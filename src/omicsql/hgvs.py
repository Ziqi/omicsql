"""HGVS DNA parser, reference checker, 3'-rule normalizer, and VCF/HGVS equivalence verifier."""

from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Literal

from omicsql.coordinates import is_symbolic_allele
from omicsql.models import AuditReport, Finding, Severity

_VALID_DNA_BASES = frozenset("ACGTNacgtn")

_COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

# Strict HGVS outer envelope: [optional_accession:]<coord_type>.<edit>
_HGVS_ENVELOPE_RE = re.compile(
    r"^(?:(?P<accession>[A-Za-z0-9_.\-]+):)?(?P<coord_type>[gcnm])\.(?P<body>.+)$"
)

# Genomic / mitochondrial / simple non-coding integer position or range
_SIMPLE_POS = r"(?P<start>\d+)(?:_(?P<end>\d+))?"

# Coding DNA (c.) position supporting UTR (*12, -15) and intronic offsets (+1, -2)
_CODING_ATOM = r"(?:[*+-]?\d+(?:[+-]\d+)?)"
_CODING_ATOM_PARSE_RE = re.compile(
    r"^(?P<prefix>[*+-]?)(?P<anchor>\d+)(?:(?P<off_sign>[+-])(?P<off_val>\d+))?$"
)
_CODING_POS_RE = re.compile(
    rf"^(?P<start>{_CODING_ATOM})(?:_(?P<end>{_CODING_ATOM}))?(?P<edit>(?:[ACGT]>[ACGT]|=|delins[ACGT]+|del[ACGT]*|dup[ACGT]*|ins[ACGT]+|inv))$"
)

# Simple numeric edit patterns (g., m., n.)
_SIMPLE_EDIT_RE = re.compile(
    rf"^{_SIMPLE_POS}(?P<edit>(?:[ACGT]>[ACGT]|=|delins[ACGT]+|del[ACGT]*|dup[ACGT]*|ins[ACGT]+|inv))$"
)

EditKind = Literal["sub", "equal", "del", "dup", "ins", "delins", "inv"]

_CODING_REGION_RANK: dict[str, int] = {"5utr": 0, "cds": 1, "3utr": 2}


@dataclass(frozen=True, slots=True)
class _CodingPos:
    """Normalized HGVS coding DNA (c.) position supporting 5' UTR, CDS, 3' UTR, and intronic offsets."""

    region: Literal["5utr", "cds", "3utr"]
    signed_anchor: int  # negative for 5utr (-15..-1), positive for cds (1..) and 3utr (1..)
    intron_offset: int  # 0 for exonic, +k for 5' intron side, -k for 3' intron side

    @property
    def order_key(self) -> tuple[int, int, int]:
        return (_CODING_REGION_RANK[self.region], self.signed_anchor, self.intron_offset)


def _parse_coding_atom(raw: str, field_name: str, full_expr: str) -> tuple[_CodingPos | None, list[Finding]]:
    findings: list[Finding] = []
    m = _CODING_ATOM_PARSE_RE.match(raw)
    if not m:
        findings.append(
            Finding(
                code="HGVS_SYNTAX_ERROR",
                severity=Severity.FAIL,
                message=f"Malformed coding HGVS coordinate atom: {raw!r}.",
                field=field_name,
                observed=raw,
            )
        )
        return None, findings

    prefix = m.group("prefix")
    anchor = int(m.group("anchor"))
    off_sign = m.group("off_sign")
    off_val_str = m.group("off_val")

    if anchor == 0:
        findings.append(
            Finding(
                code="HGVS_INVALID_POSITION_ZERO",
                severity=Severity.FAIL,
                message="HGVS coding coordinates have no position 0 (transitions directly -1 to 1).",
                field=field_name,
                observed=full_expr,
            )
        )
        return None, findings

    if prefix == "+":
        findings.append(
            Finding(
                code="HGVS_SYNTAX_ERROR",
                severity=Severity.FAIL,
                message="HGVS coding anchor cannot start with '+'; '+' is reserved for intronic offsets.",
                field=field_name,
                observed=raw,
            )
        )
        return None, findings

    intron_offset = 0
    if off_sign is not None and off_val_str is not None:
        off_val = int(off_val_str)
        if off_val == 0:
            findings.append(
                Finding(
                    code="HGVS_INVALID_INTRONIC_ZERO_OFFSET",
                    severity=Severity.FAIL,
                    message=(
                        f"HGVS intronic offset cannot be zero ({raw!r}); "
                        "offsets begin at +1 / -1 adjacent to the exon boundary."
                    ),
                    field=field_name,
                    expected="non-zero intronic offset (+/-1, +/-2, ...)",
                    observed=raw,
                )
            )
            return None, findings
        intron_offset = off_val if off_sign == "+" else -off_val

    if prefix == "-":
        return _CodingPos(region="5utr", signed_anchor=-anchor, intron_offset=intron_offset), findings
    if prefix == "*":
        return _CodingPos(region="3utr", signed_anchor=anchor, intron_offset=intron_offset), findings
    return _CodingPos(region="cds", signed_anchor=anchor, intron_offset=intron_offset), findings


def _coding_span_length(p1: _CodingPos, p2: _CodingPos) -> int | None:
    """Return exact nucleotide span length [p1..p2] inclusive when deterministically comparable."""
    if p2.order_key < p1.order_key:
        return None
    if p1.order_key == p2.order_key:
        return 1
    if p1.intron_offset == 0 and p2.intron_offset == 0:
        if p1.region == p2.region:
            return (p2.signed_anchor - p1.signed_anchor) + 1
        if p1.region == "5utr" and p2.region == "cds":
            # No position 0 exists between -1 and 1: [-1..1] covers 2 nucleotides (adjacent pair)
            return p2.signed_anchor - p1.signed_anchor
    if p1.region == p2.region and p1.signed_anchor == p2.signed_anchor:
        return (p2.intron_offset - p1.intron_offset) + 1
    return None


def reverse_complement(seq: str) -> str:
    """Return the DNA reverse complement."""
    return seq.translate(_COMPLEMENT)[::-1]


@dataclass(frozen=True, slots=True)
class ParsedHgvs:
    """Parsed HGVS DNA variant expression."""

    raw: str
    accession: str | None
    coord_type: Literal["g", "c", "n", "m"]
    kind: EditKind
    start_raw: str
    end_raw: str | None
    start: int | None
    end: int | None
    ref_allele: str | None = None
    alt_allele: str | None = None
    explicit_deleted_or_duped: str | None = None

    @property
    def is_genomic_integer(self) -> bool:
        return self.start is not None and self.coord_type in {"g", "m", "n"}


def parse_hgvs(expr: str) -> tuple[ParsedHgvs | None, tuple[Finding, ...]]:
    """Parse an HGVS DNA expression and enforce strict formal nomenclature invariants."""
    findings: list[Finding] = []
    cleaned = expr.strip()
    if not cleaned:
        findings.append(
            Finding(
                code="HGVS_EMPTY_EXPRESSION",
                severity=Severity.FAIL,
                message="HGVS expression must be non-empty.",
                field="expr",
            )
        )
        return None, tuple(findings)

    env = _HGVS_ENVELOPE_RE.match(cleaned)
    if not env:
        findings.append(
            Finding(
                code="HGVS_SYNTAX_ERROR",
                severity=Severity.FAIL,
                message=(
                    "Expression does not match HGVS DNA envelope '[ACCESSION:]<g|c|n|m>.<variant>'."
                ),
                field="expr",
                observed=cleaned,
            )
        )
        return None, tuple(findings)

    accession = env.group("accession")
    coord_type = env.group("coord_type")
    body = env.group("body")

    match = _CODING_POS_RE.match(body) if coord_type == "c" else _SIMPLE_EDIT_RE.match(body)

    if not match:
        findings.append(
            Finding(
                code="HGVS_SYNTAX_ERROR",
                severity=Severity.FAIL,
                message=f"Unsupported or malformed HGVS '{coord_type}.' variant syntax.",
                field="expr",
                observed=cleaned,
            )
        )
        return None, tuple(findings)

    start_raw = match.group("start")
    end_raw = match.group("end")
    edit = match.group("edit")

    start_int: int | None = None
    end_int: int | None = None
    span_len: int | None = None
    is_inverted_range = False
    if coord_type != "c":
        start_int = int(start_raw)
        end_int = int(end_raw) if end_raw is not None else start_int
        if start_int < 1:
            findings.append(
                Finding(
                    code="HGVS_INVALID_POSITION_ZERO",
                    severity=Severity.FAIL,
                    message="HGVS coordinates are strictly 1-based (position 0 does not exist).",
                    field="start",
                    expected=">= 1",
                    observed=start_int,
                )
            )
        if end_raw is not None and end_int < start_int:
            is_inverted_range = True
            findings.append(
                Finding(
                    code="HGVS_INVERTED_RANGE",
                    severity=Severity.FAIL,
                    message="HGVS coordinate range must satisfy start <= end.",
                    field="range",
                    expected=f"{end_int}_{start_int}",
                    observed=f"{start_int}_{end_int}",
                )
            )
        else:
            if end_raw is not None and end_int == start_int:
                findings.append(
                    Finding(
                        code="HGVS_REDUNDANT_SINGLE_BASE_RANGE",
                        severity=Severity.WARN,
                        message="Single-base range 'X_X' should be written as single coordinate 'X'.",
                        field="range",
                        expected=str(start_int),
                        observed=f"{start_int}_{end_int}",
                    )
                )
            if start_int >= 1:
                span_len = end_int - start_int + 1
    else:
        c_start, f_start = _parse_coding_atom(start_raw, "start", cleaned)
        findings.extend(f_start)
        c_end: _CodingPos | None = c_start
        if end_raw is not None:
            c_end, f_end = _parse_coding_atom(end_raw, "end", cleaned)
            findings.extend(f_end)

        if c_start is not None and c_end is not None:
            if end_raw is not None and c_end.order_key < c_start.order_key:
                is_inverted_range = True
                findings.append(
                    Finding(
                        code="HGVS_INVERTED_RANGE",
                        severity=Severity.FAIL,
                        message="HGVS coding coordinate range must satisfy start <= end.",
                        field="range",
                        expected=f"{end_raw}_{start_raw}",
                        observed=f"{start_raw}_{end_raw}",
                    )
                )
            else:
                if end_raw is not None and c_end.order_key == c_start.order_key:
                    findings.append(
                        Finding(
                            code="HGVS_REDUNDANT_SINGLE_BASE_RANGE",
                            severity=Severity.WARN,
                            message="Single-base range 'X_X' should be written as single coordinate 'X'.",
                            field="range",
                            expected=start_raw,
                            observed=f"{start_raw}_{end_raw}",
                        )
                    )
                span_len = _coding_span_length(c_start, c_end)

    kind: EditKind
    ref_allele: str | None = None
    alt_allele: str | None = None
    explicit_seq: str | None = None

    if ">" in edit:
        kind = "sub"
        ref_allele, alt_allele = edit.split(">", 1)
        if end_raw is not None:
            findings.append(
                Finding(
                    code="HGVS_SUB_WITH_RANGE",
                    severity=Severity.FAIL,
                    message="Single-nucleotide substitution ('>') cannot specify a multi-base range; use 'delins'.",
                    field="edit",
                    observed=cleaned,
                )
            )
        if ref_allele == alt_allele:
            findings.append(
                Finding(
                    code="HGVS_SYNONYMOUS_NOOP_SUBSTITUTION",
                    severity=Severity.FAIL,
                    message=(
                        f"Substitution '{ref_allele}>{alt_allele}' has identical reference and alternate "
                        "bases (use '=' for no-change; invalid no-op notation)."
                    ),
                    field="edit",
                    expected=f"{start_raw}=",
                    observed=edit,
                )
            )
    elif edit == "=":
        kind = "equal"
    elif edit.startswith("delins"):
        kind = "delins"
        alt_allele = edit[len("delins") :]
    elif edit.startswith("del"):
        kind = "del"
        suffix = edit[len("del") :]
        if suffix:
            explicit_seq = suffix
            findings.append(
                Finding(
                    code="HGVS_DEPRECATED_DEL_SEQUENCE",
                    severity=Severity.WARN,
                    message="Trailing deleted bases after 'del' are deprecated in HGVS v20+.",
                    field="edit",
                    observed=edit,
                )
            )
            if span_len is not None and len(suffix) != span_len:
                findings.append(
                    Finding(
                        code="HGVS_DEL_LENGTH_MISMATCH",
                        severity=Severity.FAIL,
                        message=(
                            "Length of explicit deleted sequence does not match the coordinate span."
                        ),
                        field="edit",
                        expected=span_len,
                        observed=len(suffix),
                    )
                )
    elif edit.startswith("dup"):
        kind = "dup"
        suffix = edit[len("dup") :]
        if suffix:
            explicit_seq = suffix
            findings.append(
                Finding(
                    code="HGVS_DEPRECATED_DUP_SEQUENCE",
                    severity=Severity.WARN,
                    message="Trailing duplicated bases after 'dup' are deprecated in HGVS v20+.",
                    field="edit",
                    observed=edit,
                )
            )
            if span_len is not None and len(suffix) != span_len:
                findings.append(
                    Finding(
                        code="HGVS_DUP_LENGTH_MISMATCH",
                        severity=Severity.FAIL,
                        message=(
                            "Length of explicit duplicated sequence does not match the coordinate span."
                        ),
                        field="edit",
                        expected=span_len,
                        observed=len(suffix),
                    )
                )
    elif edit.startswith("ins"):
        kind = "ins"
        alt_allele = edit[len("ins") :]
        if end_raw is None:
            findings.append(
                Finding(
                    code="HGVS_INS_MISSING_FLANKING_PAIR",
                    severity=Severity.FAIL,
                    message="HGVS insertion must specify two adjacent flanking coordinates (e.g. 'g.100_101insA').",
                    field="range",
                    observed=cleaned,
                )
            )
        elif not is_inverted_range and span_len is not None and span_len != 2:
            findings.append(
                Finding(
                    code="HGVS_INS_NON_ADJACENT_POSITIONS",
                    severity=Severity.FAIL,
                    message=(
                        f"HGVS insertion flanking coordinates must be strictly adjacent (2-base pair), "
                        f"got {start_raw}_{end_raw} (span={span_len})."
                    ),
                    field="range",
                    expected="adjacent flanking coordinate pair",
                    observed=f"{start_raw}_{end_raw}",
                )
            )
    elif edit == "inv":
        kind = "inv"
        if end_raw is None or (not is_inverted_range and span_len is not None and span_len < 2):
            findings.append(
                Finding(
                    code="HGVS_INV_TOO_SHORT",
                    severity=Severity.FAIL,
                    message="HGVS inversion requires at least 2 nucleotides (end > start).",
                    field="range",
                    observed=cleaned,
                )
            )
    else:
        findings.append(
            Finding(
                code="HGVS_SYNTAX_ERROR",
                severity=Severity.FAIL,
                message="Unrecognized HGVS edit.",
                field="edit",
                observed=edit,
            )
        )
        return None, tuple(findings)

    parsed = ParsedHgvs(
        raw=cleaned,
        accession=accession,
        coord_type=coord_type,  # type: ignore[arg-type]
        kind=kind,
        start_raw=start_raw,
        end_raw=end_raw,
        start=start_int,
        end=end_int,
        ref_allele=ref_allele,
        alt_allele=alt_allele,
        explicit_deleted_or_duped=explicit_seq,
    )
    return parsed, tuple(findings)


def apply_hgvs_to_reference(
    parsed: ParsedHgvs,
    ref_seq: str,
    *,
    origin_1based: int = 1,
) -> str:
    """Apply a validated integer-coordinate HGVS edit to a reference sequence slice and return mutated allele."""
    if not parsed.is_genomic_integer or parsed.start is None or parsed.end is None:
        raise ValueError("Applying HGVS to a raw reference slice requires integer coordinates (g./m./n.).")

    ref = ref_seq.upper()
    rel_start = parsed.start - origin_1based
    rel_end = parsed.end - origin_1based  # inclusive 0-based index

    if rel_start < 0 or rel_end >= len(ref):
        raise ValueError(
            f"HGVS coordinates [{parsed.start}, {parsed.end}] exceed reference slice "
            f"[{origin_1based}, {origin_1based + len(ref) - 1}]."
        )

    if parsed.kind == "equal":
        return ref
    if parsed.kind == "sub":
        assert parsed.alt_allele is not None
        return ref[:rel_start] + parsed.alt_allele + ref[rel_start + 1 :]
    if parsed.kind == "del":
        return ref[:rel_start] + ref[rel_end + 1 :]
    if parsed.kind == "dup":
        duped = ref[rel_start : rel_end + 1]
        return ref[: rel_end + 1] + duped + ref[rel_end + 1 :]
    if parsed.kind == "ins":
        assert parsed.alt_allele is not None
        # Insertion occurs strictly between parsed.start (rel_start) and parsed.end (rel_start + 1)
        return ref[: rel_start + 1] + parsed.alt_allele + ref[rel_start + 1 :]
    if parsed.kind == "delins":
        assert parsed.alt_allele is not None
        return ref[:rel_start] + parsed.alt_allele + ref[rel_end + 1 :]
    if parsed.kind == "inv":
        segment = ref[rel_start : rel_end + 1]
        return ref[:rel_start] + reverse_complement(segment) + ref[rel_end + 1 :]
    raise ValueError(f"Unsupported HGVS kind: {parsed.kind}")


def _format_hgvs(
    accession: str | None,
    coord_type: str,
    body: str,
) -> str:
    prefix = f"{accession}:" if accession else ""
    return f"{prefix}{coord_type}.{body}"


def _canonical_hgvs_from_haplotypes(
    ref_seq: str,
    alt_seq: str,
    *,
    origin_1based: int = 1,
    accession: str | None = None,
    coord_type: str = "g",
    equal_span: tuple[int, int] | None = None,
) -> str:
    """Derive the canonical HGVS 3'-rule expression from (ref_seq, alt_seq)."""
    ref = ref_seq.upper()
    alt = alt_seq.upper()
    if ref == alt:
        if equal_span is not None:
            s_pos, e_pos = equal_span
            body = f"{s_pos}=" if s_pos == e_pos else f"{s_pos}_{e_pos}="
        else:
            body = f"{origin_1based}="
        return _format_hgvs(accession, coord_type, body)

    # Maximizing the common prefix before trimming the common suffix places the minimal diff
    # at the rightmost (3'-shifted) coordinates, satisfying the HGVS 3'-rule in one pass.
    min_len = min(len(ref), len(alt))
    prefix = 0
    while prefix < min_len and ref[prefix] == alt[prefix]:
        prefix += 1

    rem_ref = ref[prefix:]
    rem_alt = alt[prefix:]
    suffix = 0
    rem_min = min(len(rem_ref), len(rem_alt))
    while suffix < rem_min and rem_ref[len(rem_ref) - 1 - suffix] == rem_alt[len(rem_alt) - 1 - suffix]:
        suffix += 1

    del_seq = rem_ref[: len(rem_ref) - suffix]
    ins_seq = rem_alt[: len(rem_alt) - suffix]
    start_idx = prefix

    if del_seq and not ins_seq:
        pos_start = origin_1based + start_idx
        pos_end = pos_start + len(del_seq) - 1
        span = f"{pos_start}" if pos_start == pos_end else f"{pos_start}_{pos_end}"
        return _format_hgvs(accession, coord_type, f"{span}del")

    if not del_seq and ins_seq:
        # HGVS requires tandem copies matching the immediately preceding reference bases to use 'dup'.
        ilen = len(ins_seq)
        if start_idx >= ilen and ref[start_idx - ilen : start_idx] == ins_seq:
            dup_start = origin_1based + start_idx - ilen
            dup_end = origin_1based + start_idx - 1
            span = f"{dup_start}" if dup_start == dup_end else f"{dup_start}_{dup_end}"
            return _format_hgvs(accession, coord_type, f"{span}dup")

        left_pos = origin_1based + start_idx - 1
        right_pos = origin_1based + start_idx
        return _format_hgvs(accession, coord_type, f"{left_pos}_{right_pos}ins{ins_seq}")

    if len(del_seq) == 1 and len(ins_seq) == 1:
        pos = origin_1based + start_idx
        return _format_hgvs(accession, coord_type, f"{pos}{del_seq}>{ins_seq}")

    if len(del_seq) == len(ins_seq) and len(del_seq) >= 2 and ins_seq == reverse_complement(del_seq):
        pos_start = origin_1based + start_idx
        pos_end = pos_start + len(del_seq) - 1
        return _format_hgvs(accession, coord_type, f"{pos_start}_{pos_end}inv")

    pos_start = origin_1based + start_idx
    pos_end = pos_start + len(del_seq) - 1
    span = f"{pos_start}" if pos_start == pos_end else f"{pos_start}_{pos_end}"
    return _format_hgvs(accession, coord_type, f"{span}delins{ins_seq}")


def verify_hgvs_against_reference(
    expr: str,
    ref_seq: str,
    *,
    origin_1based: int = 1,
    enforce_canonical_3prime: bool = False,
) -> AuditReport:
    """Verify HGVS syntax, reference bases, and optional 3'-rule canonical form."""
    parsed, parse_findings = parse_hgvs(expr)
    findings: list[Finding] = list(parse_findings)

    canonical_hgvs: str | None = None
    ref_upper = ref_seq.upper()

    if parsed is not None and not any(f.severity is Severity.FAIL for f in findings):
        if not parsed.is_genomic_integer or parsed.start is None or parsed.end is None:
            findings.append(
                Finding(
                    code="HGVS_CODING_REQUIRES_TRANSCRIPT_MODEL",
                    severity=Severity.WARN,
                    message=(
                        "Coding HGVS ('c.') syntax validated; full exon/intron reference verification "
                        "requires a transcript exon map."
                    ),
                    field="coord_type",
                    observed=parsed.coord_type,
                )
            )
        else:
            rel_start = parsed.start - origin_1based
            rel_end = parsed.end - origin_1based
            if rel_start < 0 or rel_end >= len(ref_upper):
                findings.append(
                    Finding(
                        code="HGVS_COORDINATE_OUT_OF_BOUNDS",
                        severity=Severity.FAIL,
                        message="HGVS coordinate exceeds the supplied reference sequence boundaries.",
                        field="range",
                        expected=f"[{origin_1based}, {origin_1based + len(ref_upper) - 1}]",
                        observed=f"[{parsed.start}, {parsed.end}]",
                    )
                )
            else:
                observed_ref = ref_upper[rel_start : rel_end + 1]

                # Substitution reference base check + strand-flip / ±1 shift diagnostics
                if (
                    parsed.kind == "sub"
                    and parsed.ref_allele is not None
                    and observed_ref != parsed.ref_allele
                ):
                    details: dict[str, object] = {}
                    code = "HGVS_REF_BASE_MISMATCH"
                    if reverse_complement(observed_ref) == parsed.ref_allele:
                        code = "HGVS_REF_MISMATCH_POSSIBLE_STRAND_FLIP"
                        details["strand_flip_complement_match"] = True
                    shift_matches: list[int] = []
                    if rel_start - 1 >= 0 and ref_upper[rel_start - 1] == parsed.ref_allele:
                        shift_matches.append(-1)
                    if rel_start + 1 < len(ref_upper) and ref_upper[rel_start + 1] == parsed.ref_allele:
                        shift_matches.append(+1)
                    if shift_matches:
                        details["nearby_base_shifts"] = shift_matches
                        if code == "HGVS_REF_BASE_MISMATCH":
                            code = "HGVS_REF_MISMATCH_POSSIBLE_OFF_BY_ONE"
                    findings.append(
                        Finding(
                            code=code,
                            severity=Severity.FAIL,
                            message=(
                                f"Reference base at position {parsed.start} is '{observed_ref}', "
                                f"not '{parsed.ref_allele}'."
                            ),
                            field="ref_allele",
                            expected=observed_ref,
                            observed=parsed.ref_allele,
                            details=details,
                        )
                    )

                # Explicit del / dup sequence verification
                if parsed.explicit_deleted_or_duped is not None and observed_ref != parsed.explicit_deleted_or_duped:
                    findings.append(
                        Finding(
                            code="HGVS_EXPLICIT_SEQ_MISMATCH",
                            severity=Severity.FAIL,
                            message=(
                                f"Explicit bases '{parsed.explicit_deleted_or_duped}' do not match "
                                f"reference sequence '{observed_ref}' at [{parsed.start}, {parsed.end}]."
                            ),
                            field="edit",
                            expected=observed_ref,
                            observed=parsed.explicit_deleted_or_duped,
                        )
                    )

                if not any(f.severity is Severity.FAIL for f in findings):
                    mutated = apply_hgvs_to_reference(parsed, ref_upper, origin_1based=origin_1based)
                    canonical_hgvs = _canonical_hgvs_from_haplotypes(
                        ref_upper,
                        mutated,
                        origin_1based=origin_1based,
                        accession=parsed.accession,
                        coord_type=parsed.coord_type,
                        equal_span=(parsed.start, parsed.end) if parsed.kind == "equal" else None,
                    )
                    if canonical_hgvs != parsed.raw:
                        is_ins_to_dup = parsed.kind == "ins" and "dup" in canonical_hgvs
                        code = "HGVS_INS_IS_TANDEM_DUP" if is_ins_to_dup else "HGVS_NOT_3PRIME_NORMALIZED"
                        findings.append(
                            Finding(
                                code=code,
                                severity=Severity.FAIL if enforce_canonical_3prime else Severity.WARN,
                                message=(
                                    "HGVS expression is valid but not in canonical 3'-shifted form."
                                ),
                                field="expr",
                                expected=canonical_hgvs,
                                observed=parsed.raw,
                            )
                        )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="hgvs.verify",
        findings=tuple(findings),
        summary={
            "input": expr,
            "parsed_kind": parsed.kind if parsed else None,
            "canonical_3prime": canonical_hgvs,
        },
    )


def normalize_hgvs_3prime(
    expr: str,
    ref_seq: str,
    *,
    origin_1based: int = 1,
) -> str:
    """Normalize a genomic HGVS expression to its unique canonical 3'-shifted form."""
    report = verify_hgvs_against_reference(expr, ref_seq, origin_1based=origin_1based)
    if not report.ok or report.summary.get("canonical_3prime") is None:
        raise ValueError(f"Cannot normalize invalid HGVS {expr!r}: {report.error_codes}")
    return str(report.summary["canonical_3prime"])


def are_hgvs_equivalent(
    expr_a: str,
    expr_b: str,
    ref_seq: str,
    *,
    origin_1based: int = 1,
) -> AuditReport:
    """Check whether two integer-coordinate HGVS expressions produce the same mutated haplotype."""
    rep_a = verify_hgvs_against_reference(expr_a, ref_seq, origin_1based=origin_1based)
    rep_b = verify_hgvs_against_reference(expr_b, ref_seq, origin_1based=origin_1based)
    findings: list[Finding] = []
    if not rep_a.ok:
        findings.append(
            Finding(
                code="HGVS_LHS_INVALID",
                severity=Severity.FAIL,
                message=f"Left-hand HGVS expression failed verification: {rep_a.error_codes}",
                field="expr_a",
                observed=expr_a,
            )
        )
    if not rep_b.ok:
        findings.append(
            Finding(
                code="HGVS_RHS_INVALID",
                severity=Severity.FAIL,
                message=f"Right-hand HGVS expression failed verification: {rep_b.error_codes}",
                field="expr_b",
                observed=expr_b,
            )
        )

    equivalent = False
    canon_a = rep_a.summary.get("canonical_3prime")
    canon_b = rep_b.summary.get("canonical_3prime")
    if rep_a.ok and rep_b.ok:
        parsed_a, _ = parse_hgvs(expr_a)
        parsed_b, _ = parse_hgvs(expr_b)
        assert parsed_a is not None and parsed_b is not None
        # Coding c. coordinates cannot be projected onto a raw slice without an exon model.
        for field_name, raw_expr, parsed in (("expr_a", expr_a, parsed_a), ("expr_b", expr_b, parsed_b)):
            if not parsed.is_genomic_integer or parsed.start is None or parsed.end is None:
                findings.append(
                    Finding(
                        code="HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS",
                        severity=Severity.FAIL,
                        message=(
                            "Haplotype equivalence requires integer coordinates (g./m./n.); "
                            "coding ('c.') expressions require a transcript exon model."
                        ),
                        field=field_name,
                        observed=raw_expr,
                    )
                )
        if not any(f.severity is Severity.FAIL for f in findings):
            hap_a = apply_hgvs_to_reference(parsed_a, ref_seq, origin_1based=origin_1based)
            hap_b = apply_hgvs_to_reference(parsed_b, ref_seq, origin_1based=origin_1based)
            equivalent = hap_a == hap_b
            if not equivalent:
                findings.append(
                    Finding(
                        code="HGVS_NOT_EQUIVALENT",
                        severity=Severity.FAIL,
                        message="HGVS expressions yield distinct mutated haplotypes on the reference sequence.",
                        expected=canon_a,
                        observed=canon_b,
                    )
                )

    ok = equivalent and not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="hgvs.equivalence",
        findings=tuple(findings),
        summary={
            "expr_a": expr_a,
            "expr_b": expr_b,
            "canonical_a": canon_a,
            "canonical_b": canon_b,
            "equivalent": equivalent,
        },
    )


def verify_vcf_hgvs_equivalence(
    vcf_pos: int,
    vcf_ref: str,
    vcf_alt: str,
    hgvs_expr: str,
    ref_seq: str,
    *,
    origin_1based: int = 1,
) -> AuditReport:
    """Check haplotype equivalence between a left-aligned VCF allele and a 3'-aligned HGVS expression."""
    findings: list[Finding] = []
    ref_upper = ref_seq.upper()
    vref = vcf_ref.upper()
    valt = vcf_alt.upper()

    if not vref or any(ch not in _VALID_DNA_BASES for ch in vref):
        findings.append(
            Finding(
                code="VCF_INVALID_REF_BASES",
                severity=Severity.FAIL,
                message="VCF-to-HGVS haplotype equivalence requires a non-empty DNA REF allele (A/C/G/T/N).",
                field="vcf_ref",
                observed=vref,
            )
        )
        return AuditReport(ok=False, module="hgvs.vcf_equivalence", findings=tuple(findings))

    if not valt or is_symbolic_allele(valt) or any(ch not in _VALID_DNA_BASES for ch in valt):
        findings.append(
            Finding(
                code="VCF_INVALID_ALT_BASES",
                severity=Severity.FAIL,
                message="VCF-to-HGVS haplotype equivalence requires a concrete DNA ALT allele (A/C/G/T/N).",
                field="vcf_alt",
                observed=valt,
            )
        )
        return AuditReport(ok=False, module="hgvs.vcf_equivalence", findings=tuple(findings))

    rel_idx = vcf_pos - origin_1based
    if vcf_pos < 1 or rel_idx < 0 or rel_idx + len(vref) > len(ref_upper):
        findings.append(
            Finding(
                code="VCF_OUT_OF_REFERENCE_BOUNDS",
                severity=Severity.FAIL,
                message="VCF coordinates exceed the supplied reference sequence slice.",
                field="vcf_pos",
                observed=vcf_pos,
            )
        )
        return AuditReport(ok=False, module="hgvs.vcf_equivalence", findings=tuple(findings))

    actual_ref = ref_upper[rel_idx : rel_idx + len(vref)]
    if actual_ref != vref:
        findings.append(
            Finding(
                code="VCF_REF_MISMATCH",
                severity=Severity.FAIL,
                message="VCF REF does not match the supplied reference sequence.",
                field="vcf_ref",
                expected=actual_ref,
                observed=vref,
            )
        )
        return AuditReport(ok=False, module="hgvs.vcf_equivalence", findings=tuple(findings))

    vcf_hap = ref_upper[:rel_idx] + valt + ref_upper[rel_idx + len(vref) :]
    vcf_canonical_hgvs = _canonical_hgvs_from_haplotypes(
        ref_upper,
        vcf_hap,
        origin_1based=origin_1based,
    )

    hgvs_report = verify_hgvs_against_reference(hgvs_expr, ref_upper, origin_1based=origin_1based)
    if not hgvs_report.ok:
        findings.extend(hgvs_report.findings)
        return AuditReport(
            ok=False,
            module="hgvs.vcf_equivalence",
            findings=tuple(findings),
            summary={"vcf_canonical_hgvs": vcf_canonical_hgvs, "hgvs_expr": hgvs_expr},
        )

    parsed_hgvs, _ = parse_hgvs(hgvs_expr)
    assert parsed_hgvs is not None
    if not parsed_hgvs.is_genomic_integer or parsed_hgvs.start is None or parsed_hgvs.end is None:
        findings.append(
            Finding(
                code="HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS",
                severity=Severity.FAIL,
                message=(
                    "VCF-to-HGVS haplotype equivalence requires integer coordinates (g./m./n.); "
                    "coding ('c.') expressions require a transcript exon model."
                ),
                field="hgvs_expr",
                observed=hgvs_expr,
            )
        )
        return AuditReport(
            ok=False,
            module="hgvs.vcf_equivalence",
            findings=tuple(findings),
            summary={
                "vcf": {"pos": vcf_pos, "ref": vref, "alt": valt},
                "vcf_canonical_hgvs": vcf_canonical_hgvs,
                "hgvs_expr": hgvs_expr,
                "hgvs_canonical": None,
                "equivalent": False,
            },
        )
    hgvs_hap = apply_hgvs_to_reference(parsed_hgvs, ref_upper, origin_1based=origin_1based)

    # Compare haplotypes directly (ignores optional accession prefix differences)
    equivalent = vcf_hap == hgvs_hap
    if not equivalent:
        findings.append(
            Finding(
                code="VCF_HGVS_HAPLOTYPE_DISCORDANCE",
                severity=Severity.FAIL,
                message="VCF variant and HGVS expression produce different mutated sequences.",
                expected=vcf_canonical_hgvs,
                observed=hgvs_report.summary.get("canonical_3prime"),
            )
        )

    return AuditReport(
        ok=equivalent,
        module="hgvs.vcf_equivalence",
        findings=tuple(findings),
        summary={
            "vcf": {"pos": vcf_pos, "ref": vref, "alt": valt},
            "vcf_canonical_hgvs": vcf_canonical_hgvs,
            "hgvs_expr": hgvs_expr,
            "hgvs_canonical": hgvs_report.summary.get("canonical_3prime"),
            "equivalent": equivalent,
        },
    )
