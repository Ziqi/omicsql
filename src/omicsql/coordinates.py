"""VCF (1-based closed) and BED (0-based half-open) coordinate conversion and alignment checks."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

from omicsql.models import AuditReport, Finding, Severity, normalize_chrom

_VALID_DNA_CHARS = frozenset("ACGTNacgtn")


@dataclass(frozen=True, slots=True)
class BedInterval:
    """0-based, half-open genomic interval [start, end)."""

    chrom: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start


@dataclass(frozen=True, slots=True)
class ClosedInterval1Based:
    """1-based, closed genomic interval [start, end]."""

    chrom: str
    start: int
    end: int

    @property
    def length(self) -> int:
        return self.end - self.start + 1


def is_symbolic_allele(allele: str | None) -> bool:
    """Return True for VCF symbolic alleles (<DEL>, <INS>, *, breakends)."""
    if not allele:
        return False
    a = allele.strip()
    return (
        (a.startswith("<") and a.endswith(">"))
        or a == "*"
        or "[" in a
        or "]" in a
    )


def validate_bed_interval(
    chrom: str,
    start: int,
    end: int,
    *,
    allow_zero_width: bool = False,
) -> AuditReport:
    """Validate BED 0-based half-open interval invariants."""
    findings: list[Finding] = []
    if not chrom or not chrom.strip():
        findings.append(
            Finding(
                code="BED_EMPTY_CHROM",
                severity=Severity.FAIL,
                message="BED chromosome/contig name must be non-empty.",
                field="chrom",
                observed=chrom,
            )
        )
    if start < 0:
        findings.append(
            Finding(
                code="BED_START_NEGATIVE",
                severity=Severity.FAIL,
                message="BED 0-based start coordinate cannot be negative.",
                field="start",
                expected=">= 0",
                observed=start,
            )
        )
    if end < 0:
        findings.append(
            Finding(
                code="BED_END_NEGATIVE",
                severity=Severity.FAIL,
                message="BED end coordinate cannot be negative.",
                field="end",
                expected=">= 0",
                observed=end,
            )
        )
    if start > end:
        findings.append(
            Finding(
                code="BED_INVERTED_INTERVAL",
                severity=Severity.FAIL,
                message="BED interval has start > end (inverted coordinates).",
                field="start..end",
                expected="start <= end",
                observed=f"[{start}, {end})",
            )
        )
    elif start == end and not allow_zero_width:
        findings.append(
            Finding(
                code="BED_ZERO_WIDTH_INTERVAL",
                severity=Severity.FAIL,
                message=(
                    "BED interval has zero width (start == end). "
                    "Possible closed-interval misuse (e.g. [x, x] instead of [x, x+1))."
                ),
                field="start..end",
                expected="start < end",
                observed=f"[{start}, {end})",
            )
        )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="coordinates.bed",
        findings=tuple(findings),
        summary={
            "chrom": chrom,
            "start": start,
            "end": end,
            "length": end - start,
            "coordinate_system": "0-based half-open [start, end)",
        },
    )


def bed_to_1based_closed(chrom: str, start: int, end: int) -> ClosedInterval1Based:
    """Convert a non-empty BED 0-based half-open [start, end) interval to 1-based closed [start+1, end]."""
    report = validate_bed_interval(chrom, start, end, allow_zero_width=False)
    if not report.ok:
        raise ValueError(f"Invalid BED interval: {report.error_codes}")
    return ClosedInterval1Based(chrom=chrom.strip(), start=start + 1, end=end)


def closed_1based_to_bed(chrom: str, start: int, end: int) -> BedInterval:
    """Convert a 1-based closed [start, end] interval to BED 0-based half-open [start-1, end)."""
    if not chrom or not chrom.strip():
        raise ValueError("Chromosome name must be non-empty")
    if start < 1:
        raise ValueError(f"1-based start must be >= 1, got {start}")
    if end < start:
        raise ValueError(f"1-based closed interval has end < start: [{start}, {end}]")
    return BedInterval(chrom=chrom.strip(), start=start - 1, end=end)


def trim_vcf_alleles(pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """Trim shared suffix then shared prefix from a VCF allele pair without reference left-shifting."""
    r = ref.upper()
    a = alt.upper()
    p = pos

    # Trim suffix before prefix so right-padded indels reduce to their minimal span.
    while r and a and r[-1] == a[-1]:
        r = r[:-1]
        a = a[:-1]

    while r and a and r[0] == a[0]:
        r = r[1:]
        a = a[1:]
        p += 1

    return p, r, a


def vcf_to_bed(
    chrom: str,
    pos: int,
    ref: str,
    alt: str | None = None,
    *,
    info_end: int | None = None,
    mode: Literal["full_ref", "minimal_affected"] = "full_ref",
) -> BedInterval:
    """Convert a VCF (1-based) record to a BED (0-based half-open) interval.

    Modes:
      - 'full_ref': exact span of REF bases [pos - 1, pos - 1 + len(ref)) (or [pos - 1, info_end)
        for symbolic alleles when info_end is provided).
      - 'minimal_affected': trims unchanged VCF anchor bases when `alt` is concrete:
          * Deletion (100, 'ATG', 'A') -> [100, 102) (the deleted 2 bases at 1-based 101..102)
          * Insertion (100, 'A', 'ACGT') -> [100, 100) (zero-width insertion point after base 100)
          * SNV / MNV / Complex -> exact affected [trimmed_pos - 1, trimmed_pos - 1 + len(trimmed_ref))
    """
    if not chrom or not chrom.strip():
        raise ValueError("VCF chromosome must be non-empty")
    if pos < 0:
        raise ValueError(f"VCF POS cannot be negative: {pos}")
    if pos == 0:
        # VCF 4.3 §1.4.1.2: POS=0 is strictly reserved for telomeric events before base 1.
        if alt is None or not is_symbolic_allele(alt):
            raise ValueError(
                "VCF POS=0 is only legal for telomeric symbolic/breakend records; "
                "standard VCF coordinates are 1-based."
            )
        if info_end is not None and info_end < 0:
            raise ValueError(f"VCF INFO/END ({info_end}) cannot be negative for POS=0")
        end = info_end if info_end is not None else 0
        return BedInterval(chrom=chrom.strip(), start=0, end=end)
    if not ref:
        raise ValueError("VCF REF allele must be non-empty")

    if info_end is not None and (alt is None or is_symbolic_allele(alt)):
        if info_end < pos:
            raise ValueError(f"VCF INFO/END ({info_end}) cannot be less than POS ({pos})")
        return BedInterval(chrom=chrom.strip(), start=pos - 1, end=info_end)

    if mode == "full_ref" or alt is None or is_symbolic_allele(alt):
        return BedInterval(chrom=chrom.strip(), start=pos - 1, end=pos - 1 + len(ref))

    if mode == "minimal_affected":
        trimmed_pos, trimmed_ref, _trimmed_alt = trim_vcf_alleles(pos, ref, alt)
        start = trimmed_pos - 1
        end = start + len(trimmed_ref)
        return BedInterval(chrom=chrom.strip(), start=start, end=end)

    raise ValueError(f"Unsupported conversion mode: {mode!r}")


def verify_vcf_bed_alignment(
    vcf_chrom: str,
    vcf_pos: int,
    vcf_ref: str,
    vcf_alt: str | None = None,
    *,
    bed_chrom: str,
    bed_start: int,
    bed_end: int,
    info_end: int | None = None,
    ref_seq: str | None = None,
    ref_origin_1based: int = 1,
    contig_policy: Literal["strict", "normalize_warn", "normalize_allow"] = "normalize_warn",
) -> AuditReport:
    """Verify whether a VCF record (1-based closed) and BED interval (0-based half-open) denote the same locus."""
    findings: list[Finding] = []
    matched_mode: str | None = None

    if vcf_pos <= 0:
        if vcf_pos == 0 and is_symbolic_allele(vcf_alt):
            findings.append(
                Finding(
                    code="VCF_TELOMERIC_POS_ZERO",
                    severity=Severity.WARN,
                    message="VCF POS=0 telomeric symbolic record detected.",
                    field="vcf_pos",
                    observed=vcf_pos,
                )
            )
        else:
            findings.append(
                Finding(
                    code="COORD_ZERO_BASED_IN_VCF",
                    severity=Severity.FAIL,
                    message=(
                        "VCF POS must be >= 1 (1-based). POS <= 0 indicates a 0-based coordinate "
                        "leaked into a VCF field."
                    ),
                    field="vcf_pos",
                    expected=">= 1",
                    observed=vcf_pos,
                )
            )

    if not vcf_ref or any(ch not in _VALID_DNA_CHARS for ch in vcf_ref):
        findings.append(
            Finding(
                code="VCF_INVALID_REF_BASES",
                severity=Severity.FAIL,
                message="VCF REF must contain only valid DNA bases (A/C/G/T/N).",
                field="vcf_ref",
                observed=vcf_ref,
            )
        )

    # Zero-width BED [x, x) is legal here because minimal_affected represents pure insertions that way.
    bed_check = validate_bed_interval(bed_chrom, bed_start, bed_end, allow_zero_width=True)
    findings.extend(bed_check.findings)

    norm_vcf_chrom = normalize_chrom(vcf_chrom, style="ucsc") if vcf_chrom.strip() else ""
    norm_bed_chrom = normalize_chrom(bed_chrom, style="ucsc") if bed_chrom.strip() else ""
    if vcf_chrom.strip() != bed_chrom.strip():
        if norm_vcf_chrom == norm_bed_chrom and norm_vcf_chrom:
            if contig_policy == "strict":
                findings.append(
                    Finding(
                        code="COORD_CONTIG_STYLE_MISMATCH",
                        severity=Severity.FAIL,
                        message="VCF and BED use different contig naming styles (UCSC vs Ensembl).",
                        field="chrom",
                        expected=vcf_chrom,
                        observed=bed_chrom,
                        details={"canonical_ucsc": norm_vcf_chrom},
                    )
                )
            elif contig_policy == "normalize_warn":
                findings.append(
                    Finding(
                        code="COORD_CONTIG_STYLE_MISMATCH",
                        severity=Severity.WARN,
                        message=(
                            "VCF and BED match after normalization, but raw contig prefixes differ "
                            "(silent join drop risk in downstream tools)."
                        ),
                        field="chrom",
                        expected=vcf_chrom,
                        observed=bed_chrom,
                        details={"canonical_ucsc": norm_vcf_chrom},
                    )
                )
        else:
            findings.append(
                Finding(
                    code="COORD_CHROM_MISMATCH",
                    severity=Severity.FAIL,
                    message="VCF and BED refer to different chromosomes/contigs.",
                    field="chrom",
                    expected=vcf_chrom,
                    observed=bed_chrom,
                )
            )

    expected_full: BedInterval | None = None
    expected_min: BedInterval | None = None
    has_invalid_info_end = False
    if (
        info_end is not None
        and (vcf_alt is None or is_symbolic_allele(vcf_alt))
        and ((vcf_pos >= 1 and info_end < vcf_pos) or (vcf_pos == 0 and info_end < 0))
    ):
        has_invalid_info_end = True
        findings.append(
            Finding(
                code="VCF_INVALID_INFO_END",
                severity=Severity.FAIL,
                message=(
                    f"VCF INFO/END ({info_end}) cannot be less than "
                    f"{'0 for telomeric POS=0' if vcf_pos == 0 else f'POS ({vcf_pos})'}."
                ),
                field="info_end",
                expected=f">= {vcf_pos}",
                observed=info_end,
            )
        )

    is_valid_telo_zero = vcf_pos == 0 and is_symbolic_allele(vcf_alt)
    if (
        not has_invalid_info_end
        and vcf_chrom.strip()
        and vcf_ref
        and (vcf_pos >= 1 or is_valid_telo_zero)
    ):
        expected_full = vcf_to_bed(
            vcf_chrom, vcf_pos, vcf_ref, vcf_alt, info_end=info_end, mode="full_ref"
        )
        if vcf_alt is not None and not is_symbolic_allele(vcf_alt):
            expected_min = vcf_to_bed(
                vcf_chrom, vcf_pos, vcf_ref, vcf_alt, info_end=info_end, mode="minimal_affected"
            )

        if bed_start == expected_full.start and bed_end == expected_full.end:
            matched_mode = "full_ref"
        elif expected_min is not None and bed_start == expected_min.start and bed_end == expected_min.end:
            matched_mode = "minimal_affected"
        else:
            if bed_start == expected_full.start + 1 and bed_end == expected_full.end + 1:
                findings.append(
                    Finding(
                        code="COORD_OFF_BY_ONE_VCF_TO_BED",
                        severity=Severity.FAIL,
                        message=(
                            "Observed BED interval is shifted by +1 relative to VCF (1-based POS "
                            "was likely copied directly into 0-based BED start without subtracting 1)."
                        ),
                        field="bed_start..bed_end",
                        expected=f"[{expected_full.start}, {expected_full.end})",
                        observed=f"[{bed_start}, {bed_end})",
                    )
                )
            elif bed_start == expected_full.start and bed_end == expected_full.end - 1:
                findings.append(
                    Finding(
                        code="COORD_BED_CLOSED_END_BUG",
                        severity=Severity.FAIL,
                        message=(
                            "Observed BED end is 1 base too short (BED end was likely computed as "
                            "0-based closed instead of 0-based half-open)."
                        ),
                        field="bed_end",
                        expected=expected_full.end,
                        observed=bed_end,
                    )
                )
            elif bed_start == expected_full.start - 1 and bed_end == expected_full.end - 1:
                findings.append(
                    Finding(
                        code="COORD_DOUBLE_DECREMENT_BUG",
                        severity=Severity.FAIL,
                        message=(
                            "Observed BED interval is shifted by -1 (1-based -> 0-based subtraction "
                            "was likely applied twice)."
                        ),
                        field="bed_start..bed_end",
                        expected=f"[{expected_full.start}, {expected_full.end})",
                        observed=f"[{bed_start}, {bed_end})",
                    )
                )
            else:
                expected_desc = f"full_ref=[{expected_full.start}, {expected_full.end})"
                if expected_min is not None and expected_min != expected_full:
                    expected_desc += f" or minimal_affected=[{expected_min.start}, {expected_min.end})"
                findings.append(
                    Finding(
                        code="COORD_INTERVAL_MISMATCH",
                        severity=Severity.FAIL,
                        message="Observed BED coordinates do not match the VCF allele span.",
                        field="bed_start..bed_end",
                        expected=expected_desc,
                        observed=f"[{bed_start}, {bed_end})",
                    )
                )

    if ref_seq is not None and vcf_pos >= 1 and vcf_ref:
        ref_upper = ref_seq.upper()
        rel_idx = vcf_pos - ref_origin_1based
        if rel_idx < 0 or rel_idx + len(vcf_ref) > len(ref_upper):
            findings.append(
                Finding(
                    code="COORD_REF_OUT_OF_BOUNDS",
                    severity=Severity.FAIL,
                    message="VCF position extends outside the supplied reference sequence slice.",
                    field="vcf_pos",
                    expected=f"[{ref_origin_1based}, {ref_origin_1based + len(ref_upper) - 1}]",
                    observed=f"[{vcf_pos}, {vcf_pos + len(vcf_ref) - 1}]",
                )
            )
        else:
            actual_ref = ref_upper[rel_idx : rel_idx + len(vcf_ref)]
            if actual_ref != vcf_ref.upper():
                shift_hints: list[str] = []
                if rel_idx - 1 >= 0 and ref_upper[rel_idx - 1 : rel_idx - 1 + len(vcf_ref)] == vcf_ref.upper():
                    shift_hints.append("matches_at_pos_minus_1")
                if (
                    rel_idx + 1 + len(vcf_ref) <= len(ref_upper)
                    and ref_upper[rel_idx + 1 : rel_idx + 1 + len(vcf_ref)] == vcf_ref.upper()
                ):
                    shift_hints.append("matches_at_pos_plus_1")
                code = "COORD_REF_MISMATCH_SHIFT_DETECTED" if shift_hints else "COORD_REF_MISMATCH"
                findings.append(
                    Finding(
                        code=code,
                        severity=Severity.FAIL,
                        message="VCF REF allele does not match the reference sequence at POS.",
                        field="vcf_ref",
                        expected=actual_ref,
                        observed=vcf_ref.upper(),
                        details={"shift_hints": shift_hints} if shift_hints else {},
                    )
                )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="coordinates.vcf_bed",
        findings=tuple(findings),
        summary={
            "vcf": {"chrom": vcf_chrom, "pos": vcf_pos, "ref": vcf_ref, "alt": vcf_alt},
            "bed": {"chrom": bed_chrom, "start": bed_start, "end": bed_end},
            "matched_mode": matched_mode,
            "expected_full_ref_bed": (
                {"start": expected_full.start, "end": expected_full.end} if expected_full else None
            ),
            "expected_minimal_bed": (
                {"start": expected_min.start, "end": expected_min.end} if expected_min else None
            ),
        },
    )


def intervals_overlap_bed(a: BedInterval, b: BedInterval, *, normalize: bool = True) -> bool:
    """Return True if two 0-based half-open BED intervals overlap on the same chromosome.

    Zero-width intervals [p, p) overlap a non-empty interval [s, e) iff s < p < e
    (strictly interior insertion) or coincide with another zero-width [p, p).
    """
    ca = normalize_chrom(a.chrom, style="ucsc") if normalize else a.chrom
    cb = normalize_chrom(b.chrom, style="ucsc") if normalize else b.chrom
    if ca != cb:
        return False
    if a.start == a.end and b.start == b.end:
        return a.start == b.start
    if a.start == a.end:
        return b.start < a.start < b.end
    if b.start == b.end:
        return a.start < b.start < a.end
    return a.start < b.end and b.start < a.end
