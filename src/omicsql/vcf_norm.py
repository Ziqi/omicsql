"""Tan et al. (2015) VCF left-alignment, parsimony normalization, and multi-allelic decomposition."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from dataclasses import field as dc_field
from typing import Any

from omicsql.coordinates import is_symbolic_allele
from omicsql.models import AuditReport, Finding, Severity

_VALID_DNA = frozenset("ACGTNacgtn")


@dataclass(frozen=True, slots=True)
class NormalizedVcfVariant:
    """Canonical left-aligned, parsimonious biallelic VCF representation."""

    chrom: str
    pos: int
    ref: str
    alt: str
    was_modified: bool
    left_shifted_bp: int
    trimmed_right_bp: int
    trimmed_left_bp: int
    hit_window_left_boundary: bool = False
    info: dict[str, Any] = dc_field(default_factory=dict)


def _genotype_count(num_alts: int, ploidy: int = 2) -> int:
    # VCF Number=G cardinality: C(K + P - 1, P) where K = num_alts + 1.
    k = num_alts + 1
    return math.comb(k + ploidy - 1, ploidy)


def normalize_vcf_variant(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    ref_seq: str,
    *,
    origin_1based: int = 1,
) -> tuple[NormalizedVcfVariant | None, AuditReport]:
    """Normalize a biallelic VCF variant via Tan, Abecasis & Kang (2015) Algorithm 1."""
    findings: list[Finding] = []
    ref_u = ref.upper()
    alt_u = alt.upper()
    seq_u = ref_seq.upper()

    if pos < 1:
        findings.append(
            Finding(
                code="VCF_NORM_INVALID_POS",
                severity=Severity.FAIL,
                message="VCF POS must be >= 1 for concrete allele normalization.",
                field="pos",
                expected=">= 1",
                observed=pos,
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    if is_symbolic_allele(alt_u):
        findings.append(
            Finding(
                code="VCF_NORM_SYMBOLIC_PASSTHROUGH",
                severity=Severity.WARN,
                message="Symbolic/breakend ALT alleles cannot be sequence-normalized; returned verbatim.",
                field="alt",
                observed=alt_u,
            )
        )
        passthru = NormalizedVcfVariant(
            chrom=chrom,
            pos=pos,
            ref=ref_u,
            alt=alt_u,
            was_modified=False,
            left_shifted_bp=0,
            trimmed_right_bp=0,
            trimmed_left_bp=0,
        )
        return passthru, AuditReport(
            ok=True,
            module="vcf_norm.normalize",
            findings=tuple(findings),
            summary={"pos": pos, "ref": ref_u, "alt": alt_u, "symbolic": True},
        )

    if not ref_u or not alt_u:
        findings.append(
            Finding(
                code="VCF_NORM_EMPTY_ALLELE",
                severity=Severity.FAIL,
                message="VCF REF and ALT alleles must be non-empty.",
                field="ref/alt",
                observed=f"{ref_u!r}->{alt_u!r}",
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    if any(ch not in _VALID_DNA for ch in ref_u) or any(ch not in _VALID_DNA for ch in alt_u):
        findings.append(
            Finding(
                code="VCF_NORM_INVALID_DNA_BASE",
                severity=Severity.FAIL,
                message="Concrete VCF alleles must contain only DNA bases (A/C/G/T/N).",
                field="ref/alt",
                observed=f"{ref_u}->{alt_u}",
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    rel_idx = pos - origin_1based
    if rel_idx < 0 or rel_idx + len(ref_u) > len(seq_u):
        findings.append(
            Finding(
                code="VCF_NORM_OUT_OF_REF_BOUNDS",
                severity=Severity.FAIL,
                message="VCF REF span exceeds the supplied reference sequence slice.",
                field="pos",
                expected=f"[{origin_1based}, {origin_1based + len(seq_u) - 1}]",
                observed=f"[{pos}, {pos + len(ref_u) - 1}]",
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    actual_ref = seq_u[rel_idx : rel_idx + len(ref_u)]
    if actual_ref != ref_u:
        findings.append(
            Finding(
                code="VCF_NORM_REF_MISMATCH",
                severity=Severity.FAIL,
                message="VCF REF allele does not match the reference sequence at POS.",
                field="ref",
                expected=actual_ref,
                observed=ref_u,
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    if ref_u == alt_u:
        findings.append(
            Finding(
                code="VCF_NORM_NOOP_ALLELE",
                severity=Severity.FAIL,
                message="VCF REF and ALT alleles are identical (no-op variant).",
                field="alt",
                observed=f"{ref_u}->{alt_u}",
            )
        )
        return None, AuditReport(ok=False, module="vcf_norm.normalize", findings=tuple(findings))

    cur_pos = pos
    cur_ref = ref_u
    cur_alt = alt_u
    left_shifted = 0
    trimmed_right = 0
    trimmed_left = 0
    hit_window_boundary = False

    # Tan et al. (2015) Algorithm 1: extend left when an allele hits length 1, then trim right.
    while cur_ref[-1] == cur_alt[-1]:
        if len(cur_ref) == 1 or len(cur_alt) == 1:
            if cur_pos > origin_1based:
                cur_pos -= 1
                left_shifted += 1
                pad = seq_u[cur_pos - origin_1based]
                cur_ref = pad + cur_ref
                cur_alt = pad + cur_alt
            else:
                if origin_1based > 1:
                    hit_window_boundary = True
                    findings.append(
                        Finding(
                            code="VCF_NORM_SLICE_LEFT_BOUNDARY_HIT",
                            severity=Severity.WARN,
                            message=(
                                "Left-alignment reached the left edge of the supplied reference slice "
                                "(origin_1based > 1); variant may shift further left on the full contig."
                            ),
                            field="pos",
                            observed=cur_pos,
                        )
                    )
                break
        cur_ref = cur_ref[:-1]
        cur_alt = cur_alt[:-1]
        trimmed_right += 1

    # Trim shared left padding while preserving the single anchor base required by VCF.
    while len(cur_ref) >= 2 and len(cur_alt) >= 2 and cur_ref[0] == cur_alt[0]:
        cur_ref = cur_ref[1:]
        cur_alt = cur_alt[1:]
        cur_pos += 1
        trimmed_left += 1

    was_modified = (cur_pos != pos) or (cur_ref != ref_u) or (cur_alt != alt_u)
    result = NormalizedVcfVariant(
        chrom=chrom,
        pos=cur_pos,
        ref=cur_ref,
        alt=cur_alt,
        was_modified=was_modified,
        left_shifted_bp=left_shifted,
        trimmed_right_bp=trimmed_right,
        trimmed_left_bp=trimmed_left,
        hit_window_left_boundary=hit_window_boundary,
    )
    return result, AuditReport(
        ok=True,
        module="vcf_norm.normalize",
        findings=tuple(findings),
        summary={
            "input": {"chrom": chrom, "pos": pos, "ref": ref_u, "alt": alt_u},
            "normalized": {"chrom": chrom, "pos": cur_pos, "ref": cur_ref, "alt": cur_alt},
            "was_modified": was_modified,
            "left_shifted_bp": left_shifted,
            "trimmed_right_bp": trimmed_right,
            "trimmed_left_bp": trimmed_left,
            "hit_window_left_boundary": hit_window_boundary,
        },
    )


def decompose_multiallelic_vcf(
    chrom: str,
    pos: int,
    ref: str,
    alts: Sequence[str],
    ref_seq: str,
    *,
    origin_1based: int = 1,
    info_fields: Mapping[str, Any] | None = None,
    info_numbers: Mapping[str, str] | None = None,
    ploidy: int = 2,
) -> tuple[tuple[NormalizedVcfVariant, ...], AuditReport]:
    """Split a multi-allelic VCF site into left-aligned biallelic records with Number=A/R/G projection."""
    findings: list[Finding] = []
    alt_list = [a.strip().upper() for a in alts]
    n_alts = len(alt_list)

    if n_alts == 0:
        findings.append(
            Finding(
                code="VCF_MULTIALLELIC_EMPTY_ALTS",
                severity=Severity.FAIL,
                message="ALT allele list must contain at least one allele.",
                field="alts",
            )
        )
        return (), AuditReport(ok=False, module="vcf_norm.decompose", findings=tuple(findings))

    seen_alts: set[str] = set()
    for alt in alt_list:
        if alt in seen_alts:
            findings.append(
                Finding(
                    code="VCF_MULTIALLELIC_DUPLICATE_ALT",
                    severity=Severity.FAIL,
                    message=f"Duplicate ALT allele {alt!r} at {chrom}:{pos}.",
                    field="alts",
                    observed=alt_list,
                )
            )
        seen_alts.add(alt)

    if "*" in alt_list:
        findings.append(
            Finding(
                code="VCF_MULTIALLELIC_SPANNING_STAR",
                severity=Severity.WARN,
                message="Spanning deletion placeholder '*' present; preserved as symbolic record.",
                field="alts",
            )
        )

    info_map = dict(info_fields or {})
    num_map = dict(info_numbers or {})
    expected_g = _genotype_count(n_alts, ploidy=ploidy)

    for key, number_spec in num_map.items():
        if key not in info_map or info_map[key] is None:
            continue
        val = info_map[key]
        if number_spec == "A":
            if not isinstance(val, (list, tuple)) or len(val) != n_alts:
                findings.append(
                    Finding(
                        code="VCF_MULTIALLELIC_INFO_CARDINALITY_MISMATCH",
                        severity=Severity.FAIL,
                        message=(
                            f"INFO/{key} (Number=A) must have exactly {n_alts} values (one per ALT allele)."
                        ),
                        field=f"info.{key}",
                        expected=n_alts,
                        observed=len(val) if isinstance(val, (list, tuple)) else type(val).__name__,
                    )
                )
        elif number_spec == "R":
            if not isinstance(val, (list, tuple)) or len(val) != n_alts + 1:
                findings.append(
                    Finding(
                        code="VCF_MULTIALLELIC_INFO_CARDINALITY_MISMATCH",
                        severity=Severity.FAIL,
                        message=(
                            f"INFO/{key} (Number=R) must have exactly {n_alts + 1} values (REF + each ALT)."
                        ),
                        field=f"info.{key}",
                        expected=n_alts + 1,
                        observed=len(val) if isinstance(val, (list, tuple)) else type(val).__name__,
                    )
                )
        elif number_spec == "G" and (not isinstance(val, (list, tuple)) or len(val) != expected_g):
            findings.append(
                Finding(
                    code="VCF_MULTIALLELIC_INFO_CARDINALITY_MISMATCH",
                    severity=Severity.FAIL,
                    message=(
                        f"INFO/{key} (Number=G, ploidy={ploidy}) must have exactly {expected_g} "
                        f"genotype entries for {n_alts} ALT alleles."
                    ),
                    field=f"info.{key}",
                    expected=expected_g,
                    observed=len(val) if isinstance(val, (list, tuple)) else type(val).__name__,
                )
            )

    if any(f.severity is Severity.FAIL for f in findings):
        return (), AuditReport(ok=False, module="vcf_norm.decompose", findings=tuple(findings))

    decomposed: list[NormalizedVcfVariant] = []
    for idx, alt in enumerate(alt_list):
        norm_var, norm_rep = normalize_vcf_variant(
            chrom, pos, ref, alt, ref_seq, origin_1based=origin_1based
        )
        findings.extend(norm_rep.findings)
        if not norm_rep.ok or norm_var is None:
            return (), AuditReport(ok=False, module="vcf_norm.decompose", findings=tuple(findings))

        split_info: dict[str, Any] = {}
        for key, val in info_map.items():
            nspec = num_map.get(key)
            if nspec == "A" and isinstance(val, (list, tuple)):
                split_info[key] = [val[idx]]
            elif nspec == "R" and isinstance(val, (list, tuple)):
                split_info[key] = [val[0], val[idx + 1]]
            elif nspec == "G" and isinstance(val, (list, tuple)) and ploidy == 2:
                # VCF diploid genotype index for (j <= k) is k*(k+1)//2 + j; project (0/0, 0/a, a/a).
                a = idx + 1
                g_0a = a * (a + 1) // 2
                split_info[key] = [val[0], val[g_0a], val[g_0a + a]]
            else:
                split_info[key] = val

        decomposed.append(
            NormalizedVcfVariant(
                chrom=norm_var.chrom,
                pos=norm_var.pos,
                ref=norm_var.ref,
                alt=norm_var.alt,
                was_modified=norm_var.was_modified,
                left_shifted_bp=norm_var.left_shifted_bp,
                trimmed_right_bp=norm_var.trimmed_right_bp,
                trimmed_left_bp=norm_var.trimmed_left_bp,
                hit_window_left_boundary=norm_var.hit_window_left_boundary,
                info=split_info,
            )
        )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return (tuple(decomposed) if ok else ()), AuditReport(
        ok=ok,
        module="vcf_norm.decompose",
        findings=tuple(findings),
        summary={
            "input_pos": pos,
            "input_ref": ref.upper(),
            "input_alts": alt_list,
            "decomposed_count": len(decomposed),
            "decomposed": [
                {"pos": v.pos, "ref": v.ref, "alt": v.alt, "was_modified": v.was_modified}
                for v in decomposed
            ],
        },
    )


def audit_multiallelic_decomposition(
    chrom: str,
    orig_pos: int,
    orig_ref: str,
    orig_alts: Sequence[str],
    claimed_records: Sequence[tuple[int, str, str]],
    ref_seq: str,
    *,
    origin_1based: int = 1,
    require_normalized: bool = True,
) -> AuditReport:
    """Verify a biallelic decomposition against Tan et al. (2015) normalized haplotypes."""
    expected_vars, exp_rep = decompose_multiallelic_vcf(
        chrom, orig_pos, orig_ref, orig_alts, ref_seq, origin_1based=origin_1based
    )
    findings: list[Finding] = list(exp_rep.findings)
    if not exp_rep.ok:
        return AuditReport(ok=False, module="vcf_norm.audit_decomposition", findings=tuple(findings))

    if len(claimed_records) != len(expected_vars):
        findings.append(
            Finding(
                code="VCF_DECOMP_COUNT_MISMATCH",
                severity=Severity.FAIL,
                message="Number of claimed decomposed records does not match input ALT count.",
                field="claimed_records",
                expected=len(expected_vars),
                observed=len(claimed_records),
            )
        )
        return AuditReport(ok=False, module="vcf_norm.audit_decomposition", findings=tuple(findings))

    seq_u = ref_seq.upper()
    expected_haps = {}
    for ev in expected_vars:
        if is_symbolic_allele(ev.alt):
            expected_haps[("SYMBOLIC", ev.pos, ev.ref, ev.alt)] = ev
        else:
            r_idx = ev.pos - origin_1based
            hap = seq_u[:r_idx] + ev.alt + seq_u[r_idx + len(ev.ref) :]
            expected_haps[("HAP", hap)] = ev

    matched_keys: set[tuple[Any, ...]] = set()
    for i, (c_pos, c_ref, c_alt) in enumerate(claimed_records):
        c_ref_u = c_ref.upper()
        c_alt_u = c_alt.upper()
        if is_symbolic_allele(c_alt_u):
            key: tuple[Any, ...] = ("SYMBOLIC", c_pos, c_ref_u, c_alt_u)
            if key not in expected_haps:
                findings.append(
                    Finding(
                        code="VCF_DECOMP_HAPLOTYPE_MISMATCH",
                        severity=Severity.FAIL,
                        message=f"Claimed symbolic record #{i} does not match any input allele.",
                        field=f"claimed_records[{i}]",
                        observed=f"{c_pos}:{c_ref_u}>{c_alt_u}",
                    )
                )
            else:
                matched_keys.add(key)
            continue

        c_norm, c_rep = normalize_vcf_variant(
            chrom, c_pos, c_ref_u, c_alt_u, seq_u, origin_1based=origin_1based
        )
        if not c_rep.ok or c_norm is None:
            findings.append(
                Finding(
                    code="VCF_DECOMP_INVALID_RECORD",
                    severity=Severity.FAIL,
                    message=f"Claimed record #{i} failed basic VCF validation: {c_rep.error_codes}.",
                    field=f"claimed_records[{i}]",
                    observed=f"{c_pos}:{c_ref_u}>{c_alt_u}",
                )
            )
            continue

        r_idx = c_norm.pos - origin_1based
        c_hap = seq_u[:r_idx] + c_norm.alt + seq_u[r_idx + len(c_norm.ref) :]
        key = ("HAP", c_hap)
        if key not in expected_haps:
            findings.append(
                Finding(
                    code="VCF_DECOMP_HAPLOTYPE_MISMATCH",
                    severity=Severity.FAIL,
                    message=f"Claimed record #{i} produces a haplotype absent from the original multi-allelic site.",
                    field=f"claimed_records[{i}]",
                    observed=f"{c_pos}:{c_ref_u}>{c_alt_u}",
                )
            )
            continue
        matched_keys.add(key)

        exp_v = expected_haps[key]
        if require_normalized and (c_pos != exp_v.pos or c_ref_u != exp_v.ref or c_alt_u != exp_v.alt):
            findings.append(
                Finding(
                    code="VCF_DECOMP_UNNORMALIZED_ALLELE",
                    severity=Severity.FAIL,
                    message=f"Claimed record #{i} preserves haplotype but is not parsimonious or left-aligned.",
                    field=f"claimed_records[{i}]",
                    expected=f"{exp_v.pos}:{exp_v.ref}>{exp_v.alt}",
                    observed=f"{c_pos}:{c_ref_u}>{c_alt_u}",
                )
            )

    if len(matched_keys) != len(expected_haps):
        findings.append(
            Finding(
                code="VCF_DECOMP_MISSING_OR_DUPLICATE_ALLELE",
                severity=Severity.FAIL,
                message="Claimed records did not cover every distinct allele from the original record 1-to-1.",
                expected=len(expected_haps),
                observed=len(matched_keys),
            )
        )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="vcf_norm.audit_decomposition",
        findings=tuple(findings),
        summary={
            "expected_normalized": [
                {"pos": v.pos, "ref": v.ref, "alt": v.alt} for v in expected_vars
            ],
            "claimed_count": len(claimed_records),
        },
    )
