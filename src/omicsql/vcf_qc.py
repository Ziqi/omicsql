"""Deterministic VCF depth, VAF, Fisher Strand (FS), and GATK Symmetric Odds Ratio (SOR) checks."""

from __future__ import annotations

import gzip
import math
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

from omicsql.models import AuditReport, Finding, Severity
from omicsql.vcf_header import parse_vcf_header_lines

_MAX_PHRED_FS = 3000.0


@dataclass(frozen=True, slots=True)
class StrandCounts:
    """2x2 strand contingency counts for reference and alternate alleles."""

    ref_fwd: int
    ref_rev: int
    alt_fwd: int
    alt_rev: int

    @property
    def ref_total(self) -> int:
        return self.ref_fwd + self.ref_rev

    @property
    def alt_total(self) -> int:
        return self.alt_fwd + self.alt_rev

    @property
    def depth(self) -> int:
        return self.ref_total + self.alt_total


@dataclass(frozen=True, slots=True)
class VcfQcPolicy:
    """Deterministic thresholds for VCF depth, allele support, and strand-bias filtering."""

    min_depth: int = 20
    min_alt_reads: int = 5
    min_vaf: float = 0.05
    max_vaf: float = 1.0
    max_fisher_strand: float = 60.0
    max_sor: float = 3.0
    min_alt_reads_per_strand: int = 1
    require_pass_filter: bool = True

    @classmethod
    def germline_standard(cls) -> VcfQcPolicy:
        return cls(
            min_depth=20,
            min_alt_reads=5,
            min_vaf=0.20,
            max_vaf=1.0,
            max_fisher_strand=60.0,
            max_sor=3.0,
            min_alt_reads_per_strand=2,
            require_pass_filter=True,
        )

    @classmethod
    def somatic_strict(cls) -> VcfQcPolicy:
        return cls(
            min_depth=100,
            min_alt_reads=5,
            min_vaf=0.02,
            max_vaf=1.0,
            max_fisher_strand=60.0,
            max_sor=2.5,
            min_alt_reads_per_strand=1,
            require_pass_filter=True,
        )

    @classmethod
    def ctdna_duplex(cls) -> VcfQcPolicy:
        return cls(
            min_depth=500,
            min_alt_reads=4,
            min_vaf=0.005,
            max_vaf=1.0,
            max_fisher_strand=60.0,
            max_sor=2.5,
            min_alt_reads_per_strand=1,
            require_pass_filter=True,
        )


def _validate_strand_counts(ref_fwd: int, ref_rev: int, alt_fwd: int, alt_rev: int) -> None:
    if ref_fwd < 0 or ref_rev < 0 or alt_fwd < 0 or alt_rev < 0:
        raise ValueError(
            f"Strand counts must be non-negative integers, got ({ref_fwd}, {ref_rev}, {alt_fwd}, {alt_rev})"
        )


def _log_hypergeom_pmf(k: int, r1: int, r2: int, c1: int, n: int) -> float:
    return (
        math.lgamma(r1 + 1)
        - math.lgamma(k + 1)
        - math.lgamma(r1 - k + 1)
        + math.lgamma(r2 + 1)
        - math.lgamma(c1 - k + 1)
        - math.lgamma(r2 - c1 + k + 1)
        - (math.lgamma(n + 1) - math.lgamma(c1 + 1) - math.lgamma(n - c1 + 1))
    )


def fisher_exact_two_sided_p(ref_fwd: int, ref_rev: int, alt_fwd: int, alt_rev: int) -> float:
    """Compute exact two-sided Fisher's exact p-value for a 2x2 strand contingency table."""
    _validate_strand_counts(ref_fwd, ref_rev, alt_fwd, alt_rev)
    r1 = ref_fwd + ref_rev
    r2 = alt_fwd + alt_rev
    c1 = ref_fwd + alt_fwd
    c2 = ref_rev + alt_rev
    n = r1 + r2
    if n == 0 or r1 == 0 or r2 == 0 or c1 == 0 or c2 == 0:
        return 1.0

    k_min = max(0, r1 + c1 - n)
    k_max = min(r1, c1)
    log_p_obs = _log_hypergeom_pmf(ref_fwd, r1, r2, c1, n)
    cutoff = log_p_obs + 1e-12

    p_sum = 0.0
    for k in range(k_min, k_max + 1):
        lp = _log_hypergeom_pmf(k, r1, r2, c1, n)
        if lp <= cutoff:
            p_sum += math.exp(lp)
    if p_sum >= 1.0 - 1e-12:
        return 1.0
    return p_sum


def fisher_strand_phred(ref_fwd: int, ref_rev: int, alt_fwd: int, alt_rev: int) -> float:
    """Compute Phred-scaled Fisher Strand bias FS = -10 * log10(p) capped at 3000.0."""
    p_val = fisher_exact_two_sided_p(ref_fwd, ref_rev, alt_fwd, alt_rev)
    if p_val >= 1.0 - 1e-12:
        return 0.0
    return min(-10.0 * math.log10(max(p_val, 1e-300)), _MAX_PHRED_FS)


def symmetric_odds_ratio(ref_fwd: int, ref_rev: int, alt_fwd: int, alt_rev: int) -> float:
    """Compute GATK Symmetric Odds Ratio (SOR) with +1 Laplace smoothing."""
    _validate_strand_counts(ref_fwd, ref_rev, alt_fwd, alt_rev)
    a = ref_fwd + 1.0
    b = ref_rev + 1.0
    c = alt_fwd + 1.0
    d = alt_rev + 1.0
    ratio = (a * d) / (b * c)
    sym_ratio = ratio + (1.0 / ratio)
    ref_ratio = min(a, b) / max(a, b)
    alt_ratio = min(c, d) / max(c, d)
    return math.log(sym_ratio) + math.log(ref_ratio) - math.log(alt_ratio)


def audit_vcf_variant_qc(
    chrom: str,
    pos: int,
    ref: str,
    alt: str,
    *,
    filter_status: str = "PASS",
    depth: int | None = None,
    ref_reads: int | None = None,
    alt_reads: int | None = None,
    strand_counts: StrandCounts | None = None,
    info_fs: float | None = None,
    info_sor: float | None = None,
    policy: VcfQcPolicy | None = None,
) -> AuditReport:
    """Audit a single VCF variant record for depth, allele support, VAF, and FS/SOR strand bias."""
    cfg = policy or VcfQcPolicy()
    findings: list[Finding] = []
    locus = f"{chrom}:{pos}:{ref}>{alt}"

    computed_fs: float | None = None
    computed_sor: float | None = None
    if strand_counts is not None:
        if (
            strand_counts.ref_fwd < 0
            or strand_counts.ref_rev < 0
            or strand_counts.alt_fwd < 0
            or strand_counts.alt_rev < 0
        ):
            findings.append(
                Finding(
                    code="VCF_NEGATIVE_STRAND_COUNTS",
                    severity=Severity.FAIL,
                    message=f"{locus}: strand counts cannot be negative.",
                    field="strand_counts",
                    observed=(
                        strand_counts.ref_fwd,
                        strand_counts.ref_rev,
                        strand_counts.alt_fwd,
                        strand_counts.alt_rev,
                    ),
                )
            )
        else:
            computed_fs = fisher_strand_phred(
                strand_counts.ref_fwd,
                strand_counts.ref_rev,
                strand_counts.alt_fwd,
                strand_counts.alt_rev,
            )
            computed_sor = symmetric_odds_ratio(
                strand_counts.ref_fwd,
                strand_counts.ref_rev,
                strand_counts.alt_fwd,
                strand_counts.alt_rev,
            )
            if ref_reads is None:
                ref_reads = strand_counts.ref_total
            if alt_reads is None:
                alt_reads = strand_counts.alt_total
            if depth is None:
                depth = strand_counts.depth

            if (
                cfg.min_alt_reads_per_strand > 0
                and (
                    strand_counts.alt_fwd < cfg.min_alt_reads_per_strand
                    or strand_counts.alt_rev < cfg.min_alt_reads_per_strand
                )
            ):
                findings.append(
                    Finding(
                        code="VCF_SINGLE_STRAND_BIAS",
                        severity=Severity.FAIL,
                        message=(
                            f"{locus}: alternate allele lacks bidirectional strand support "
                            f"(fwd={strand_counts.alt_fwd}, rev={strand_counts.alt_rev}, "
                            f"min_per_strand={cfg.min_alt_reads_per_strand})."
                        ),
                        field="strand_counts",
                        expected=(
                            f"alt_fwd >= {cfg.min_alt_reads_per_strand} and "
                            f"alt_rev >= {cfg.min_alt_reads_per_strand}"
                        ),
                        observed=[strand_counts.alt_fwd, strand_counts.alt_rev],
                    )
                )

    if depth is None and ref_reads is not None and alt_reads is not None:
        depth = ref_reads + alt_reads

    if cfg.require_pass_filter and filter_status not in {"PASS", "."}:
        findings.append(
            Finding(
                code="VCF_FILTER_NOT_PASS",
                severity=Severity.FAIL,
                message=f"{locus}: FILTER is {filter_status!r}, expected 'PASS'.",
                field="filter",
                expected="PASS",
                observed=filter_status,
            )
        )

    if depth is not None and depth < cfg.min_depth:
        findings.append(
            Finding(
                code="VCF_LOW_DEPTH",
                severity=Severity.FAIL,
                message=f"{locus}: read depth ({depth}) is below threshold ({cfg.min_depth}).",
                field="depth",
                expected=f">= {cfg.min_depth}",
                observed=depth,
            )
        )

    if alt_reads is not None and alt_reads < cfg.min_alt_reads:
        findings.append(
            Finding(
                code="VCF_LOW_ALT_READS",
                severity=Severity.FAIL,
                message=f"{locus}: alternate supporting reads ({alt_reads}) below threshold ({cfg.min_alt_reads}).",
                field="alt_reads",
                expected=f">= {cfg.min_alt_reads}",
                observed=alt_reads,
            )
        )

    vaf: float | None = None
    if alt_reads is not None and depth is not None and depth > 0:
        vaf = alt_reads / depth
        if vaf < cfg.min_vaf or vaf > cfg.max_vaf:
            findings.append(
                Finding(
                    code="VCF_VAF_OUT_OF_RANGE",
                    severity=Severity.FAIL,
                    message=f"{locus}: VAF ({vaf:.4f}) is outside [{cfg.min_vaf:.4f}, {cfg.max_vaf:.4f}].",
                    field="vaf",
                    expected=f"[{cfg.min_vaf}, {cfg.max_vaf}]",
                    observed=round(vaf, 6),
                )
            )

    fs_candidates = [v for v in (computed_fs, info_fs) if v is not None]
    effective_fs = max(fs_candidates) if fs_candidates else None
    if effective_fs is not None and effective_fs > cfg.max_fisher_strand:
        findings.append(
            Finding(
                code="VCF_FISHER_STRAND_EXCEEDED",
                severity=Severity.FAIL,
                message=(
                    f"{locus}: Fisher Strand FS ({effective_fs:.3f}) exceeds limit ({cfg.max_fisher_strand:.3f})."
                ),
                field="fs",
                expected=f"<= {cfg.max_fisher_strand}",
                observed=round(effective_fs, 4),
            )
        )

    sor_candidates = [v for v in (computed_sor, info_sor) if v is not None]
    effective_sor = max(sor_candidates) if sor_candidates else None
    if effective_sor is not None and effective_sor > cfg.max_sor:
        findings.append(
            Finding(
                code="VCF_SOR_EXCEEDED",
                severity=Severity.FAIL,
                message=f"{locus}: Symmetric Odds Ratio SOR ({effective_sor:.3f}) exceeds limit ({cfg.max_sor:.3f}).",
                field="sor",
                expected=f"<= {cfg.max_sor}",
                observed=round(effective_sor, 4),
            )
        )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="vcf.qc",
        findings=tuple(findings),
        summary={
            "locus": locus,
            "filter": filter_status,
            "depth": depth,
            "ref_reads": ref_reads,
            "alt_reads": alt_reads,
            "vaf": round(vaf, 6) if vaf is not None else None,
            "computed_fs": round(computed_fs, 4) if computed_fs is not None else None,
            "info_fs": round(info_fs, 4) if info_fs is not None else None,
            "effective_fs": round(effective_fs, 4) if effective_fs is not None else None,
            "computed_sor": round(computed_sor, 4) if computed_sor is not None else None,
            "info_sor": round(info_sor, 4) if info_sor is not None else None,
            "effective_sor": round(effective_sor, 4) if effective_sor is not None else None,
        },
    )


def _open_vcf_text(path: Path) -> TextIO:
    with path.open("rb") as fh:
        is_gz = fh.read(2) == b"\x1f\x8b"
    if is_gz:
        return gzip.open(path, mode="rt", encoding="utf-8")
    return path.open(mode="r", encoding="utf-8")


def _parse_int_list(raw: str | None) -> list[int] | None:
    if not raw or raw == ".":
        return None
    out: list[int] = []
    for tok in raw.split(","):
        if tok == "." or tok == "":
            return None
        out.append(int(tok))
    return out


def _parse_float(raw: str | None) -> float | None:
    if not raw or raw == ".":
        return None
    return float(raw.split(",")[0])


def _extract_strand_counts(
    sample_kv: dict[str, str],
    info_kv: dict[str, str | None],
) -> StrandCounts | None:
    sb_raw = sample_kv.get("SB") or info_kv.get("SB")
    sb_vals = _parse_int_list(sb_raw)
    if sb_vals is not None and len(sb_vals) >= 4:
        return StrandCounts(sb_vals[0], sb_vals[1], sb_vals[2], sb_vals[3])

    adf_raw = sample_kv.get("ADF") or info_kv.get("ADF")
    adr_raw = sample_kv.get("ADR") or info_kv.get("ADR")
    adf = _parse_int_list(adf_raw)
    adr = _parse_int_list(adr_raw)
    if adf is not None and adr is not None and len(adf) >= 2 and len(adr) >= 2:
        return StrandCounts(adf[0], adr[0], sum(adf[1:]), sum(adr[1:]))
    return None


def audit_vcf_file_qc(
    path: str | Path,
    *,
    policy: VcfQcPolicy | None = None,
    sample: str | None = None,
    max_findings: int = 200,
) -> AuditReport:
    """Stream-audit a plain .vcf or .vcf.gz file for depth, VAF, and FS/SOR strand bias."""
    cfg = policy or VcfQcPolicy()
    p = Path(path)

    header_lines: list[str] = []
    with _open_vcf_text(p) as fh:
        for line in fh:
            if line.startswith("#"):
                header_lines.append(line)
                if line.startswith("#CHROM"):
                    break
            else:
                break
    header = parse_vcf_header_lines(header_lines)

    sample_idx: int | None = None
    selected_sample: str | None = None
    if header.samples:
        if sample is not None:
            if sample not in header.samples:
                raise ValueError(f"Sample {sample!r} not found in VCF header: {header.samples}")
            sample_idx = header.samples.index(sample)
            selected_sample = sample
        else:
            sample_idx = 0
            selected_sample = header.samples[0]

    total_records = 0
    passed_records = 0
    failed_records = 0
    failure_counts: dict[str, int] = {}
    findings: list[Finding] = []
    fs_values: list[float] = []
    sor_values: list[float] = []

    with _open_vcf_text(p) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            stripped = line.rstrip("\r\n")
            if not stripped:
                continue
            cols = stripped.split("\t")
            if len(cols) < 8:
                raise ValueError(f"Malformed VCF data row (< 8 columns): {stripped[:120]!r}")

            chrom = cols[0]
            pos = int(cols[1])
            ref = cols[3]
            alt = cols[4]
            flt = cols[6]

            info_kv: dict[str, str | None] = {}
            if cols[7] and cols[7] != ".":
                for tok in cols[7].split(";"):
                    if not tok:
                        continue
                    if "=" in tok:
                        k, v = tok.split("=", 1)
                        info_kv[k] = v
                    else:
                        info_kv[tok] = None

            sample_kv: dict[str, str] = {}
            if sample_idx is not None and len(cols) >= 10 + sample_idx:
                fmt_keys = cols[8].split(":")
                s_raw = cols[9 + sample_idx]
                if s_raw != ".":
                    s_vals = s_raw.split(":")
                    sample_kv = {fmt_keys[i]: s_vals[i] for i in range(min(len(fmt_keys), len(s_vals)))}

            strand_counts = _extract_strand_counts(sample_kv, info_kv)
            ad_vals = _parse_int_list(sample_kv.get("AD") or info_kv.get("AD"))
            ref_reads = ad_vals[0] if (ad_vals is not None and len(ad_vals) >= 2) else None
            alt_reads = sum(ad_vals[1:]) if (ad_vals is not None and len(ad_vals) >= 2) else None

            dp_raw = sample_kv.get("DP") or info_kv.get("DP")
            depth = int(dp_raw) if (dp_raw and dp_raw != ".") else None
            info_fs = _parse_float(info_kv.get("FS"))
            info_sor = _parse_float(info_kv.get("SOR"))

            rec_rep = audit_vcf_variant_qc(
                chrom,
                pos,
                ref,
                alt,
                filter_status=flt,
                depth=depth,
                ref_reads=ref_reads,
                alt_reads=alt_reads,
                strand_counts=strand_counts,
                info_fs=info_fs,
                info_sor=info_sor,
                policy=cfg,
            )

            total_records += 1
            eff_fs = rec_rep.summary["effective_fs"]
            eff_sor = rec_rep.summary["effective_sor"]
            if eff_fs is not None:
                fs_values.append(eff_fs)
            if eff_sor is not None:
                sor_values.append(eff_sor)

            if rec_rep.ok:
                passed_records += 1
            else:
                failed_records += 1
                for f in rec_rep.findings:
                    if f.severity is Severity.FAIL:
                        failure_counts[f.code] = failure_counts.get(f.code, 0) + 1
                    if len(findings) < max_findings:
                        findings.append(f)

    if total_records == 0:
        findings.append(
            Finding(
                code="VCF_EMPTY_RECORDS",
                severity=Severity.FAIL,
                message="VCF input contains zero variant records.",
                field="records",
                observed=0,
            )
        )

    ok = failed_records == 0 and total_records > 0
    return AuditReport(
        ok=ok,
        module="vcf.qc_file",
        findings=tuple(findings),
        summary={
            "source": p.name,
            "sample": selected_sample,
            "total_records": total_records,
            "passed_records": passed_records,
            "failed_records": failed_records,
            "pass_rate": round(passed_records / total_records, 6) if total_records > 0 else 0.0,
            "failure_counts_by_code": dict(sorted(failure_counts.items())),
            "mean_fs": round(sum(fs_values) / len(fs_values), 4) if fs_values else None,
            "max_fs": round(max(fs_values), 4) if fs_values else None,
            "mean_sor": round(sum(sor_values) / len(sor_values), 4) if sor_values else None,
            "max_sor": round(max(sor_values), 4) if sor_values else None,
            "findings_truncated": failed_records > 0 and len(findings) >= max_findings,
        },
    )


__all__ = [
    "StrandCounts",
    "VcfQcPolicy",
    "audit_vcf_file_qc",
    "audit_vcf_variant_qc",
    "fisher_exact_two_sided_p",
    "fisher_strand_phred",
    "symmetric_odds_ratio",
]
