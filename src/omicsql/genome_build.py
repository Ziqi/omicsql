"""GRCh37/hg19 vs GRCh38 primary contig-length fingerprinting and coordinate bounds checks."""

from __future__ import annotations

import re
from collections.abc import Iterable, Mapping
from typing import Literal

from omicsql.models import AuditReport, Finding, Severity, normalize_chrom

# Official UCSC / GRC primary assembly contig lengths (canonical UCSC naming).
GRCH37_CONTIG_LENGTHS: dict[str, int] = {
    "chr1": 249250621,
    "chr2": 243199373,
    "chr3": 198022430,
    "chr4": 191154276,
    "chr5": 180915260,
    "chr6": 171115067,
    "chr7": 159138663,
    "chr8": 146364022,
    "chr9": 141213431,
    "chr10": 135534747,
    "chr11": 135006516,
    "chr12": 133851895,
    "chr13": 115169878,
    "chr14": 107349540,
    "chr15": 102531392,
    "chr16": 90354753,
    "chr17": 81195210,
    "chr18": 78077248,
    "chr19": 59128983,
    "chr20": 63025520,
    "chr21": 48129895,
    "chr22": 51304566,
    "chrX": 155270560,
    "chrY": 59373566,
    "chrM": 16569,  # rCRS (NC_012920.1); UCSC legacy hg19 chrM is 16571 (NC_001807)
}

HG19_UCSC_MITO_LENGTH = 16571
RCRS_MITO_LENGTH = 16569

GRCH38_CONTIG_LENGTHS: dict[str, int] = {
    "chr1": 248956422,
    "chr2": 242193529,
    "chr3": 198295559,
    "chr4": 190214555,
    "chr5": 181538259,
    "chr6": 170805979,
    "chr7": 159345973,
    "chr8": 145138636,
    "chr9": 138394717,
    "chr10": 133797422,
    "chr11": 135086622,
    "chr12": 133275309,
    "chr13": 114364328,
    "chr14": 107043718,
    "chr15": 101991189,
    "chr16": 90338345,
    "chr17": 83257441,
    "chr18": 80373285,
    "chr19": 58617616,
    "chr20": 64444167,
    "chr21": 46709983,
    "chr22": 50818468,
    "chrX": 156040895,
    "chrY": 57227415,
    "chrM": 16569,
}

_CONTIG_LINE_RE = re.compile(r"^##contig=<(.+)>$")
_ID_RE = re.compile(r"(?:^|,)ID=([^,>]+)")
_LEN_RE = re.compile(r"(?:^|,)length=(\d+)")


def parse_vcf_contig_lengths(header_lines: Iterable[str]) -> dict[str, int]:
    """Extract {contig_id: length} from VCF ##contig=<ID=...,length=...> header lines."""
    contigs: dict[str, int] = {}
    for raw in header_lines:
        line = raw.strip()
        m = _CONTIG_LINE_RE.match(line)
        if not m:
            continue
        inner = m.group(1)
        m_id = _ID_RE.search(inner)
        m_len = _LEN_RE.search(inner)
        if m_id and m_len:
            contigs[m_id.group(1).strip()] = int(m_len.group(1))
    return contigs


def fingerprint_genome_build(
    contigs: Mapping[str, int],
    *,
    expected_build: Literal["auto", "GRCh37", "GRCh38"] = "auto",
) -> AuditReport:
    """Identify human GRCh37/hg19 vs GRCh38 from primary contig lengths (chr1..chr22, chrX, chrY)."""
    findings: list[Finding] = []
    if not contigs:
        findings.append(
            Finding(
                code="GENOME_BUILD_NO_CONTIGS",
                severity=Severity.FAIL,
                message="No contig length entries supplied for genome build fingerprinting.",
                field="contigs",
            )
        )
        return AuditReport(
            ok=False,
            module="genome_build.fingerprint",
            findings=tuple(findings),
            summary={"detected_build": "UNKNOWN", "matched_primary_contigs": 0},
        )

    matched_37: list[str] = []
    matched_38: list[str] = []
    unknown_lengths: dict[str, int] = {}
    saw_ucsc_style = False
    saw_ensembl_style = False
    mito_length: int | None = None

    for raw_name, length in contigs.items():
        if length <= 0:
            findings.append(
                Finding(
                    code="GENOME_BUILD_INVALID_CONTIG_LENGTH",
                    severity=Severity.FAIL,
                    message=f"Contig {raw_name!r} has non-positive length {length}.",
                    field=raw_name,
                    expected="> 0",
                    observed=length,
                )
            )
            continue

        canon = normalize_chrom(raw_name, style="ucsc")
        if canon not in GRCH38_CONTIG_LENGTHS:
            continue  # Skip alt/decoy/patch contigs; only primary chromosomes fingerprint the build.

        if raw_name.lower().startswith("chr"):
            saw_ucsc_style = True
        else:
            saw_ensembl_style = True

        if canon == "chrM":
            mito_length = length
            if length == HG19_UCSC_MITO_LENGTH:
                matched_37.append(canon)
                findings.append(
                    Finding(
                        code="GENOME_BUILD_HG19_NON_RCRS_MITO",
                        severity=Severity.WARN,
                        message=(
                            "Mitochondrial contig length 16571 matches legacy UCSC hg19 (NC_001807), "
                            "not rCRS (NC_012920.1, 16569 bp); mitochondrial coordinates shift by 1-2 bp."
                        ),
                        field=raw_name,
                        expected=RCRS_MITO_LENGTH,
                        observed=length,
                    )
                )
            elif length != RCRS_MITO_LENGTH:
                unknown_lengths[canon] = length
            continue

        # Primary chromosomes chr1..chr22, chrX, and chrY have disjoint lengths in GRCh37 vs GRCh38.
        if length == GRCH38_CONTIG_LENGTHS[canon]:
            matched_38.append(canon)
        elif length == GRCH37_CONTIG_LENGTHS[canon]:
            matched_37.append(canon)
        else:
            unknown_lengths[canon] = length

    if saw_ucsc_style and saw_ensembl_style:
        findings.append(
            Finding(
                code="GENOME_BUILD_MIXED_CONTIG_STYLE",
                severity=Severity.WARN,
                message="Header mixes UCSC ('chr*') and Ensembl (bare) primary contig names.",
                field="contigs",
            )
        )

    if unknown_lengths:
        findings.append(
            Finding(
                code="GENOME_BUILD_UNRECOGNIZED_PRIMARY_LENGTH",
                severity=Severity.FAIL,
                message=(
                    f"Primary contig length(s) match neither GRCh37 nor GRCh38: {unknown_lengths}."
                ),
                field="contigs",
                observed=unknown_lengths,
            )
        )

    detected_build: str
    if matched_37 and matched_38:
        detected_build = "MIXED_GRCh37_GRCh38"
        findings.append(
            Finding(
                code="GENOME_BUILD_MIXED_CONTIGS",
                severity=Severity.FAIL,
                message=(
                    f"Header mixes incompatible human assemblies: GRCh37 contigs {sorted(matched_37)} "
                    f"alongside GRCh38 contigs {sorted(matched_38)}."
                ),
                field="contigs",
                details={"grch37_contigs": sorted(matched_37), "grch38_contigs": sorted(matched_38)},
            )
        )
    elif matched_38:
        detected_build = "GRCh38"
    elif matched_37:
        detected_build = "GRCh37_UCSC_HG19" if mito_length == HG19_UCSC_MITO_LENGTH else "GRCh37"
    else:
        detected_build = "UNKNOWN"
        findings.append(
            Finding(
                code="GENOME_BUILD_INDETERMINATE",
                severity=Severity.FAIL,
                message=(
                    "No distinguishing primary human chromosomes (chr1..chr22, chrX, chrY) "
                    "matched GRCh37 or GRCh38."
                ),
                field="contigs",
            )
        )

    if expected_build != "auto" and detected_build not in {"UNKNOWN", "MIXED_GRCh37_GRCh38"}:
        detected_family = "GRCh37" if detected_build.startswith("GRCh37") else detected_build
        if detected_family != expected_build:
            findings.append(
                Finding(
                    code="GENOME_BUILD_MISMATCH",
                    severity=Severity.FAIL,
                    message=(
                        f"Detected reference assembly '{detected_build}' contradicts expected "
                        f"build '{expected_build}' (coordinate assembly mismatch)."
                    ),
                    field="genome_build",
                    expected=expected_build,
                    observed=detected_build,
                )
            )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="genome_build.fingerprint",
        findings=tuple(findings),
        summary={
            "detected_build": detected_build,
            "expected_build": expected_build,
            "grch37_matches": sorted(matched_37),
            "grch38_matches": sorted(matched_38),
            "unknown_primary_lengths": unknown_lengths,
            "mito_length": mito_length,
            "contig_style": (
                "mixed"
                if (saw_ucsc_style and saw_ensembl_style)
                else ("ucsc" if saw_ucsc_style else ("ensembl" if saw_ensembl_style else "other"))
            ),
        },
    )


def verify_position_in_build(
    chrom: str,
    pos: int,
    ref_len: int = 1,
    *,
    build: Literal["GRCh37", "GRCh38"] = "GRCh38",
) -> AuditReport:
    """Verify that a 1-based VCF span [pos, pos + ref_len - 1] lies within primary contig bounds."""
    findings: list[Finding] = []
    table = GRCH38_CONTIG_LENGTHS if build == "GRCh38" else GRCH37_CONTIG_LENGTHS
    canon = normalize_chrom(chrom, style="ucsc")

    if pos < 1 or ref_len < 1:
        findings.append(
            Finding(
                code="GENOME_POS_INVALID",
                severity=Severity.FAIL,
                message="1-based coordinate pos and ref_len must both be >= 1.",
                field="pos",
                observed={"pos": pos, "ref_len": ref_len},
            )
        )
    elif canon not in table:
        findings.append(
            Finding(
                code="GENOME_POS_NON_PRIMARY_CONTIG",
                severity=Severity.WARN,
                message=f"Contig {chrom!r} is not in primary {build} table; bounds not checked.",
                field="chrom",
                observed=chrom,
            )
        )
    else:
        max_len = table[canon]
        end_pos = pos + ref_len - 1
        if end_pos > max_len:
            other_table = GRCH37_CONTIG_LENGTHS if build == "GRCh38" else GRCH38_CONTIG_LENGTHS
            other_build = "GRCh37" if build == "GRCh38" else "GRCh38"
            fits_other = end_pos <= other_table[canon]
            findings.append(
                Finding(
                    code="GENOME_POS_OUT_OF_BUILD_BOUNDS",
                    severity=Severity.FAIL,
                    message=(
                        f"{canon}:{pos}-{end_pos} exceeds {build} length ({max_len} bp)"
                        + (
                            f"; fits within {other_build} ({other_table[canon]} bp), possible build mismatch."
                            if fits_other
                            else "."
                        )
                    ),
                    field="pos",
                    expected=f"<= {max_len}",
                    observed=end_pos,
                    details={"fits_alternate_build": other_build if fits_other else None},
                )
            )

    ok = not any(f.severity is Severity.FAIL for f in findings)
    return AuditReport(
        ok=ok,
        module="genome_build.position",
        findings=tuple(findings),
        summary={
            "chrom": canon,
            "pos": pos,
            "end_pos": pos + ref_len - 1,
            "build": build,
            "contig_length": table.get(canon),
        },
    )
