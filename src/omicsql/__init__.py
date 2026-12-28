"""Zero-dependency VCF, BED, HGVS, and FASTQ validator with optional DuckDB SQL reader."""

from __future__ import annotations

from typing import Any

from omicsql.coordinates import (
    BedInterval,
    ClosedInterval1Based,
    bed_to_1based_closed,
    closed_1based_to_bed,
    intervals_overlap_bed,
    trim_vcf_alleles,
    validate_bed_interval,
    vcf_to_bed,
    verify_vcf_bed_alignment,
)
from omicsql.fastq import (
    DEFAULT_ADAPTER_SEQUENCES,
    FastqQcPolicy,
    FastqRecord,
    PhredEncoding,
    audit_fastq_file,
    audit_fastq_stream,
    audit_fastq_text,
    classify_phred_bounds,
    detect_phred_encoding,
)
from omicsql.genome_build import (
    GRCH37_CONTIG_LENGTHS,
    GRCH38_CONTIG_LENGTHS,
    HG19_UCSC_MITO_LENGTH,
    RCRS_MITO_LENGTH,
    fingerprint_genome_build,
    parse_vcf_contig_lengths,
    verify_position_in_build,
)
from omicsql.hgvs import (
    ParsedHgvs,
    apply_hgvs_to_reference,
    are_hgvs_equivalent,
    normalize_hgvs_3prime,
    parse_hgvs,
    reverse_complement,
    verify_hgvs_against_reference,
    verify_vcf_hgvs_equivalence,
)
from omicsql.models import AuditReport, Finding, Severity, normalize_chrom
from omicsql.synthetic import (
    SYNTHETIC_GRCH38_CONTIGS,
    SyntheticVariantSpec,
    build_synthetic_grch38_header,
    default_oncology_panel_truth_specs,
    generate_synthetic_grch38_vcf,
    generate_synthetic_truth_suite,
)
from omicsql.vcf_header import (
    VcfFieldSpec,
    VcfHeader,
    decode_vcf_info_string,
    parse_structured_kv,
    parse_vcf_header_lines,
)
from omicsql.vcf_norm import (
    NormalizedVcfVariant,
    audit_multiallelic_decomposition,
    decompose_multiallelic_vcf,
    normalize_vcf_variant,
)
from omicsql.vcf_qc import (
    StrandCounts,
    VcfQcPolicy,
    audit_vcf_file_qc,
    audit_vcf_variant_qc,
    fisher_exact_two_sided_p,
    fisher_strand_phred,
    symmetric_odds_ratio,
)

__version__ = "0.3.0.dev0"

_OPTIONAL_DUCKDB_EXPORTS = frozenset(
    {
        "STANDARD_VECTOR_SIZE",
        "build_arrow_schema",
        "compute_msi",
        "compute_msi_from_length_table",
        "compute_msi_from_vcf",
        "compute_tmb",
        "iter_vcf_record_batches",
        "read_vcf",
        "read_vcf_header",
        "register_vcf",
    }
)


def __getattr__(name: str) -> Any:
    if name in _OPTIONAL_DUCKDB_EXPORTS:
        from omicsql import duckdb as _duckdb_mod

        return getattr(_duckdb_mod, name)
    raise AttributeError(f"module 'omicsql' has no attribute {name!r}")


__all__ = [
    "DEFAULT_ADAPTER_SEQUENCES",
    "GRCH37_CONTIG_LENGTHS",
    "GRCH38_CONTIG_LENGTHS",
    "HG19_UCSC_MITO_LENGTH",
    "RCRS_MITO_LENGTH",
    "SYNTHETIC_GRCH38_CONTIGS",
    "AuditReport",
    "BedInterval",
    "ClosedInterval1Based",
    "FastqQcPolicy",
    "FastqRecord",
    "Finding",
    "NormalizedVcfVariant",
    "ParsedHgvs",
    "PhredEncoding",
    "Severity",
    "StrandCounts",
    "SyntheticVariantSpec",
    "VcfFieldSpec",
    "VcfHeader",
    "VcfQcPolicy",
    "__version__",
    "apply_hgvs_to_reference",
    "are_hgvs_equivalent",
    "audit_fastq_file",
    "audit_fastq_stream",
    "audit_fastq_text",
    "audit_multiallelic_decomposition",
    "audit_vcf_file_qc",
    "audit_vcf_variant_qc",
    "bed_to_1based_closed",
    "build_synthetic_grch38_header",
    "classify_phred_bounds",
    "closed_1based_to_bed",
    "decode_vcf_info_string",
    "decompose_multiallelic_vcf",
    "default_oncology_panel_truth_specs",
    "detect_phred_encoding",
    "fingerprint_genome_build",
    "fisher_exact_two_sided_p",
    "fisher_strand_phred",
    "generate_synthetic_grch38_vcf",
    "generate_synthetic_truth_suite",
    "intervals_overlap_bed",
    "normalize_chrom",
    "normalize_hgvs_3prime",
    "normalize_vcf_variant",
    "parse_hgvs",
    "parse_structured_kv",
    "parse_vcf_contig_lengths",
    "parse_vcf_header_lines",
    "reverse_complement",
    "symmetric_odds_ratio",
    "trim_vcf_alleles",
    "validate_bed_interval",
    "vcf_to_bed",
    "verify_hgvs_against_reference",
    "verify_position_in_build",
    "verify_vcf_bed_alignment",
    "verify_vcf_hgvs_equivalence",
]
