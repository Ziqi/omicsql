"""Tests for omicsql.genome_build (GRCh37/hg19 vs GRCh38 contig fingerprinting)."""

from __future__ import annotations

from omicsql.genome_build import (
    GRCH37_CONTIG_LENGTHS,
    GRCH38_CONTIG_LENGTHS,
    HG19_UCSC_MITO_LENGTH,
    fingerprint_genome_build,
    parse_vcf_contig_lengths,
    verify_position_in_build,
)


class TestGenomeBuildFingerprinting:
    def test_identifies_full_grch38_and_grch37(self) -> None:
        rep38 = fingerprint_genome_build(GRCH38_CONTIG_LENGTHS, expected_build="GRCh38")
        assert rep38.ok
        assert rep38.summary["detected_build"] == "GRCh38"
        assert len(rep38.summary["grch38_matches"]) == 24

        # Ensembl bare contig naming for GRCh37 (1..22, X, Y, MT)
        ensembl37 = {
            (k[3:] if k != "chrM" else "MT"): v for k, v in GRCH37_CONTIG_LENGTHS.items()
        }
        rep37 = fingerprint_genome_build(ensembl37, expected_build="GRCh37")
        assert rep37.ok
        assert rep37.summary["detected_build"] == "GRCh37"
        assert rep37.summary["contig_style"] == "ensembl"

    def test_detects_legacy_ucsc_hg19_mito_16571_warning(self) -> None:
        hg19 = dict(GRCH37_CONTIG_LENGTHS)
        hg19["chrM"] = HG19_UCSC_MITO_LENGTH
        rep = fingerprint_genome_build(hg19, expected_build="GRCh37")
        assert rep.ok
        assert rep.summary["detected_build"] == "GRCh37_UCSC_HG19"
        assert "GENOME_BUILD_HG19_NON_RCRS_MITO" in rep.warning_codes

    def test_blocks_grch37_fed_into_grch38_pipeline(self) -> None:
        rep = fingerprint_genome_build(
            {"chr1": 249250621, "chr17": 81195210}, expected_build="GRCh38"
        )
        assert not rep.ok
        assert "GENOME_BUILD_MISMATCH" in rep.error_codes
        assert rep.summary["detected_build"] == "GRCh37"

    def test_blocks_mixed_build_header(self) -> None:
        rep = fingerprint_genome_build(
            {"chr1": 248956422, "chr17": 81195210},  # chr1=GRCh38, chr17=GRCh37
            expected_build="auto",
        )
        assert not rep.ok
        assert "GENOME_BUILD_MIXED_CONTIGS" in rep.error_codes

    def test_warns_mixed_contig_naming_styles(self) -> None:
        rep = fingerprint_genome_build({"chr1": 248956422, "17": 83257441})
        assert rep.ok
        assert "GENOME_BUILD_MIXED_CONTIG_STYLE" in rep.warning_codes
        assert rep.summary["contig_style"] == "mixed"

    def test_parse_vcf_contig_header_lines(self) -> None:
        lines = [
            "##fileformat=VCFv4.3",
            "##contig=<ID=chr1,length=248956422,assembly=GRCh38>",
            "##contig=<ID=chr17,length=83257441>",
            "##contig=<ID=chr1_KI270706v1_random,length=175055>",
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
        ]
        contigs = parse_vcf_contig_lengths(lines)
        assert contigs["chr1"] == 248956422
        assert contigs["chr17"] == 83257441
        rep = fingerprint_genome_build(contigs, expected_build="GRCh38")
        assert rep.ok
        assert rep.summary["detected_build"] == "GRCh38"

    def test_position_bounds_detects_build_mixup_hint(self) -> None:
        # Position 249,100,000 fits GRCh37 (249,250,621) but exceeds GRCh38 (248,956,422).
        rep_oob = verify_position_in_build("chr1", 249_100_000, build="GRCh38")
        assert not rep_oob.ok
        assert "GENOME_POS_OUT_OF_BUILD_BOUNDS" in rep_oob.error_codes
        assert rep_oob.findings[0].details["fits_alternate_build"] == "GRCh37"

        rep_ok = verify_position_in_build("chr1", 249_100_000, build="GRCh37")
        assert rep_ok.ok
