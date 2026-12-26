"""Tests for omicsql.coordinates (VCF 1-based closed <-> BED 0-based half-open)."""

from __future__ import annotations

import pytest

from omicsql.coordinates import (
    BedInterval,
    bed_to_1based_closed,
    closed_1based_to_bed,
    intervals_overlap_bed,
    trim_vcf_alleles,
    validate_bed_interval,
    vcf_to_bed,
    verify_vcf_bed_alignment,
)
from omicsql.models import normalize_chrom


class TestContigNormalization:
    def test_ucsc_and_ensembl_roundtrip(self) -> None:
        assert normalize_chrom("1", style="ucsc") == "chr1"
        assert normalize_chrom("chr17", style="ensembl") == "17"
        assert normalize_chrom("MT", style="ucsc") == "chrM"
        assert normalize_chrom("chrM", style="ensembl") == "MT"
        assert normalize_chrom("chrMT", style="ucsc") == "chrM"
        assert normalize_chrom("x", style="ucsc") == "chrX"
        assert normalize_chrom("chr1_KI270706v1_random", style="ensembl") == "chr1_KI270706v1_random"
        assert normalize_chrom("17", style="strict") == "17"


class TestIntervalConversions:
    def test_snv_vcf_to_bed(self) -> None:
        bed = vcf_to_bed("chr17", 43094464, "G", "A")
        assert bed == BedInterval("chr17", 43094463, 43094464)
        assert bed.length == 1

        closed = bed_to_1based_closed("chr17", 43094463, 43094464)
        assert closed.start == 43094464
        assert closed.end == 43094464
        assert closed.length == 1
        assert closed_1based_to_bed("chr17", 43094464, 43094464) == bed

    def test_deletion_full_ref_vs_minimal_affected(self) -> None:
        # VCF: POS=100, REF=ATG, ALT=A -> anchor at 100, deleted bases at 1-based 101..102
        full = vcf_to_bed("chr1", 100, "ATG", "A", mode="full_ref")
        minimal = vcf_to_bed("chr1", 100, "ATG", "A", mode="minimal_affected")
        assert full == BedInterval("chr1", 99, 102)
        assert minimal == BedInterval("chr1", 100, 102)
        assert minimal.length == 2

    def test_insertion_full_ref_vs_zero_width_minimal(self) -> None:
        # VCF: POS=100, REF=A, ALT=ACGT -> insertion point after base 100 -> BED [100, 100)
        full = vcf_to_bed("chr1", 100, "A", "ACGT", mode="full_ref")
        minimal = vcf_to_bed("chr1", 100, "A", "ACGT", mode="minimal_affected")
        assert full == BedInterval("chr1", 99, 100)
        assert minimal == BedInterval("chr1", 100, 100)
        assert minimal.length == 0

    def test_symbolic_deletion_with_info_end(self) -> None:
        bed = vcf_to_bed("chr7", 1000, "A", "<DEL>", info_end=1500)
        assert bed == BedInterval("chr7", 999, 1500)
        assert bed.length == 501

    def test_telomeric_pos_zero_guard(self) -> None:
        with pytest.raises(ValueError, match="1-based"):
            vcf_to_bed("chr1", 0, "A", "G")
        with pytest.raises(ValueError, match="negative"):
            vcf_to_bed("chr1", 0, "N", "<INS>", info_end=-5)
        telo = vcf_to_bed("chr1", 0, "N", "<INS>", info_end=0)
        assert telo == BedInterval("chr1", 0, 0)

    def test_telomeric_pos_zero_and_invalid_info_end_alignment(self) -> None:
        # Telomeric POS=0 symbolic record with mismatched BED must fail closed
        rep_bad = verify_vcf_bed_alignment(
            "chr1", 0, "N", "<DEL>", bed_chrom="chr1", bed_start=999, bed_end=1000, info_end=500
        )
        assert not rep_bad.ok
        assert "COORD_INTERVAL_MISMATCH" in rep_bad.error_codes

        # Matching telomeric POS=0 symbolic record passes with telomeric warning
        rep_ok = verify_vcf_bed_alignment(
            "chr1", 0, "N", "<DEL>", bed_chrom="chr1", bed_start=0, bed_end=500, info_end=500
        )
        assert rep_ok.ok
        assert "VCF_TELOMERIC_POS_ZERO" in rep_ok.warning_codes
        assert rep_ok.summary["matched_mode"] == "full_ref"

        # Invalid INFO/END < POS or negative INFO/END on POS=0 returns AuditReport(ok=False), never crashes
        rep_end_lt = verify_vcf_bed_alignment(
            "chr1", 100, "A", "<DEL>", bed_chrom="chr1", bed_start=99, bed_end=100, info_end=50
        )
        assert not rep_end_lt.ok
        assert "VCF_INVALID_INFO_END" in rep_end_lt.error_codes

        rep_end_neg = verify_vcf_bed_alignment(
            "chr1", 0, "N", "<INS>", bed_chrom="chr1", bed_start=0, bed_end=0, info_end=-5
        )
        assert not rep_end_neg.ok
        assert "VCF_INVALID_INFO_END" in rep_end_neg.error_codes

    def test_trim_vcf_alleles(self) -> None:
        assert trim_vcf_alleles(100, "ATG", "A") == (101, "TG", "")
        assert trim_vcf_alleles(100, "A", "ACGT") == (101, "", "CGT")
        # 100=C, 101=A, 102=T->C, 103=G
        assert trim_vcf_alleles(100, "CATG", "CACG") == (102, "T", "C")


class TestCrossFormatVerification:
    def test_exact_snv_match_passes(self) -> None:
        rep = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="chr17", bed_start=99, bed_end=100
        )
        assert rep.ok
        assert rep.summary["matched_mode"] == "full_ref"

    def test_deletion_minimal_affected_match_passes(self) -> None:
        rep = verify_vcf_bed_alignment(
            "chr1", 100, "ATG", "A", bed_chrom="chr1", bed_start=100, bed_end=102
        )
        assert rep.ok
        assert rep.summary["matched_mode"] == "minimal_affected"

    def test_catches_classic_plus_one_off_by_one_bug(self) -> None:
        # Copied 1-based POS=100 straight into BED start=100, end=101
        rep = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="chr17", bed_start=100, bed_end=101
        )
        assert not rep.ok
        assert "COORD_OFF_BY_ONE_VCF_TO_BED" in rep.error_codes

    def test_catches_closed_end_bed_bug(self) -> None:
        # Used 0-based start=99, closed end=99 (zero-width) instead of half-open [99, 100)
        rep = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="chr17", bed_start=99, bed_end=99
        )
        assert not rep.ok
        assert "COORD_BED_CLOSED_END_BUG" in rep.error_codes

    def test_catches_double_decrement_bug(self) -> None:
        rep = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="chr17", bed_start=98, bed_end=99
        )
        assert not rep.ok
        assert "COORD_DOUBLE_DECREMENT_BUG" in rep.error_codes

    def test_catches_zero_based_leak_into_vcf(self) -> None:
        rep = verify_vcf_bed_alignment(
            "chr1", 0, "A", "G", bed_chrom="chr1", bed_start=0, bed_end=1
        )
        assert not rep.ok
        assert "COORD_ZERO_BASED_IN_VCF" in rep.error_codes

    def test_contig_prefix_mismatch_policies(self) -> None:
        rep_warn = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="17", bed_start=99, bed_end=100, contig_policy="normalize_warn"
        )
        assert rep_warn.ok
        assert "COORD_CONTIG_STYLE_MISMATCH" in rep_warn.warning_codes

        rep_strict = verify_vcf_bed_alignment(
            "chr17", 100, "A", "G", bed_chrom="17", bed_start=99, bed_end=100, contig_policy="strict"
        )
        assert not rep_strict.ok
        assert "COORD_CONTIG_STYLE_MISMATCH" in rep_strict.error_codes

    def test_reference_base_shift_diagnostic(self) -> None:
        # Synthetic ref slice starting at 1-based 98: 98=C, 99=G, 100=T, 101=A
        ref = "CGTA"
        rep_ok = verify_vcf_bed_alignment(
            "chr1", 100, "T", "C", bed_chrom="chr1", bed_start=99, bed_end=100, ref_seq=ref, ref_origin_1based=98
        )
        assert rep_ok.ok

        # REF='G' at POS=100 when 'G' is at POS=99 (+1 coordinate shift).
        rep_shift = verify_vcf_bed_alignment(
            "chr1", 100, "G", "A", bed_chrom="chr1", bed_start=99, bed_end=100, ref_seq=ref, ref_origin_1based=98
        )
        assert not rep_shift.ok
        assert "COORD_REF_MISMATCH_SHIFT_DETECTED" in rep_shift.error_codes
        assert rep_shift.findings[0].details["shift_hints"] == ["matches_at_pos_minus_1"]

    def test_bed_validation_and_overlap(self) -> None:
        assert not validate_bed_interval("chr1", -1, 10).ok
        assert not validate_bed_interval("chr1", 20, 10).ok
        assert not validate_bed_interval("chr1", 10, 10, allow_zero_width=False).ok
        assert validate_bed_interval("chr1", 10, 10, allow_zero_width=True).ok

        # Adjacent half-open intervals [10, 20) and [20, 30) do not overlap.
        assert not intervals_overlap_bed(BedInterval("chr1", 10, 20), BedInterval("1", 20, 30))
        assert intervals_overlap_bed(BedInterval("chr1", 10, 21), BedInterval("1", 20, 30))
        # Zero-width insertion [15, 15) overlaps [10, 20), but not [15, 20)
        assert intervals_overlap_bed(BedInterval("chr1", 15, 15), BedInterval("chr1", 10, 20))
        assert not intervals_overlap_bed(BedInterval("chr1", 15, 15), BedInterval("chr1", 15, 20))
