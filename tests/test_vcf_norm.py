"""Tests for omicsql.vcf_norm (Tan et al. 2015 normalization and multi-allelic decomposition)."""

from __future__ import annotations

from omicsql.hgvs import verify_vcf_hgvs_equivalence
from omicsql.vcf_norm import (
    audit_multiallelic_decomposition,
    decompose_multiallelic_vcf,
    normalize_vcf_variant,
)


class TestTan2015Normalization:
    def test_dinucleotide_repeat_left_alignment(self) -> None:
        # Tan et al. 2015 classic CA-repeat deletion example:
        # 1-based: 1=G 2=G 3=G 4=C 5=A 6=C 7=A 8=C 9=A 10=C 11=A 12=G 13=T
        ref_seq = "GGGCACACACAGT"
        norm, rep = normalize_vcf_variant("chr1", 8, "CAC", "C", ref_seq)
        assert rep.ok and norm is not None
        assert (norm.pos, norm.ref, norm.alt) == (3, "GCA", "G")
        assert norm.was_modified is True
        assert norm.left_shifted_bp == 5
        assert norm.hit_window_left_boundary is False

        # Left-aligned VCF (3, GCA->G) matches 3'-right-aligned HGVS (g.10_11del).
        assert verify_vcf_hgvs_equivalence(norm.pos, norm.ref, norm.alt, "g.10_11del", ref_seq).ok

    def test_redundant_flanking_snv_parsimony_trimming(self) -> None:
        # 100=C, 101=A, 102=T, 103=G -> padded SNV CATG>CACG must collapse to 102 T>C
        norm, rep = normalize_vcf_variant("chr7", 100, "CATG", "CACG", "CATG", origin_1based=100)
        assert rep.ok and norm is not None
        assert (norm.pos, norm.ref, norm.alt) == (102, "T", "C")
        assert norm.trimmed_right_bp == 1
        assert norm.trimmed_left_bp == 2

    def test_insertion_left_alignment_in_homopolymer(self) -> None:
        # 1=G, 2..5=T, 6=C -> inserting 'T' at pos 5 (TC -> TTC) shifts left to pos 1 (G -> GT)
        ref_seq = "GTTTTC"
        norm, rep = normalize_vcf_variant("chr2", 5, "T", "TT", ref_seq)
        assert rep.ok and norm is not None
        assert (norm.pos, norm.ref, norm.alt) == (1, "G", "GT")

    def test_slice_left_boundary_warning(self) -> None:
        # Cropped window starting at 1-based 500 with leading homopolymer AAAA
        norm, rep = normalize_vcf_variant("chr1", 502, "AA", "A", "AAAAC", origin_1based=500)
        assert rep.ok and norm is not None
        assert norm.pos == 500
        assert norm.hit_window_left_boundary is True
        assert "VCF_NORM_SLICE_LEFT_BOUNDARY_HIT" in rep.warning_codes

    def test_rejects_ref_mismatch_and_noop(self) -> None:
        _, rep_bad_ref = normalize_vcf_variant("chr1", 2, "G", "A", "CAAAAT")
        assert not rep_bad_ref.ok
        assert "VCF_NORM_REF_MISMATCH" in rep_bad_ref.error_codes

        _, rep_noop = normalize_vcf_variant("chr1", 2, "A", "A", "CAAAAT")
        assert not rep_noop.ok
        assert "VCF_NORM_NOOP_ALLELE" in rep_noop.error_codes

    def test_symbolic_allele_passthrough(self) -> None:
        norm, rep = normalize_vcf_variant("chr1", 10, "A", "<DEL>", "ACGTACGTACGT", origin_1based=1)
        assert rep.ok and norm is not None
        assert norm.alt == "<DEL>"
        assert "VCF_NORM_SYMBOLIC_PASSTHROUGH" in rep.warning_codes


class TestMultiallelicDecompositionAndAudit:
    def test_decomposes_and_renormalizes_with_number_a_r_g_projection(self) -> None:
        # Ref at origin 100: 100=C, 101=A, 102=T, 103=G, 104=C
        # Multi-allelic site: POS=100, REF=CATG, ALTs=[C, CACG]
        # ALT 1 (C) -> deletion of ATG at 100: (100, CATG, C)
        # ALT 2 (CACG) is SNV T>C padded by the deletion; reduces to (102, T, C).
        ref_seq = "CATGC"
        records, rep = decompose_multiallelic_vcf(
            "chr17",
            100,
            "CATG",
            ["C", "CACG"],
            ref_seq,
            origin_1based=100,
            info_fields={
                "AF": [0.15, 0.35],  # Number=A (2 alts)
                "AD": [50, 12, 28],  # Number=R (REF + 2 alts)
                "PL": [0, 30, 180, 45, 90, 210],  # Number=G (diploid 3 alleles -> 6 genotypes)
                "DP": 90,  # Number=1 passthrough
            },
            info_numbers={"AF": "A", "AD": "R", "PL": "G", "DP": "1"},
        )
        assert rep.ok
        assert len(records) == 2

        r0, r1 = records
        assert (r0.pos, r0.ref, r0.alt) == (100, "CATG", "C")
        assert r0.info == {"AF": [0.15], "AD": [50, 12], "PL": [0, 30, 180], "DP": 90}

        assert (r1.pos, r1.ref, r1.alt) == (102, "T", "C")
        # For allele index 2 (a=2): (0/0)=idx 0 -> 0, (0/2)=idx 3 -> 45, (2/2)=idx 5 -> 210
        assert r1.info == {"AF": [0.35], "AD": [50, 28], "PL": [0, 45, 210], "DP": 90}

    def test_catches_info_cardinality_violations(self) -> None:
        ref_seq = "CATGC"
        # Wrong Number=G length: 5 instead of 6 for 2 ALT alleles
        _, rep_g = decompose_multiallelic_vcf(
            "chr1",
            100,
            "CATG",
            ["C", "CACG"],
            ref_seq,
            origin_1based=100,
            info_fields={"PL": [0, 10, 20, 30, 40]},
            info_numbers={"PL": "G"},
        )
        assert not rep_g.ok
        assert "VCF_MULTIALLELIC_INFO_CARDINALITY_MISMATCH" in rep_g.error_codes

        # Wrong Number=A length
        _, rep_a = decompose_multiallelic_vcf(
            "chr1",
            100,
            "CATG",
            ["C", "CACG"],
            ref_seq,
            origin_1based=100,
            info_fields={"AF": [0.5]},
            info_numbers={"AF": "A"},
        )
        assert not rep_a.ok
        assert "VCF_MULTIALLELIC_INFO_CARDINALITY_MISMATCH" in rep_a.error_codes

    def test_catches_duplicate_alt_and_warns_spanning_star(self) -> None:
        _, rep_dup = decompose_multiallelic_vcf("chr1", 1, "A", ["G", "G"], "ACGT")
        assert not rep_dup.ok
        assert "VCF_MULTIALLELIC_DUPLICATE_ALT" in rep_dup.error_codes

        recs, rep_star = decompose_multiallelic_vcf("chr1", 1, "A", ["G", "*"], "ACGT")
        assert rep_star.ok
        assert len(recs) == 2
        assert "VCF_MULTIALLELIC_SPANNING_STAR" in rep_star.warning_codes

    def test_audit_catches_naive_unnormalized_split(self) -> None:
        ref_seq = "CATGC"
        # Naive splitter left second record bloated as (100, CATG, CACG) instead of (102, T, C)
        rep_naive = audit_multiallelic_decomposition(
            "chr17",
            100,
            "CATG",
            ["C", "CACG"],
            claimed_records=[(100, "CATG", "C"), (100, "CATG", "CACG")],
            ref_seq=ref_seq,
            origin_1based=100,
            require_normalized=True,
        )
        assert not rep_naive.ok
        assert "VCF_DECOMP_UNNORMALIZED_ALLELE" in rep_naive.error_codes

        # Proper normalized split passes
        rep_ok = audit_multiallelic_decomposition(
            "chr17",
            100,
            "CATG",
            ["C", "CACG"],
            claimed_records=[(100, "CATG", "C"), (102, "T", "C")],
            ref_seq=ref_seq,
            origin_1based=100,
            require_normalized=True,
        )
        assert rep_ok.ok

        # Mismatched haplotype fails closed.
        rep_halluc = audit_multiallelic_decomposition(
            "chr17",
            100,
            "CATG",
            ["C", "CACG"],
            claimed_records=[(100, "CATG", "C"), (102, "T", "A")],
            ref_seq=ref_seq,
            origin_1based=100,
        )
        assert not rep_halluc.ok
        assert "VCF_DECOMP_HAPLOTYPE_MISMATCH" in rep_halluc.error_codes
