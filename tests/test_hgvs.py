"""Tests for omicsql.hgvs (syntax, reference checks, 3'-rule normalization, VCF equivalence)."""

from __future__ import annotations

import pytest

from omicsql.hgvs import (
    are_hgvs_equivalent,
    normalize_hgvs_3prime,
    parse_hgvs,
    verify_hgvs_against_reference,
    verify_vcf_hgvs_equivalence,
)


class TestHgvsSyntaxAndAntiHallucination:
    def test_valid_genomic_and_coding_expressions(self) -> None:
        p1, f1 = parse_hgvs("NC_000017.11:g.43094464G>A")
        assert p1 is not None and not f1
        assert p1.accession == "NC_000017.11" and p1.start == 43094464

        p2, f2 = parse_hgvs("NM_000546.6:c.743+1G>A")
        assert p2 is not None and not f2
        assert p2.coord_type == "c" and p2.kind == "sub"

        p3, f3 = parse_hgvs("NM_000546.6:c.*12A>T")
        assert p3 is not None and not f3

    def test_intercepts_noop_substitution_hallucination(self) -> None:
        rep = verify_hgvs_against_reference("g.2A>A", "CAAAAT")
        assert not rep.ok
        assert "HGVS_SYNONYMOUS_NOOP_SUBSTITUTION" in rep.error_codes

    def test_intercepts_non_adjacent_insertion_hallucination(self) -> None:
        rep = verify_hgvs_against_reference("g.2_5insGT", "CAAAAT")
        assert not rep.ok
        assert "HGVS_INS_NON_ADJACENT_POSITIONS" in rep.error_codes

        rep_single = verify_hgvs_against_reference("g.2insGT", "CAAAAT")
        assert not rep_single.ok
        assert "HGVS_INS_MISSING_FLANKING_PAIR" in rep_single.error_codes

    def test_intercepts_zero_coordinate_and_single_base_inversion(self) -> None:
        _, f_zero_g = parse_hgvs("g.0A>G")
        assert any(f.code == "HGVS_INVALID_POSITION_ZERO" for f in f_zero_g)

        _, f_zero_c = parse_hgvs("c.0A>G")
        assert any(f.code == "HGVS_INVALID_POSITION_ZERO" for f in f_zero_c)

        _, f_inv = parse_hgvs("g.5inv")
        assert any(f.code == "HGVS_INV_TOO_SHORT" for f in f_inv)

    def test_coding_c_invariants_and_zero_intronic_offset(self) -> None:
        # Zero intronic offset (+0 / -0) must FAIL deterministically
        for expr in ("c.100+0A>G", "c.100-0A>G", "c.-10+0A>G", "c.*5-0del", "c.100+0_100+2del"):
            _, findings = parse_hgvs(expr)
            assert any(f.code == "HGVS_INVALID_INTRONIC_ZERO_OFFSET" for f in findings), expr

        # Coding c. non-adjacent insertion, inverted range, 1-bp inv, and del/dup length mismatch
        _, f_ins = parse_hgvs("c.100_105insAT")
        assert any(f.code == "HGVS_INS_NON_ADJACENT_POSITIONS" for f in f_ins)

        _, f_inv_range = parse_hgvs("c.200_100del")
        assert any(f.code == "HGVS_INVERTED_RANGE" for f in f_inv_range)

        _, f_short_inv = parse_hgvs("c.100_100inv")
        assert any(f.code == "HGVS_INV_TOO_SHORT" for f in f_short_inv)

        _, f_del_len = parse_hgvs("c.100_105delA")
        assert any(f.code == "HGVS_DEL_LENGTH_MISMATCH" for f in f_del_len)

        _, f_dup_len = parse_hgvs("c.100_105dupAA")
        assert any(f.code == "HGVS_DUP_LENGTH_MISMATCH" for f in f_dup_len)

        # Intronic same-anchor & UTR ranges
        _, f_intron_ins = parse_hgvs("c.100+1_100+5insAT")
        assert any(f.code == "HGVS_INS_NON_ADJACENT_POSITIONS" for f in f_intron_ins)

        _, f_intron_inv = parse_hgvs("c.100+5_100+1del")
        assert any(f.code == "HGVS_INVERTED_RANGE" for f in f_intron_inv)

        _, f_utr5_ins = parse_hgvs("c.-15_-10insAT")
        assert any(f.code == "HGVS_INS_NON_ADJACENT_POSITIONS" for f in f_utr5_ins)

        _, f_utr3_inv = parse_hgvs("c.*15_*10del")
        assert any(f.code == "HGVS_INVERTED_RANGE" for f in f_utr3_inv)

        # Valid coding boundaries MUST pass with zero findings:
        # -1_1 cross-zero boundary, exon-intron boundary, adjacent intronic & UTR insertions
        for ok_expr in (
            "c.-1_1insAT",
            "c.100_101insAT",
            "c.100_100+1insAT",
            "c.100-1_100insAT",
            "c.100+1_100+2insAT",
            "c.-15_-14insAT",
            "c.*10_*11insAT",
            "c.100_105inv",
            "c.100+5_101-5del",
        ):
            parsed, f_ok = parse_hgvs(ok_expr)
            assert parsed is not None and not f_ok, f"{ok_expr} failed unexpectedly: {f_ok}"

    def test_intercepts_strand_flip_and_off_by_one_ref_mismatch(self) -> None:
        # Ref: 1=G, 2=A, 3=T, 4=C; complement of A is T -> strand flip.
        rep_strand = verify_hgvs_against_reference("g.2T>C", "GATC")
        assert not rep_strand.ok
        assert "HGVS_REF_MISMATCH_POSSIBLE_STRAND_FLIP" in rep_strand.error_codes

        # Ref: 1=C, 2=A, 3=G, 4=T; G sits at pos 3 (not complement of A) -> +1 shift.
        rep_shift = verify_hgvs_against_reference("g.2G>T", "CAGT")
        assert not rep_shift.ok
        assert "HGVS_REF_MISMATCH_POSSIBLE_OFF_BY_ONE" in rep_shift.error_codes
        assert rep_shift.findings[0].details["nearby_base_shifts"] == [1]

    def test_explicit_deleted_sequence_mismatch_rejected(self) -> None:
        rep = verify_hgvs_against_reference("g.2_3delGT", "CAAAAT")
        assert not rep.ok
        assert "HGVS_EXPLICIT_SEQ_MISMATCH" in rep.error_codes


class TestHgvs3PrimeNormalizationAndEquivalence:
    def test_homopolymer_deletion_3prime_shifting(self) -> None:
        ref = "CAAAAT"  # 1=C, 2..5=A, 6=T
        assert normalize_hgvs_3prime("g.2del", ref) == "g.5del"
        assert normalize_hgvs_3prime("g.3del", ref) == "g.5del"
        assert normalize_hgvs_3prime("g.5del", ref) == "g.5del"

        # Strict mode rejects non-3'-normalized forms
        strict_rep = verify_hgvs_against_reference("g.2del", ref, enforce_canonical_3prime=True)
        assert not strict_rep.ok
        assert "HGVS_NOT_3PRIME_NORMALIZED" in strict_rep.error_codes

    def test_tandem_insertion_normalizes_to_dup(self) -> None:
        # Inserting 'A' in homopolymer CAAAAT MUST normalize to g.5dup
        ref = "CAAAAT"
        assert normalize_hgvs_3prime("g.1_2insA", ref) == "g.5dup"
        rep = verify_hgvs_against_reference("g.1_2insA", ref, enforce_canonical_3prime=True)
        assert not rep.ok
        assert "HGVS_INS_IS_TANDEM_DUP" in rep.error_codes

        # Dinucleotide repeat: inserting AT at 1_2 equals duplicating 6_7.
        dinuc_ref = "GATATATC"
        assert normalize_hgvs_3prime("g.1_2insAT", dinuc_ref) == "g.6_7dup"

    def test_complex_delins_and_del_mathematical_equivalence(self) -> None:
        ref = "CAAAAT"
        eq = are_hgvs_equivalent("g.2_3delinsA", "g.5del", ref)
        assert eq.ok
        assert eq.summary["equivalent"] is True
        assert eq.summary["canonical_a"] == "g.5del"
        assert eq.summary["canonical_b"] == "g.5del"

        neq = are_hgvs_equivalent("g.2_3del", "g.5del", ref)
        assert not neq.ok
        assert "HGVS_NOT_EQUIVALENT" in neq.error_codes

    def test_inversion_normalization(self) -> None:
        # 1=A, 2=C, 3=G, 4=T, 5=C, 6=A; inverting 2..4 (CGT -> ACG)
        ref = "ACGTCA"
        assert normalize_hgvs_3prime("g.2_4delinsACG", ref) == "g.2_4inv"
        assert are_hgvs_equivalent("g.2_4delinsACG", "g.2_4inv", ref).ok

    def test_vcf_left_aligned_equals_hgvs_right_aligned(self) -> None:
        # Classic homopolymer deletion:
        # Ref slice origin 100: 100=C, 101=A, 102=A, 103=A, 104=A, 105=T
        # VCF left-aligned: POS=100, REF=CA, ALT=C
        # HGVS 3'-aligned: g.104del
        ref = "CAAAAT"
        rep = verify_vcf_hgvs_equivalence(
            vcf_pos=100,
            vcf_ref="CA",
            vcf_alt="C",
            hgvs_expr="NC_000001.11:g.104del",
            ref_seq=ref,
            origin_1based=100,
        )
        assert rep.ok
        assert rep.summary["vcf_canonical_hgvs"] == "g.104del"

        # Tandem insertion VCF left-aligned: POS=100, REF=C, ALT=CA -> HGVS g.104dup
        rep_ins = verify_vcf_hgvs_equivalence(
            vcf_pos=100,
            vcf_ref="C",
            vcf_alt="CA",
            hgvs_expr="g.104dup",
            ref_seq=ref,
            origin_1based=100,
        )
        assert rep_ins.ok

        # Discordant variant must fail closed
        rep_bad = verify_vcf_hgvs_equivalence(
            vcf_pos=100,
            vcf_ref="CA",
            vcf_alt="C",
            hgvs_expr="g.103_104del",
            ref_seq=ref,
            origin_1based=100,
        )
        assert not rep_bad.ok
        assert "VCF_HGVS_HAPLOTYPE_DISCORDANCE" in rep_bad.error_codes

    def test_normalize_raises_on_invalid_hgvs(self) -> None:
        with pytest.raises(ValueError, match="Cannot normalize"):
            normalize_hgvs_3prime("g.2A>A", "CAAAAT")

    def test_coding_hgvs_equivalence_fails_closed_without_crashing(self) -> None:
        rep_eq = are_hgvs_equivalent("c.1A>G", "c.1A>G", "A")
        assert not rep_eq.ok
        assert rep_eq.summary["equivalent"] is False
        assert "HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS" in rep_eq.error_codes

        rep_mix = are_hgvs_equivalent("g.1A>G", "c.1A>G", "A")
        assert not rep_mix.ok
        assert "HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS" in rep_mix.error_codes

        rep_vcf = verify_vcf_hgvs_equivalence(1, "A", "G", "c.1A>G", "A")
        assert not rep_vcf.ok
        assert rep_vcf.summary["equivalent"] is False
        assert "HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS" in rep_vcf.error_codes

    def test_no_change_equal_preserves_locus_coordinate(self) -> None:
        assert normalize_hgvs_3prime("g.5=", "ACGTACGT") == "g.5="
        assert normalize_hgvs_3prime("g.3_6=", "ACGTACGT") == "g.3_6="
        rep = verify_hgvs_against_reference("g.5=", "ACGTACGT", enforce_canonical_3prime=True)
        assert rep.ok
        assert rep.summary["canonical_3prime"] == "g.5="

    def test_vcf_hgvs_equivalence_rejects_invalid_ref_and_alt(self) -> None:
        rep_empty_ref = verify_vcf_hgvs_equivalence(2, "", "A", "g.1_2insA", "CC")
        assert not rep_empty_ref.ok
        assert "VCF_INVALID_REF_BASES" in rep_empty_ref.error_codes

        rep_bad_ref = verify_vcf_hgvs_equivalence(1, "Z", "A", "g.1C>A", "CC")
        assert not rep_bad_ref.ok
        assert "VCF_INVALID_REF_BASES" in rep_bad_ref.error_codes

        rep_sym_alt = verify_vcf_hgvs_equivalence(1, "A", "<DEL>", "g.1del", "ACGT")
        assert not rep_sym_alt.ok
        assert "VCF_INVALID_ALT_BASES" in rep_sym_alt.error_codes

        rep_empty_alt = verify_vcf_hgvs_equivalence(1, "A", "", "g.1del", "ACGT")
        assert not rep_empty_alt.ok
        assert "VCF_INVALID_ALT_BASES" in rep_empty_alt.error_codes
