"""Tests for omicsql.fastq (Phred+33/+64 classification and Q30 thresholds)."""

from __future__ import annotations

import gzip
from pathlib import Path

from omicsql.fastq import (
    FastqQcPolicy,
    PhredEncoding,
    audit_fastq_file,
    audit_fastq_text,
    classify_phred_bounds,
    detect_phred_encoding,
)


def _make_read(read_id: str, seq: str, qual: str, plus_echo: str = "") -> str:
    return f"@{read_id}\n{seq}\n+{plus_echo}\n{qual}\n"


class TestPhredEncodingClassification:
    def test_exact_ascii_boundaries(self) -> None:
        # Sanger / Illumina 1.8+ Phred+33: ASCII 33 ('!') .. 74 ('J')
        assert classify_phred_bounds(33, 74) is PhredEncoding.PHRED_33
        # Extended high-Q Phred+33 (PacBio/ONT): min < 59, max <= 93
        assert classify_phred_bounds(40, 88) is PhredEncoding.PHRED_33_EXTENDED
        # Solexa+64: min in 59..63 and max in 75..104
        assert classify_phred_bounds(59, 100) is PhredEncoding.SOLEXA_64
        # Ambiguous overlap window: ASCII 59..74 (valid in Phred+33 Q26..Q41 and Solexa/Phred+64)
        assert classify_phred_bounds(60, 73) is PhredEncoding.AMBIGUOUS_33_OR_64
        assert classify_phred_bounds(64, 74) is PhredEncoding.AMBIGUOUS_33_OR_64
        # Classic Illumina 1.3-1.7 Phred+64: min >= 64, max in 75..104
        assert classify_phred_bounds(64, 104) is PhredEncoding.PHRED_64
        # Mixed Phred+33 and Phred+64 contamination: min < 59 and max > 93 (e.g. 104)
        assert classify_phred_bounds(35, 104) is PhredEncoding.MIXED_OR_CORRUPT
        # Non-printable ASCII
        assert classify_phred_bounds(31, 70) is PhredEncoding.INVALID_ASCII
        assert classify_phred_bounds(33, 127) is PhredEncoding.INVALID_ASCII

    def test_detect_phred_encoding_helper(self) -> None:
        enc, lo, hi = detect_phred_encoding(["!#$%IIIIII", "55555FFFFF"])
        assert enc is PhredEncoding.PHRED_33
        assert lo == 33 and hi == 73

        # Non-ASCII code points must return INVALID_ASCII, never be masked into '?' (63).
        enc_bad, _, hi_bad = detect_phred_encoding(["IIII\u20ac"])
        assert enc_bad is PhredEncoding.INVALID_ASCII
        assert hi_bad == 0x20AC

    def test_phred33_q27_reads_not_misclassified_as_solexa64(self) -> None:
        # ASCII 60 ('<') = Q27 in Phred+33; overlaps Solexa+64 so explicit phred33 policy resolves it.
        fq = _make_read("Q27_READ", "A" * 20, "<" * 20)
        rep = audit_fastq_text(fq, policy=FastqQcPolicy(expected_encoding="phred33", min_q30_ratio=0.0))
        assert rep.ok
        assert rep.summary["detected_encoding"] == "AMBIGUOUS_33_OR_64"
        assert rep.summary["resolved_phred_offset"] == 33


class TestFastqDeterministicAudit:
    def test_clean_phred33_passes_q30_lock(self) -> None:
        # 25 bp reads: 22 bases at 'I' (Q40) + 3 bases at '5' (Q20); Q30=0.88, min_ord=53 -> PHRED_33.
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "IIIIIIIIIIIIIIIIIIIIII555"
        fq = _make_read("SYN_READ_1", seq, qual) + _make_read("SYN_READ_2", seq, qual, "SYN_READ_2")

        rep = audit_fastq_text(fq)
        assert rep.ok
        assert rep.summary["detected_encoding"] == "PHRED_33"
        assert rep.summary["resolved_phred_offset"] == 33
        assert rep.summary["q30_ratio"] == 0.88
        assert rep.summary["q20_ratio"] == 1.0

    def test_phred64_fails_under_phred33_policy(self) -> None:
        # ASCII 104 ('h') is Q40 in Phred+64; misreading as Phred+33 would inflate to Q71.
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "hhhhhhhhhhhhhhhhhhhhhBBBB"
        fq = _make_read("LEGACY_1", seq, qual)

        rep_fail = audit_fastq_text(fq, policy=FastqQcPolicy(expected_encoding="phred33"))
        assert not rep_fail.ok
        assert "FASTQ_PHRED_ENCODING_MISMATCH" in rep_fail.error_codes

        # Same file passes when explicit phred64 policy is set (21/25 = 0.84 >= 0.80 Q30; 'B'=66=Q2 -> Q20=0.84)
        rep_ok = audit_fastq_text(
            fq, policy=FastqQcPolicy(expected_encoding="phred64", min_q20_ratio=0.80)
        )
        assert rep_ok.ok
        assert rep_ok.summary["detected_encoding"] == "PHRED_64"
        assert rep_ok.summary["resolved_phred_offset"] == 64

    def test_ambiguous_64_to_74_fails_auto_and_warns_explicit(self) -> None:
        # ASCII 73 ('I') is valid in both Phred+33 (Q40) and Phred+64 (Q9).
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "I" * len(seq)
        fq = _make_read("AMBIG_1", seq, qual)

        rep_auto = audit_fastq_text(fq, policy=FastqQcPolicy(expected_encoding="auto"))
        assert not rep_auto.ok
        assert "FASTQ_PHRED_AMBIGUOUS" in rep_auto.error_codes

        rep_explicit = audit_fastq_text(fq, policy=FastqQcPolicy(expected_encoding="phred33"))
        assert rep_explicit.ok
        assert "FASTQ_PHRED_AMBIGUOUS_RESOLVED_BY_POLICY" in rep_explicit.warning_codes
        assert rep_explicit.summary["q30_ratio"] == 1.0

    def test_mixed_phred33_and_phred64_contamination_rejected(self) -> None:
        seq = "ACGTACGTACGTACGTACGTACGTA"
        fq = _make_read("R1", seq, "55555" + "I" * 20) + _make_read("R2", seq, "h" * 25)
        rep = audit_fastq_text(fq)
        assert not rep.ok
        assert "FASTQ_PHRED_MIXED_CONTAMINATION" in rep.error_codes

    def test_q30_threshold_failure(self) -> None:
        # '5' = ASCII 53 = Q20 (below Q30) -> q30_ratio = 0.0
        seq = "ACGTACGTACGTACGTACGTACGTA"
        fq = _make_read("LOWQ_1", seq, "5" * 25)
        rep = audit_fastq_text(fq)
        assert not rep.ok
        assert "FASTQ_Q30_BELOW_THRESHOLD" in rep.error_codes

    def test_clinical_illumina_q30_85_preset(self) -> None:
        # Q30 = 42/50 = 0.84: passes default 0.80, fails clinical_illumina 0.85.
        seq = "ACGTACGTAC" * 5
        qual_84 = "I" * 42 + "5" * 8
        fq_84 = _make_read("CLIN_84", seq, qual_84)
        assert audit_fastq_text(fq_84).ok
        rep_fail = audit_fastq_text(fq_84, policy=FastqQcPolicy.clinical_illumina())
        assert not rep_fail.ok
        assert "FASTQ_Q30_BELOW_THRESHOLD" in rep_fail.error_codes

        # 44 bases at 'I' + 6 bases at '5' -> Q30 = 0.88 >= 0.85 -> PASS
        qual_88 = "I" * 44 + "5" * 6
        rep_ok = audit_fastq_text(_make_read("CLIN_88", seq, qual_88), policy=FastqQcPolicy.clinical_illumina())
        assert rep_ok.ok

    def test_structural_corruption_cases(self) -> None:
        # Length mismatch
        rep_len = audit_fastq_text("@R1\nACGTACGTACGTACGTACGT\n+\nIIIII\n")
        assert not rep_len.ok
        assert "FASTQ_SEQ_QUAL_LENGTH_MISMATCH" in rep_len.error_codes

        # Truncated 3-line record
        rep_trunc = audit_fastq_text("@R1\nACGTACGTACGTACGTACGT\n+\n")
        assert not rep_trunc.ok
        assert "FASTQ_TRUNCATED_RECORD" in rep_trunc.error_codes

        # Plus-line ID mismatch
        rep_plus = audit_fastq_text("@R1\nACGTACGTACGTACGTACGT\n+R999\n" + "I" * 20 + "\n")
        assert not rep_plus.ok
        assert "FASTQ_PLUS_HEADER_MISMATCH" in rep_plus.error_codes

        # Duplicate read IDs
        seq = "ACGTACGTACGTACGTACGT"
        qual = "5" + "I" * 19
        rep_dup = audit_fastq_text(_make_read("DUP", seq, qual) + _make_read("DUP", seq, qual))
        assert not rep_dup.ok
        assert "FASTQ_DUPLICATE_READ_IDS" in rep_dup.error_codes

    def test_trailing_blank_lines_ok_but_stray_midfile_blank_fails(self) -> None:
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "55" + "I" * 23

        # Single & multiple trailing blank lines before EOF MUST pass cleanly
        fq_trailing = _make_read("R1", seq, qual) + "\n\r\n   \n"
        rep_ok = audit_fastq_text(fq_trailing)
        assert rep_ok.ok
        assert rep_ok.summary["reads"] == 1

        # Blank-only input must report FASTQ_EMPTY_FILE, not FASTQ_TRUNCATED_RECORD
        rep_empty = audit_fastq_text("\n   \n\r\n")
        assert not rep_empty.ok
        assert "FASTQ_EMPTY_FILE" in rep_empty.error_codes
        assert "FASTQ_TRUNCATED_RECORD" not in rep_empty.error_codes

        # Stray blank line mid-file between records must fail closed with FASTQ_STRAY_BLANK_LINE
        fq_mid_blank = _make_read("R1", seq, qual) + "\n" + _make_read("R2", seq, qual)
        rep_stray = audit_fastq_text(fq_mid_blank)
        assert not rep_stray.ok
        assert "FASTQ_STRAY_BLANK_LINE" in rep_stray.error_codes
        assert rep_stray.summary["reads"] == 2

    def test_max_tracked_read_ids_memory_cap(self) -> None:
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "55" + "I" * 23
        fq = "".join(_make_read(f"READ_{i}", seq, qual) for i in range(6))

        rep = audit_fastq_text(fq, policy=FastqQcPolicy(max_tracked_read_ids=3))
        assert rep.ok
        assert "FASTQ_READ_ID_TRACKING_CAPPED" in rep.warning_codes
        assert rep.summary["tracked_read_ids"] == 3
        assert rep.summary["read_id_tracking_capped"] is True

    def test_gzip_streaming_audit(self, tmp_path: Path) -> None:
        seq = "ACGTACGTACGTACGTACGTACGTA"
        qual = "55" + "I" * 23  # 23/25 = 0.92 Q30
        gz_path = tmp_path / "synthetic_sample.fastq.gz"
        with gzip.open(gz_path, "wt", encoding="ascii") as fh:
            for i in range(10):
                fh.write(_make_read(f"SYN_GZ_{i}", seq, qual))

        rep = audit_fastq_file(gz_path)
        assert rep.ok
        assert rep.summary["reads"] == 10
        assert rep.summary["total_bases"] == 250
        assert rep.summary["q30_ratio"] == 0.92

    def test_utf8_bom_and_non_ascii_bytes_emit_valid_utf8_json(self, tmp_path: Path) -> None:
        bom_payload = b"\xef\xbb\xbf@r1\nACGT\n+\nIIII\n"
        bom_path = tmp_path / "bom.fastq"
        bom_path.write_bytes(bom_payload)
        rep = audit_fastq_file(bom_path)
        assert not rep.ok
        assert "FASTQ_INVALID_HEADER" in rep.error_codes
        assert rep.to_canonical_json().encode("utf-8")

        bom_gz = tmp_path / "bom.fastq.gz"
        with gzip.open(bom_gz, "wb") as fh:
            fh.write(bom_payload)
        rep_gz = audit_fastq_file(bom_gz)
        assert not rep_gz.ok
        assert "FASTQ_INVALID_HEADER" in rep_gz.error_codes
        assert rep_gz.to_canonical_json().encode("utf-8")

        bad_qual = tmp_path / "non_ascii_qual.fastq"
        bad_qual.write_bytes(b"@r1\n" + b"ACGT" * 5 + b"\n+\n" + b"I" * 19 + b"\xff\n")
        rep_q = audit_fastq_file(bad_qual)
        assert not rep_q.ok
        assert rep_q.error_codes.count("FASTQ_NON_PRINTABLE_QUAL") == 1
        assert rep_q.to_canonical_json().encode("utf-8")

        # Defense-in-depth: lone surrogates passed directly in memory must remain UTF-8 serializable.
        rep_surr = audit_fastq_text("\udcef\udcbb\udcbf@r1\nACGT\n+\nIIII\n")
        assert not rep_surr.ok
        assert "FASTQ_INVALID_HEADER" in rep_surr.error_codes
        assert rep_surr.to_canonical_json().encode("utf-8")

    def test_adapter_contamination_and_gc_shift_gates(self) -> None:
        clean_seq = "ACGTACGTAC" * 5
        adapter_seq = "ACGTACGTAC" * 3 + "AGATCGGAAGAG" + "ACGTACGT"
        qual = "555" + "I" * 47

        # 2 of 4 reads (50%) carry TruSeq adapter prefix -> fails clinical_illumina (max 5%).
        fq_adapter = (
            _make_read("R1", clean_seq, qual)
            + _make_read("R2", clean_seq, qual)
            + _make_read("R3", adapter_seq, qual)
            + _make_read("R4", adapter_seq, qual)
        )
        rep_ad = audit_fastq_text(fq_adapter, policy=FastqQcPolicy.clinical_illumina())
        assert not rep_ad.ok
        assert "FASTQ_ADAPTER_CONTAMINATION" in rep_ad.error_codes
        assert rep_ad.summary["adapter_contaminated_reads"] == 2
        assert rep_ad.summary["adapter_read_ratio"] == 0.5
        assert rep_ad.summary["adapter_hits_by_motif"]["AGATCGGAAGAG"] == 2

        # Extreme GC bias (84% GC) fails clinical_illumina expected_gc_range (0.35, 0.65).
        gc_heavy_seq = "GGGGCCCCGG" * 4 + "GGCCAATTCC"
        fq_gc = _make_read("GC1", gc_heavy_seq, qual) + _make_read("GC2", gc_heavy_seq, qual)
        rep_gc = audit_fastq_text(fq_gc, policy=FastqQcPolicy.clinical_illumina())
        assert not rep_gc.ok
        assert "FASTQ_GC_BIAS_OUT_OF_RANGE" in rep_gc.error_codes
        assert rep_gc.summary["gc_shift_from_expected"] > 0.30
        assert rep_gc.summary["mean_read_gc"] > 0.80
        assert rep_gc.summary["read_gc_std"] == 0.0
