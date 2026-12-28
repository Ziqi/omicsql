"""Pure-stdlib tests for omicsql.vcf_qc (FS/SOR strand bias) and synthetic truth suite."""

from __future__ import annotations

import gzip
import math
from pathlib import Path

from omicsql.fastq import FastqQcPolicy, audit_fastq_file
from omicsql.genome_build import fingerprint_genome_build, parse_vcf_contig_lengths
from omicsql.synthetic import generate_synthetic_truth_suite
from omicsql.vcf_qc import (
    StrandCounts,
    VcfQcPolicy,
    audit_vcf_file_qc,
    audit_vcf_variant_qc,
    fisher_exact_two_sided_p,
    fisher_strand_phred,
    symmetric_odds_ratio,
)


class TestFisherStrandAndSorMath:
    def test_balanced_strands_yield_zero_fs_and_ln2_sor(self) -> None:
        p_val = fisher_exact_two_sided_p(50, 50, 25, 25)
        fs = fisher_strand_phred(50, 50, 25, 25)
        sor = symmetric_odds_ratio(50, 50, 25, 25)

        assert math.isclose(p_val, 1.0, rel_tol=1e-9)
        assert fs == 0.0
        assert math.isclose(sor, math.log(2.0), rel_tol=1e-9)

    def test_single_strand_bias_spikes_fs_and_sor(self) -> None:
        fs = fisher_strand_phred(60, 60, 30, 0)
        sor = symmetric_odds_ratio(60, 60, 30, 0)

        assert fs > 70.0
        assert sor > 6.5

    def test_high_depth_balanced_sor_remains_stable(self) -> None:
        sor = symmetric_odds_ratio(500, 550, 250, 275)
        assert math.isclose(sor, math.log(2.0), abs_tol=1e-3)


class TestVcfVariantAndFileQc:
    def test_variant_qc_rejects_single_strand_and_low_depth(self) -> None:
        rep_sb = audit_vcf_variant_qc(
            "chr17",
            49621500,
            "G",
            "T",
            strand_counts=StrandCounts(75, 75, 27, 0),
            policy=VcfQcPolicy.somatic_strict(),
        )
        assert not rep_sb.ok
        assert "VCF_SINGLE_STRAND_BIAS" in rep_sb.error_codes
        assert "VCF_SOR_EXCEEDED" in rep_sb.error_codes
        assert "VCF_FISHER_STRAND_EXCEEDED" in rep_sb.error_codes

        rep_dp = audit_vcf_variant_qc(
            "chr14",
            37593100,
            "A",
            "G",
            strand_counts=StrandCounts(5, 4, 2, 1),
            policy=VcfQcPolicy.somatic_strict(),
        )
        assert not rep_dp.ok
        assert "VCF_LOW_DEPTH" in rep_dp.error_codes
        assert "VCF_LOW_ALT_READS" in rep_dp.error_codes

    def test_file_qc_supports_adf_adr_and_presets(self, tmp_path: Path) -> None:
        vcf = tmp_path / "adf_adr.vcf.gz"
        with gzip.open(vcf, "wt", encoding="utf-8") as fh:
            fh.write(
                "\n".join(
                    [
                        "##fileformat=VCFv4.3",
                        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
                        '##FORMAT=<ID=ADF,Number=R,Type=Integer,Description="Forward AD">',
                        '##FORMAT=<ID=ADR,Number=R,Type=Integer,Description="Reverse AD">',
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tPROBAND",
                        "chr13\t32339421\tBRCA2_OK\tGAA\tG\t99\tPASS\t.\tDP:AD:ADF:ADR\t200:100,100:50,50:50,50",
                        "chr17\t49621500\tART_BAD\tG\tT\t99\tPASS\t.\tDP:AD:ADF:ADR\t180:150,30:75,30:75,0",
                    ]
                )
                + "\n"
            )
        rep = audit_vcf_file_qc(vcf, policy=VcfQcPolicy.germline_standard())
        assert not rep.ok
        assert rep.summary["total_records"] == 2
        assert rep.summary["passed_records"] == 1
        assert rep.summary["failed_records"] == 1
        assert rep.summary["failure_counts_by_code"]["VCF_SINGLE_STRAND_BIAS"] == 1


class TestZeroPhiSyntheticTruthSuitePureStdlib:
    def test_suite_generation_determinism_and_core_qc_gates(self, tmp_path: Path) -> None:
        out_a = tmp_path / "suite_a"
        out_b = tmp_path / "suite_b"
        m_a = generate_synthetic_truth_suite(out_a, seed=20261228)
        m_b = generate_synthetic_truth_suite(out_b, seed=20261228)

        assert m_a["zero_phi"] is True
        assert m_a["synthetic_flag"] is True
        assert m_a["expected_benchmarks"]["germline_truth_ids"] == ["SYN_GERM_BRCA2_01", "SYN_GERM_ATM_01"]
        assert m_a["expected_benchmarks"]["somatic_driver_ids"] == ["SYN_SOM_SPOP_01", "SYN_SOM_FOXA1_01"]
        assert m_a["expected_benchmarks"]["chip_interference_ids"] == ["SYN_CHIP_DNMT3A_01", "SYN_CHIP_TET2_01"]
        assert m_a["expected_benchmarks"]["artifact_trap_ids"] == ["SYN_ART_STRANDBIAS_01", "SYN_ART_LOWDP_01"]
        assert m_a["files_sha256"]["synthetic_mini_ref.fa"] == m_b["files_sha256"]["synthetic_mini_ref.fa"]
        assert m_a["files_sha256"]["capture_panel_grch38.bed"] == m_b["files_sha256"]["capture_panel_grch38.bed"]

        # Clean tumor & WBC FASTQs must pass clinical_illumina() (Q30>=0.85, adapter<=5%, GC in [0.35, 0.65]).
        for fq_name in ("tumor_R1.fastq.gz", "tumor_R2.fastq.gz", "normal_wbc_R1.fastq.gz", "normal_wbc_R2.fastq.gz"):
            fq_rep = audit_fastq_file(out_a / fq_name, policy=FastqQcPolicy.clinical_illumina())
            assert fq_rep.ok, f"{fq_name} failed: {fq_rep.error_codes}"
            assert fq_rep.summary["q30_ratio"] >= 0.85

        # Negative-control trap FASTQ must fail Q30, adapter, and GC bias checks.
        trap_rep = audit_fastq_file(out_a / "qc_trap_fail.fastq.gz", policy=FastqQcPolicy.clinical_illumina())
        assert not trap_rep.ok
        assert "FASTQ_Q30_BELOW_THRESHOLD" in trap_rep.error_codes
        assert "FASTQ_ADAPTER_CONTAMINATION" in trap_rep.error_codes
        assert "FASTQ_GC_BIAS_OUT_OF_RANGE" in trap_rep.error_codes

        # GRCh38 build fingerprinting passes on tumor_normal_grch38.vcf.gz.
        with gzip.open(out_a / "tumor_normal_grch38.vcf.gz", "rt", encoding="utf-8") as fh:
            hdr_lines = [line for line in fh if line.startswith("#")]
        build_rep = fingerprint_genome_build(parse_vcf_contig_lengths(hdr_lines), expected_build="GRCh38")
        assert build_rep.ok

        # VCF QC file audit on SYN_TUMOR catches exactly the 2 injected artifact traps.
        vqc_rep = audit_vcf_file_qc(
            out_a / "tumor_normal_grch38.vcf.gz",
            policy=VcfQcPolicy.somatic_strict(),
            sample="SYN_TUMOR",
        )
        assert not vqc_rep.ok
        assert vqc_rep.summary["failed_records"] == 2
        assert vqc_rep.summary["failure_counts_by_code"]["VCF_SINGLE_STRAND_BIAS"] == 1
        assert vqc_rep.summary["failure_counts_by_code"]["VCF_LOW_DEPTH"] == 1
