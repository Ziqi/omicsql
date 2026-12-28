"""Tests for optional [duckdb] TMB (mut/Mb) and microsatellite Shannon-entropy MSI calculators."""

from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path

import pytest

from omicsql.cli import main as cli_main
from omicsql.synthetic import generate_synthetic_truth_suite

HAS_DUCKDB_EXTRA = (
    importlib.util.find_spec("duckdb") is not None and importlib.util.find_spec("pyarrow") is not None
)


def test_tmb_and_msi_bare_env_import_error(tmp_path: Path) -> None:
    if HAS_DUCKDB_EXTRA:
        return
    from omicsql.duckdb import compute_msi, compute_tmb

    with pytest.raises(ImportError, match=r'omicsql\[duckdb\]'):
        compute_tmb(tmp_path / "dummy.vcf", [("chr1", 0, 1000)])
    with pytest.raises(ImportError, match=r'omicsql\[duckdb\]'):
        compute_msi([{"locus_id": "L1", "allele_length": 25, "read_count": 50}])


@pytest.mark.skipif(not HAS_DUCKDB_EXTRA, reason='Requires optional extra: pip install "omicsql[duckdb]"')
class TestDuckdbTmbAndMsiCalculators:
    def test_tmb_on_synthetic_truth_suite_subtracts_germline_chip_and_artifacts(self, tmp_path: Path) -> None:
        from omicsql import compute_tmb

        manifest = generate_synthetic_truth_suite(tmp_path / "truth", seed=20261228)
        rep = compute_tmb(
            tmp_path / "truth" / "tumor_normal_grch38.vcf.gz",
            tmp_path / "truth" / "capture_panel_grch38.bed",
            sample="SYN_TUMOR",
            normal_sample="SYN_NORMAL_WBC",
            min_depth=100,
            min_vaf=0.02,
            max_sor=2.5,
        )
        assert rep.ok
        assert rep.summary["capture_bp"] == 1_200_000
        assert rep.summary["in_capture_variants"] == 20
        assert rep.summary["failed_qc_variants"] == 2
        assert rep.summary["excluded_germline_or_chip_variants"] == 4
        assert rep.summary["qualifying_mutations"] == 14
        assert rep.summary["tmb_mut_per_mb"] == manifest["expected_benchmarks"]["expected_tmb_mut_per_mb"]
        assert rep.summary["classification"] == "TMB-High"

    def test_tmb_pure_tumor_normal_subtraction_without_info_flags_and_overlapping_bed(self, tmp_path: Path) -> None:
        from omicsql.duckdb import compute_tmb

        vcf_path = tmp_path / "unlabeled.vcf.gz"
        with gzip.open(vcf_path, "wt", encoding="utf-8") as fh:
            fh.write(
                "\n".join(
                    [
                        "##fileformat=VCFv4.3",
                        '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
                        '##FORMAT=<ID=SB,Number=4,Type=Integer,Description="SB">',
                        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tTUMOR\tWBC",
                        # Somatic variant (Ensembl '1' must normalize to 'chr1' and match BED)
                        "1\t1000\tSOM1\tA\tG\t99\tPASS\t.\tDP:AD:SB\t200:140,60:70,70,30,30\t200:200,0:100,100,0,0",
                        # Germline variant (unflagged in INFO, caught purely by WBC normal AD)
                        "chr1\t2000\tGERM1\tC\tT\t99\tPASS\t.\tDP:AD:SB\t200:100,100:50,50,50,50\t200:102,98:51,51,49,49",
                        # CHIP variant (unflagged in INFO, 4% tumor vs 12% WBC -> caught purely by WBC normal AD)
                        "chr1\t3000\tCHIP1\tG\tA\t99\tPASS\t.\tDP:AD:SB\t200:192,8:96,96,4,4\t200:176,24:88,88,12,12",
                        # Single-strand artifact (caught purely by in-SQL SOR & strand check)
                        "chr1\t4000\tSB1\tT\tC\t99\tPASS\t.\tDP:AD:SB\t200:170,30:85,85,30,0\t200:200,0:100,100,0,0",
                    ]
                )
                + "\n"
            )

        # Overlapping BED intervals: [0, 300000) and [100000, 500000) merge to exact 500,000 bp (0.50 Mb).
        rep = compute_tmb(
            vcf_path,
            [("chr1", 0, 300_000), ("1", 100_000, 500_000)],
            sample="TUMOR",
            normal_sample="WBC",
            min_depth=100,
            min_vaf=0.03,
            max_sor=3.0,
            exclude_info_flags=(),
        )
        assert rep.ok
        assert rep.summary["capture_bp"] == 500_000
        assert rep.summary["failed_qc_variants"] == 1
        assert rep.summary["excluded_germline_or_chip_variants"] == 2
        assert rep.summary["qualifying_mutations"] == 1
        assert rep.summary["tmb_mut_per_mb"] == 2.0
        assert rep.summary["classification"] == "TMB-Low"

    def test_msi_distinguishes_mss_vs_msih_on_synthetic_truth_vcfs(self, tmp_path: Path) -> None:
        from omicsql import compute_msi

        generate_synthetic_truth_suite(tmp_path / "truth", seed=20261228)
        msi_bed = tmp_path / "truth" / "msi_loci_grch38.bed"

        rep_mss = compute_msi(
            tmp_path / "truth" / "tumor_normal_grch38.vcf.gz",
            loci_bed=msi_bed,
            sample="SYN_TUMOR",
            normal_sample="SYN_NORMAL_WBC",
        )
        assert rep_mss.ok
        assert rep_mss.summary["evaluable_loci"] == 6
        assert rep_mss.summary["unstable_loci"] == 0
        assert rep_mss.summary["status"] == "MSS"
        assert rep_mss.summary["msi_score"] == 0.0

        rep_msih = compute_msi(
            tmp_path / "truth" / "msi_high_example.vcf.gz",
            loci_bed=msi_bed,
            sample="SYN_TUMOR",
            normal_sample="SYN_NORMAL_WBC",
        )
        assert rep_msih.ok
        assert rep_msih.summary["evaluable_loci"] == 6
        assert rep_msih.summary["unstable_loci"] == 4
        assert rep_msih.summary["status"] == "MSI-H"
        assert rep_msih.summary["mean_jsd_bits"] > 0.30

    def test_msi_paired_jsd_prevents_germline_polymorphic_false_positive_and_indeterminate(self) -> None:
        from omicsql.duckdb import compute_msi_from_length_table

        # 5 loci with wide repeat length distribution IDENTICAL in tumor and matched normal -> JSD == 0 -> MSS!
        rows = []
        for idx in range(5):
            for length, cnt in ((25, 40), (24, 40), (23, 40), (22, 40)):
                rows.append(
                    {
                        "locus_id": f"POLY_{idx}",
                        "allele_length": length,
                        "read_count": cnt,
                        "normal_read_count": cnt,
                    }
                )
        rep = compute_msi_from_length_table(rows, min_loci=5)
        assert rep.ok
        assert rep.summary["status"] == "MSS"
        assert rep.summary["mean_entropy_bits"] == 2.0
        assert rep.summary["mean_jsd_bits"] == 0.0

        # Too few evaluable loci fails closed as INDETERMINATE.
        rep_low = compute_msi_from_length_table(rows[:8], min_loci=5)
        assert not rep_low.ok
        assert rep_low.summary["status"] == "INDETERMINATE"
        assert "MSI_INSUFFICIENT_EVALUABLE_LOCI" in rep_low.error_codes

    def test_cli_tmb_and_msi_subcommands(self, tmp_path: Path, capsys) -> None:
        generate_synthetic_truth_suite(tmp_path / "truth", seed=20261228)

        rc_tmb = cli_main(
            [
                "tmb",
                str(tmp_path / "truth" / "tumor_normal_grch38.vcf.gz"),
                "--bed",
                str(tmp_path / "truth" / "capture_panel_grch38.bed"),
                "--sample",
                "SYN_TUMOR",
                "--normal-sample",
                "SYN_NORMAL_WBC",
            ]
        )
        assert rc_tmb == 0
        out_tmb = json.loads(capsys.readouterr().out)
        assert out_tmb["summary"]["qualifying_mutations"] == 14
        assert out_tmb["summary"]["classification"] == "TMB-High"

        rc_msi = cli_main(
            [
                "msi",
                str(tmp_path / "truth" / "msi_high_example.vcf.gz"),
                "--bed",
                str(tmp_path / "truth" / "msi_loci_grch38.bed"),
                "--sample",
                "SYN_TUMOR",
                "--normal-sample",
                "SYN_NORMAL_WBC",
            ]
        )
        assert rc_msi == 0
        out_msi = json.loads(capsys.readouterr().out)
        assert out_msi["summary"]["status"] == "MSI-H"
