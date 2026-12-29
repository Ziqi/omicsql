"""CLI integration tests, zero-dependency import guard, and package license integrity checks."""

from __future__ import annotations

import gzip
import json
import os
import subprocess
import sys
from pathlib import Path

from omicsql.cli import main

ROOT = Path(__file__).resolve().parent.parent


def test_cli_coord_hgvs_and_fastq(tmp_path: Path, capsys) -> None:
    rc_bad = main(
        [
            "coord",
            "--vcf-chrom",
            "chr17",
            "--vcf-pos",
            "100",
            "--vcf-ref",
            "A",
            "--vcf-alt",
            "G",
            "--bed-chrom",
            "chr17",
            "--bed-start",
            "100",
            "--bed-end",
            "101",
        ]
    )
    assert rc_bad == 1
    out_bad = json.loads(capsys.readouterr().out)
    assert out_bad["ok"] is False
    assert "COORD_OFF_BY_ONE_VCF_TO_BED" in out_bad["error_codes"]

    rc_hgvs = main(
        [
            "hgvs",
            "g.5del",
            "--ref-seq",
            "CAAAAT",
            "--vcf-pos",
            "1",
            "--vcf-ref",
            "CA",
            "--vcf-alt",
            "C",
        ]
    )
    assert rc_hgvs == 0
    out_hgvs = json.loads(capsys.readouterr().out)
    assert out_hgvs["ok"] is True

    # Coding c. HGVS VCF equivalence fails closed with canonical JSON.
    rc_hgvs_c = main(
        [
            "hgvs",
            "c.1A>G",
            "--ref-seq",
            "A",
            "--vcf-pos",
            "1",
            "--vcf-ref",
            "A",
            "--vcf-alt",
            "G",
        ]
    )
    assert rc_hgvs_c == 1
    out_hgvs_c = json.loads(capsys.readouterr().out)
    assert out_hgvs_c["ok"] is False
    assert "HGVS_EQUIVALENCE_REQUIRES_INTEGER_COORDS" in out_hgvs_c["error_codes"]

    fq_gz = tmp_path / "cli_test.fastq.gz"
    with gzip.open(fq_gz, "wt", encoding="ascii") as fh:
        fh.write("@SYN_1\n" + "ACGTACGTAC" * 5 + "\n+\n" + "55555" + "I" * 45 + "\n")
    rc_fq = main(["fastq", str(fq_gz), "--clinical-illumina"])
    assert rc_fq == 0
    out_fq = json.loads(capsys.readouterr().out)
    assert out_fq["ok"] is True
    assert out_fq["summary"]["detected_encoding"] == "PHRED_33"

    rc_norm = main(
        [
            "norm",
            "--chrom",
            "chr17",
            "--pos",
            "100",
            "--ref",
            "CATG",
            "--alt",
            "C,CACG",
            "--ref-seq",
            "CATGC",
            "--ref-origin",
            "100",
        ]
    )
    assert rc_norm == 0
    out_norm = json.loads(capsys.readouterr().out)
    assert out_norm["ok"] is True
    assert out_norm["summary"]["decomposed"][1]["pos"] == 102

    vcf37 = tmp_path / "hg19.vcf"
    vcf37.write_text(
        "##fileformat=VCFv4.3\n##contig=<ID=chr1,length=249250621>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
    )
    rc_build = main(["build", str(vcf37), "--expected", "GRCh38"])
    assert rc_build == 1
    out_build = json.loads(capsys.readouterr().out)
    assert "GENOME_BUILD_MISMATCH" in out_build["error_codes"]

    vcf_sb = tmp_path / "strand_bias.vcf"
    vcf_sb.write_text(
        "\n".join(
            [
                "##fileformat=VCFv4.3",
                '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">',
                '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="AD">',
                '##FORMAT=<ID=SB,Number=4,Type=Integer,Description="SB">',
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1",
                "chr17\t100\t.\tG\tT\t99\tPASS\t.\tDP:AD:SB\t150:120,30:60,60,30,0",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    rc_vqc = main(["vcf-qc", str(vcf_sb), "--preset", "somatic"])
    assert rc_vqc == 1
    out_vqc = json.loads(capsys.readouterr().out)
    assert "VCF_SINGLE_STRAND_BIAS" in out_vqc["error_codes"]
    assert "VCF_SOR_EXCEEDED" in out_vqc["error_codes"]


def _subprocess_src_env() -> dict[str, str]:
    src_dir = str(ROOT / "src")
    existing = os.environ.get("PYTHONPATH", "")
    py_path = f"{src_dir}{os.pathsep}{existing}" if existing else src_dir
    return {**os.environ, "PYTHONIOENCODING": "utf-8", "PYTHONPATH": py_path}


def test_cli_fastq_utf8_bom_emits_valid_json(tmp_path: Path) -> None:
    """CLI fastq command must emit valid UTF-8 JSON (not UnicodeEncodeError) on BOM FASTQ."""
    bom_fastq = tmp_path / "bom.fastq"
    bom_fastq.write_bytes(b"\xef\xbb\xbf@r1\nACGT\n+\nIIII\n")
    proc = subprocess.run(
        [sys.executable, "-m", "omicsql.cli", "fastq", str(bom_fastq)],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=_subprocess_src_env(),
    )
    assert proc.returncode == 1
    assert proc.stderr == ""
    payload = json.loads(proc.stdout)
    assert payload["ok"] is False
    assert "FASTQ_INVALID_HEADER" in payload["error_codes"]


def test_core_import_never_loads_optional_duckdb_or_pyarrow() -> None:
    """Importing top-level omicsql and CLI modules must touch zero third-party packages."""
    proc = subprocess.run(
        [
            sys.executable,
            "-c",
            (
                "import sys, omicsql, omicsql.cli, omicsql.vcf_header, omicsql.vcf_qc, omicsql.synthetic; "
                "assert omicsql.__version__ == '0.3.0'; "
                "assert 'duckdb' not in sys.modules, 'duckdb imported eagerly'; "
                "assert 'pyarrow' not in sys.modules, 'pyarrow imported eagerly'"
            ),
        ],
        check=True,
        capture_output=True,
        text=True,
        env=_subprocess_src_env(),
    )
    assert proc.returncode == 0


def test_official_apache_2_license_integrity() -> None:
    """Verify LICENSE contains the exact official Apache-2.0 text (11,357 bytes)."""
    lic = (ROOT / "LICENSE").read_bytes()
    assert len(lic) == 11357
    text = lic.decode("utf-8")
    assert "Apache License" in text
    assert "Version 2.0, January 2004" in text
    assert "APPENDIX: How to apply the Apache License to your work." in text
