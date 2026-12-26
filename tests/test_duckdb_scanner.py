"""Pure-stdlib VCF header/synthetic tests and optional DuckDB/Arrow streaming VCF SQL scanner tests."""

from __future__ import annotations

import importlib.util
import json
import os
import subprocess
import sys
import time
from pathlib import Path

import pytest

from omicsql.synthetic import generate_synthetic_grch38_vcf
from omicsql.vcf_header import (
    decode_vcf_info_string,
    parse_structured_kv,
    parse_vcf_header_lines,
)

HAS_DUCKDB_EXTRA = (
    importlib.util.find_spec("duckdb") is not None and importlib.util.find_spec("pyarrow") is not None
)


class TestPureStdlibVcfHeaderAndEscaping:
    """Runs unconditionally in both bare zero-dependency and full [duckdb] environments."""

    def test_quoted_commas_and_escapes(self) -> None:
        kv = parse_structured_kv(
            'ID=LowQual,Description="Synthetic quality score below 30, flagged \\"strict\\"",Number=1'
        )
        assert kv["ID"] == "LowQual"
        assert kv["Description"] == 'Synthetic quality score below 30, flagged "strict"'
        assert kv["Number"] == "1"

    def test_single_pass_vcf_v43_percent_escape_decoding(self) -> None:
        # Single-pass decoding: %253B must decode to literal "%3B", NOT ";"
        assert decode_vcf_info_string("a%3Bb%3Dc%25d%2Ce%3Af%253B") == "a;b=c%d,e:f%3B"

    def test_parse_generated_synthetic_header_pure_stdlib(self, tmp_path: Path) -> None:
        vcf_path = generate_synthetic_grch38_vcf(tmp_path / "hdr.vcf", num_variants=5)
        lines = [line for line in vcf_path.read_text(encoding="utf-8").splitlines() if line.startswith("#")]
        hdr = parse_vcf_header_lines(lines)
        assert hdr.fileformat == "VCFv4.3"
        assert "DP" in hdr.info_specs and hdr.info_specs["DP"].type == "Integer"
        assert "AF" in hdr.info_specs and hdr.info_specs["AF"].number == "A"
        assert len(hdr.contig_specs) == 5
        assert hdr.samples == ("SYN_PROBAND", "SYN_CONTROL")

    def test_optional_duckdb_missing_dependency_error_message(self, tmp_path: Path) -> None:
        """In a bare environment without duckdb/pyarrow, calling read_vcf raises actionable ImportError."""
        if HAS_DUCKDB_EXTRA:
            return
        from omicsql.duckdb import read_vcf

        vcf_path = generate_synthetic_grch38_vcf(tmp_path / "bare.vcf", num_variants=2)
        with pytest.raises(ImportError, match=r'omicsql\[duckdb\]'):
            read_vcf(vcf_path)


@pytest.mark.skipif(not HAS_DUCKDB_EXTRA, reason='Requires optional extra: pip install "omicsql[duckdb]"')
class TestDuckdbVectorizedVcfScanning:
    def test_read_vcf_header_sql(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import read_vcf_header

        vcf_gz = generate_synthetic_grch38_vcf(tmp_path / "hdr.vcf.gz", num_variants=10)
        con = duckdb.connect()
        rel = read_vcf_header(vcf_gz, con=con)
        con.register("vcf_hdr", rel)

        fileformat = con.sql("SELECT id FROM vcf_hdr WHERE category = 'fileformat'").fetchall()[0]
        assert fileformat == ("VCFv4.3",)

        info_rows = con.sql(
            "SELECT id, number, type FROM vcf_hdr WHERE category = 'INFO' ORDER BY id"
        ).fetchall()
        assert ("AF", "A", "Float") in info_rows
        assert ("DB", "0", "Flag") in info_rows
        assert ("DP", "1", "Integer") in info_rows

        contigs = con.sql("SELECT COUNT(*) FROM vcf_hdr WHERE category = 'contig'").fetchall()[0]
        assert contigs == (5,)

    def test_plain_and_gzip_parity_with_typed_info_and_format(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import register_vcf

        plain_vcf = generate_synthetic_grch38_vcf(tmp_path / "syn.vcf", num_variants=250, seed=42)
        gz_vcf = generate_synthetic_grch38_vcf(tmp_path / "syn.vcf.gz", num_variants=250, seed=42)

        con = duckdb.connect()
        register_vcf(con, plain_vcf, view_name="v_plain", batch_size=64)
        register_vcf(con, gz_vcf, view_name="v_gz", batch_size=64)

        assert con.sql("SELECT COUNT(*) FROM v_plain").fetchall()[0] == (250,)
        assert con.sql("SELECT COUNT(*) FROM v_gz").fetchall()[0] == (250,)

        diff = con.sql(
            """
            SELECT COUNT(*) FROM (
                SELECT chrom, pos, id, ref, alt, qual, filter, info.DP, info.DB FROM v_plain
                EXCEPT
                SELECT chrom, pos, id, ref, alt, qual, filter, info.DP, info.DB FROM v_gz
            )
            """
        ).fetchall()[0]
        assert diff == (0,)

        multi = con.sql(
            """
            SELECT chrom, pos, alt_alleles, list_count(alt_alleles) AS n_alt,
                   info.AF[1] AS af1, info.AF[2] AS af2,
                   samples['SYN_PROBAND'].GT AS gt,
                   samples['SYN_PROBAND'].DP AS dp,
                   samples['SYN_PROBAND'].AD[1] AS ref_ad
            FROM v_gz
            WHERE list_count(alt_alleles) = 2
            LIMIT 5
            """
        ).fetchall()
        assert len(multi) == 5
        for row in multi:
            assert row[2] == ["G", "T"]
            assert row[3] == 2
            assert 0.0 < row[4] < 1.0 and 0.0 < row[5] < 1.0
            assert row[6] in {"0/1", "0/0"}
            assert row[7] > 0 and row[8] > 0

        extra = con.sql(
            "SELECT info_extra['CUSTOM_TAG'] FROM v_gz WHERE info_extra['CUSTOM_TAG'] IS NOT NULL"
        ).fetchall()
        assert extra == [("synthetic_ok",)]

        null_ids = con.sql("SELECT COUNT(*) FROM v_gz WHERE id IS NULL").fetchall()[0]
        assert null_ids[0] > 0

    def test_map_mode_and_site_only_vcf(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import register_vcf

        site_only = generate_synthetic_grch38_vcf(
            tmp_path / "sites.vcf.gz", num_variants=50, samples=()
        )
        con = duckdb.connect()
        register_vcf(con, site_only, view_name="sites", info_mode="map", format_mode="map")

        res = con.sql(
            """
            SELECT COUNT(*), COUNT(samples), MAX(CAST(info['DP'] AS INTEGER))
            FROM sites
            WHERE filter = 'PASS'
            """
        ).fetchall()[0]
        assert res is not None
        assert res[0] > 0
        assert res[1] == 0
        assert res[2] >= 30

    def test_direct_streaming_read_vcf_without_materialization(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import read_vcf

        vcf_gz = generate_synthetic_grch38_vcf(tmp_path / "stream.vcf.gz", num_variants=300)
        con = duckdb.connect()
        rel = read_vcf(vcf_gz, con=con, batch_size=128)
        con.register("stream_rel", rel)
        agg = con.sql(
            """
            SELECT chrom, COUNT(*) AS n, AVG(qual) AS mean_qual, SUM(CASE WHEN info.DB THEN 1 ELSE 0 END) AS dbsnp_n
            FROM stream_rel
            GROUP BY chrom
            ORDER BY chrom
            """
        ).fetchall()
        assert len(agg) == 5
        assert sum(r[1] for r in agg) == 300

    def test_malformed_vcf_fails_closed(self, tmp_path: Path) -> None:
        from omicsql.duckdb import read_vcf

        bad_vcf = tmp_path / "missing_header.vcf"
        bad_vcf.write_text("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nchr1\t10\t.\tA\tG\t50\tPASS\t.\n")
        with pytest.raises(ValueError, match="fileformat"):
            read_vcf(bad_vcf)

    def test_register_vcf_blocks_sql_identifier_injection(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import register_vcf

        vcf_gz = generate_synthetic_grch38_vcf(tmp_path / "sec.vcf.gz", num_variants=5)
        con = duckdb.connect()
        con.execute("CREATE TABLE victim (id INT); INSERT INTO victim VALUES (42);")

        payloads = [
            'vcf"; DROP TABLE victim; --',
            'vcf"; COPY (SELECT 1) TO \'/tmp/pwned.csv\'; --',
            "vcf\x00evil",
            "",
            "123invalid",
            "bad name",
            "valid_with_newline\n",
            "__omicsql_stream_tmp",
        ]
        for payload in payloads:
            with pytest.raises(ValueError):
                register_vcf(con, vcf_gz, view_name=payload)

        assert con.sql("SELECT id FROM victim").fetchall() == [(42,)]

        register_vcf(con, vcf_gz, view_name="valid_variants_01")
        assert con.sql("SELECT COUNT(*) FROM valid_variants_01").fetchall() == [(5,)]

    def test_vcf_v43_info_percent_escape_decoding_in_sql(self, tmp_path: Path) -> None:
        import duckdb

        from omicsql.duckdb import register_vcf

        esc_vcf = tmp_path / "escaped_info.vcf"
        esc_vcf.write_text(
            "\n".join(
                [
                    "##fileformat=VCFv4.3",
                    '##INFO=<ID=NOTE,Number=1,Type=String,Description="Free text note">',
                    '##INFO=<ID=TAGS,Number=.,Type=String,Description="List of string tags">',
                    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO",
                    "chr1\t100\t.\tA\tG\t60\tPASS\tNOTE=k%3Dv%3B50%25%253B;TAGS=foo%2Cbar,baz%3Bqux;UNDECL=x%3Dy%3Bz",
                ]
            )
            + "\n",
            encoding="utf-8",
        )
        con = duckdb.connect()
        register_vcf(con, esc_vcf, view_name="esc_typed", info_mode="typed_struct")
        row = con.sql("SELECT info.NOTE, info.TAGS, info_extra['UNDECL'] FROM esc_typed").fetchall()[0]
        assert row == ("k=v;50%%3B", ["foo,bar", "baz;qux"], "x=y;z")

        register_vcf(con, esc_vcf, view_name="esc_map", info_mode="map")
        mrow = con.sql("SELECT info['NOTE'], info['UNDECL'] FROM esc_map").fetchall()[0]
        assert mrow == ("k=v;50%%3B", "x=y;z")

    def test_10k_synthetic_grch38_vcf_gz_throughput(self, tmp_path: Path) -> None:
        """Benchmark 10,000 synthetic GRCh38 multi-sample variants in VCF.GZ end-to-end SQL."""
        import duckdb

        from omicsql.duckdb import read_vcf

        vcf_gz = generate_synthetic_grch38_vcf(tmp_path / "bench_10k.vcf.gz", num_variants=10_000)
        con = duckdb.connect()

        t0 = time.perf_counter()
        rel = read_vcf(vcf_gz, con=con, batch_size=2048)
        con.register("bench_rel", rel)
        rows = con.sql(
            """
            SELECT chrom,
                   COUNT(*) AS total_vars,
                   SUM(CASE WHEN filter = 'PASS' AND info.DP >= 30 THEN 1 ELSE 0 END) AS hi_conf
            FROM bench_rel
            GROUP BY chrom
            ORDER BY chrom
            """
        ).fetchall()
        elapsed = time.perf_counter() - t0

        assert sum(r[1] for r in rows) == 10_000
        assert sum(r[2] for r in rows) > 0
        assert elapsed < 3.0, f"10k VCF.GZ scan too slow: {elapsed:.3f}s"

    def test_benchmark_worker_handles_quoted_parquet_path(self, tmp_path: Path) -> None:
        """Verify benchmark Parquet export safely handles legal POSIX paths containing single quotes."""
        vcf_gz = generate_synthetic_grch38_vcf(tmp_path / "mini.vcf.gz", num_variants=12)
        pq_path = tmp_path / "test'quote.parquet"
        bench_script = Path(__file__).resolve().parent.parent / "scripts" / "bench_1m_grch38.py"
        src_root = str(Path(__file__).resolve().parent.parent / "src")
        env = dict(os.environ)
        env["PYTHONPATH"] = src_root + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
        env["PYTHONDONTWRITEBYTECODE"] = "1"

        proc = subprocess.run(
            [
                sys.executable,
                str(bench_script),
                "--worker",
                "--vcf",
                str(vcf_gz),
                "--label",
                "quoted_pq",
                "--query",
                "q4_to_parquet",
                "--info-mode",
                "typed_struct",
                "--format-mode",
                "typed_struct",
                "--batch-size",
                "64",
                "--expected-variants",
                "12",
                "--parquet-out",
                str(pq_path),
            ],
            check=True,
            capture_output=True,
            text=True,
            env=env,
        )
        payload = json.loads(proc.stdout.strip())
        assert payload["variants_processed"] == 12
        assert pq_path.is_file()
