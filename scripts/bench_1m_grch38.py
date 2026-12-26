"""Reproducible 1,000,000-variant synthetic GRCh38 VCF.GZ streaming benchmark for omicsql.

Generates synthetic multi-sample GRCh38 VCF.GZ data (no real patient data) and executes
each DuckDB streaming query inside an isolated child process to measure OS Peak RSS
and Python heap high-water marks alongside end-to-end throughput.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import os
import platform
import resource
import subprocess
import sys
import tempfile
import time
import tracemalloc
from pathlib import Path
from typing import Any

import duckdb
import pyarrow as pa

from omicsql.duckdb import read_vcf
from omicsql.synthetic import generate_synthetic_grch38_vcf


def _peak_rss_mib() -> float:
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # macOS reports ru_maxrss in bytes; Linux reports KiB
    if sys.platform == "darwin":
        return rss / (1024 * 1024)
    return rss / 1024.0


def _run_worker(args: argparse.Namespace) -> dict[str, Any]:
    vcf_path = Path(args.vcf)
    con = duckdb.connect()
    if args.trace_heap:
        tracemalloc.start()
    t0 = time.perf_counter()

    rel = read_vcf(
        vcf_path,
        con=con,
        batch_size=args.batch_size,
        info_mode=args.info_mode,
        format_mode=args.format_mode,
    )
    con.register("vcf_1m", rel)

    if args.query == "q1_chrom_agg":
        rows = con.sql(
            """
            SELECT chrom,
                   COUNT(*) AS n,
                   SUM(CASE WHEN filter = 'PASS' AND info.DP >= 30 THEN 1 ELSE 0 END) AS hi_conf,
                   ROUND(AVG(samples['SYN_PROBAND'].GQ), 2) AS avg_gq
            FROM vcf_1m
            GROUP BY chrom
            ORDER BY chrom
            """
        ).fetchall()
        total_rows = sum(r[1] for r in rows)
        extra: dict[str, Any] = {"groups": len(rows), "sample_row": list(rows[0])}
    elif args.query == "q2_multiallelic_gt":
        rows = con.sql(
            """
            SELECT samples['SYN_PROBAND'].GT AS gt,
                   COUNT(*) AS n,
                   ROUND(AVG(info.AF[1]), 4) AS mean_af1
            FROM vcf_1m
            WHERE list_count(alt_alleles) = 2 AND info.AF[1] >= 0.20
            GROUP BY gt
            ORDER BY gt
            """
        ).fetchall()
        total_rows = args.expected_variants
        extra = {"matched_rows": sum(r[1] for r in rows), "breakdown": [list(r) for r in rows]}
    elif args.query == "q3_map_mode":
        row = con.sql(
            """
            SELECT COUNT(*) AS n,
                   SUM(CASE WHEN filter = 'PASS' AND CAST(info['DP'] AS INTEGER) >= 30 THEN 1 ELSE 0 END) AS hi_conf
            FROM vcf_1m
            """
        ).fetchall()[0]
        total_rows = int(row[0])
        extra = {"hi_conf": int(row[1])}
    elif args.query == "q4_to_parquet":
        out_pq = Path(args.parquet_out)
        out_pq_sql = str(out_pq).replace("'", "''")
        con.sql(f"COPY (SELECT * FROM vcf_1m) TO '{out_pq_sql}' (FORMAT PARQUET, COMPRESSION ZSTD)")
        pq_mib = out_pq.stat().st_size / (1024 * 1024)
        total_rows = int(
            con.execute("SELECT COUNT(*) FROM read_parquet(?)", [str(out_pq)]).fetchall()[0][0]
        )
        extra = {"parquet_mib": round(pq_mib, 2)}
    else:
        raise ValueError(f"Unknown query profile: {args.query}")

    elapsed = time.perf_counter() - t0
    if args.trace_heap:
        _cur_heap, peak_heap_bytes = tracemalloc.get_traced_memory()
        tracemalloc.stop()
        peak_heap_mib: float | None = round(peak_heap_bytes / (1024 * 1024), 2)
    else:
        peak_heap_mib = None

    return {
        "profile": args.label,
        "query": args.query,
        "info_mode": args.info_mode,
        "format_mode": args.format_mode,
        "batch_size": args.batch_size,
        "variants_processed": total_rows,
        "elapsed_sec": round(elapsed, 3),
        "throughput_vars_per_sec": round(total_rows / elapsed, 1),
        "os_peak_rss_mib": round(_peak_rss_mib(), 2),
        "python_peak_heap_mib": peak_heap_mib,
        "details": extra,
    }


def _file_sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        while chunk := fh.read(1 << 20):
            h.update(chunk)
    return h.hexdigest()


def _uncompressed_size_bytes(gz_path: Path) -> int:
    total = 0
    with gzip.open(gz_path, "rb") as fh:
        while chunk := fh.read(1 << 20):
            total += len(chunk)
    return total


def run_suite(num_variants: int = 1_000_000, *, trace_heap: bool = True) -> dict[str, Any]:
    with tempfile.TemporaryDirectory(prefix="omicsql_bench_") as td:
        tmp = Path(td)
        vcf_gz = tmp / f"synthetic_grch38_{num_variants}.vcf.gz"
        t_gen0 = time.perf_counter()
        generate_synthetic_grch38_vcf(vcf_gz, num_variants=num_variants, seed=20261225)
        gen_sec = time.perf_counter() - t_gen0

        gz_bytes = vcf_gz.stat().st_size
        raw_bytes = _uncompressed_size_bytes(vcf_gz)
        sha256 = _file_sha256(vcf_gz)

        profiles = [
            ("P1_typed_struct_bs2048", "q1_chrom_agg", "typed_struct", "typed_struct", 2048),
            ("P2_typed_struct_bs8192", "q1_chrom_agg", "typed_struct", "typed_struct", 8192),
            ("P3_multiallelic_gt_bs8192", "q2_multiallelic_gt", "typed_struct", "typed_struct", 8192),
            ("P4_map_mode_bs8192", "q3_map_mode", "map", "map", 8192),
            ("P5_stream_to_parquet_zstd", "q4_to_parquet", "typed_struct", "typed_struct", 8192),
        ]

        results: list[dict[str, Any]] = []
        env = dict(os.environ)
        src_root = str(Path(__file__).resolve().parent.parent / "src")
        env["PYTHONPATH"] = src_root + (":" + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")

        for label, query, info_mode, format_mode, bs in profiles:
            pq_out = tmp / f"{label}.parquet"
            cmd = [
                sys.executable,
                str(Path(__file__).resolve()),
                "--worker",
                "--vcf",
                str(vcf_gz),
                "--label",
                label,
                "--query",
                query,
                "--info-mode",
                info_mode,
                "--format-mode",
                format_mode,
                "--batch-size",
                str(bs),
                "--expected-variants",
                str(num_variants),
                "--parquet-out",
                str(pq_out),
            ]
            if trace_heap:
                cmd.append("--trace-heap")
            proc = subprocess.run(cmd, check=True, capture_output=True, text=True, env=env)
            results.append(json.loads(proc.stdout.strip()))

        return {
            "environment": {
                "platform": platform.platform(),
                "machine": platform.machine(),
                "cpu_count": os.cpu_count(),
                "python": platform.python_version(),
                "duckdb": duckdb.__version__,
                "pyarrow": pa.__version__,
            },
            "dataset": {
                "synthetic_variants": num_variants,
                "samples": ["SYN_PROBAND", "SYN_CONTROL"],
                "seed": 20261225,
                "generation_sec": round(gen_sec, 3),
                "compressed_mib": round(gz_bytes / (1024 * 1024), 2),
                "uncompressed_mib": round(raw_bytes / (1024 * 1024), 2),
                "compression_ratio": round(raw_bytes / gz_bytes, 2),
                "sha256": sha256,
            },
            "profiles": results,
        }


def main() -> None:
    parser = argparse.ArgumentParser(description="1M synthetic GRCh38 VCF.GZ benchmark for omicsql")
    parser.add_argument("--variants", type=int, default=1_000_000)
    parser.add_argument("--worker", action="store_true")
    parser.add_argument("--vcf", default="")
    parser.add_argument("--label", default="")
    parser.add_argument("--query", default="q1_chrom_agg")
    parser.add_argument("--info-mode", default="typed_struct")
    parser.add_argument("--format-mode", default="typed_struct")
    parser.add_argument("--batch-size", type=int, default=2048)
    parser.add_argument("--expected-variants", type=int, default=1_000_000)
    parser.add_argument("--parquet-out", default="")
    parser.add_argument(
        "--trace-heap",
        action="store_true",
        help="Enable tracemalloc heap tracking (adds CPU overhead)",
    )
    parser.add_argument(
        "--no-trace-heap",
        action="store_true",
        help="Disable tracemalloc in suite mode for native throughput",
    )
    args = parser.parse_args()

    if args.worker:
        print(json.dumps(_run_worker(args)))
    else:
        print(json.dumps(run_suite(num_variants=args.variants, trace_heap=not args.no_trace_heap), indent=2))


if __name__ == "__main__":
    main()
