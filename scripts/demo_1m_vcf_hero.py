#!/usr/bin/env python3
"""Reproducible 1,000,000-row synthetic GRCh38 VCF scan & typed Arrow/DuckDB demo."""

from __future__ import annotations

import os
import tempfile
import time
from pathlib import Path

from omicsql import GRCH38_CONTIG_LENGTHS, verify_position_in_build


def main() -> int:
    import duckdb

    from omicsql.duckdb import register_vcf

    with tempfile.TemporaryDirectory() as td:
        vcf = Path(td) / "synthetic_1m_grch38.vcf"
        chr1_max = GRCH38_CONTIG_LENGTHS["chr1"]
        chunk = "".join(
            f"chr1\t{100_000 + i}\t.\tA\tG\t60\tPASS\tDP=48;AF=0.32\n" for i in range(10_000)
        )
        with vcf.open("w", encoding="utf-8") as fh:
            fh.write(
                "##fileformat=VCFv4.3\n"
                f"##contig=<ID=chr1,length={chr1_max}>\n"
                "##contig=<ID=chr2,length=242193529>\n"
                '##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
                '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            )
            for _ in range(99):
                fh.write(chunk)
            for j in range(9_000):
                fh.write(f"chr2\t{50_000 + j}\t.\tC\tT\t55\tPASS\tDP=36;AF=0.28\n")
            for k in range(1_000):
                fh.write(f"chr1\t{chr1_max + 100 + k}\t.\tN\tG\t11\tLOWQ\tDP=3;AF=0.01\n")

        mb = os.path.getsize(vcf) / (1024 * 1024)
        con = duckdb.connect()
        t0 = time.perf_counter()
        row = con.execute(
            f"""
            SELECT count(*),
                   sum(CASE WHEN CHROM='chr1' AND POS > {chr1_max} THEN 1 ELSE 0 END),
                   sum(CASE WHEN REF NOT IN ('A','C','G','T') THEN 1 ELSE 0 END)
            FROM read_csv('{vcf}', delim='\t', comment='#', header=false, auto_detect=false,
                          columns={{'CHROM':'VARCHAR','POS':'BIGINT','ID':'VARCHAR',
                                    'REF':'VARCHAR','ALT':'VARCHAR','QUAL':'DOUBLE',
                                    'FILTER':'VARCHAR','INFO':'VARCHAR'}})
            """
        ).fetchone()
        ms = (time.perf_counter() - t0) * 1000.0
        assert row is not None
        total, oob, bad_ref = row
        sample_chk = verify_position_in_build("chr1", chr1_max + 101, 1, build="GRCh38")

        panel_vcf = Path(td) / "panel_5k.vcf"
        with panel_vcf.open("w", encoding="utf-8") as pfh:
            pfh.write(
                "##fileformat=VCFv4.3\n"
                f"##contig=<ID=chr1,length={chr1_max}>\n"
                '##INFO=<ID=DP,Number=1,Type=Integer,Description="Read depth">\n'
                '##INFO=<ID=AF,Number=A,Type=Float,Description="Allele frequency">\n'
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
            )
            for i in range(5_000):
                pfh.write(f"chr1\t{200_000 + i * 10}\t.\tG\tA\t80\tPASS\tDP=120;AF=0.18\n")
        con_arrow = duckdb.connect()
        register_vcf(con_arrow, panel_vcf, view_name="panel_variants")
        panel_row = con_arrow.execute("SELECT count(*), avg(info.DP) FROM panel_variants").fetchone()
        assert panel_row is not None
        n_pass, mean_dp = panel_row

        code = sample_chk.findings[0].code if sample_chk.findings else "OK"
        print(f"[omicsql + DuckDB] Scanned {total:,} VCF rows ({mb:.1f} MiB) in {ms:.1f} ms")
        print(f"  -> GRCh38 out-of-bounds coordinates caught : {oob:,} (omicsql code={code})")
        print(f"  -> Non-ACGT reference allele defects caught: {bad_ref:,}")
        print(f"  -> Typed Arrow view 'panel_variants'       : {n_pass:,} variants | mean DP={mean_dp:.1f}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
