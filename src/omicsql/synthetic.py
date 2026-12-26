"""Synthetic GRCh38 VCF / VCF.GZ generator for tests and throughput benchmarks."""

from __future__ import annotations

import gzip
import random
from pathlib import Path

SYNTHETIC_GRCH38_CONTIGS: tuple[tuple[str, int], ...] = (
    ("chr1", 248956422),
    ("chr7", 159345973),
    ("chr13", 114364328),
    ("chr17", 83257441),
    ("chr22", 50818468),
)

_BASES = ("A", "C", "G", "T")


def build_synthetic_grch38_header(samples: tuple[str, ...] = ("SYN_PROBAND", "SYN_CONTROL")) -> str:
    """Return a VCFv4.3 header using synthetic GRCh38 contig lengths."""
    lines = [
        "##fileformat=VCFv4.3",
        "##source=omicsql-synthetic-benchmark-v0.2",
        "##reference=GRCh38.synthetic",
    ]
    for name, length in SYNTHETIC_GRCH38_CONTIGS:
        lines.append(f"##contig=<ID={name},length={length}>")
    lines.extend(
        [
            '##FILTER=<ID=PASS,Description="All synthetic QC filters passed">',
            '##FILTER=<ID=LowQual,Description="Synthetic quality score below 30, flagged">',
            '##FILTER=<ID=LowDP,Description="Synthetic read depth below 15">',
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Combined synthetic read depth">',
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Synthetic allele frequency, per ALT">',
            '##INFO=<ID=DB,Number=0,Type=Flag,Description="Synthetic dbSNP membership flag">',
            '##INFO=<ID=CSQ,Number=1,Type=String,Description="Synthetic consequence annotation">',
            '##INFO=<ID=END,Number=1,Type=Integer,Description="End position for symbolic variants">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample read depth">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths for ref and alt">',
        ]
    )
    cols = ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]
    if samples:
        cols.append("FORMAT")
        cols.extend(samples)
    lines.append("\t".join(cols))
    return "\n".join(lines) + "\n"


def generate_synthetic_grch38_vcf(
    output_path: str | Path,
    *,
    num_variants: int = 1000,
    seed: int = 20261225,
    samples: tuple[str, ...] = ("SYN_PROBAND", "SYN_CONTROL"),
    compress: bool | None = None,
) -> Path:
    """Generate a reproducible synthetic GRCh38 VCF or VCF.GZ file."""
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    use_gz = out.name.endswith(".gz") if compress is None else compress

    rng = random.Random(seed)
    opener = gzip.open if use_gz else open

    with opener(out, mode="wt", encoding="utf-8") as fh:
        fh.write(build_synthetic_grch38_header(samples=samples))
        for idx in range(num_variants):
            chrom, chrom_len = SYNTHETIC_GRCH38_CONTIGS[idx % len(SYNTHETIC_GRCH38_CONTIGS)]
            pos = 10_000 + (idx * 733) % (chrom_len - 20_000)
            vid = f"rs_syn_{idx + 1}" if idx % 3 != 0 else "."

            kind = idx % 10
            if kind == 7:
                ref = "A"
                alt = "G,T"
                af_str = f"{rng.uniform(0.05, 0.45):.4f},{rng.uniform(0.01, 0.20):.4f}"
                ad_vals = [20, 12, 8]
            elif kind == 8:
                ref = "ATG"
                alt = "A"
                af_str = f"{rng.uniform(0.05, 0.50):.4f}"
                ad_vals = [18, 16]
            elif kind == 9:
                ref = "C"
                alt = "<DEL>"
                af_str = f"{rng.uniform(0.01, 0.15):.4f}"
                ad_vals = [25, 15]
            else:
                ref = _BASES[idx % 4]
                alt = _BASES[(idx + 1) % 4]
                af_str = f"{rng.uniform(0.01, 0.99):.4f}"
                ad_vals = [15, 25]

            qual = round(rng.uniform(15.0, 99.5), 2)
            dp = sum(ad_vals)
            flt = "PASS" if qual >= 30.0 and dp >= 15 else "LowQual"
            csq = ("missense", "synonymous", "intron", "splice_donor")[idx % 4]
            info_parts = [f"DP={dp}", f"AF={af_str}", f"CSQ={csq}"]
            if idx % 2 == 0:
                info_parts.append("DB")
            if kind == 9:
                info_parts.append(f"END={pos + 250}")
            if idx == 0:
                # Undeclared tag exercises info_extra pass-through in typed_struct mode.
                info_parts.append("CUSTOM_TAG=synthetic_ok")

            row = [chrom, str(pos), vid, ref, alt, f"{qual:.2f}", flt, ";".join(info_parts)]
            if samples:
                row.append("GT:DP:GQ:AD")
                for s_i in range(len(samples)):
                    gt = "0/1" if (idx + s_i) % 2 == 0 else "0/0"
                    gq = 99 if flt == "PASS" else 22
                    s_dp = dp if s_i == 0 else max(10, dp - 5)
                    ad_str = ",".join(str(x) for x in ad_vals)
                    row.append(f"{gt}:{s_dp}:{gq}:{ad_str}")
            fh.write("\t".join(row) + "\n")

    return out
