"""CLI entrypoint for omicsql."""

from __future__ import annotations

import argparse
import gzip
import sys
from pathlib import Path

from omicsql import __version__
from omicsql.coordinates import verify_vcf_bed_alignment
from omicsql.fastq import FastqQcPolicy, audit_fastq_file
from omicsql.genome_build import fingerprint_genome_build, parse_vcf_contig_lengths
from omicsql.hgvs import verify_hgvs_against_reference, verify_vcf_hgvs_equivalence
from omicsql.vcf_norm import decompose_multiallelic_vcf, normalize_vcf_variant


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="omicsql",
        description="VCF, BED, HGVS, assembly build, and FASTQ validator.",
    )
    parser.add_argument("-V", "--version", action="version", version=f"omicsql {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("version", help="Print omicsql version")

    p_coord = sub.add_parser("coord", help="Verify VCF (1-based) vs BED (0-based half-open) alignment")
    p_coord.add_argument("--vcf-chrom", required=True)
    p_coord.add_argument("--vcf-pos", type=int, required=True)
    p_coord.add_argument("--vcf-ref", required=True)
    p_coord.add_argument("--vcf-alt", default=None)
    p_coord.add_argument("--bed-chrom", required=True)
    p_coord.add_argument("--bed-start", type=int, required=True)
    p_coord.add_argument("--bed-end", type=int, required=True)
    p_coord.add_argument("--ref-seq", default=None)
    p_coord.add_argument("--ref-origin", type=int, default=1)

    p_hgvs = sub.add_parser("hgvs", help="Verify HGVS syntax, reference consistency, and 3'-normalization")
    p_hgvs.add_argument("expr", help="HGVS DNA expression (e.g. g.5del or NC_000017.11:g.100A>G)")
    p_hgvs.add_argument("--ref-seq", required=True)
    p_hgvs.add_argument("--ref-origin", type=int, default=1)
    p_hgvs.add_argument("--strict-3prime", action="store_true")
    p_hgvs.add_argument("--vcf-pos", type=int, default=None)
    p_hgvs.add_argument("--vcf-ref", default=None)
    p_hgvs.add_argument("--vcf-alt", default=None)

    p_norm = sub.add_parser("norm", help="Normalize VCF variant (Tan et al. 2015) and split multi-allelic ALTs")
    p_norm.add_argument("--chrom", default="chr1")
    p_norm.add_argument("--pos", type=int, required=True)
    p_norm.add_argument("--ref", required=True)
    p_norm.add_argument("--alt", required=True, help="Single ALT or comma-separated multi-allelic ALTs")
    p_norm.add_argument("--ref-seq", required=True)
    p_norm.add_argument("--ref-origin", type=int, default=1)

    p_build = sub.add_parser("build", help="Fingerprint GRCh37/hg19 vs GRCh38 from VCF/VCF.GZ ##contig headers")
    p_build.add_argument("vcf_path", help="Path to .vcf or .vcf.gz file")
    p_build.add_argument("--expected", choices=["auto", "GRCh37", "GRCh38"], default="auto")

    p_fq = sub.add_parser("fastq", help="Audit FASTQ/FASTQ.GZ Phred encoding and Q30 thresholds")
    p_fq.add_argument("path", help="Path to .fastq or .fastq.gz file")
    p_fq.add_argument("--expected-encoding", choices=["auto", "phred33", "phred64"], default="phred33")
    p_fq.add_argument("--min-q30", type=float, default=0.80)
    p_fq.add_argument("--min-q20", type=float, default=0.90)
    p_fq.add_argument("--min-length", type=int, default=20)
    p_fq.add_argument("--clinical-illumina", action="store_true", help="Apply strict clinical preset (Q30>=0.85)")

    return parser


def _read_vcf_header_lines(path: Path) -> list[str]:
    with path.open("rb") as raw:
        is_gz = raw.read(2) == b"\x1f\x8b"
    opener = gzip.open if is_gz else open
    lines: list[str] = []
    with opener(path, mode="rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#"):
                lines.append(line)
                if line.startswith("#CHROM"):
                    break
            else:
                break
    return lines


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command == "version":
        print(f"omicsql {__version__}")
        return 0
    if args.command == "coord":
        report = verify_vcf_bed_alignment(
            args.vcf_chrom,
            args.vcf_pos,
            args.vcf_ref,
            args.vcf_alt,
            bed_chrom=args.bed_chrom,
            bed_start=args.bed_start,
            bed_end=args.bed_end,
            ref_seq=args.ref_seq,
            ref_origin_1based=args.ref_origin,
        )
    elif args.command == "hgvs":
        if args.vcf_pos is not None and args.vcf_ref is not None and args.vcf_alt is not None:
            report = verify_vcf_hgvs_equivalence(
                args.vcf_pos,
                args.vcf_ref,
                args.vcf_alt,
                args.expr,
                args.ref_seq,
                origin_1based=args.ref_origin,
            )
        else:
            report = verify_hgvs_against_reference(
                args.expr,
                args.ref_seq,
                origin_1based=args.ref_origin,
                enforce_canonical_3prime=args.strict_3prime,
            )
    elif args.command == "norm":
        alts = [a.strip() for a in args.alt.split(",")]
        if len(alts) > 1:
            _, report = decompose_multiallelic_vcf(
                args.chrom, args.pos, args.ref, alts, args.ref_seq, origin_1based=args.ref_origin
            )
        else:
            _, report = normalize_vcf_variant(
                args.chrom, args.pos, args.ref, alts[0], args.ref_seq, origin_1based=args.ref_origin
            )
    elif args.command == "build":
        contigs = parse_vcf_contig_lengths(_read_vcf_header_lines(Path(args.vcf_path)))
        report = fingerprint_genome_build(contigs, expected_build=args.expected)
    else:
        if args.clinical_illumina:
            policy = FastqQcPolicy.clinical_illumina()
        else:
            policy = FastqQcPolicy(
                expected_encoding=args.expected_encoding,
                min_q30_ratio=args.min_q30,
                min_q20_ratio=args.min_q20,
                min_read_length=args.min_length,
            )
        report = audit_fastq_file(args.path, policy=policy)

    print(report.to_canonical_json())
    return 0 if report.ok else 1


if __name__ == "__main__":
    sys.exit(main())
