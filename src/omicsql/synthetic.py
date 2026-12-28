"""Synthetic GRCh38 VCF / VCF.GZ generator for tests and throughput benchmarks."""

from __future__ import annotations

import gzip
import hashlib
import json
import random
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Literal

from omicsql.genome_build import GRCH38_CONTIG_LENGTHS
from omicsql.hgvs import reverse_complement
from omicsql.vcf_qc import fisher_strand_phred, symmetric_odds_ratio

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


@dataclass(frozen=True, slots=True)
class SyntheticVariantSpec:
    """Parameterized ground-truth variant specification for zero-PHI synthetic benchmarks."""

    variant_id: str
    gene: str
    chrom: str
    grch38_pos: int
    miniref_pos: int
    ref: str
    alt: str
    origin: Literal["GERMLINE", "SOMATIC", "CHIP", "ARTIFACT"]
    consequence: str
    tumor_vaf: float
    normal_vaf: float
    tumor_depth: int
    normal_depth: int
    expected_truth_category: str
    strand_bias_single_strand: bool = False
    filter_status: str = "PASS"


def default_oncology_panel_truth_specs() -> tuple[SyntheticVariantSpec, ...]:
    """Return a zero-PHI seeded panel with germline, somatic, CHIP, passenger, and artifact truth sites."""
    specs: list[SyntheticVariantSpec] = [
        # Germline HRR truth variants (~50% VAF in both tumor and matched WBC normal)
        SyntheticVariantSpec(
            variant_id="SYN_GERM_BRCA2_01",
            gene="BRCA2",
            chrom="chr13",
            grch38_pos=32339421,
            miniref_pos=4200,
            ref="GAA",
            alt="G",
            origin="GERMLINE",
            consequence="frameshift_variant",
            tumor_vaf=0.52,
            normal_vaf=0.49,
            tumor_depth=220,
            normal_depth=180,
            expected_truth_category="germline_hrr_truth",
        ),
        SyntheticVariantSpec(
            variant_id="SYN_GERM_ATM_01",
            gene="ATM",
            chrom="chr11",
            grch38_pos=108312456,
            miniref_pos=4200,
            ref="C",
            alt="T",
            origin="GERMLINE",
            consequence="stop_gained",
            tumor_vaf=0.48,
            normal_vaf=0.50,
            tumor_depth=210,
            normal_depth=175,
            expected_truth_category="germline_hrr_truth",
        ),
        # Somatic driver truth variants (tumor-only, 0 reads in matched WBC normal)
        SyntheticVariantSpec(
            variant_id="SYN_SOM_SPOP_01",
            gene="SPOP",
            chrom="chr17",
            grch38_pos=49619184,
            miniref_pos=4200,
            ref="T",
            alt="C",
            origin="SOMATIC",
            consequence="missense_variant",
            tumor_vaf=0.36,
            normal_vaf=0.0,
            tumor_depth=260,
            normal_depth=190,
            expected_truth_category="somatic_driver_truth",
        ),
        SyntheticVariantSpec(
            variant_id="SYN_SOM_FOXA1_01",
            gene="FOXA1",
            chrom="chr14",
            grch38_pos=37591940,
            miniref_pos=4200,
            ref="G",
            alt="A",
            origin="SOMATIC",
            consequence="missense_variant",
            tumor_vaf=0.29,
            normal_vaf=0.0,
            tumor_depth=240,
            normal_depth=185,
            expected_truth_category="somatic_driver_truth",
        ),
        # Clonal hematopoiesis (CHIP) interference sites present in matched WBC normal
        SyntheticVariantSpec(
            variant_id="SYN_CHIP_DNMT3A_01",
            gene="DNMT3A",
            chrom="chr2",
            grch38_pos=25234373,
            miniref_pos=4200,
            ref="C",
            alt="T",
            origin="CHIP",
            consequence="missense_variant",
            tumor_vaf=0.045,
            normal_vaf=0.14,
            tumor_depth=250,
            normal_depth=240,
            expected_truth_category="chip_interference_truth",
        ),
        SyntheticVariantSpec(
            variant_id="SYN_CHIP_TET2_01",
            gene="TET2",
            chrom="chr4",
            grch38_pos=105235412,
            miniref_pos=4200,
            ref="G",
            alt="A",
            origin="CHIP",
            consequence="stop_gained",
            tumor_vaf=0.035,
            normal_vaf=0.11,
            tumor_depth=240,
            normal_depth=220,
            expected_truth_category="chip_interference_truth",
        ),
        # Deliberate sequencing artifact traps (single-strand bias and low-depth)
        SyntheticVariantSpec(
            variant_id="SYN_ART_STRANDBIAS_01",
            gene="SPOP",
            chrom="chr17",
            grch38_pos=49621500,
            miniref_pos=6500,
            ref="G",
            alt="T",
            origin="ARTIFACT",
            consequence="missense_variant",
            tumor_vaf=0.15,
            normal_vaf=0.0,
            tumor_depth=180,
            normal_depth=160,
            expected_truth_category="artifact_single_strand_bias",
            strand_bias_single_strand=True,
        ),
        SyntheticVariantSpec(
            variant_id="SYN_ART_LOWDP_01",
            gene="FOXA1",
            chrom="chr14",
            grch38_pos=37593100,
            miniref_pos=6500,
            ref="A",
            alt="G",
            origin="ARTIFACT",
            consequence="missense_variant",
            tumor_vaf=0.25,
            normal_vaf=0.0,
            tumor_depth=12,
            normal_depth=150,
            expected_truth_category="artifact_low_depth",
        ),
    ]

    # 12 somatic passenger SNVs inside the 1.20 Mb capture territory -> total 14 somatic / 1.20 Mb = 11.6667 mut/Mb.
    passenger_anchors = (
        ("chr13", 32345000, 7200, "A", "G"),
        ("chr13", 32351000, 7800, "C", "T"),
        ("chr11", 108320000, 7200, "G", "A"),
        ("chr11", 108328000, 7800, "T", "C"),
        ("chr17", 49625000, 7200, "C", "A"),
        ("chr17", 49631000, 7800, "G", "T"),
        ("chr14", 37593800, 7200, "A", "C"),
        ("chr14", 37594500, 7800, "T", "G"),
        ("chr2", 25242000, 7200, "G", "C"),
        ("chr2", 25251000, 7800, "C", "T"),
        ("chr4", 105245000, 7200, "A", "T"),
        ("chr4", 105252000, 7800, "T", "A"),
    )
    for idx, (chrom, g_pos, m_pos, ref, alt) in enumerate(passenger_anchors, 1):
        specs.append(
            SyntheticVariantSpec(
                variant_id=f"SYN_SOM_PASS_{idx:02d}",
                gene=f"SYN_EXON_{idx:02d}",
                chrom=chrom,
                grch38_pos=g_pos,
                miniref_pos=m_pos,
                ref=ref,
                alt=alt,
                origin="SOMATIC",
                consequence="missense_variant",
                tumor_vaf=round(0.18 + (idx % 5) * 0.04, 3),
                normal_vaf=0.0,
                tumor_depth=200,
                normal_depth=180,
                expected_truth_category="somatic_passenger_tmb",
            )
        )
    return tuple(specs)


def _split_strand_counts(depth: int, vaf: float, *, single_strand: bool) -> tuple[int, int, int, int]:
    alt_total = round(depth * vaf)
    if vaf > 0.0 and alt_total == 0:
        alt_total = 1
    ref_total = max(0, depth - alt_total)
    ref_fwd = ref_total // 2
    ref_rev = ref_total - ref_fwd
    if single_strand:
        alt_fwd = alt_total
        alt_rev = 0
    else:
        alt_fwd = alt_total // 2
        alt_rev = alt_total - alt_fwd
    return ref_fwd, ref_rev, alt_fwd, alt_rev


def _random_dna(rng: random.Random, length: int, gc_prob: float = 0.46) -> list[str]:
    at_prob = (1.0 - gc_prob) / 2.0
    gc_half = gc_prob / 2.0
    weights = (at_prob, gc_half, gc_half, at_prob)
    return rng.choices(_BASES, weights=weights, k=length)


def _write_fasta(path: Path, contigs: dict[str, str]) -> None:
    with path.open("w", encoding="utf-8") as fh:
        for name, seq in contigs.items():
            fh.write(f">{name}\n")
            for i in range(0, len(seq), 80):
                fh.write(seq[i : i + 80] + "\n")


def _emit_paired_reads_for_locus(
    r1_fh: Any,
    r2_fh: Any,
    *,
    contig_seq: str,
    spec: SyntheticVariantSpec,
    depth: int,
    vaf: float,
    single_strand: bool,
    sample_prefix: str,
    rng: random.Random,
    read_len: int = 150,
    insert_size: int = 300,
) -> int:
    rf, rr, af, ar = _split_strand_counts(depth, vaf, single_strand=single_strand)
    idx0 = spec.miniref_pos - 1
    mut_contig = contig_seq[:idx0] + spec.alt + contig_seq[idx0 + len(spec.ref) :]
    # 93% Q40 ('I') + 7% Q28 ('=') -> Phred+33, Q30 = 0.93 >= 0.85, Q20 = 1.00.
    qual_hi = "I" * (read_len - 10) + "=" * 10

    plan = (
        ("REF_F", False, True, rf),
        ("REF_R", False, False, rr),
        ("ALT_F", True, True, af),
        ("ALT_R", True, False, ar),
    )
    emitted = 0
    for tag, is_alt, r1_forward, count in plan:
        src = mut_contig if is_alt else contig_seq
        for i in range(count):
            offset = rng.randint(15, read_len - 25)
            frag_start = max(0, min(idx0 - offset, len(src) - insert_size))
            frag = src[frag_start : frag_start + insert_size]
            if r1_forward:
                seq1 = frag[:read_len]
                seq2 = reverse_complement(frag[-read_len:])
            else:
                seq1 = reverse_complement(frag[-read_len:])
                seq2 = frag[:read_len]
            rid = f"{sample_prefix}_{spec.variant_id}_{tag}_{i + 1:04d}"
            r1_fh.write(f"@{rid}/1\n{seq1}\n+\n{qual_hi}\n")
            r2_fh.write(f"@{rid}/2\n{seq2}\n+\n{qual_hi}\n")
            emitted += 1
    return emitted


def _write_truth_vcf(
    path: Path,
    *,
    specs: tuple[SyntheticVariantSpec, ...],
    use_grch38: bool,
    msi_loci: tuple[tuple[str, int, str, str, str], ...],
) -> None:
    contig_names = sorted({s.chrom for s in specs} | {m[0] for m in msi_loci})
    lines = [
        "##fileformat=VCFv4.3",
        "##source=omicsql-synthetic-truth-v0.3",
        f"##reference={'GRCh38.synthetic' if use_grch38 else 'SYN_MINIREF_10KB'}",
    ]
    for c in contig_names:
        c_len = GRCH38_CONTIG_LENGTHS[c] if use_grch38 else 10_000
        lines.append(f"##contig=<ID={c},length={c_len}>")
    lines.extend(
        [
            '##FILTER=<ID=PASS,Description="All synthetic QC filters passed">',
            '##INFO=<ID=DP,Number=1,Type=Integer,Description="Combined read depth">',
            '##INFO=<ID=AF,Number=A,Type=Float,Description="Tumor allele frequency">',
            '##INFO=<ID=FS,Number=1,Type=Float,Description="Phred-scaled Fisher Strand p-value">',
            '##INFO=<ID=SOR,Number=1,Type=Float,Description="GATK Symmetric Odds Ratio">',
            '##INFO=<ID=CSQ,Number=1,Type=String,Description="Synthetic functional consequence">',
            '##INFO=<ID=GENE,Number=1,Type=String,Description="Synthetic target gene symbol">',
            '##INFO=<ID=ORIGIN,Number=1,Type=String,Description="Synthetic ground truth class">',
            '##INFO=<ID=MS_LOCUS,Number=1,Type=String,Description="Synthetic microsatellite locus ID">',
            '##INFO=<ID=GERMLINE,Number=0,Type=Flag,Description="Ground-truth germline variant">',
            '##INFO=<ID=CHIP,Number=0,Type=Flag,Description="Ground-truth CHIP hematopoietic interference">',
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
            '##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Sample read depth">',
            '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">',
            '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths (ref, alt)">',
            '##FORMAT=<ID=SB,Number=4,Type=Integer,Description="Strand counts (ref_fwd,ref_rev,alt_fwd,alt_rev)">',
            '##FORMAT=<ID=MSL,Number=1,Type=String,Description="Microsatellite length histogram len=count">',
            "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSYN_TUMOR\tSYN_NORMAL_WBC",
        ]
    )

    records: list[tuple[str, int, str]] = []
    for s in specs:
        pos = s.grch38_pos if use_grch38 else s.miniref_pos
        t_rf, t_rr, t_af, t_ar = _split_strand_counts(
            s.tumor_depth, s.tumor_vaf, single_strand=s.strand_bias_single_strand
        )
        n_rf, n_rr, n_af, n_ar = _split_strand_counts(s.normal_depth, s.normal_vaf, single_strand=False)
        t_ref = t_rf + t_rr
        t_alt = t_af + t_ar
        n_ref = n_rf + n_rr
        n_alt = n_af + n_ar
        fs_val = fisher_strand_phred(t_rf, t_rr, t_af, t_ar)
        sor_val = symmetric_odds_ratio(t_rf, t_rr, t_af, t_ar)
        t_vaf_actual = (t_alt / (t_ref + t_alt)) if (t_ref + t_alt) > 0 else 0.0

        info_parts = [
            f"DP={s.tumor_depth + s.normal_depth}",
            f"AF={t_vaf_actual:.4f}",
            f"FS={fs_val:.3f}",
            f"SOR={sor_val:.3f}",
            f"CSQ={s.consequence}",
            f"GENE={s.gene}",
            f"ORIGIN={s.origin}",
        ]
        if s.origin == "GERMLINE":
            info_parts.append("GERMLINE")
        elif s.origin == "CHIP":
            info_parts.append("CHIP")

        t_gt = "0/1" if t_alt > 0 else "0/0"
        n_gt = "0/1" if n_alt > 0 else "0/0"
        t_fmt = f"{t_gt}:{t_ref + t_alt}:99:{t_ref},{t_alt}:{t_rf},{t_rr},{t_af},{t_ar}:."
        n_fmt = f"{n_gt}:{n_ref + n_alt}:99:{n_ref},{n_alt}:{n_rf},{n_rr},{n_af},{n_ar}:."
        row = "\t".join(
            [
                s.chrom,
                str(pos),
                s.variant_id,
                s.ref,
                s.alt,
                "99.00",
                s.filter_status,
                ";".join(info_parts),
                "GT:DP:GQ:AD:SB:MSL",
                t_fmt,
                n_fmt,
            ]
        )
        records.append((s.chrom, pos, row))

    for chrom, pos, locus_id, t_msl, n_msl in msi_loci:
        t_dp = sum(int(tok.split("=")[1]) for tok in t_msl.split(","))
        n_dp = sum(int(tok.split("=")[1]) for tok in n_msl.split(","))
        tq = t_dp // 4
        t_sb = f"{tq},{tq},{tq},{t_dp - 3 * tq}"
        row = "\t".join(
            [
                chrom,
                str(pos),
                locus_id,
                "AAAAAAAAAAAAAAA",
                "AAAAAAAAAAAAAA",
                "99.00",
                "PASS",
                f"DP={t_dp + n_dp};MS_LOCUS={locus_id};ORIGIN=MSI_MARKER",
                "GT:DP:GQ:AD:SB:MSL",
                f"0/1:{t_dp}:99:{t_dp // 2},{t_dp - t_dp // 2}:{t_sb}:{t_msl}",
                f"0/0:{n_dp}:99:{n_dp},0:{n_dp // 2},{n_dp - n_dp // 2},0,0:{n_msl}",
            ]
        )
        records.append((chrom, pos, row))

    records.sort(key=lambda r: (r[0], r[1]))
    with gzip.open(path, "wt", encoding="utf-8") as fh:
        for line in lines:
            fh.write(line + "\n")
        for _, _, row in records:
            fh.write(row + "\n")


def _sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def generate_synthetic_truth_suite(
    output_dir: str | Path,
    *,
    seed: int = 20261228,
    specs: tuple[SyntheticVariantSpec, ...] | None = None,
) -> dict[str, Any]:
    """Generate a reproducible zero-PHI paired FASTQ + VCF + BED + mini-ref benchmark suite."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    active_specs = specs or default_oncology_panel_truth_specs()
    rng = random.Random(seed)

    # Build 10 kb deterministic synthetic mini-reference contigs with exact REF alleles implanted.
    contigs_list = sorted({s.chrom for s in active_specs})
    contig_seqs: dict[str, str] = {}
    for chrom in contigs_list:
        bases = _random_dna(rng, 10_000, gc_prob=0.46)
        for s in active_specs:
            if s.chrom == chrom:
                idx0 = s.miniref_pos - 1
                bases[idx0 : idx0 + len(s.ref)] = list(s.ref)
        contig_seqs[chrom] = "".join(bases)

    miniref_path = out / "synthetic_mini_ref.fa"
    _write_fasta(miniref_path, contig_seqs)

    # Emit paired-end 150 bp FASTQ.GZ for SYN_TUMOR and matched SYN_NORMAL_WBC.
    tumor_r1 = out / "tumor_R1.fastq.gz"
    tumor_r2 = out / "tumor_R2.fastq.gz"
    normal_r1 = out / "normal_wbc_R1.fastq.gz"
    normal_r2 = out / "normal_wbc_R2.fastq.gz"

    tumor_pairs = 0
    normal_pairs = 0
    with (
        gzip.open(tumor_r1, "wt", encoding="ascii") as tr1,
        gzip.open(tumor_r2, "wt", encoding="ascii") as tr2,
        gzip.open(normal_r1, "wt", encoding="ascii") as nr1,
        gzip.open(normal_r2, "wt", encoding="ascii") as nr2,
    ):
        for s in active_specs:
            tumor_pairs += _emit_paired_reads_for_locus(
                tr1,
                tr2,
                contig_seq=contig_seqs[s.chrom],
                spec=s,
                depth=s.tumor_depth,
                vaf=s.tumor_vaf,
                single_strand=s.strand_bias_single_strand,
                sample_prefix="SYN_TUM",
                rng=rng,
            )
            normal_pairs += _emit_paired_reads_for_locus(
                nr1,
                nr2,
                contig_seq=contig_seqs[s.chrom],
                spec=s,
                depth=s.normal_depth,
                vaf=s.normal_vaf,
                single_strand=False,
                sample_prefix="SYN_WBC",
                rng=rng,
            )

    # Negative-control QC trap FASTQ (low Q30 + TruSeq adapter spike + high-GC bias).
    qc_trap_path = out / "qc_trap_fail.fastq.gz"
    with gzip.open(qc_trap_path, "wt", encoding="ascii") as fh:
        for i in range(100):
            body = "".join(_random_dna(rng, 138, gc_prob=0.80))
            if i < 20:
                seq = body[:120] + "AGATCGGAAGAG" + body[120:138]
            else:
                seq = body + "".join(_random_dna(rng, 12, gc_prob=0.80))
            qual = "5" * 90 + "I" * 60  # Q30 = 0.40 < 0.85
            fh.write(f"@SYN_TRAP_{i + 1:04d}\n{seq}\n+\n{qual}\n")

    # Exact 1.20 Mb (1,200,000 bp) GRCh38 exome-capture BED covering all 6 target chromosomes (200 kb each).
    capture_bed_path = out / "capture_panel_grch38.bed"
    capture_regions = (
        ("chr2", 25200000, 25400000, "SYN_CAP_DNMT3A"),
        ("chr4", 105200000, 105400000, "SYN_CAP_TET2"),
        ("chr11", 108200000, 108400000, "SYN_CAP_ATM"),
        ("chr13", 32300000, 32500000, "SYN_CAP_BRCA2"),
        ("chr14", 37500000, 37700000, "SYN_CAP_FOXA1"),
        ("chr17", 49500000, 49700000, "SYN_CAP_SPOP"),
    )
    with capture_bed_path.open("w", encoding="utf-8") as fh:
        for c, start, end, name in capture_regions:
            fh.write(f"{c}\t{start}\t{end}\t{name}\n")

    # Microsatellite BED (6 canonical synthetic loci outside the 6 capture coding blocks so TMB is untouched).
    msi_bed_path = out / "msi_loci_grch38.bed"
    mss_loci = (
        ("chr4", 54727442, "SYN_MS_BAT25", "25=180,24=6,26=4", "25=185,24=5,26=3"),
        ("chr2", 47414420, "SYN_MS_BAT26", "27=190,26=5,28=3", "27=188,26=4,28=2"),
        ("chr14", 23183100, "SYN_MS_NR21", "21=175,20=4,22=3", "21=180,20=5,22=2"),
        ("chr2", 95184120, "SYN_MS_NR24", "24=182,23=5,25=2", "24=185,23=4,25=3"),
        ("chr11", 102322800, "SYN_MS_MONO27", "27=170,26=6,28=4", "27=178,26=5,28=3"),
        ("chr13", 31150900, "SYN_MS_HSP110", "17=195,16=3,18=2", "17=192,16=4,18=2"),
    )
    msih_loci = (
        ("chr4", 54727442, "SYN_MS_BAT25", "25=55,24=45,23=38,22=28,21=18", "25=185,24=5,26=3"),
        ("chr2", 47414420, "SYN_MS_BAT26", "27=50,26=42,25=36,24=30,23=22", "27=188,26=4,28=2"),
        ("chr14", 23183100, "SYN_MS_NR21", "21=48,20=44,19=38,18=26,17=19", "21=180,20=5,22=2"),
        ("chr2", 95184120, "SYN_MS_NR24", "24=52,23=40,22=35,21=29,20=16", "24=185,23=4,25=3"),
        ("chr11", 102322800, "SYN_MS_MONO27", "27=170,26=6,28=4", "27=178,26=5,28=3"),
        ("chr13", 31150900, "SYN_MS_HSP110", "17=195,16=3,18=2", "17=192,16=4,18=2"),
    )
    with msi_bed_path.open("w", encoding="utf-8") as fh:
        for c, pos, lid, _, _ in mss_loci:
            fh.write(f"{c}\t{pos - 1}\t{pos + 20}\t{lid}\n")

    grch38_vcf_path = out / "tumor_normal_grch38.vcf.gz"
    miniref_vcf_path = out / "truth_variants_miniref.vcf.gz"
    msih_vcf_path = out / "msi_high_example.vcf.gz"

    _write_truth_vcf(grch38_vcf_path, specs=active_specs, use_grch38=True, msi_loci=mss_loci)
    _write_truth_vcf(miniref_vcf_path, specs=active_specs, use_grch38=False, msi_loci=())
    _write_truth_vcf(msih_vcf_path, specs=(), use_grch38=True, msi_loci=msih_loci)

    somatic_truth_count = sum(1 for s in active_specs if s.origin == "SOMATIC")
    capture_bp = sum(end - start for _, start, end, _ in capture_regions)
    expected_tmb = round(somatic_truth_count / (capture_bp / 1_000_000.0), 4)

    artifact_files = [
        miniref_path,
        tumor_r1,
        tumor_r2,
        normal_r1,
        normal_r2,
        qc_trap_path,
        capture_bed_path,
        msi_bed_path,
        grch38_vcf_path,
        miniref_vcf_path,
        msih_vcf_path,
    ]
    file_hashes = {p.name: _sha256_file(p) for p in artifact_files}

    truth_manifest: dict[str, Any] = {
        "schema_version": "omicsql-synthetic-truth/1.0",
        "synthetic_flag": True,
        "zero_phi": True,
        "provenance": "parametric_forward_simulation",
        "prng_seed": seed,
        "tumor_read_pairs": tumor_pairs,
        "normal_wbc_read_pairs": normal_pairs,
        "capture_bp": capture_bp,
        "capture_mb": capture_bp / 1_000_000.0,
        "expected_benchmarks": {
            "genome_build": "GRCh38",
            "germline_truth_ids": [s.variant_id for s in active_specs if s.origin == "GERMLINE"],
            "somatic_driver_ids": [
                s.variant_id for s in active_specs if s.expected_truth_category == "somatic_driver_truth"
            ],
            "chip_interference_ids": [s.variant_id for s in active_specs if s.origin == "CHIP"],
            "artifact_trap_ids": [s.variant_id for s in active_specs if s.origin == "ARTIFACT"],
            "expected_qualifying_somatic_mutations": somatic_truth_count,
            "expected_tmb_mut_per_mb": expected_tmb,
            "expected_tmb_classification": "TMB-High" if expected_tmb >= 10.0 else "TMB-Low",
            "expected_mss_status": "MSS",
            "expected_mss_score": 0.0,
            "expected_msih_status": "MSI-H",
            "expected_msih_score": round(4 / 6, 6),
        },
        "variants": [asdict(s) for s in active_specs],
        "files_sha256": file_hashes,
    }
    truth_json_path = out / "truth_table.json"
    truth_json_path.write_text(json.dumps(truth_manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")

    all_for_sums = [*artifact_files, truth_json_path]
    sums_lines = [f"{_sha256_file(p)}  {p.name}\n" for p in sorted(all_for_sums, key=lambda x: x.name)]
    (out / "SHA256SUMS").write_text("".join(sums_lines), encoding="utf-8")

    return truth_manifest
