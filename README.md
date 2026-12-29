<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" />
    <img alt="omicsql" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" width="360" />
  </picture>
</p>

<p align="center">
  Zero-dependency VCF, BED, HGVS, assembly build, and FASTQ validator for Python, with an optional DuckDB/PyArrow SQL reader and TMB/MSI analytics engine for VCF and VCF.GZ files.
</p>

<p align="center">
  <a href="https://github.com/Ziqi/omicsql/blob/main/LICENSE"><img alt="License: Apache-2.0" src="https://img.shields.io/badge/license-Apache--2.0-0F172A?style=flat-square" /></a>
  <a href="https://pypi.org/project/omicsql/"><img alt="PyPI" src="https://img.shields.io/badge/pypi-omicsql-0F172A?style=flat-square" /></a>
  <img alt="Dependencies: 0 stdlib core" src="https://img.shields.io/badge/dependencies-0%20stdlib%20core-0F766E?style=flat-square" />
</p>

<p align="center">
  English · <a href="https://github.com/Ziqi/omicsql/blob/main/README.zh-CN.md">简体中文</a> · <a href="https://github.com/Ziqi/omicsql/blob/main/SECURITY.md">Security</a>
</p>

<p align="center">
  <img alt="omicsql 0.3.0 1M GRCh38 VCF + DuckDB benchmark" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-1m-vcf-hero.svg" width="820" />
</p>

## Install

```bash
pip install omicsql
pip install "omicsql[duckdb]"
```

## What's New in v0.3.0

- **NGS FASTQ Adapter & GC-Bias Checks (`omicsql.fastq`)**: Streaming 12-mer Illumina TruSeq, Nextera, and small-RNA adapter contamination detection (`max_adapter_read_ratio`, `FASTQ_ADAPTER_CONTAMINATION`) plus single-pass Welford per-read GC distribution and `expected_gc_range` shift guards (`FASTQ_GC_BIAS_OUT_OF_RANGE`), preconfigured in `FastqQcPolicy.clinical_illumina()`.
- **VCF Fisher Strand (FS) & GATK SOR Strand-Bias Filter (`omicsql.vcf_qc`)**: Exact two-sided hypergeometric Fisher Strand Phred score (`fisher_strand_phred`), Laplace-smoothed Symmetric Odds Ratio (`symmetric_odds_ratio`), bidirectional ALT read support (`VCF_SINGLE_STRAND_BIAS`), and preset depth/VAF policies (`germline_standard`, `somatic_strict`, `ctdna_duplex`) via Python API and `omicsql vcf-qc`.
- **DuckDB Tumor Mutational Burden & Microsatellite Instability (`omicsql.duckdb`)**: `compute_tmb` / `omicsql tmb` merges overlapping capture BED intervals, subtracts germline/CHIP variants using matched normal WBC allelic depths or INFO flags, enforces in-SQL FS/SOR strand-bias filters, and reports `mut/Mb`; `compute_msi` / `omicsql msi` computes microsatellite repeat-length Shannon entropy (bits) and paired tumor-normal Jensen-Shannon divergence (`JSD`) in DuckDB.
- **Zero-PHI Synthetic GRCh38 Truth Suite (`omicsql.synthetic`)**: `generate_synthetic_truth_suite()` produces deterministic paired-end 150 bp `FASTQ.GZ` files, tumor-normal GRCh38 `VCF.GZ` benchmarks (germline HRR, somatic drivers/passengers, CHIP interference, strand-bias/low-depth traps, MSS and MSI-H panels), `1.20 Mb` capture BEDs, and SHA-256 `truth_table.json` manifests.

## Usage

Core Python API (standard library only, no `duckdb` or `pyarrow` required):

```python
from omicsql import (
    FastqQcPolicy,
    StrandCounts,
    VcfQcPolicy,
    audit_fastq_text,
    audit_vcf_variant_qc,
    fingerprint_genome_build,
    normalize_vcf_variant,
    verify_vcf_bed_alignment,
    verify_vcf_hgvs_equivalence,
)

assert not verify_vcf_bed_alignment("chr17", 100, "A", "G", bed_chrom="chr17", bed_start=100, bed_end=101).ok
norm, rep = normalize_vcf_variant("chr1", 8, "CAC", "C", "GGGCACACACAGT")
assert rep.ok and (norm.pos, norm.ref, norm.alt) == (3, "GCA", "G")
assert verify_vcf_hgvs_equivalence(1, "CA", "C", "g.5del", "CAAAAT").ok
assert not fingerprint_genome_build({"chr1": 249250621}, expected_build="GRCh38").ok

fq_trap = "@r1\n" + ("GCGC" * 10) + "AGATCGGAAGAG\n+\n" + ("I" * 52) + "\n"
fq_rep = audit_fastq_text(fq_trap, policy=FastqQcPolicy.clinical_illumina())
assert "FASTQ_ADAPTER_CONTAMINATION" in fq_rep.error_codes and "FASTQ_GC_BIAS_OUT_OF_RANGE" in fq_rep.error_codes

sb_rep = audit_vcf_variant_qc(
    "chr17", 49621500, "G", "T", strand_counts=StrandCounts(60, 60, 30, 0), policy=VcfQcPolicy.somatic_strict()
)
assert "VCF_SINGLE_STRAND_BIAS" in sb_rep.error_codes and "VCF_SOR_EXCEEDED" in sb_rep.error_codes
print(f"{norm.chrom}:{norm.pos} {norm.ref}>{norm.alt}")  # chr1:3 GCA>G
```

CLI (prints canonical JSON, exits `0` on pass and `1` on failure; also supports `omicsql fastq`, `omicsql vcf-qc`, `omicsql tmb`, and `omicsql msi`):

```bash
omicsql version
omicsql coord --vcf-chrom chr17 --vcf-pos 100 --vcf-ref A --vcf-alt G --bed-chrom chr17 --bed-start 99 --bed-end 100
omicsql hgvs g.5del --ref-seq CAAAAT --vcf-pos 1 --vcf-ref CA --vcf-alt C
omicsql norm --chrom chr1 --pos 8 --ref CAC --alt C --ref-seq GGGCACACACAGT
```

Optional DuckDB SQL scanner, TMB/MSI analytics, and synthetic GRCh38 truth suite (`pip install "omicsql[duckdb]"`):

```python
import tempfile
from pathlib import Path
import duckdb
from omicsql import compute_msi, compute_tmb, generate_synthetic_grch38_vcf, generate_synthetic_truth_suite
from omicsql.duckdb import register_vcf

with tempfile.TemporaryDirectory() as tmp:
    tmp_dir = Path(tmp)
    vcf_gz = generate_synthetic_grch38_vcf(tmp_dir / "sample.vcf.gz", num_variants=100)
    con = duckdb.connect()
    register_vcf(con, vcf_gz, view_name="variants")
    rows = con.sql(
        "SELECT chrom, COUNT(*) AS n FROM variants WHERE filter = 'PASS' AND info.DP >= 30 GROUP BY chrom ORDER BY chrom"
    ).fetchall()
    assert sum(n for _, n in rows) > 0

    suite_dir = tmp_dir / "truth_suite"
    manifest = generate_synthetic_truth_suite(suite_dir, seed=20261228)
    tmb_rep = compute_tmb(
        suite_dir / "tumor_normal_grch38.vcf.gz",
        suite_dir / "capture_panel_grch38.bed",
        sample="SYN_TUMOR",
        normal_sample="SYN_NORMAL_WBC",
        min_vaf=0.02,
        max_sor=2.5,
    )
    assert tmb_rep.ok and tmb_rep.summary["tmb_mut_per_mb"] == manifest["expected_benchmarks"]["expected_tmb_mut_per_mb"]
    msi_rep = compute_msi(
        suite_dir / "msi_high_example.vcf.gz",
        loci_bed=suite_dir / "msi_loci_grch38.bed",
        sample="SYN_TUMOR",
        normal_sample="SYN_NORMAL_WBC",
    )
    assert msi_rep.ok and msi_rep.summary["status"] == "MSI-H"
```

## Supported Scope and Limits

What `omicsql` checks:

- `omicsql.coordinates`: VCF (1-based closed) and BED (0-based half-open) conversions (`full_ref` and `minimal_affected`), telomeric `POS=0` symbolic records, contig style checks (`chr1` vs `1`), and `+-1` shift diagnostics.
- `omicsql.vcf_norm`: Tan, Abecasis & Kang (2015) Algorithm 1 left-alignment and parsimony normalization, plus multi-allelic decomposition with `Number=A`, `Number=R`, and `Number=G` INFO cardinality checks and diploid genotype projection.
- `omicsql.hgvs`: `g.`, `c.`, `n.`, and `m.` DNA syntax checks, 3'-rule right-shift normalization, tandem duplication (`ins` to `dup`), and left-aligned VCF vs 3'-aligned HGVS haplotype equivalence.
- `omicsql.genome_build`: Human GRCh37/hg19 vs GRCh38 detection from VCF `##contig` primary chromosome lengths, contig coordinate upper-bound checks (`verify_position_in_build`), and mixed-build header rejection (including UCSC `hg19` `chrM=16571` vs rCRS `16569`).
- `omicsql.fastq`: Streaming `.fastq` and `.fastq.gz` 4-line framing, Phred+33 / Phred+64 / Solexa+64 ASCII-bound classification, Q20/Q30 threshold checks, 12-mer Illumina adapter screening, and GC-bias shift bounds (`FastqQcPolicy.clinical_illumina()` sets `min_q30_ratio=0.85`, `max_adapter_read_ratio=0.05`, and `expected_gc_range=(0.35, 0.65)`).
- `omicsql.vcf_qc`: Streaming `.vcf` and `.vcf.gz` variant QC for read depth, ALT read support, VAF bounds, exact two-sided Fisher Strand Phred score (`FS`), GATK Symmetric Odds Ratio (`SOR`), and bidirectional strand support across `germline`, `somatic`, and `ctdna` presets.
- `omicsql.synthetic`: Reproducible zero-PHI synthetic GRCh38 `VCF.GZ` and paired tumor-normal `FASTQ.GZ` + `VCF.GZ` + `BED` truth-suite generators with SHA-256 ground-truth manifests.
- `omicsql.duckdb` (`[duckdb]` extra): Streaming `.vcf` and `.vcf.gz` ingestion into DuckDB via `2,048`-row Arrow `RecordBatchReader` batches with typed `INFO` structs and per-sample `FORMAT` maps, paired with in-SQL capture-panel Tumor Mutational Burden (`compute_tmb`) and Shannon-entropy / paired-JSD Microsatellite Instability (`compute_msi`) calculators.

Hard boundaries:

- The core package has `dependencies = []` and never imports `duckdb` or `pyarrow` at top level.
- No bundled reference genomes, transcript exon models, or external variant databases. Coding `c.` expressions are syntax-checked only; `are_hgvs_equivalent()` and `verify_vcf_hgvs_equivalence()` return `ok=False` for `c.` coordinates because projecting coding coordinates requires an external transcript reference.
- Assembly fingerprinting covers human primary contigs (`GRCh37`/`hg19` and `GRCh38`) only; it does not perform coordinate liftover or cover non-human builds.
- Version `0.3.0` ships the Python/PyArrow streaming reader and DuckDB SQL calculators only (no C++ DuckDB extension).

## Citation

```bibtex
@software{xiao2026omicsql,
  author  = {Xiao, Ziqi},
  title   = {omicsql: Zero-dependency VCF, BED, HGVS, and FASTQ validator with optional DuckDB SQL reader},
  version = {0.3.0},
  year    = {2026},
  url     = {https://github.com/Ziqi/omicsql}
}
```

## License

Apache-2.0. See [LICENSE](https://github.com/Ziqi/omicsql/blob/main/LICENSE).
