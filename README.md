<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" />
    <img alt="omicsql" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" width="360" />
  </picture>
</p>

<p align="center">
  Zero-dependency VCF, BED, HGVS, assembly build, and FASTQ validator for Python, with an optional DuckDB/PyArrow SQL reader for VCF and VCF.GZ files.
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
  <img alt="omicsql 1M GRCh38 VCF scan benchmark (43.5 ms)" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-1m-vcf-hero.svg" width="840" />
</p>

## Install

```bash
pip install omicsql
pip install "omicsql[duckdb]"
```

## Usage

Core Python API (standard library only, no `duckdb` or `pyarrow` required):

```python
from omicsql import (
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
print(f"{norm.chrom}:{norm.pos} {norm.ref}>{norm.alt}")  # chr1:3 GCA>G
```

CLI (prints canonical JSON, exits `0` on pass and `1` on failure):

```bash
omicsql coord --vcf-chrom chr17 --vcf-pos 100 --vcf-ref A --vcf-alt G --bed-chrom chr17 --bed-start 99 --bed-end 100
omicsql hgvs g.5del --ref-seq CAAAAT --vcf-pos 1 --vcf-ref CA --vcf-alt C
omicsql norm --chrom chr1 --pos 8 --ref CAC --alt C --ref-seq GGGCACACACAGT
```

Optional DuckDB SQL scanner (`pip install "omicsql[duckdb]"`):

```python
import tempfile
from pathlib import Path
import duckdb
from omicsql import generate_synthetic_grch38_vcf
from omicsql.duckdb import register_vcf

with tempfile.TemporaryDirectory() as tmp:
    vcf_gz = generate_synthetic_grch38_vcf(Path(tmp) / "sample.vcf.gz", num_variants=100)
    con = duckdb.connect()
    register_vcf(con, vcf_gz, view_name="variants")
    rows = con.sql(
        "SELECT chrom, COUNT(*) AS n FROM variants WHERE filter = 'PASS' AND info.DP >= 30 GROUP BY chrom ORDER BY chrom"
    ).fetchall()
    assert sum(n for _, n in rows) > 0
```

## Supported Scope and Limits

What `omicsql` checks:

- `omicsql.coordinates`: VCF (1-based closed) and BED (0-based half-open) conversions (`full_ref` and `minimal_affected`), telomeric `POS=0` symbolic records, contig style checks (`chr1` vs `1`), and `+-1` shift diagnostics.
- `omicsql.vcf_norm`: Tan, Abecasis & Kang (2015) Algorithm 1 left-alignment and parsimony normalization, plus multi-allelic decomposition with `Number=A`, `Number=R`, and `Number=G` INFO cardinality checks and diploid genotype projection.
- `omicsql.hgvs`: `g.`, `c.`, `n.`, and `m.` DNA syntax checks, 3'-rule right-shift normalization, tandem duplication (`ins` to `dup`), and left-aligned VCF vs 3'-aligned HGVS haplotype equivalence.
- `omicsql.genome_build`: Human GRCh37/hg19 vs GRCh38 detection from VCF `##contig` primary chromosome lengths, rejecting mixed-build headers and build mismatches (including UCSC `hg19` `chrM=16571` vs rCRS `16569`).
- `omicsql.fastq`: Streaming `.fastq` and `.fastq.gz` 4-line framing, Phred+33 / Phred+64 / Solexa+64 ASCII-bound classification, Q20/Q30 threshold checks (`FastqQcPolicy.clinical_illumina()` sets `min_q30_ratio=0.85`), Illumina/Nextera/BGI adapter prefix detection, and GC-content window checks.
- `omicsql.vcf_qc`: Pure-stdlib two-sided Fisher's exact strand bias (`FS` Phred-scaled p-value), Symmetric Odds Ratio (`SOR`), allele-depth/VAF gates, and somatic/germline QC presets (`omicsql vcf-qc`).
- `omicsql.synthetic`: Deterministic synthetic GRCh38 VCF/VCF.GZ truth-set generator (`generate_synthetic_grch38_vcf`, `generate_synthetic_truth_suite`) with zero patient data.
- `omicsql.duckdb` (`[duckdb]` extra): Streaming `.vcf` and `.vcf.gz` ingestion into DuckDB via `2,048`-row Arrow `RecordBatchReader` batches with typed `INFO` structs, per-sample `FORMAT` maps, and SQL-backed Tumor Mutational Burden (`compute_tmb`) and Microsatellite Instability (`compute_msi`) summaries (`scripts/demo_1m_vcf_hero.py` scans `1,000,000` synthetic GRCh38 VCF rows in `43.5 ms` via DuckDB CSV scan and ~`207k vars/sec` via full typed PyArrow `RecordBatchReader` ingestion on Apple Silicon).

Hard boundaries:

- The core package has `dependencies = []` and never imports `duckdb` or `pyarrow` at top level.
- No bundled reference genomes, transcript exon models, or external variant databases. Coding `c.` expressions are syntax-checked only; `are_hgvs_equivalent()` and `verify_vcf_hgvs_equivalence()` return `ok=False` for `c.` coordinates because projecting coding coordinates requires an external transcript reference.
- Assembly fingerprinting covers human primary contigs (`GRCh37`/`hg19` and `GRCh38`) only; it does not perform coordinate liftover or cover non-human builds.
- Version `0.3.0` ships the Python/PyArrow streaming reader only (no C++ DuckDB extension).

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
