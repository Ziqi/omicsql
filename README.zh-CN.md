<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" />
    <img alt="omicsql" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" width="360" />
  </picture>
</p>

<p align="center">
  零第三方依赖的 Python 生信数据校验库（覆盖 VCF、BED、HGVS、参考基因组版本与 FASTQ），附带可选的 DuckDB/PyArrow 流式 VCF SQL 读取器及 TMB/MSI 计算引擎。
</p>

<p align="center">
  <a href="https://github.com/Ziqi/omicsql/blob/main/LICENSE"><img alt="License: Apache-2.0" src="https://img.shields.io/badge/license-Apache--2.0-0F172A?style=flat-square" /></a>
  <a href="https://pypi.org/project/omicsql/"><img alt="PyPI" src="https://img.shields.io/badge/pypi-omicsql-0F172A?style=flat-square" /></a>
  <img alt="Dependencies: 0 stdlib core" src="https://img.shields.io/badge/dependencies-0%20stdlib%20core-0F766E?style=flat-square" />
</p>

<p align="center">
  <a href="https://github.com/Ziqi/omicsql/blob/main/README.md">English</a> · 简体中文 · <a href="https://github.com/Ziqi/omicsql/blob/main/SECURITY.md">安全策略</a>
</p>

<p align="center">
  <img alt="omicsql 0.3.0 1M GRCh38 VCF + DuckDB benchmark" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-1m-vcf-hero.svg" width="820" />
</p>

## 安装

```bash
pip install omicsql
pip install "omicsql[duckdb]"
```

## v0.3.0 新增特性

- **NGS FASTQ 接头污染与 GC 偏移质控（`omicsql.fastq`）**：流式扫描 Illumina TruSeq、Nextera 与 small-RNA 12-mer 接头序列（`max_adapter_read_ratio`、`FASTQ_ADAPTER_CONTAMINATION`），单遍 Welford 统计单读长 GC 均值/标准差与 `expected_gc_range` 偏移告警（`FASTQ_GC_BIAS_OUT_OF_RANGE`），并集成至 `FastqQcPolicy.clinical_illumina()`。
- **VCF Fisher Strand (FS) 与 GATK SOR 链偏倚过滤（`omicsql.vcf_qc`）**：纯标准库精确双侧超几何分布 Fisher Strand Phred 分数（`fisher_strand_phred`）、带 Laplace 平滑的对称优势比（`symmetric_odds_ratio`）、正反双链最小支持读数拦截（`VCF_SINGLE_STRAND_BIAS`），内置 `germline`、`somatic` 与 `ctdna` 三档质控策略及 `omicsql vcf-qc` 子命令。
- **DuckDB 肿瘤突变负荷（TMB）与微卫星不稳定性（MSI）（`omicsql.duckdb`）**：`compute_tmb` / `omicsql tmb` 自动合并重叠捕获区 BED 区间、支持配对白细胞对照（WBC）扣减胚系/CHIP 克隆造血干扰与 SQL 内置 FS/SOR 过滤；`compute_msi` / `omicsql msi` 基于微卫星重复长度分布计算 Shannon 信息熵（bits）与配对样本 Jensen-Shannon 散度（`JSD`）。
- **零患者隐私合成 GRCh38 真值基准套件（`omicsql.synthetic`）**：`generate_synthetic_truth_suite()` 可重现生成配对双端 150 bp `FASTQ.GZ`、肿瘤-对照 GRCh38 `VCF.GZ`（含胚系 HRR、体细胞驱动/乘客突变、CHIP 干扰、单链偏倚与低深度陷阱、MSS 与 MSI-H 位点）、`1.20 Mb` 捕获 BED 及 SHA-256 `truth_table.json` 真值清单。

## 快速示例

核心 Python 接口（仅用 Python 标准库，无需安装 `duckdb` 或 `pyarrow`）：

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

命令行接口（输出规范 JSON，通过返回 `0`，失败返回 `1`；同时支持 `omicsql fastq`、`omicsql vcf-qc`、`omicsql tmb` 与 `omicsql msi`）：

```bash
omicsql version
omicsql coord --vcf-chrom chr17 --vcf-pos 100 --vcf-ref A --vcf-alt G --bed-chrom chr17 --bed-start 99 --bed-end 100
omicsql hgvs g.5del --ref-seq CAAAAT --vcf-pos 1 --vcf-ref CA --vcf-alt C
omicsql norm --chrom chr1 --pos 8 --ref CAC --alt C --ref-seq GGGCACACACAGT
```

可选 DuckDB SQL 扫描器、TMB/MSI 计算与合成 GRCh38 真值套件（需安装 `pip install "omicsql[duckdb]"`）：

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

## 支持范围与工程边界

核心功能：

- `omicsql.coordinates`：VCF（1-based 闭区间）与 BED（0-based 半开区间）互转及对齐校验，支持 `full_ref` / `minimal_affected`、端粒 `POS=0` 符号等位基因、染色体前缀差异（`chr1` 与 `1`）及 `+-1` 偏移诊断。
- `omicsql.vcf_norm`：Tan, Abecasis & Kang (2015) Algorithm 1 左对齐与精简归一化，以及多等位拆分时的 `Number=A/R/G` INFO 长度校验和二倍体基因型投影。
- `omicsql.hgvs`：`g.`、`c.`、`n.`、`m.` 语法检查、3' 右移归一化、串联重复（`ins` 转 `dup`）及左对齐 VCF 与右对齐 HGVS 的单倍型等价校验。
- `omicsql.genome_build`：依据 VCF `##contig` 主染色体长度识别 GRCh37/hg19 与 GRCh38，校验染色体坐标越界（`verify_position_in_build`），拦截混合参考版本的表头及 UCSC `hg19` 线粒体 `16571 bp` 与 rCRS `16569 bp` 差异。
- `omicsql.fastq`：流式校验 `.fastq` / `.fastq.gz` 四行结构、依据 ASCII 边界判别 Phred+33 / Phred+64 / Solexa+64 编码、Q20/Q30 质量阈值、12-mer 接头污染率与 GC 比例范围校验（内置 `FastqQcPolicy.clinical_illumina()`，`min_q30_ratio=0.85`、`max_adapter_read_ratio=0.05`、`expected_gc_range=(0.35, 0.65)`）。
- `omicsql.vcf_qc`：流式校验 `.vcf` / `.vcf.gz` 覆盖深度、ALT 支持读数、VAF 范围、精确双侧 Fisher Strand Phred 分数（`FS`）、GATK 对称优势比（`SOR`）及正反双链支持度（含 `germline`、`somatic`、`ctdna` 预设）。
- `omicsql.synthetic`：可重现零患者隐私合成 GRCh38 `VCF.GZ` 与配对肿瘤-对照 `FASTQ.GZ` + `VCF.GZ` + `BED` 真值基准生成器（附 SHA-256 校验清单）。
- `omicsql.duckdb`（`[duckdb]` 扩展）：按 `2,048` 行 Arrow `RecordBatchReader` 批次流式读取 `.vcf` / `.vcf.gz` 到 DuckDB，支持带类型的 `INFO` 结构体、样本 `FORMAT` 映射，以及 SQL 捕获面板 TMB（`compute_tmb`）与 Shannon 熵 / 配对 JSD 微卫星不稳定性（`compute_msi`）计算。

限制与非目标：

- 核心包无第三方运行时依赖（`dependencies = []`），导入顶层模块时不会加载 `duckdb` 或 `pyarrow`。
- 不内置参考基因组序列、转录本外显子模型或外部变异数据库。`c.` 编码区 HGVS 仅做语法校验；在缺少外部转录本参考模型时，`are_hgvs_equivalent()` 与 `verify_vcf_hgvs_equivalence()` 对 `c.` 坐标返回 `ok=False`。
- 版本指纹仅覆盖人类主染色体（`GRCh37`/`hg19` 与 `GRCh38`），不提供跨版本坐标转换（liftover）或非人类物种长度表。
- `v0.3.0` 仅包含 Python/PyArrow 流式 SQL 读取器与 DuckDB 计算函数，不包含 C++ DuckDB 扩展。

## 学术引用

```bibtex
@software{xiao2026omicsql,
  author  = {Xiao, Ziqi},
  title   = {omicsql: Zero-dependency VCF, BED, HGVS, and FASTQ validator with optional DuckDB SQL reader},
  version = {0.3.0},
  year    = {2026},
  url     = {https://github.com/Ziqi/omicsql}
}
```

## 许可证

Apache-2.0，见 [LICENSE](https://github.com/Ziqi/omicsql/blob/main/LICENSE)。
