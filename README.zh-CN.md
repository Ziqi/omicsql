<p align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-dark.svg" />
    <source media="(prefers-color-scheme: light)" srcset="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" />
    <img alt="omicsql" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-light.svg" width="360" />
  </picture>
</p>

<p align="center">
  零第三方依赖的 Python 生信数据校验库（覆盖 VCF、BED、HGVS、参考基因组版本与 FASTQ），附带可选的 DuckDB/PyArrow 流式 VCF SQL 读取器。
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
  <img alt="omicsql 100万行合成 GRCh38 VCF 极速扫描演示 (43.5 ms)" src="https://raw.githubusercontent.com/Ziqi/omicsql/main/assets/omicsql-1m-vcf-hero.svg" width="840" />
</p>

## 安装

```bash
pip install omicsql
pip install "omicsql[duckdb]"
```

## 快速示例

核心 Python 接口（仅用 Python 标准库，无需安装 `duckdb` 或 `pyarrow`）：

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

命令行接口（输出规范 JSON，通过返回 `0`，失败返回 `1`）：

```bash
omicsql coord --vcf-chrom chr17 --vcf-pos 100 --vcf-ref A --vcf-alt G --bed-chrom chr17 --bed-start 99 --bed-end 100
omicsql hgvs g.5del --ref-seq CAAAAT --vcf-pos 1 --vcf-ref CA --vcf-alt C
omicsql norm --chrom chr1 --pos 8 --ref CAC --alt C --ref-seq GGGCACACACAGT
```

可选 DuckDB SQL 扫描器（需安装 `pip install "omicsql[duckdb]"`）：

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

## 支持范围与工程边界

核心功能：

- `omicsql.coordinates`：VCF（1-based 闭区间）与 BED（0-based 半开区间）互转及对齐校验，支持 `full_ref` / `minimal_affected`、端粒 `POS=0` 符号等位基因、染色体前缀差异（`chr1` 与 `1`）及 `+-1` 偏移诊断。
- `omicsql.vcf_norm`：Tan, Abecasis & Kang (2015) Algorithm 1 左对齐与精简归一化，以及多等位拆分时的 `Number=A/R/G` INFO 长度校验和二倍体基因型投影。
- `omicsql.hgvs`：`g.`、`c.`、`n.`、`m.` 语法检查、3' 右移归一化、串联重复（`ins` 转 `dup`）及左对齐 VCF 与右对齐 HGVS 的单倍型等价校验。
- `omicsql.genome_build`：依据 VCF `##contig` 主染色体长度识别 GRCh37/hg19 与 GRCh38，拦截混合参考版本的表头、版本不匹配及 UCSC `hg19` 线粒体 `16571 bp` 与 rCRS `16569 bp` 差异。
- `omicsql.fastq`：流式校验 `.fastq` / `.fastq.gz` 四行结构、依据 ASCII 边界判别 Phred+33 / Phred+64 / Solexa+64 编码、Q20/Q30 质量阈值校验（内置 `FastqQcPolicy.clinical_illumina()`）、接头序列前缀检测与 GC 含量区间校验。
- `omicsql.vcf_qc`：纯标准库双侧 Fisher 精确检验链偏倚（`FS` Phred 分值）、对称优势比（`SOR`）、等位深度/VAF 阈值门禁及体细胞/胚系预设（`omicsql vcf-qc`）。
- `omicsql.synthetic`：纯合成 GRCh38 VCF/VCF.GZ 基准真值集生成器（零患者数据）。
- `omicsql.duckdb`（`[duckdb]` 扩展）：按 `2,048` 行 Arrow `RecordBatchReader` 批次流式读取 `.vcf` / `.vcf.gz` 到 DuckDB，支持带类型的 `INFO` 结构体、样本 `FORMAT` 映射以及基于 SQL 的肿瘤突变负荷（`compute_tmb`）与微卫星不稳定性（`compute_msi`）聚合（Apple Silicon 上 `scripts/demo_1m_vcf_hero.py` 向量化扫描 100 万行合成 GRCh38 VCF 耗时 `43.5 ms`，完整类型化 Arrow 流式解析吞吐约 `207k vars/sec`）。

限制与非目标：

- 核心包无第三方运行时依赖（`dependencies = []`），导入顶层模块时不会加载 `duckdb` 或 `pyarrow`。
- 不内置参考基因组序列、转录本外显子模型或外部变异数据库。`c.` 编码区 HGVS 仅做语法校验；在缺少外部转录本参考模型时，`are_hgvs_equivalent()` 与 `verify_vcf_hgvs_equivalence()` 对 `c.` 坐标返回 `ok=False`。
- 版本指纹仅覆盖人类主染色体（`GRCh37`/`hg19` 与 `GRCh38`），不提供跨版本坐标转换（liftover）或非人类物种长度表。
- `v0.3.0` 仅包含 Python/PyArrow 流式 SQL 读取器，不包含 C++ DuckDB 扩展。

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
