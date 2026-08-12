---
name: bulk-rnaseq
description: >
  Use when running bulk RNA-seq analysis from raw FASTQ to differential expression
  and pathway enrichment for aquatic biology (fish, crustaceans, mollusks, algae).
  This is a ROUTER/ORCHESTRATOR skill that chains other skills into a reproducible
  pipeline: FastQC + trim → align/quant (STAR/Salmon or nf-core/rnaseq) → counts
  matrix → FPKM + TMM normalization → DE (pydeseq2) → enrichment (pathway-enrichment)
  → figures (seaborn/matplotlib).
  Supports both model and non-model organisms with de novo assembly options.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, bulk-rnaseq, pipeline, orchestrator, aquatic-biology, non-model-organism]
    related_skills: [pydeseq2, pathway-enrichment, pysam, biopython, polars, seaborn, matplotlib, transcriptome-assembly, functional-annotation]
---

# Bulk RNA-seq Pipeline

## Overview

本技能是 **路由/编排层**——它不重新实现各步骤工具，而是将其他技能串联为
完整的 bulk RNA-seq 分析流水线。从原始 FASTQ 出发，经质控、比对/定量、
差异表达、功能富集到发表级可视化，覆盖水生生物研究中常见的非模式生物场景。

核心编排：

```
FastQC/trim → align/quant (STAR/Salmon) → counts matrix → FPKM + TMM normalization → DE (pydeseq2) → enrichment (pathway-enrichment) → figures (seaborn/matplotlib)
```

两条上游路径：
- **Path A**：nf-core/rnaseq via Nextflow（推荐，容器化，可重复性最佳）
- **Path B**：standalone STAR/Salmon（学习、调试、集群受限场景）

## When to Use

- 用户有 bulk RNA-seq 原始 FASTQ 数据，需要端到端分析
- 水生生物转录组研究（鱼类、甲壳类、软体动物、藻类）
- 非模式生物需要 de novo 组装 + homology-based 注释
- 需要将多个子技能（pydeseq2、pathway-enrichment 等）编排为流水线
- 从 nf-core/rnaseq 产出中导入 counts matrix 做下游 Python 分析

**不适用于：**
- 单细胞 RNA-seq（使用 Scanpy/Seurat 体系）
- 已完成差异表达、仅需富集分析（直接使用 `pathway-enrichment`）
- 纯数据可视化（直接使用 `seaborn` / `matplotlib`）
- 小 RNA-seq（需要专门的 miRNA 流程）

## Pipeline Architecture

### Pipeline Flowchart

```mermaid
flowchart TD
    fastq["Raw FASTQ + samplesheet"] --> qc["FastQC + MultiQC"]
    qc --> trim["Trim: fastp / Trim Galore"]
    trim --> align["Align + quant: STAR and/or Salmon"]
    align --> counts["Gene-level counts matrix"]
    counts --> norm["FPKM + TMM normalization"]
    norm --> de["Differential expression"]
    norm --> fig
    de --> enrich["Pathway / GSEA enrichment"]
    de --> fig["Figures"]
    enrich --> fig
    nfcore["nf-core/rnaseq via nextflow"] -.->|"path A"| align
    manual["Standalone recipes"] -.->|"path B"| align
    pydeseq2skill["pydeseq2 skill"] -.-> de
    pwskill["pathway-enrichment skill"] -.-> enrich
    vizskill["seaborn / matplotlib"] -.-> fig
```

### Non-Model Organism Branch

当目标物种没有参考基因组时，在 align 之前插入 de novo 分支：

```mermaid
flowchart TD
    trim["Clean reads"] --> trinity["Trinity de novo assembly"]
    trinity --> busco["BUSCO completeness assessment"]
    busco --> cdhit["CD-HIT-EST clustering / redundancy removal"]
    cdhit --> salmon_idx["Salmon index on transcriptome"]
    salmon_idx --> salmon_quant["Salmon quant (alignment-free)"]
    salmon_quant --> counts["Gene-level counts matrix"]
```

### Step Overview

| Step | Sub-skill / Tool | Input | Output |
|------|------------------|-------|--------|
| 1. QC | FastQC + MultiQC | Raw FASTQ | QC HTML reports |
| 2. Trim | fastp / Trim Galore | Raw FASTQ | Clean FASTQ |
| 3. Align + Quant | STAR + Salmon (Path A/B) | Clean FASTQ | BAM / SF files |
| 4. Counts Matrix | `build_counts_matrix.py` bridge | STAR/Salmon output | pydeseq2-ready CSV |
| 4.5 Expression Matrix | FPKM + TMM normalization | Counts matrix | FPKM / TMM-normalized FPKM matrices |
| 5. DE | `pydeseq2` skill | Counts matrix | DE results table |
| 6. Enrichment | `pathway-enrichment` skill | DE gene list | GO/KEGG/GSEA results |
| 7. Figures | `seaborn` / `matplotlib` | All upstream tables | Publication-ready figures |

## Installation

### Conda 环境（统一安装）

```bash
# 创建 conda 环境，bioconda + conda-forge 统一管理所有依赖
mamba create -n bulk-rnaseq -y \
  -c bioconda -c conda-forge \
  fastqc multiqc fastp trim-galore \
  star salmon \
  samtools \
  nextflow nf-core \
  trinity busco cd-hit \
  pydeseq2 gseapy polars pandas \
  seaborn matplotlib biopython pysam

# 激活环境
mamba activate bulk-rnaseq
```

> **为什么不混用 pip？** 在同一环境中混用 conda 和 pip 容易导致依赖冲突（尤其是 numpy/scipy 等 C 扩展库版本不一致）。所有依赖统一通过 bioconda + conda-forge 安装，保证环境一致性。

### 备选：仅 pip 环境（无 conda 时）

当环境不支持 conda 时，仅安装 Python 胶水层：

```bash
python -m venv bulk-rnaseq-env
source bulk-rnaseq-env/bin/activate
pip install pydeseq2 gseapy polars pandas seaborn matplotlib biopython pysam
```

上游生物信息学工具（STAR、Salmon、FastQC 等）需另行安装（apt/homebrew/brew）。

### nf-core/rnaseq (Path A)

```bash
# 测试 nf-core/rnaseq pipeline 是否可用
nextflow run nf-core/rnaseq --help

# 首次运行会自动下载 pipeline
nextflow pull nf-core/rnaseq
```

## Workflow

### Path A: nf-core/rnaseq (推荐)

nf-core/rnaseq 是社区维护的标准化流程，内含 STAR + Salmon 双定量、
MultiQC 汇总、自动化质控。适合正式项目。

#### 1. 准备 samplesheet

```python
# scripts/make_samplesheet.py
# 将 FASTQ 目录扫描为 nf-core/rnaseq 格式的 CSV samplesheet

import polars as pl
from pathlib import Path

def make_samplesheet(fastq_dir: str, output: str, paired: bool = True) -> None:
    """扫描 FASTQ 目录，生成 nf-core samplesheet CSV"""
    fastq_path = Path(fastq_dir)
    # 匹配所有 R1/R2 文件对
    r1_files = sorted(fastq_path.glob("*_R1*.fastq.gz"))

    rows = []
    for r1 in r1_files:
        # 从 R1 文件名推断 sample ID
        sample_id = r1.name.split("_R1")[0]
        r2 = r1.with_name(r1.name.replace("_R1", "_R2"))
        if paired and r2.exists():
            rows.append({"sample": sample_id, "fastq_1": str(r1), "fastq_2": str(r2), "strandedness": "auto"})
        else:
            rows.append({"sample": sample_id, "fastq_1": str(r1), "fastq_2": "", "strandedness": "auto"})

    df = pl.DataFrame(rows)
    df.write_csv(output)
    print(f"Samplesheet 已生成: {output} ({len(rows)} 样本)")

# 用法
make_samplesheet("/data/raw_fastq", "samplesheet.csv")
```

#### 2. 运行 nf-core/rnaseq

```bash
# 使用 Docker/Singularity 容器运行（推荐）
nextflow run nf-core/rnaseq \
  -profile docker \
  --input samplesheet.csv \
  --genome null \
  --fasta /ref/genome.fa \
  --gtf /ref/annotation.gtf \
  --outdir results/ \
  -resume

# 无参考基因组时使用 Trinity 组装的转录组
nextflow run nf-core/rnaseq \
  -profile singularity \
  --input samplesheet.csv \
  --genome null \
  --fasta /ref/trinity_assembly.fa \
  --gtf /ref/trinity_annotation.gtf \
  --aligner salmon \
  --outdir results/ \
  -resume
```

#### 3. 导入 nf-core 产出到 Python

```python
# 从 nf-core/rnaseq 的 Salmon 产出中提取 counts matrix
# nf-core 产出路径: results/salmon/{sample}/quant.sf

import polars as pl
from pathlib import Path

def import_nfcore_salmon(results_dir: str) -> pl.DataFrame:
    """从 nf-core/rnaseq Salmon 产出构建 counts matrix"""
    salmon_dir = Path(results_dir) / "salmon"
    all_counts = []

    for quant_file in sorted(salmon_dir.glob("*/quant.sf")):
        sample_name = quant_file.parent.name
        # 读取 Salmon quant.sf 文件
        df = pl.read_csv(quant_file, separator="\t")
        # 提取 transcript ID 和 estimated counts
        # 注意：Salmon Name 列是 transcript ID，需 tx2gene 文件聚合到 gene 级别
        counts_df = df.select(
            pl.col("Name").alias("gene_id"),
            pl.col("NumReads").cast(pl.Int64).alias(sample_name),
        )
        all_counts.append(counts_df)

    # 逐样本合并（基于 gene_id 做 join）
    merged = all_counts[0]
    for df in all_counts[1:]:
        merged = merged.join(df, on="gene_id", how="outer_coalesce")

    # 填充缺失值为 0
    count_cols = [c for c in merged.columns if c != "gene_id"]
    merged = merged.with_columns([pl.col(c).fill_null(0) for c in count_cols])

    return merged
```

### Path B: Standalone STAR + Salmon

适合学习、调试或集群不支持 Nextflow 的场景。

#### Step 1-2: QC + Trim

```bash
# FastQC 质控
fastqc -t 8 -o qc_reports/ raw_fastq/*.fastq.gz
multiqc qc_reports/ -o qc_reports/

# fastp 修剪（推荐，速度快）
fastp \
  -i raw_fastq/sample_R1.fastq.gz \
  -I raw_fastq/sample_R2.fastq.gz \
  -o clean_fastq/sample_R1.clean.fastq.gz \
  -O clean_fastq/sample_R2.clean.fastq.gz \
  --detect_adapter_for_pe \
  --html qc_reports/sample_fastp.html \
  --json qc_reports/sample_fastp.json \
  --thread 8
```

#### Step 3: STAR 比对

```bash
# 构建 STAR 索引（仅首次）
STAR --runMode genomeGenerate \
  --genomeDir index/star/ \
  --genomeFastaFiles genome.fa \
  --sjdbGTFfile annotation.gtf \
  --runThreadN 16

# 比对
STAR \
  --genomeDir index/star/ \
  --readFilesIn clean_fastq/sample_R1.clean.fastq.gz clean_fastq/sample_R2.clean.fastq.gz \
  --readFilesCommand zcat \
  --outFileNamePrefix align/sample_ \
  --outSAMtype BAM SortedByCoordinate \
  --runThreadN 16 \
  --quantMode GeneCounts \
  --twopassMode Basic
```

#### Step 3-alt: Salmon 定量（alignment-free）

```bash
# 构建 Salmon 索引
salmon index \
  -t transcriptome.fa \
  -i index/salmon/ \
  -k 31

# 定量（自动检测链特异性）
salmon quant \
  -i index/salmon/ \
  -l A \
  -1 clean_fastq/sample_R1.clean.fastq.gz \
  -2 clean_fastq/sample_R2.clean.fastq.gz \
  -o salmon_out/sample/ \
  -p 8 \
  --validateMappings
```

### Step 4: Build Counts Matrix (Bridge Script)

`scripts/build_counts_matrix.py` 是连接上游定量工具与下游 pydeseq2 的桥梁。
支持从 STAR `ReadsPerGene.out.tab` 或 Salmon `quant.sf` 产出 counts matrix。

```python
#!/usr/bin/env python3
"""
build_counts_matrix.py
桥接上游定量工具（STAR/Salmon）与下游 pydeseq2 差异表达分析。
产出 pydeseq2 可直接读取的 counts matrix CSV。
"""
import argparse
from pathlib import Path

import polars as pl


def read_star_counts(star_dir: str, column: int = 2) -> pl.DataFrame:
    """从 STAR 的 ReadsPerGene.out.tab 文件读取 counts"""
    path = Path(star_dir)
    all_samples = []
    for f in sorted(path.glob("*_ReadsPerGene.out.tab")):
        sample_name = f.name.replace("_ReadsPerGene.out.tab", "")
        df = pl.read_csv(
            f, separator="\t", has_header=False,
            new_columns=["gene_id", "unstranded", "forward", "reverse"],
            skip_rows=4,  # 跳过 STAR 头部统计行
        )
        counts = df.select(
            pl.col("gene_id"),
            pl.col(df.columns[column]).cast(pl.Int64).alias(sample_name),
        )
        all_samples.append(counts)
    return _merge_counts(all_samples)


def read_salmon_counts(salmon_dir: str) -> pl.DataFrame:
    """从 Salmon quant.sf 文件读取 counts"""
    path = Path(salmon_dir)
    all_samples = []
    for f in sorted(path.glob("*/quant.sf")):
        sample_name = f.parent.name
        df = pl.read_csv(f, separator="\t")
        counts = df.select(
            pl.col("Name").alias("gene_id"),
            pl.col("NumReads").cast(pl.Int64).alias(sample_name),
        )
        all_samples.append(counts)
    return _merge_counts(all_samples)


def _merge_counts(sample_dfs: list[pl.DataFrame]) -> pl.DataFrame:
    """合并多样本 counts，基于 gene_id 外连接"""
    merged = sample_dfs[0]
    for df in sample_dfs[1:]:
        merged = merged.join(df, on="gene_id", how="outer_coalesce")
    # 缺失值填充为 0
    count_cols = [c for c in merged.columns if c != "gene_id"]
    merged = merged.with_columns([pl.col(c).fill_null(0) for c in count_cols])
    return merged


def filter_low_expression(matrix: pl.DataFrame, min_count: int = 10, min_samples: int = 3) -> pl.DataFrame:
    """过滤低表达基因：至少在 min_samples 个样本中 count >= min_count"""
    count_cols = [c for c in matrix.columns if c != "gene_id"]
    # 计算每个基因满足条件的样本数
    condition = pl.lit(0)
    for c in count_cols:
        condition = condition + (pl.col(c) >= min_count).cast(pl.Int32)
    return matrix.filter(condition >= min_samples)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="构建 pydeseq2-ready counts matrix")
    parser.add_argument("--tool", choices=["star", "salmon"], required=True, help="上游定量工具")
    parser.add_argument("--input-dir", required=True, help="定量结果目录")
    parser.add_argument("--star-column", type=int, default=2, choices=[1, 2, 3],
                        help="STAR counts 列: 1=unstranded, 2=forward, 3=reverse")
    parser.add_argument("--output", required=True, help="输出 CSV 路径")
    parser.add_argument("--min-count", type=int, default=10, help="最低 count 阈值")
    parser.add_argument("--min-samples", type=int, default=3, help="最少满足阈值的样本数")
    args = parser.parse_args()

    # 根据工具读取 counts
    if args.tool == "star":
        matrix = read_star_counts(args.input_dir, args.star_column)
    else:
        matrix = read_salmon_counts(args.input_dir)

    # 过滤低表达基因
    filtered = filter_low_expression(matrix, args.min_count, args.min_samples)

    # 写出 CSV
    filtered.write_csv(args.output)
    print(f"Counts matrix: {matrix.shape[0]} genes x {matrix.shape[1]-1} samples")
    print(f"After filtering: {filtered.shape[0]} genes (min_count={args.min_count}, min_samples={args.min_samples})")
    print(f"Output: {args.output}")
```

```bash
# STAR 模式
python scripts/build_counts_matrix.py \
  --tool star \
  --input-dir align/ \
  --star-column 3 \
  --output counts_matrix.csv \
  --min-count 10 --min-samples 3

# Salmon 模式
python scripts/build_counts_matrix.py \
  --tool salmon \
  --input-dir salmon_out/ \
  --output counts_matrix.csv \
  --min-count 10 --min-samples 3
```

### Step 4.5: 表达矩阵构建（FPKM → TMM 标准化）

`build_counts_matrix.py` 产出的 raw counts 矩阵有两类下游消费：

- **DEA（pydeseq2）**：直接使用整数 raw counts（见 Step 5）；
- **表达水平分析（热图、ssGSEA 等）**：需要先转换为 **FPKM**，再做 **TMM 标准化**。

定量流程为：**counts → FPKM → TMM 标准化**（FPKM 是表达量定量的标准产出单位，
同时按基因长度和测序深度归一化；TMM 在此基础上校正文库组成偏差）。

#### 1. FPKM 计算

```
FPKM = counts × 10^9 / (gene_length × total_mapped_reads)
```

基因长度来源：
- featureCounts：输出文件的 `Length` 列（对应 gene_id）；
- STAR `ReadsPerGene.out.tab`：无长度列，需从 GTF 计算（合并外显子长度）；
- Salmon：`quant.sf` 的 `Length` 列，聚合到基因级时取最长转录本（或加权平均）。

```python
import polars as pl

# counts 矩阵 + 基因长度表（来自 featureCounts Length 列或 GTF）
counts = pl.read_csv("counts_matrix.csv")
gene_length = pl.read_csv("gene_lengths.tsv", separator="\t")  # gene_id, length

counts = counts.join(gene_length, on="gene_id")
count_cols = [c for c in counts.columns if c not in ("gene_id", "length")]

# 每样本总比对 reads（测序深度）—— FPKM 分母
# 首选：从 samtools flagstat 统计的真实总比对 reads（推荐，准确）
#   samtools flagstat sample.sorted.bam → "N + M mapped" → 写为 total_reads.tsv（sample_name\ttotal_mapped_reads）
# 次选：使用过滤前 counts 矩阵的列总和（若矩阵已做低表达过滤，分母会被低估，FPKM 系统性偏高）
import os

if os.path.exists("total_reads.tsv"):
    tr = pl.read_csv("total_reads.tsv", separator="\t")
    total_reads = {r["sample_name"]: r["total_mapped_reads"] for r in tr.iter_rows(named=True)}
    total_reads = {c: total_reads.get(c, counts[c].sum()) for c in count_cols}
else:
    # 近似值：仅当 counts 矩阵未过滤或过滤极轻时使用；
    # 若已用 --min-count 10 --min-samples 3 过滤，请改用 flagstat 路径
    total_reads = {c: counts[c].sum() for c in count_cols}

# FPKM = counts × 1e9 / (length × total_mapped_reads)
fpkm = counts.with_columns([
    (pl.col(c) * 1e9 / (pl.col("length") * total_reads[c])).alias(c)
    for c in count_cols
]).select(["gene_id"] + count_cols)

fpkm.write_csv("expression_fpkm_matrix.csv")
```

#### 2. TMM 标准化（基于 FPKM）

TMM（Trimmed Mean of M-values）通过计算样本间归一化因子校正文库组成偏差，
**标准化基于 FPKM 矩阵**。同一基因的 FPKM 与 counts 仅差常数因子
`1e9/(length × library_size)`，TMM 的 M 值 = log2(x1/x2) 中该常数项相互抵消，
因此基于 FPKM 计算的 TMM 因子与基于 counts 的标准做法数学等价。

```r
# R 实现（推荐，使用 edgeR）
library(edgeR)

# 读取 FPKM 矩阵（行 = 基因，列 = 样本）
fpkm <- read.csv("expression_fpkm_matrix.csv", row.names = 1, check.names = FALSE)

# TMM 归一化因子 —— 基于 FPKM 计算（长度项在 M 值中抵消，与 counts 等价）
d <- DGEList(counts = fpkm)
d <- calcNormFactors(d, method = "TMM")
norm_factors <- d$samples$norm.factors

# 对 FPKM 矩阵应用 TMM 因子，得到 TMM 归一化 FPKM 表达矩阵
tmm_fpkm <- sweep(fpkm, 2, norm_factors, "/")

write.csv(tmm_fpkm, "expression_tmm_fpkm_matrix.csv")
```

> Python 环境推荐使用 **rpy2 桥接 edgeR**（与上述 R 实现等价）：
> `pip install rpy2` 后调用 R 脚本；`tmm` 包（`pip install tmm`）为可选方案，
> 使用前请先验证其在目标环境可安装且 API 可用，不保证与 edgeR 完全一致。

#### 3. 输出

| 文件 | 说明 | 下游消费 |
|------|------|---------|
| `expression_fpkm_matrix.csv` | FPKM 表达矩阵（长度 + 深度归一化） | 表达水平比较 |
| `expression_tmm_fpkm_matrix.csv` | TMM 归一化 FPKM | 热图 Scenario A（表达量热图）、ssGSEA、跨样本表达比较 |

> **注意**：DEA（pydeseq2）必须使用整数 raw counts（`counts_matrix.csv`），
> **不能**使用 FPKM/TMM 矩阵（连续值不符合 PyDESeq2 输入要求）。
> FPKM/TMM 矩阵仅用于表达水平展示与可视化。

### Step 5-7: Downstream Analysis

counts matrix 就绪后，交给下游子技能：

| Step | 调用技能 | 说明 |
|------|---------|------|
| 5. DE | `pydeseq2` | 差异表达分析，产出 DE 结果表 |
| 6. Enrichment | `pathway-enrichment` | GO/KEGG/GSEA 富集分析 |
| 7. Figures | `seaborn` + `matplotlib` | 火山图、热图、PCA 图等 |

详细参数与用法参见各子技能文档：`pydeseq2`、`pathway-enrichment`、`seaborn`、`matplotlib`。

## Non-Model Organism Specifics

### De Novo Transcriptome Assembly (Trinity)

当目标水生物种无参考基因组时，先进行 de novo 转录组组装：

```bash
# Trinity 组装（耗时较长，建议后台运行）
nohup Trinity \
  --seqType fq \
  --max_memory 64G \
  --CPU 16 \
  --left clean_fastq/*_R1.clean.fastq.gz \
  --right clean_fastq/*_R2.clean.fastq.gz \
  --output trinity_out/ \
  > trinity.log 2>&1 &

echo $! > trinity.pid
```

### BUSCO Completeness Assessment

```bash
# 评估转录组组装质量
busco -i trinity_out/Trinity.fasta -o busco_out/ -l actinopterygii_odb10 -m transcriptome -c 16
```

常用 BUSCO lineage 数据集（水生生物）：

| 物种类型 | BUSCO lineage |
|---------|--------------|
| 硬骨鱼类 | `actinopterygii_odb10` |
| 甲壳类 | `arthropoda_odb10` |
| 软体动物 | `mollusca_odb10` |
| 藻类 | `chlorophyta_odb10` / `eukaryota_odb10` |

### Strandedness Determination

链特异性对 counts 准确性至关重要。Salmon 自动检测 (`-l A`)，STAR 需要手动设置：

```bash
# 用 Salmon 快速检测链特异性（取一个样本的少量 reads）
salmon quant -i index/salmon/ -l A \
  -1 <(zcat sample_R1.fastq.gz | head -400000) \
  -2 <(zcat sample_R2.fastq.gz | head -400000) \
  -o strand_check/ -p 4 --validateMappings

# lib_format_counts.json 中: ISF=stranded forward(-s 1), ISR=stranded reverse(-s 2), IU=unstranded(-s 0)
```

### Gene Annotation

```bash
# TransDecoder ORF 预测（从 Trinity 核苷酸组装提取蛋白编码区）
TransDecoder.LongOrfs -t trinity_out/Trinity.fasta
TransDecoder.Predict -t trinity_out/Trinity.fasta

# eggNOG-mapper 功能注释（用 TransDecoder 产出的蛋白序列）
eggnog-mapper -i trinity_out/Trinity.fasta.transdecoder_dir/longest_orfs.pep \
  --itype proteins --cpu 16 -o eggnog_out/ --tax_scope auto

# InterProScan 蛋白结构域注释
interproscan.sh -i trinity_out/Trinity.fasta.transdecoder_dir/longest_orfs.pep \
  -o interpro_results.tsv -f tsv -goterms -pa -cpu 8
```

## Common Pitfalls

1. **链特异性参数不匹配** → STAR 比对与 Salmon 定量的 strandness 设置必须一致，否则 counts 错误 30-50%。始终先用 Salmon `-l A` 检测。
2. **非模式生物 gene_id 混乱** → de novo 组装的 transcript ID 格式不统一（Trinity: `TRINITY_DN...`），需在 `build_counts_matrix.py` 阶段统一处理。
3. **nf-core/rnaseq 的 genome 参数** → 当使用自定义参考基因组时，必须设 `--genome null` 并分别提供 `--fasta` 和 `--gtf`，否则 pipeline 尝试下载 iGenomes 配置。
4. **Salmon quant.sf 中 transcript → gene 映射** → 如果 Salmon 用 `--gene-maps` 参数，quant.sf 的 Name 列是 transcript ID 而非 gene ID，需要额外聚合。
5. **STAR 索引内存不足** → STAR genomeGenerate 需要 ~30GB RAM 用于哺乳动物基因组，水生生物基因组通常较小（1-2GB），但仍需 16GB+。
6. **BUSCO lineage 选错** → 水生生物的 BUSCO lineage 选择不当会导致完整性评估偏低。硬骨鱼用 `actinopterygii`，甲壳类用 `arthropoda`。
7. **Counts matrix 低表达基因噪声** → 未过滤低表达基因会导致 pydeseq2 标准化偏差。`build_counts_matrix.py` 的 `filter_low_expression` 函数默认过滤 count<10 且少于 3 个样本满足条件的基因。
8. **多样本 merge 时 gene_id 不匹配** → 不同样本的 STAR/Salmon 产出可能因注释版本差异导致 gene_id 集合不完全相同，`outer_coalesce` join 后需 `fill_null(0)`。

## Verification Checklist

### Pipeline 启动前

- [ ] 原始 FASTQ 文件完整（md5sum 校验可选）
- [ ] Samplesheet CSV 格式正确（sample, fastq_1, fastq_2, strandedness 列）
- [ ] 参考基因组 / 转录组文件可用（FASTA + GTF 或 Trinity FASTA）
- [ ] Conda 环境或 Nextflow + Docker/Singularity 就绪
- [ ] 磁盘空间充足（STAR 索引 ~30GB，中间文件 ~2x FASTQ 大小）

### QC + Trim 后

- [ ] FastQC 报告中无严重 adapter contamination（>10% 需重 trim）
- [ ] Trim 后 reads 平均质量 ≥ Q30
- [ ] Clean reads 数量合理（损耗 <20%）

### 比对/定量后

- [ ] STAR 唯一比对率 ≥ 70%（水生模式生物）或 ≥ 50%（非模式生物）
- [ ] Salmon 映射率 ≥ 70%
- [ ] BUSCO 完整性 ≥ 80%（de novo 组装场景）
- [ ] 链特异性与预期一致（检查 lib_format_counts.json）

### Counts Matrix 后

- [ ] 矩阵维度合理（基因数 > 10,000，样本数正确）
- [ ] 无全零列（样本级问题）
- [ ] 低表达基因已过滤
- [ ] gene_id 格式统一（无混合版本后缀）

### 表达矩阵（FPKM + TMM）后

- [ ] FPKM 矩阵已生成（使用基因长度归一化）
- [ ] TMM 归一化因子在合理范围（0.5-2.0 为佳）
- [ ] `expression_tmm_fpkm_matrix.csv` 已产出，供热图/ssGSEA 使用
- [ ] raw counts 矩阵保留（pydeseq2 DEA 必须使用整数 counts）

### DE + Enrichment 后

- [ ] pydeseq2 DE 结果存在且显著差异基因数 > 0
- [ ] 富集分析使用了正确的背景基因集（expressed genes only）
- [ ] 非模式生物的 gene ID 映射策略已记录

### 最终完整性

- [ ] 全流程日志可追溯（每步的 log 文件齐全）
- [ ] 关键中间文件路径已记录在追踪表中
- [ ] 可视化图表比例正常、标注完整
