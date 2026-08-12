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
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, bulk-rnaseq, pipeline, orchestrator, aquatic-biology, non-model-organism]
    related_skills: [pydeseq2, pathway-enrichment, pysam, biopython, polars, seaborn, matplotlib, transcriptome-assembly, functional-annotation]
---

# Bulk RNA-seq Pipeline

## Overview

This skill is a **router/orchestration layer** — it does not re-implement the
per-step tools but chains other skills into a complete bulk RNA-seq analysis
pipeline. From raw FASTQ through QC, alignment/quantification, differential
expression, functional enrichment, to publication-grade visualization, covering
non-model organism scenarios common in aquatic biology research.

Core orchestration:

```
FastQC/trim → align/quant (STAR/Salmon) → counts matrix → FPKM + TMM normalization → DE (pydeseq2) → enrichment (pathway-enrichment) → figures (seaborn/matplotlib)
```

Two upstream paths:
- **Path A**: nf-core/rnaseq via Nextflow (recommended, containerized, best reproducibility)
- **Path B**: standalone STAR/Salmon (learning, debugging, cluster-restricted scenarios)

## When to Use

- Bulk RNA-seq raw FASTQ data needs end-to-end analysis
- Aquatic organism transcriptomics (fish, crustaceans, mollusks, algae)
- Non-model organisms needing de novo assembly + homology-based annotation
- Orchestrating sub-skills (pydeseq2, pathway-enrichment, etc.) into a pipeline
- Importing counts matrices from nf-core/rnaseq outputs for downstream Python analysis

**Not suitable for:**
- Single-cell RNA-seq (use the Scanpy/Seurat ecosystem)
- DE already done, only enrichment needed (use `pathway-enrichment` directly)
- Pure data visualization (use `seaborn` / `matplotlib` directly)
- Small RNA-seq (needs dedicated miRNA pipelines)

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

When the target species has no reference genome, insert the de novo branch
before alignment:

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

### Conda environment (unified installation)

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

> **Why not mix pip?** Mixing conda and pip in one environment easily causes
> dependency conflicts (especially inconsistent versions of C extension
> libraries such as numpy/scipy). Install everything from bioconda +
> conda-forge for environment consistency.

### Alternative: pip-only environment (no conda)

When conda is unavailable, install only the Python glue layer:

```bash
python -m venv bulk-rnaseq-env
source bulk-rnaseq-env/bin/activate
pip install pydeseq2 gseapy polars pandas seaborn matplotlib biopython pysam
```

Upstream bioinformatics tools (STAR, Salmon, FastQC, etc.) must be installed
separately (apt/homebrew/brew).

### nf-core/rnaseq (Path A)

```bash
# 测试 nf-core/rnaseq pipeline 是否可用
nextflow run nf-core/rnaseq --help

# 首次运行会自动下载 pipeline
nextflow pull nf-core/rnaseq
```

## Workflow

### Path A: nf-core/rnaseq (recommended)

nf-core/rnaseq is the community-maintained standardized workflow with dual
STAR + Salmon quantification, MultiQC aggregation, and automated QC. Suitable
for production projects.

#### 1. Prepare the samplesheet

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

#### 2. Run nf-core/rnaseq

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

#### 3. Import nf-core outputs into Python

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

Suitable for learning, debugging, or clusters without Nextflow.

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

#### Step 3: STAR alignment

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

#### Step 3-alt: Salmon quantification (alignment-free)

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

`scripts/build_counts_matrix.py` bridges upstream quantification tools with
downstream pydeseq2. Supports building a counts matrix from STAR
`ReadsPerGene.out.tab` or Salmon `quant.sf` outputs.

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

### Step 4.5: Expression Matrix Construction (FPKM → TMM Normalization)

The raw counts matrix produced by `build_counts_matrix.py` feeds two downstream
consumers:

- **DEA (pydeseq2)**: uses integer raw counts directly (see Step 5);
- **Expression-level analysis (heatmaps, ssGSEA, etc.)**: convert to **FPKM**
  first, then apply **TMM normalization**.

The quantification flow is: **counts → FPKM → TMM normalization** (FPKM is the
standard expression unit, normalizing by both gene length and sequencing depth;
TMM further corrects library composition bias).

#### 1. FPKM calculation

```
FPKM = counts × 10^9 / (gene_length × total_mapped_reads)
```

Gene length sources:
- featureCounts: the `Length` column of the output file (per gene_id);
- STAR `ReadsPerGene.out.tab`: no length column; compute merged exon lengths from the GTF;
- Salmon: the `Length` column of `quant.sf`; when aggregating to gene level, take the longest transcript (or a weighted average).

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

#### 2. TMM normalization (based on FPKM)

TMM (Trimmed Mean of M-values) computes per-sample normalization factors to
correct library composition bias; **normalization is based on the FPKM matrix**.
The FPKM of a gene differs from its counts only by the constant factor
`1e9/(length × library_size)`, which cancels out in the TMM M-values
`log2(x1/x2)`. Therefore the TMM factors computed on FPKM are mathematically
equivalent to the standard counts-based procedure.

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

> For Python environments, **rpy2 bridging to edgeR** is recommended (equivalent
> to the R implementation above): `pip install rpy2` and call the R script. The
> `tmm` package (`pip install tmm`) is an optional alternative — verify it
> installs and its API works in the target environment first; it is not
> guaranteed to match edgeR exactly.

#### 3. Output

| File | Description | Downstream consumer |
|------|-------------|---------------------|
| `expression_fpkm_matrix.csv` | FPKM expression matrix (length + depth normalized) | Expression level comparison |
| `expression_tmm_fpkm_matrix.csv` | TMM-normalized FPKM | Heatmap Scenario A (expression level heatmap), ssGSEA, cross-sample expression comparison |

> **Note**: DEA (pydeseq2) must use integer raw counts (`counts_matrix.csv`),
> **not** the FPKM/TMM matrices (continuous values violate PyDESeq2 input
> requirements). The FPKM/TMM matrices are only for expression-level display and
> visualization.

### Step 5-7: Downstream Analysis

Once the counts matrix is ready, hand off to downstream sub-skills:

| Step | Skill to call | Description |
|------|---------------|-------------|
| 5. DE | `pydeseq2` | Differential expression analysis, DE result tables |
| 6. Enrichment | `pathway-enrichment` | GO/KEGG/GSEA enrichment analysis |
| 7. Figures | `seaborn` + `matplotlib` | Volcano plots, heatmaps, PCA plots, etc. |

See the individual skill documents for detailed parameters and usage:
`pydeseq2`, `pathway-enrichment`, `seaborn`, `matplotlib`.

## Non-Model Organism Specifics

### De Novo Transcriptome Assembly (Trinity)

When the target aquatic species has no reference genome, perform de novo
transcriptome assembly first:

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

Common BUSCO lineage datasets (aquatic organisms):

| Species type | BUSCO lineage |
|--------------|---------------|
| Teleost fish | `actinopterygii_odb10` |
| Crustaceans | `arthropoda_odb10` |
| Mollusks | `mollusca_odb10` |
| Algae | `chlorophyta_odb10` / `eukaryota_odb10` |

### Strandedness Determination

Strandedness is critical for counts accuracy. Salmon auto-detects (`-l A`);
STAR needs manual configuration:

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

1. **Strandedness parameter mismatch** → STAR alignment and Salmon
   quantification must agree on strandness, otherwise counts are off by 30-50%.
   Always detect first with Salmon `-l A`.
2. **Gene ID chaos in non-model organisms** → de novo transcript IDs are not
   uniform (Trinity: `TRINITY_DN...`); standardize them in the
   `build_counts_matrix.py` stage.
3. **The nf-core/rnaseq genome parameter** → with a custom reference genome, set
   `--genome null` and provide `--fasta` and `--gtf` separately, otherwise the
   pipeline tries to download iGenomes.
4. **Transcript → gene mapping in Salmon quant.sf** → if Salmon is run with
   `--gene-maps`, the Name column of quant.sf contains transcript IDs, not gene
   IDs; aggregate additionally.
5. **STAR index out of memory** → STAR genomeGenerate needs ~30 GB RAM for
   mammalian genomes; aquatic genomes are usually smaller (1-2 GB) but still
   need 16 GB+.
6. **Wrong BUSCO lineage** → an inappropriate lineage underestimates
   completeness. Teleost fish use `actinopterygii`, crustaceans `arthropoda`.
7. **Low-expression gene noise in the counts matrix** → unfiltered low-expression
   genes bias pydeseq2 normalization. `build_counts_matrix.py`
   `filter_low_expression` defaults to filtering genes with count < 10 in fewer
   than 3 samples.
8. **Gene ID mismatch when merging multiple samples** → different STAR/Salmon
   runs may have different gene ID sets due to annotation version differences;
   after `outer_coalesce` join, fill missing values with `fill_null(0)`.

## Verification Checklist

### Before pipeline launch

- [ ] Raw FASTQ files complete (optional md5sum check)
- [ ] Samplesheet CSV format correct (sample, fastq_1, fastq_2, strandedness columns)
- [ ] Reference genome / transcriptome available (FASTA + GTF or Trinity FASTA)
- [ ] Conda environment or Nextflow + Docker/Singularity ready
- [ ] Sufficient disk space (STAR index ~30 GB, intermediates ~2x FASTQ size)

### After QC + Trim

- [ ] No severe adapter contamination in FastQC reports (>10% needs re-trimming)
- [ ] Average read quality after trimming ≥ Q30
- [ ] Clean read volume reasonable (loss <20%)

### After alignment/quantification

- [ ] STAR unique alignment rate ≥ 70% (model aquatic organisms) or ≥ 50% (non-model)
- [ ] Salmon mapping rate ≥ 70%
- [ ] BUSCO completeness ≥ 80% (de novo assembly scenario)
- [ ] Strandedness consistent with expectation (check lib_format_counts.json)

### After the counts matrix

- [ ] Matrix dimensions reasonable (genes > 10,000, correct sample count)
- [ ] No all-zero columns (sample-level problem)
- [ ] Low-expression genes filtered
- [ ] Gene ID formats uniform (no mixed version suffixes)

### After the expression matrix (FPKM + TMM)

- [ ] FPKM matrix generated (length-normalized)
- [ ] TMM normalization factors within a reasonable range (0.5-2.0 preferred)
- [ ] `expression_tmm_fpkm_matrix.csv` produced for heatmaps/ssGSEA
- [ ] Raw counts matrix retained (pydeseq2 DEA must use integer counts)

### After DE + Enrichment

- [ ] pydeseq2 DE results exist with significant gene count > 0
- [ ] Enrichment uses the correct background gene set (expressed genes only)
- [ ] Gene ID mapping strategy for non-model organisms recorded

### Final completeness

- [ ] Full-pipeline logs traceable (log file for each step)
- [ ] Key intermediate file paths recorded in a tracking table
- [ ] Visualization figures properly scaled and annotated
