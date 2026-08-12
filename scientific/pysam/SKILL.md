---
name: pysam
description: >
  Use when working with BAM/CRAM/SAM alignment files or VCF/BCF variant files in Python.
  Covers read counting, coverage calculation, pileup analysis, variant filtering, and
  region extraction via the pysam htslib wrapper. Critical for non-model aquatic species
  with de novo assembled genomes and high heterozygosity.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [pysam, bam, vcf, htslib, alignment, variant, aquatic-genomics]
    related_skills: [biopython, pydeseq2, bulk-rnaseq, variant-calling, population-genetics, population-genomics-pipeline]
---

# pysam: Alignment & Variant File Processing for High-Throughput Sequencing

## Overview

pysam is the Python wrapper of htslib, providing efficient read/write interfaces
for SAM/BAM/CRAM alignment files and VCF/BCF variant files. It supports indexed
queries, region extraction, read counting, coverage computation, pileup analysis,
and variant site filtering — the core tool for processing NGS data in Python
bioinformatics pipelines.

pysam is especially prominent in aquatic non-model organism research: many
aquatic species (e.g. shrimp, oyster, sea cucumber) lack high-quality reference
genomes, and researchers typically rely on de novo assembled genomes or
transcriptomes as references. The contig naming, chromosome structure, and
annotation level of these references differ greatly from model organisms.
Moreover, aquatic species generally have **high heterozygosity** (e.g. Pacific
oyster up to 4-5%), adding challenges to variant detection and read counting.
pysam's flexible API adapts well to these non-standard scenarios.

## When to Use

- Reading, filtering, or counting reads in BAM/CRAM/SAM alignment files
- Computing sequencing coverage/depth per gene or region
- Read counting from BAM (preparing count matrices for DE analysis)
- Pileup analysis to obtain per-position base composition and variant information
- Reading, filtering, or counting VCF/BCF variant files
- Assessing alignment quality against de novo assembled references
- Extracting alignment information for specific genomic regions (e.g. candidate gene intervals)

**Not suitable for:**
- Sequence alignment itself (use HISAT2 / STAR / BWA-MEM2)
- Variant calling workflows (use GATK / bcftools / FreeBayes)
- Raw FastQ QC (use fastp / FastQC)
- Differential expression analysis (use pydeseq2)

## Installation

```bash
# 推荐通过 pip 安装（会自动编译 htslib）
pip install pysam

# 或通过 conda 安装（推荐，避免编译问题）
conda install -c bioconda pysam

# 验证安装
python -c "import pysam; print(pysam.__version__)"

# 如需 SAM/BAM 索引功能，确保 samtools 可用
# macOS
brew install samtools

# Ubuntu/Debian
sudo apt-get install samtools

# 或通过 conda
conda install -c bioconda samtools
```

## Workflow

### Step 1. Opening BAM files and basic statistics

```python
import pysam

# 打开 BAM 文件（自动检测索引 .bai）
bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# 基本统计信息
print(f"参考序列数: {bam.nreferences}")
print(f"总比对 reads: {bam.mapped:,}")
print(f"未比对 reads: {bam.unmapped:,}")
print(f"比对率: {bam.mapped / (bam.mapped + bam.unmapped):.2%}")

# 查看参考序列列表
for i, name in enumerate(bam.references):
    length = bam.lengths[i]
    if length > 10000:  # 只看 > 10kb 的 contig
        print(f"  {name}: {length:,} bp")

bam.close()
```

### Step 2. Region-based read extraction

```python
import pysam

bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# 提取特定区域的 reads
region_reads = []
for read in bam.fetch("NODE_1_length_54321_cov_45.6", 1000, 5000):
    # 过滤：只保留比对质量 >= 20 的 primary alignment
    if read.mapping_quality >= 20 and not read.is_secondary:
        region_reads.append(read)

print(f"区域内高质量 reads: {len(region_reads)}")

# 统计正负链分布（链特异性文库需关注）
forward = sum(1 for r in region_reads if not r.is_reverse)
reverse = len(region_reads) - forward
print(f"正链: {forward}, 负链: {reverse}")

bam.close()
```

### Step 3. Coverage / Depth computation

```python
import pysam
import numpy as np

bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# 方法一：使用 count_coverage（高效，适合已知区域）
# 返回 (A, C, G, T) 四个 numpy 数组，每个位置一个计数
contig = "NODE_1_length_54321_cov_45.6"
start, end = 0, 10000
a, c, g, t = bam.count_coverage(contig, start, end, quality_threshold=20)

# 计算每个位置的总覆盖深度
depth = np.array(a) + np.array(c) + np.array(g) + np.array(t)
print(f"区域 {contig}:{start}-{end}")
print(f"  平均深度: {depth.mean():.1f}x")
print(f"  最大深度: {depth.max()}x")
print(f"  覆盖度 (>0): {(depth > 0).sum() / len(depth):.2%}")

# 方法二：全基因组覆盖度统计（使用 samtools depth 的 pysam 等价操作）
# 适用于 de novo 组装的基因组组装质量评估
def contig_avg_depth(bamfile, contig_name):
    """计算单个 contig 的平均覆盖深度。"""
    total_bases = 0
    total_depth = 0
    for col in bamfile.pileup(contig_name, min_base_quality=20):
        total_bases += 1
        total_depth += col.nsegments
    if total_bases == 0:
        return 0.0
    return total_depth / total_bases

avg = contig_avg_depth(bam, "NODE_1_length_54321_cov_45.6")
print(f"Contig 平均深度: {avg:.1f}x")

bam.close()
```

### Step 4. Read Counting (preparing count matrices for DE analysis)

```python
import pysam
import pandas as pd

# 从 BED 文件提取基因区间
genes = pd.read_csv("gene_regions.bed", sep="\t",
                     names=["contig", "start", "end", "gene_id"])

# 构建基因区间索引
gene_counts = {gene_id: 0 for gene_id in genes["gene_id"]}

bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

for _, gene in genes.iterrows():
    # 统计落在每个基因区间的 reads
    for read in bam.fetch(gene["contig"], gene["start"], gene["end"]):
        # 过滤条件：
        # 1. 比对质量 >= 10
        # 2. 非 secondary / supplementary alignment
        # 3. 非 PCR 重复
        if (read.mapping_quality >= 10
                and not read.is_secondary
                and not read.is_supplementary
                and not read.is_duplicate):
            gene_counts[gene["gene_id"]] += 1

# 转换为 DataFrame
count_df = pd.DataFrame.from_dict(gene_counts, orient="index", columns=["count"])
count_df.index.name = "gene_id"
count_df.to_csv("raw_counts.csv")
print(f"基因数: {len(count_df)}")
print(f"总 reads: {count_df['count'].sum():,}")

# 查看 counts 分布（评估是否有足够深度）
print(count_df.describe())

bam.close()
```

### Step 5. VCF variant file processing

```python
import pysam

# 打开 VCF/BCF 文件
vcf = pysam.VariantFile("variants.vcf.gz", "r")

# 查看 header 信息
print(f"样本数: {len(vcf.samples)}")
print(f"样本名: {list(vcf.samples)}")
print(f"Contigs: {list(vcf.header.contigs)[:5]}...")  # 前 5 个

# 遍历变异位点，按条件过滤
filtered_variants = []
for record in vcf.fetch():
    # 过滤条件（高杂合度物种的 SNP 过滤）
    # 1. 仅保留 SNP（排除 INDEL）
    is_snp = all(len(ref) == 1 and len(alt) == 1
                 for ref in [record.ref] for alt in record.alts)
    if not is_snp:
        continue

    # 2. 质量值过滤
    if record.qual is not None and record.qual < 30:
        continue

    # 3. 检查样本基因型（以第一个样本为例）
    sample = list(vcf.samples)[0]
    genotype = record.samples[sample]["GT"]
    if genotype == (None, None):  # 跳过缺失基因型
        continue

    # 4. 深度过滤
    dp = record.samples[sample].get("DP", 0)
    if dp < 5:
        continue

    filtered_variants.append({
        "chrom": record.chrom,
        "pos": record.pos,
        "ref": record.ref,
        "alt": record.alts[0] if record.alts else ".",
        "qual": record.qual,
        "gt": "/".join(str(g) if g is not None else "." for g in genotype),
        "dp": dp,
    })

print(f"过滤后 SNP 数: {len(filtered_variants)}")

# 统计杂合/纯合比例
het_count = sum(1 for v in filtered_variants if len(set(v["gt"].split("/"))) > 1)
hom_count = len(filtered_variants) - het_count
print(f"杂合: {het_count} ({het_count/len(filtered_variants):.1%})")
print(f"纯合: {hom_count} ({hom_count/len(filtered_variants):.1%})")

vcf.close()
```

### Step 6. Multi-sample count matrix construction (RNA-seq scenario)

```python
import pysam
import pandas as pd
import os

# 读取基因区间
genes = pd.read_csv("gene_regions.bed", sep="\t",
                     names=["contig", "start", "end", "gene_id"])

# 定义样本 BAM 文件列表
sample_bams = {
    "control_1": "control_1.bam",
    "control_2": "control_2.bam",
    "control_3": "control_3.bam",
    "treated_1": "treated_1.bam",
    "treated_2": "treated_2.bam",
    "treated_3": "treated_3.bam",
}

# 构建 count 矩阵
count_matrix = pd.DataFrame(index=genes["gene_id"])

for sample_name, bam_path in sample_bams.items():
    counts = {}
    bam = pysam.AlignmentFile(bam_path, "rb")

    for _, gene in genes.iterrows():
        count = 0
        for read in bam.fetch(gene["contig"], gene["start"], gene["end"]):
            # 链特异性文库需注意 read.is_reverse 与基因链方向的关系
            if (read.mapping_quality >= 10
                    and not read.is_secondary
                    and not read.is_supplementary):
                count += 1
        counts[gene["gene_id"]] = count

    count_matrix[sample_name] = counts
    bam.close()
    print(f"  {sample_name} 计数完成")

# 保存 count 矩阵（整数类型，可直接用于 PyDESeq2）
count_matrix = count_matrix.astype(int)
count_matrix.to_csv("expression_raw_matrix.csv")
print(f"矩阵维度: {count_matrix.shape[0]} 基因 x {count_matrix.shape[1]} 样本")
```

### Step 7. Pileup analysis (per-position base statistics)

```python
import pysam

bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# Pileup 可获取每个位置的碱基覆盖详情
# 适用于验证候选 SNP 位点或检查编辑位点
target_contig = "NODE_5_length_12345_cov_30.2"
target_start, target_end = 5000, 5050

print(f"Pileup: {target_contig}:{target_start}-{target_end}")
for pileup_col in bam.pileup(target_contig, target_start, target_end,
                              min_base_quality=20,
                              min_mapping_quality=20):
    bases = [read.alignment.query_sequence[read.query_position]
             for read in pileup_col.pileups
             if read.query_position is not None]
    # 统计各位点碱基组成
    if len(bases) >= 5:  # 最少 5 条 reads 覆盖
        from collections import Counter
        base_counts = Counter(bases)
        print(f"  pos={pileup_col.reference_pos}  "
              f"depth={pileup_col.n}  "
              f"bases={dict(base_counts)}")

bam.close()
```

## Common Pitfalls

1. **BAM file missing index (.bai)** → create the index with
   `pysam.index("file.bam")` or `samtools index file.bam`. Both `fetch()` and
   `count_coverage()` require an index.

2. **Special characters in de novo contig names** → contig names may contain
   `|`, `:` and other characters that break `fetch()` parsing. Replace special
   characters with underscores during preprocessing.

3. **High heterozygosity lowers mapping quality** → aquatic species (e.g.
   oyster, shrimp) have high heterozygosity; reads in highly similar homologous
   regions get lower mapping quality. Do not set the MQ threshold too high
   (10-20 recommended instead of 30).

4. **pileup extremely slow on large regions** → `pileup()` walks column by
   column and is impractical genome-wide. Use `count_coverage()` or
   `samtools depth` for large-region coverage statistics.

5. **record.alts may be None in VCF** → check for None or an empty tuple before
   accessing `record.alts[0]`, otherwise IndexError.

6. **Duplicate counting in read counting** → a read spanning multiple gene
   intervals is counted multiple times. Use `featureCounts` or `htseq-count` for
   overlap handling; simple pysam counting suits non-overlapping gene intervals.

7. **CRAM files need the reference sequence** → specify `reference_filename`
   when opening CRAM files, otherwise decoding fails.

## Verification Checklist

- [ ] BAM file indexed (.bai) and `pysam.AlignmentFile` opens normally
- [ ] Filter conditions (mapping quality, secondary/supplementary/duplicate) set correctly
- [ ] All values in the count matrix are **integers** (not floats), usable directly by PyDESeq2
- [ ] Variant site count after VCF filtering reasonable (check het/hom ratio)
- [ ] Coverage results cross-validated against `samtools depth`
- [ ] de novo contig names contain no special characters that `fetch()` cannot parse
