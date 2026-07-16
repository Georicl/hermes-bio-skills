---
name: pysam
description: >
  Use when working with BAM/CRAM/SAM alignment files or VCF/BCF variant files in Python.
  Covers read counting, coverage calculation, pileup analysis, variant filtering, and
  region extraction via the pysam htslib wrapper. Critical for non-model aquatic species
  with de novo assembled genomes and high heterozygosity.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [pysam, bam, vcf, htslib, alignment, variant, aquatic-genomics]
    related_skills: [biopython, pydeseq2, bulk-rnaseq]
---

# pysam: 高通量测序数据的比对文件与变异文件处理

## Overview

pysam 是 htslib 的 Python 封装，提供了对 SAM/BAM/CRAM 比对文件和 VCF/BCF 变异文件
的高效读写接口。它支持索引查询、区域提取、read counting、覆盖度计算、pileup 分析
以及变异位点过滤等操作，是 Python 生物信息学流程中处理二代测序数据的核心工具。

在水产非模式生物研究中，pysam 的应用场景尤为突出：许多水产物种（如对虾、牡蛎、
海参）缺乏高质量参考基因组，研究者通常依赖 de novo 组装的基因组或转录组作为参考。
这些参考序列的 contig 命名、染色体结构和注释水平与模式生物差异很大。此外，水产
物种普遍具有**高杂合度**（如太平洋牡蛎杂合度可达 4-5%），这给变异检测和 read
counting 带来额外挑战。pysam 灵活的 API 能够很好地适应这些非标准场景。

## When to Use

- 需要读取、过滤或统计 BAM/CRAM/SAM 比对文件中的 reads
- 需要按基因/区域计算测序覆盖度（coverage / depth）
- 需要从 BAM 中进行 read counting（为差异表达分析准备 count 矩阵）
- 需要执行 pileup 分析，获取每个位点的碱基组成和变异信息
- 需要读取、过滤或统计 VCF/BCF 变异文件
- 需要对 de novo 组装的参考序列进行比对质量评估
- 需要提取特定基因组区域（如候选基因区间）的比对信息

**不适用于：**
- 序列比对本身（使用 HISAT2 / STAR / BWA-MEM2 等工具）
- 变异检测流程（使用 GATK / bcftools / FreeBayes）
- 原始 FastQ 质控（使用 fastp / FastQC）
- 差异表达分析（使用 pydeseq2）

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

### Step 1. BAM 文件打开与基本统计

```python
import pysam

# 打开 BAM 文件（自动检测索引 .bai）
bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# 基本统计信息
print(f"参考序列数: {bam.nreferences}")
print(f"总比对 reads: {bam.mapped:,}")
print(f"未比对 reads: {bam.unmapped:,}")
print(f"比对率: {bam.mapped / (bam.mapped + bam.unmapped):.2%}")

# 查看参考序列（contig）列表
# 非模式物种 de novo 组装通常有大量 contig
for i, name in enumerate(bam.references):
    length = bam.lengths[i]
    if length > 10000:  # 只看 > 10kb 的 contig
        print(f"  {name}: {length:,} bp")

bam.close()
```

### Step 2. 按区域提取 reads

```python
import pysam

bam = pysam.AlignmentFile("aligned_reads.bam", "rb")

# 提取特定区域的 reads（如某个候选基因所在的 contig 区段）
# 非模式物种的 contig 名称通常类似 "NODE_1_length_54321_cov_45.6"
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

### Step 3. 覆盖度（Coverage / Depth）计算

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
        total_depth += col.get_num_aligned()
    if total_bases == 0:
        return 0.0
    return total_depth / total_bases

avg = contig_avg_depth(bam, "NODE_1_length_54321_cov_45.6")
print(f"Contig 平均深度: {avg:.1f}x")

bam.close()
```

### Step 4. Read Counting（为差异表达分析准备 count 矩阵）

```python
import pysam
import pandas as pd

# 从 GFF/GTF 提取基因区间（此处使用预处理的 BED 格式）
# 非模式物种通常没有标准 GFF，需要自行从注释结果提取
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

### Step 5. VCF 变异文件处理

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
    # 过滤条件（适合高杂合度水产物种的 SNP 过滤）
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

# 统计杂合/纯合比例（水产物种杂合度高，杂合 SNP 比例是重要指标）
het_count = sum(1 for v in filtered_variants if len(set(v["gt"].split("/"))) > 1)
hom_count = len(filtered_variants) - het_count
print(f"杂合: {het_count} ({het_count/len(filtered_variants):.1%})")
print(f"纯合: {hom_count} ({hom_count/len(filtered_variants):.1%})")

vcf.close()
```

### Step 6. 多样本 count 矩阵构建（RNA-seq 场景）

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

### Step 7. Pileup 分析（位点级别碱基统计）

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

1. **BAM 文件缺少索引 (.bai)** → 使用 `pysam.index("file.bam")` 或
   `samtools index file.bam` 创建索引。`fetch()` 和 `count_coverage()` 都要求索引存在。

2. **de novo 组装 contig 名称含特殊字符** → contig 名中可能含 `|`、`:` 等字符，
   在 `fetch()` 调用时导致解析错误。预处理时将特殊字符替换为下划线。

3. **高杂合度导致 mapping quality 偏低** → 水产物种（如牡蛎、对虾）杂合度高，
   reads 在高度相似的同源区域 mapping quality 会降低。不要将 MQ 阈值设得过高
   （推荐 10-20 而非 30）。

4. **pileup 在大区域上极慢** → `pileup()` 逐列遍历，对全基因组不现实。
   大区域覆盖度统计使用 `count_coverage()` 或 `samtools depth`。

5. **VCF 中 record.alts 可能为 None** → 访问 `record.alts[0]` 前先检查是否为 None
   或空元组，否则 IndexError。

6. **read counting 时重复计数** → 一个 read 如果跨越多个基因区间会被多次计数。
   使用 `featureCounts` 或 `htseq-count` 处理 overlap 问题；pysam 简单计数适合
   非重叠基因区间。

7. **CRAM 文件需要参考序列** → 打开 CRAM 文件时需指定 `reference_filename` 参数，
   否则无法解码。

## Verification Checklist

- [ ] BAM 文件已有索引文件（.bai），`pysam.AlignmentFile` 可正常打开
- [ ] 过滤条件（mapping quality、secondary/supplementary/duplicate）已正确设置
- [ ] count 矩阵中所有值为**整数**（非浮点），可直接用于 PyDESeq2
- [ ] VCF 过滤后的变异位点数量合理（检查杂合/纯合比例）
- [ ] 覆盖度计算结果与 `samtools depth` 交叉验证一致
- [ ] de novo contig 名称不含 `fetch()` 无法解析的特殊字符
