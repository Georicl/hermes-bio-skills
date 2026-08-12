---
name: variant-annotation
description: >
  Use when annotating VCF variants with functional effects using SnpEff (primary)
  or VEP (optional). Covers database download for model organisms and custom
  database build from GFF/GTF for non-model organisms, effect annotation,
  and affected-gene extraction for downstream enrichment analysis.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [variant-annotation, snpeff, vep, vcf, functional-effect, non-model-organism]
    related_skills: [variant-calling, reads-alignment, pathway-enrichment, pysam, functional-annotation]
---

# Variant Annotation: VCF Functional Effect (SnpEff)

## Overview

对变异检测产出的 VCF 进行功能注释，判断每个位点的变异效应（同义/错义/移码/剪接位点/上游/下游/基因间区等）。核心工具 **SnpEff**（轻量、支持非模式物种自定义数据库构建），**VEP** 为可选替代（模式物种、需要 Ensembl 生态时）。

- 输入：VCF（来自 `variant-calling` 的过滤后输出）
- 输出：带 ANN 字段的注释 VCF + 效应分类统计 + 受影响基因列表

注释后的受影响基因列表可直接作为 `pathway-enrichment` / `functional-annotation` 的输入，实现"变异 → 基因 → 功能"链路。

## When to Use

- 变异检测完成后需要注释功能效应
- 需要提取受影响基因列表用于下游富集分析
- 非模式物种已有 GFF/GTF 注释文件（自建 SnpEff 数据库）

**不适用于：**
- 变异检测本身（使用 `variant-calling`）
- 群体遗传分析（使用 `population-genetics`）
- 基因/转录本层面的功能注释（使用 `functional-annotation`）

## Installation

```bash
mamba create -n variant-annotation -y \
  -c bioconda -c conda-forge \
  snpeff snpsift bcftools tabix
mamba activate variant-annotation

# 验证
snpEff -version

# VEP（可选，仅模式物种需要时）
# mamba install -c bioconda ensembl-vep
```

## 数据库准备

### Mode A — 模式物种（下载现成数据库）

```bash
# 列出可用数据库（含基因组版本）
snpEff databases | grep -iE "GRCh38|GRCm39" | head -5

# 下载并安装（如人类 GRCh38.105）
snpEff download GRCh38.105 -v
```

### Mode B — 非模式物种（从 GFF/GTF 自建，推荐）

```bash
# 1. 在 snpEff.config 中添加物种定义（追加到配置文件末尾）：
#    # 物种名使用小写，避免与现成数据库冲突
#    sp.{species_name}.genome : {species_name}

# 2. 构建数据库（GFF3 用 -gff3；GTF 用 -gtf22）
snpEff build -gff3 -v {species_name}
```

> **自建要求**：FASTA 与 GFF/GTF 的序列 ID 必须**完全一致**。
> 构建前用 `grep "^>" {genome}.fa` 与 GFF 第 1 列逐条核对；
> 不一致时用 `seqkit replace` 统一命名。

## Input

| 参数 | 说明 |
|------|------|
| `input_vcf` | 待注释 VCF（建议为 variant-calling 过滤后输出） |
| `database` | SnpEff 数据库名（Mode A: 如 `GRCh38.105`；Mode B: 自定义 `{species_name}`） |
| `genome` | 参考基因组 FASTA（Mode B 构建数据库时需要） |
| `annotation_gff` | GFF/GTF 注释文件（Mode B 构建数据库时需要） |
| `output_dir` | 输出目录 |
| `threads` | 线程数（SnpEff 使用 `-t`） |

## Output

```
output_dir/
├── {sample}.ann.vcf.gz          ← 注释 VCF（INFO/ANN 字段）
├── {sample}.ann.vcf.gz.tbi      ← 索引
├── snpEff_summary.html          ← 效应分类统计（变异类型/影响级别/功能类别）
├── snpEff_genes.txt             ← 基因级影响统计
└── affected_genes.tsv           ← 受影响基因列表（下游富集输入）
```

### ANN 字段格式（`|` 分隔，共 16 个子字段）

```
Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type |
Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA_pos |
cds_pos | aa_pos | Distance | ERRORS
```

> 常用子字段：**Gene_Name（第 4 个）**、**Gene_ID（第 5 个）**、Annotation（第 2 个）。

## One-Shot Recipe

### 1. 运行注释

```bash
snpEff ann -v -t {threads} {database} {input_vcf} \
  > {output_dir}/{sample}.ann.vcf

# 压缩 + 索引
bgzip {output_dir}/{sample}.ann.vcf
tabix -p vcf {output_dir}/{sample}.ann.vcf.gz
```

### 2. 提取受影响基因列表（供 pathway-enrichment 使用）

```bash
# ANN 第 4 字段 = Gene_Name；过滤基因间区/内含子等中性变异，保留功能影响位点的基因
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%ANN\n' {output_dir}/{sample}.ann.vcf.gz \
  | awk -F'\t' '{split($5,a,"|");
                 if (a[2] != "intergenic_region" && a[2] != "intron_variant" \
                     && a[2] != "upstream_gene_variant" && a[2] != "downstream_gene_variant")
                   print a[4]}' \
  | sort -u > {output_dir}/affected_genes.tsv

wc -l {output_dir}/affected_genes.tsv
```

> 提取的基因列表在进入 `pathway-enrichment` 前需完成 ID 映射
> （模式物种用标准 ID；非模式物种参考 pathway-enrichment 的 gene ID 映射章节）。

### 3. 效应统计摘要（可选）

```bash
# SnpEff 已生成 snpEff_summary.html；如需文本统计：
bcftools query -f '%ANN\n' {output_dir}/{sample}.ann.vcf.gz \
  | awk -F'|' '{print $2}' | sort | uniq -c | sort -rn | head -20
```

## Common Pitfalls

1. **数据库版本与参考基因组不匹配** → 变异坐标错位，注释全部无效。必须确认
   SnpEff 数据库版本与比对/变异检测所用的 FASTA 版本一致（如 GRCh38.105 ↔ hg38）
2. **Mode B 构建失败（序列名不一致）** → FASTA 头与 GFF 序列名必须完全一致；
   构建前逐条核对，不一致用 `seqkit replace` 统一
3. **ANN 字段解析错误** → ANN 为 `|` 分隔 16 字段；Gene_Name 是第 4 个、
   Gene_ID 是第 5 个，用 `split($5,a,"|")` 时注意 awk 的转义
4. **未过滤 VCF 直接注释** → 建议先使用 variant-calling 的 hard filtering 产出，
   否则噪声位点淹没功能变异信号
5. **内存不足** → SnpEff 为 Java 应用，大基因组加 JVM 堆：`java -Xmx8g -jar snpEff.jar`
   或设置 `SNPEFF_JAVA_OPTS`
6. **高杂合物种注释量大** → 数百万位点注释耗时较长，用 `-t {threads}` 并行；
   非模式物种建议只注释过滤后的位点集

## Verification Checklist

- [ ] 注释 VCF 的 INFO/ANN 字段存在且可解析（`bcftools query -f '%ANN'` 非空）
- [ ] `snpEff_summary.html` 已生成，变异类型分布合理（错义/同义比例符合预期）
- [ ] 抽查已知位点（如已知致病/关键基因变异）注释正确
- [ ] `affected_genes.tsv` 已提取且非空
- [ ] 数据库名称与版本已记录（供结果可重复）
- [ ] 注释 VCF 已 bgzip + tabix 索引
