---
name: dna-seq
description: >
  Use when performing DNA-seq WGS analysis: alignment of FASTQ to reference genome
  and variant calling. Two-step workflow: dna-seq-align (QC + BWA-MEM2) then
  dna-seq-vc (post-alignment processing + variant calling).
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, wgs, alignment, variant-calling, bwa-mem2, gatk]
    related_skills: [dna-seq-align, dna-seq-vc, dna-seq-cq]
---

# DNA-seq: Alignment + Variant Calling

## Overview

DNA-seq WGS的变异分析包含两个核心步骤：

| Step | Skill | Input | Output | Key Tool |
|------|-------|-------|--------|----------|
| 1 | `dna-seq-align` | raw FASTQ | sorted BAM | BWA-MEM2 |
| 2 | `dna-seq-vc` | sorted BAM | VCF/GVCF | GATK HaplotypeCaller / DeepVariant |

## When to Use

- 需要对 DNA 测序数据进行比对和变异检测
- 全基因组测序（WGS）、全外显子测序（WES）均适用

**不适用于：**
- RNA-seq（使用 `rna-seq-*` 系列 skill）
- 已有排序 BAM，直接从变异检测开始（使用 `dna-seq-vc`）

## Data Bus: sample_info.csv

`sample_info.csv` 是流程的数据总线，位于 `output_dir/` 根目录。

- `dna-seq-align` 追加列：`bam_data`、`align_rate`、`align_status`
- `dna-seq-vc` 追加列：`vcf_data`、`vc_status`

## Sub-skills

- **`dna-seq-align`**：BWA-MEM2 比对
- **`dna-seq-vc`**：Post-alignment 处理 + Variant Calling
- **`dna-seq-cq`**（可选）：CQ 性别特异区分析（需雌雄配对 BAM）

## Common Pitfalls

1. **BAM 未坐标排序** → `dna-seq-vc` 要求输入为坐标排序 BAM
2. **VCF 样本名与 BAM RG 不一致** → 确保 `@RG SM:<sample_name>` 与 sample_info.csv 中的 sample_name 匹配

## Verification Checklist

- [ ] `sample_info.csv` 存在于 output_dir
- [ ] 每行样本含 `bam_data` 和 `align_status`
- [ ] 变异检测完成后含 `vcf_data` 和 `vc_status`
