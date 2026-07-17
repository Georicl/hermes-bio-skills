---
name: variant-calling
description: >
  Use when performing SNP/INDEL variant calling from aligned sequencing data (BAM/CRAM).
  Covers GATK4 HaplotypeCaller, bcftools mpileup, FreeBayes, and DeepVariant workflows,
  VCF hard filtering, multi-sample merging, and non-model organism considerations for
  high-heterozygosity aquatic species with de novo assembled references.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [variant-calling, gatk, bcftools, freebayes, deepvariant, snp, indel, vcf]
    related_skills: [pysam, population-genetics, polars]
---

# Variant Calling: SNP/INDEL Detection

## Overview

变异检测（Variant Calling）是从比对后的 BAM/CRAM 文件中识别 SNP 和 INDEL 的核心流程。
本技能覆盖四种主流变异检测工具的使用场景与操作方式，并针对非模式水产物种的特殊需求
（高杂合度、de novo 组装参考基因组、无已知变异数据库）提供适配策略。

**核心工具对比：**

| 工具 | 原理 | 优势 | 典型场景 |
|------|------|------|----------|
| GATK4 HaplotypeCaller | 局部组装 + PairHMM | 业界标准，二倍体最优 | 标准二倍体，高质量参考 |
| bcftools mpileup + call | 贝叶斯基因型似然 | 轻量快速，依赖少 | 快速探索，大批量样本 |
| FreeBayes | 基于单倍型的贝叶斯推断 | 支持任意倍性 | 混合池测序，多倍体 |
| DeepVariant | 深度学习（CNN） | 准确率最高 | 追求精度，样本数较少 |

**非模式水产物种的挑战：**
- 高杂合度（牡蛎 4-5%，对虾 ~2%），导致大量杂合位点
- de novo 组装的参考基因组使用非标准 contig 命名（如 `NODE_1_length_54321`）
- 无已知变异数据库（dbSNP），无法使用 VQSR，只能依赖 hard filtering
- 参考基因组质量参差不齐，contig 数量多、scaffold 碎片化

## When to Use

- 需要从 BAM/CRAM 文件中检测 SNP 和 INDEL
- 需要对 VCF 文件进行质量过滤（hard filtering）
- 需要合并多个样本的变异结果（joint calling / merge）
- 需要为群体遗传学分析准备高质量的变异数据集
- 需要选择合适的变异检测工具（基于物种倍性、样本量、精度需求）

**不适用于：**
- 序列比对（使用 BWA-MEM2 / HISAT2 / STAR）
- 原始 FastQ 质控（使用 fastp / FastQC）
- 变异注释与功能预测（使用 SnpEff / VEP / ANNOVAR）
- 群体遗传学下游分析（使用 population-genetics 技能）
- VCF 文件的 Python 读取与统计（使用 pysam 技能）

## Installation

```bash
# 统一环境安装（推荐 mamba，速度快）
mamba create -n variant-calling \
  -c bioconda -c conda-forge \
  gatk4 bcftools freebayes samtools \
  deepvariant picard python=3.10

# 激活环境
mamba activate variant-calling

# 验证各工具
gatk --version
bcftools --version
freebayes --version
samtools --version

# DeepVariant 单独验证（依赖 TensorFlow）
# 推荐使用 Docker 方式，避免 CUDA 版本冲突
# docker pull gcr.io/deepvariant-docker/deepvariant
```

## Workflow

### Step 1. 输入验证（BAM + 参考基因组）

```bash
# 参考基因组建立索引
samtools faidx reference.fasta

# 如果参考基因组含非标准 contig 名（de novo 组装常见），
# 需要清理特殊字符（保留 [A-Za-z0-9_.-]）
# 用 seqkit 或 sed 预处理
sed -E 's/>[^[:space:]]+/\0/' reference.fasta > reference_clean.fasta
samtools faidx reference_clean.fasta

# 验证 BAM 文件完整性
samtools quickcheck sample.bam

# 确保 BAM 已排序且有索引
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam

# 检查 BAM header 中的参考序列是否与 FASTA 一致
samtools view -H sample.sorted.bam | grep "@SQ"
```

```python
import pysam

# Python 验证：BAM 与参考基因组的一致性
bam = pysam.AlignmentFile("sample.sorted.bam", "rb")
ref = pysam.FastaFile("reference.fasta")

bam_contigs = set(bam.references)
ref_contigs = set(ref.references)

# 检查 contig 名称是否匹配
mismatch = bam_contigs - ref_contigs
if mismatch:
    print(f"警告：BAM 中有 {len(mismatch)} 个 contig 不在参考基因组中")
    for c in list(mismatch)[:5]:
        print(f"  {c}")
else:
    print("BAM 与参考基因组 contig 一致")

print(f"比对率: {bam.mapped / (bam.mapped + bam.unmapped):.2%}")
bam.close()
ref.close()
```

### Step 2. 预处理（GATK 专用流程）

```bash
# 标记 PCR 重复（GATK 流程必须）
gatk MarkDuplicates \
  -I sample.sorted.bam \
  -O sample.dedup.bam \
  -M sample.dup_metrics.txt

samtools index sample.dedup.bam

# 碱基质量重校准（BQSR）
# 无已知变异数据库时，先用一轮宽松 calling 生成初始 SNP 集
# 再用该 SNP 集作为 known-sites 进行 BQSR

# 第一轮宽松 calling（生成初始 SNP 集）
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.dedup.bam \
  -O initial_variants.vcf.gz \
  --native-pair-hmm-threads 8

# 过滤高质量 SNP 作为 known-sites
gatk SelectVariants \
  -V initial_variants.vcf.gz \
  --select-type-to-include SNP \
  -O known_sites.vcf.gz

gatk VariantFiltration \
  -V known_sites.vcf.gz \
  --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0" \
  --filter-name "BQSR_FILTER" \
  -O known_sites.filtered.vcf.gz

# BQSR 模型构建
gatk BaseRecalibrator \
  -R reference.fasta \
  -I sample.dedup.bam \
  --known-sites known_sites.filtered.vcf.gz \
  -O recal_data.table

# 应用重校准
gatk ApplyBQSR \
  -R reference.fasta \
  -I sample.dedup.bam \
  --bqsr-recal-file recal_data.table \
  -O sample.recal.bam

samtools index sample.recal.bam
```

### Step 3. 变异检测（按场景选择工具）

#### 3a. GATK HaplotypeCaller（标准二倍体，推荐）

```bash
# GVCF 模式（推荐，便于后续多样本联合分型）
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.recal.bam \
  -O sample.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads 8

# 非高杂合度物种的默认参数即可
# 高杂合度物种（如牡蛎）需调整：
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.recal.bam \
  -O sample_het.g.vcf.gz \
  -ERC GVCF \
  --heterozygosity 0.04 \
  --native-pair-hmm-threads 8
```

#### 3b. bcftools mpileup + call（快速探索）

```bash
# 轻量级流程，适合大批量样本快速筛查
bcftools mpileup \
  -f reference.fasta \
  -q 20 -Q 20 \
  --annotate FORMAT/AD,FORMAT/ADF,FORMAT/ADR,INFO/AD \
  sample.sorted.bam \
  | bcftools call \
    -mv \
    --ploidy 2 \
    -Oz -o sample.bcftools.vcf.gz

# 建立索引
bcftools index sample.bcftools.vcf.gz

# 多样本并行（GNU parallel）
# parallel -j 8 'bcftools mpileup -f ref.fasta -q 20 -Q 20 {} | bcftools call -mv -Oz -o {.}.vcf.gz' ::: *.bam
```

#### 3c. FreeBayes（混合池 / 多倍体）

```bash
# 混合池测序（pool-seq），如 30 个个体混合
freebayes \
  -f reference.fasta \
  --pooled-discrete \
  --ploidy 60 \
  sample_pool.bam \
  > sample_pool.freebayes.vcf

# 多倍体物种（如四倍体）
freebayes \
  -f reference.fasta \
  --ploidy 4 \
  sample.bam \
  > sample.freebayes.vcf

# 普通二倍体
freebayes \
  -f reference.fasta \
  --min-alternate-count 3 \
  --min-mapping-quality 20 \
  --min-base-quality 20 \
  sample.bam \
  > sample.freebayes.vcf

# 压缩并建索引
bgzip sample.freebayes.vcf
bcftools index sample.freebayes.vcf.gz
```

#### 3d. DeepVariant（深度学习，最高精度）

```bash
# 推荐使用 Docker 运行
# 需要根据物种选择正确的模型（WGS / WES / PacBio）
docker run \
  -v "${PWD}":"/data" \
  gcr.io/deepvariant-docker/deepvariant \
  /opt/deepvariant/bin/run_deepvariant.wgs \
  --model_type=WGS \
  --ref="/data/reference.fasta" \
  --reads="/data/sample.sorted.bam" \
  --output_vcf="/data/sample.deepvariant.vcf.gz" \
  --num_shards=8

# Singularity 方式（HPC 集群常用）
singularity exec deepvariant.sif \
  /opt/deepvariant/bin/run_deepvariant.wgs \
  --model_type=WGS \
  --ref=reference.fasta \
  --reads=sample.sorted.bam \
  --output_vcf=sample.deepvariant.vcf.gz \
  --num_shards=8
```

### Step 4. VCF Hard Filtering

```bash
# GATK SNP hard filtering
gatk VariantFiltration \
  -V sample.g.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 60.0" --filter-name "FS60" \
  --filter-expression "MQ < 40.0" --filter-name "MQ40" \
  --filter-expression "MQRankSum < -12.5" --filter-name "MQRS" \
  --filter-expression "ReadPosRankSum < -8.0" --filter-name "RPRS" \
  -O sample.filtered.vcf.gz

# GATK INDEL hard filtering
gatk VariantFiltration \
  -V sample.g.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 200.0" --filter-name "FS200" \
  --filter-expression "ReadPosRankSum < -20.0" --filter-name "RPRS" \
  -O sample.indel.filtered.vcf.gz
```

```python
import pysam

# Python 精细过滤（适用于高杂合度物种的自定义策略）
vcf_in = pysam.VariantFile("sample.filtered.vcf.gz", "r")
vcf_out = pysam.VariantFile("sample.final.vcf.gz", "w", header=vcf_in.header)

passed, filtered_out = 0, 0
for record in vcf_in:
    # 跳过被 GATK 标记为低质量的位点
    filt = record.filter
    if len(filt) > 0 and list(filt)[0] != "PASS":
        filtered_out += 1
        continue

    # 深度过滤（按样本）
    sample = list(vcf_in.samples)[0]
    dp = record.samples[sample].get("DP", 0)
    if dp < 8 or dp > 200:
        filtered_out += 1
        continue

    # 基因型质量过滤
    gq = record.samples[sample].get("GQ", 0)
    if gq < 20:
        filtered_out += 1
        continue

    vcf_out.write(record)
    passed += 1

print(f"通过: {passed:,}")
print(f"过滤掉: {filtered_out:,}")
print(f"通过率: {passed / (passed + filtered_out):.2%}")

vcf_in.close()
vcf_out.close()
```

**高杂合度物种的放宽策略：**

| 过滤指标 | 标准阈值 | 高杂合度放宽阈值 | 说明 |
|----------|----------|-------------------|------|
| QD | >= 2.0 | >= 1.0 | 杂合位点 QD 天然偏低 |
| FS | <= 60.0 | <= 80.0 | 高杂合度增加链偏向噪声 |
| MQ | >= 40.0 | >= 30.0 | reads 在高相似区 MQ 偏低 |
| MQRankSum | >= -12.5 | >= -15.0 | 允许更大的秩和偏差 |
| ReadPosRankSum | >= -8.0 | >= -10.0 | INDEL 附近读段位置偏移 |

### Step 5. 多样本合并

```bash
# 方法一：bcftools merge（适用于 bcftools / FreeBayes 输出）
bcftools merge \
  sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
  -Oz -o merged.vcf.gz

bcftools index merged.vcf.gz

# 方法二：GATK CombineGVCFs + GenotypeGVCFs（推荐用于 GATK GVCF）
gatk CombineGVCFs \
  -R reference.fasta \
  -V sample1.g.vcf.gz \
  -V sample2.g.vcf.gz \
  -V sample3.g.vcf.gz \
  -O cohort.combined.g.vcf.gz

gatk GenotypeGVCFs \
  -R reference.fasta \
  -V cohort.combined.g.vcf.gz \
  -O cohort.raw.vcf.gz

# 方法三：多样本联合分型（FreeBayes，直接输入 BAM 列表）
# 创建 BAM 列表文件
# echo -e "sample1.bam\nsample2.bam\nsample3.bam" > bam_list.txt
freebayes \
  -f reference.fasta \
  --bam-list bam_list.txt \
  > cohort.freebayes.vcf
```

```python
import pysam

# 合并后统计：检查各样本的缺失率
vcf = pysam.VariantFile("merged.vcf.gz", "r")
samples = list(vcf.samples)
missing_counts = {s: 0 for s in samples}
total_sites = 0

for record in vcf:
    total_sites += 1
    for s in samples:
        gt = record.samples[s]["GT"]
        if gt == (None,) or gt == (None, None):
            missing_counts[s] += 1

print(f"总位点数: {total_sites:,}")
for s in samples:
    miss_rate = missing_counts[s] / total_sites
    print(f"  {s}: 缺失率 {miss_rate:.2%} ({missing_counts[s]:,})")

vcf.close()
```

### 决策路由表

| 场景 | 推荐工具 | 关键参数 |
|------|----------|----------|
| 标准二倍体，高质量参考 | GATK HaplotypeCaller | GVCF 模式 + BQSR |
| 快速探索，大批量样本 | bcftools mpileup + call | `-q 20 -Q 20` |
| 混合池测序 / 多倍体 | FreeBayes | `--pooled-discrete --ploidy N` |
| 追求最高准确率 | DeepVariant | WGS 模型 + GPU |
| 高杂合度物种（牡蛎、对虾） | GATK + 放宽过滤 | `--heterozygosity 0.04` |
| HPC 集群，无 Docker | GATK 或 bcftools | Singularity 容器 |
| de novo 参考基因组 | bcftools（无需 BQSR） | 跳过 BQSR，直接 call |

## Common Pitfalls

1. **BQSR 需要已知变异数据库** → 非模式物种无 dbSNP 时，先做一轮宽松 calling
   生成初始 SNP 集，再用于 BQSR。如果参考基因组质量很差，跳过 BQSR 直接用
   bcftools 调用可能更可靠。

2. **GATK 要求标准染色体命名** → de novo 组装的 contig 名（如 `NODE_1_length_54321`）
   本身可用，但某些 GATK 版本对含 `_` 或特殊字符的 contig 处理有 bug。
   如遇到问题，使用 bcftools 作为替代。

3. **高杂合度导致 HaplotypeCaller 漏检** → 默认 `--heterozygosity 1e-3` 远低于
   牡蛎（4-5%）和对虾（~2%）的实际杂合度。必须用 `--heterozygosity` 参数调整，
   否则大量杂合位点会被错误过滤为纯合参考。

4. **FreeBayes 在大数据集上极慢** → FreeBayes 的时间复杂度随样本数增长较快。
   超过 20 个样本时考虑使用 `--use-best-n-alleles` 限制等位基因数，或切换到
   GATK / bcftools。

5. **DeepVariant 模型与测序平台不匹配** → WGS 模型不能用于 PacBio 数据，
   反之亦然。使用前确认 `--model_type` 与数据类型匹配（WGS / WES / PacBio）。

6. **bcftools merge 要求所有输入 VCF 有索引** → 合并前确保每个 VCF 都已
   `bcftools index`，否则报 "no index" 错误。

7. **多样本合并后缺失率高** → 不同 caller 对同一位点的检出灵敏度不同，
   合并时未检出的样本会被标记为缺失（`.`）。后续分析需设置合理的最大缺失率阈值
   （通常 10-30%）。

8. **INDEL 假阳性率远高于 SNP** → INDEL 检测本身噪声大，过滤时 FS 阈值应
   适当放宽（<=200），同时要求更高的深度支持（DP >= 10）。

9. **PCR 重复未标记** → 跳过 MarkDuplicates 会导致 PCR 扩增偏差被当作真实变异。
   所有 GATK / DeepVariant 流程必须先标记重复。bcftools 可通过 `-d` 参数调整。

## Verification Checklist

- [ ] 参考基因组已建立 samtools faidx 索引
- [ ] BAM 文件已排序（coordinate-sorted）且有 .bai 索引
- [ ] BAM header 中的 contig 名称与参考基因组 FASTA 一致
- [ ] PCR 重复已标记（MarkDuplicates），重复率合理（<20%）
- [ ] 变异检测结果数量在预期范围内（SNP 数 / 基因组大小 ≈ 预期杂合度）
- [ ] VCF hard filtering 后的通过率合理（通常 60-90%）
- [ ] 高杂合度物种已调整 `--heterozygosity` 参数和过滤阈值
- [ ] 多样本合并后各样本缺失率已统计，低于设定阈值
- [ ] 最终 VCF 已建立索引（bcftools index 或 tabix）
- [ ] 使用 pysam 或 bcftools stats 交叉验证过滤后 VCF 的基本统计
