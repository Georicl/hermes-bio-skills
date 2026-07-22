---
name: dna-seq-vc
description: Use when performing DNA-seq post-alignment processing and variant calling. Input: sorted BAM. Output: VCF/GVCF. Includes MarkDuplicates, BQSR, and HaplotypeCaller or DeepVariant.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, variant-calling, gatk, deepvariant, bqsr, vcf]
    related_skills: [dna-seq, dna-seq-align]
---

# DNA-seq Step 2: Post-alignment Processing + Variant Calling

## Overview

DNA-seq 流程的变异分析，对排序后 BAM 进行后处理并调用变异。

包含三个子步骤（按序执行）：
1. **MarkDuplicates**：标记重复 reads
2. **BQSR**（Base Quality Score Recalibration）：碱基质量校正
3. **Variant Calling**：变异检测（GATK HaplotypeCaller 或 DeepVariant）

最终输出 VCF/GVCF 文件。

## When to Use

- DNA-seq 流程第二步，承接 `dna-seq-align` 的 sorted BAM
- 从中间阶段开始（如果已有处理后 BAM，跳过 BQSR 直接做 variant calling）

**不适用于：**
- RNA-seq（使用 `rna-seq-*` 系列 skill）
- 已有 VCF，只需做过滤（直接使用 VQSR 或 hard filtering 工具）

## Data Bus: sample_info.csv

`sample_info.csv` 位于 `output_dir/` 根目录。

Variant Calling 步骤追加以下列：

| 列名 | 说明 |
|------|------|
| `vcf_data` | VCF/GVCF 文件路径 |
| `vc_status` | PASS / WARN / FAIL |

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `input_bam` | 排序后 BAM 路径（来自 align 步骤） |
| `sample_name` | 样本名称 |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `annotation` | BED 文件路径（可选，用于 targeted sequencing 限定区域） |
| `caller` | 变异检测工具：`haplotypecaller`（默认）或 `deepvariant` |
| `threads` | 最大线程数 |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `input_dir` | 包含多个样本子文件夹的根目录 |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `annotation` | BED 文件路径（可选） |
| `caller` | 变异检测工具 |
| `threads` | 最大线程数 |

批量模式从 `sample_info.csv` 读取 `bam_data` 列作为输入。

## Output

### 目录结构

```
output_dir/
├── sample_info.csv                    ← 数据总线（根目录）
├── vc/
│   ├── sample1_dedup.bam              ← MarkDuplicates 后的 BAM
│   ├── sample1_recal_data.table       ← BQSR 校正表
│   ├── sample1_recal.bam               ← BQSR 后的 BAM
│   ├── sample1.g.vcf.gz               ← HaplotypeCaller GVCF（如果有 gVCF 模式）
│   ├── sample1.g.vcf.gz.tbi           ← GVCF 索引
│   ├── sample1.vcf.gz                  ← 最终 VCF
│   ├── sample1_vc.log                  ← Variant calling 日志
│   └── sample1_dedup_metrics          ← MarkDuplicates 统计
└── ...
```

### sample_info.csv 示例（Variant Calling 完成后）

```csv
sample_name,bam_data,align_rate,align_status,vcf_data,vc_status
sample1,/data/align/sample1_sorted.bam,0.98,PASS,/data/vc/sample1.g.vcf.gz,PASS
sample2,/data/align/sample2_sorted.bam,0.95,WARN,/data/vc/sample2.g.vcf.gz,PASS
```

## One-Shot Recipe

### GATK HaplotypeCaller（默认）

#### 单样本 GVCF 模式（推荐）

```bash
# Step 1: MarkDuplicates
gatk MarkDuplicates \
  -I {input_bam} \
  -O {output_dir}/vc/{sample_name}_dedup.bam \
  -M {output_dir}/vc/{sample_name}_dedup_metrics \
  --CREATE_INDEX true

# Step 2: BQSR
gatk BaseRecalibrator \
  -R {genome} \
  -I {output_dir}/vc/{sample_name}_dedup.bam \
  --known-sites {dbsnp_vcf} \
  -O {output_dir}/vc/{sample_name}_recal_data.table

gatk ApplyBQSR \
  -R {genome} \
  -I {output_dir}/vc/{sample_name}_dedup.bam \
  --bqsr-recal-file {output_dir}/vc/{sample_name}_recal_data.table \
  -O {output_dir}/vc/{sample_name}_recal.bam

# Step 3: HaplotypeCaller GVCF
gatk HaplotypeCaller \
  -R {genome} \
  -I {output_dir}/vc/{sample_name}_recal.bam \
  -O {output_dir}/vc/{sample_name}.g.vcf.gz \
  -ERC GVCF \
  {--L {annotation.bed} if annotation provided}
```

#### DeepVariant

```bash
# Step 1: MarkDuplicates（同上）

# Step 2: DeepVariant（DeepVariant 不需要 BQSR）
run_deepvariant \
  --model_type=WGS \
  --ref={genome} \
  --reads={output_dir}/vc/{sample_name}_dedup.bam \
  --output_gvcf={output_dir}/vc/{sample_name}.g.vcf.gz \
  --num_shards={threads}
```

## Execution Protocol

变异检测（GATK HaplotypeCaller / DeepVariant）通常运行 1-24 小时，**必须**使用后台执行流程。

### Phase 1: 后台启动

```bash
# GATK HaplotypeCaller 示例
nohup gatk HaplotypeCaller \
  -R {genome} \
  -I {output_dir}/vc/{sample_name}_recal.bam \
  -O {output_dir}/vc/{sample_name}.g.vcf.gz \
  -ERC GVCF \
  > {output_dir}/vc/{sample_name}_vc.log 2>&1 &

echo $! > {output_dir}/vc/{sample_name}.pid
```

```bash
# DeepVariant 示例
nohup run_deepvariant \
  --model_type=WGS \
  --ref={genome} \
  --reads={output_dir}/vc/{sample_name}_dedup.bam \
  --output_gvcf={output_dir}/vc/{sample_name}.g.vcf.gz \
  --num_shards={threads} \
  > {output_dir}/vc/{sample_name}_vc.log 2>&1 &

echo $! > {output_dir}/vc/{sample_name}.pid
```

### Phase 2: 轮询检测

每隔 5-10 分钟检查进程状态（变异检测运行时间长，轮询间隔可适当加大）：

```bash
PID=$(cat {output_dir}/vc/{sample_name}.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/vc/{sample_name}_vc.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. VCF/GVCF 文件存在且非空
ls -lh {output_dir}/vc/{sample_name}.g.vcf.gz

# 2. VCF 完整性
bcftools quickcheck {output_dir}/vc/{sample_name}.g.vcf.gz

# 3. 索引文件存在
ls -lh {output_dir}/vc/{sample_name}.g.vcf.gz.tbi

# 4. VCF header 包含正确样本名
bcftools query -l {output_dir}/vc/{sample_name}.g.vcf.gz
```

验证通过后，更新 `sample_info.csv`（追加 `vcf_data`、`vc_status`）。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ {sample_name} 变异检测完成
- 工具: GATK HaplotypeCaller / DeepVariant
- VCF 文件: {path} ({size})
- 索引: {tbi_path}
- 状态: PASS / WARN / FAIL
- sample_info.csv 已更新
下一步: 可进行 VQSR 过滤或 joint calling。
```

失败时：
```
❌ {sample_name} 变异检测失败
- 错误信息: [从 vc.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Variant Calling Status 判定规则

| 条件 | vc_status |
|------|------------|
| VCF 文件存在且大小 > 1KB | `PASS` |
| VCF 文件存在但 size ≤ 1KB（极少变异） | `WARN` |
| VCF 不存在或为空 | `FAIL` |

## Common Pitfalls

1. **参考基因组版本不匹配** → 确保 BAM、VCF、基因组版本一致（hg19/hg38/GRCh37/GRCh38）
2. **BAM 未坐标排序** → HaplotypeCaller 要求坐标排序 BAM
3. **缺少 dbSNP VCF 用于 BQSR** → 从 GATK resource bundle 下载
4. **DeepVariant 模型与测序平台不匹配** → `--model_type` 需指定 WGS / WES / PACBIO 等
5. **GVCF 模式 vs 直接 VCF** → 推荐 GVCF 模式，便于后续 joint calling
6. **样本名 RG 标签与 VCF 不一致** → 确保 `@RG SM:<sample_name>` 与 CSV 一致

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本 `vcf_data` 和 `vc_status`
- [ ] `vcf_data` 指向的文件存在且为有效 VCF/GVCF
- [ ] `vcf_data`.tbi 索引文件存在
- [ ] `bcftools quickcheck {vcf_data}` 无报错
- [ ] VCF header 包含正确样本名
