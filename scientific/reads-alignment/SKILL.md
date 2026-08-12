---
name: reads-alignment
description: >
  Use when aligning DNA-seq FASTQ reads to a reference genome using BWA-MEM2.
  Outputs coordinate-sorted BAM with index and alignment-rate QC. Covers index
  building, single-sample and batch modes, and long-running execution protocol.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, alignment, bwa-mem2, fastq, bam, reads-alignment]
    related_skills: [variant-calling, population-genomics-pipeline, pysam, variant-annotation]
---

# Reads Alignment: DNA-seq FASTQ → sorted BAM (BWA-MEM2)

## Overview

对 DNA 测序的 FASTQ 数据进行 reads-to-reference 比对。核心工具 **BWA-MEM2**
（BWA-MEM 的 SIMD 加速实现，速度与内存占用均优于原版）。

- 输入：FASTQ（R1/R2 或 SE）
- 输出：坐标排序 BAM + `.bai` 索引 + 比对率统计（flagstat）
- 按需构建基因组索引，缓存于 `output_dir/index/`

本技能产出的 BAM 直接作为 `variant-calling`（变异检测）与
`population-genomics-pipeline`（群体基因组流程 Path A）的输入起点。

## When to Use

- DNA 测序（WGS / WES / targeted）FASTQ 需要比对到参考基因组
- 为下游变异检测 / 群体遗传分析准备坐标排序 BAM

**不适用于：**
- RNA-seq 比对（使用 `bulk-rnaseq` 的 STAR/Salmon 路径）
- 多序列比对 MSA（使用 `sequence-alignment`）
- 已有排序 BAM，跳过比对（直接使用 `variant-calling`）

## Installation

```bash
mamba create -n reads-alignment -y \
  -c bioconda -c conda-forge \
  bwa-mem2 samtools
mamba activate reads-alignment

# 验证
bwa-mem2 version
samtools --version | head -1
```

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `input_r1` | R1 FASTQ.gz 路径 |
| `input_r2` | R2 FASTQ.gz 路径（PE 需要，SE 省略） |
| `sample_name` | 样本名称（仅字母/数字/下划线） |
| `genome` | 参考基因组 FASTA 路径 |
| `output_dir` | 输出根目录 |
| `threads` | 最大线程数 |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `input_dir` | 含多个样本子目录的根目录 |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组 FASTA 路径 |
| `threads` | 最大线程数 |

文件名配对规则：`_R1/_R2`、`_1/_2`、`.1/.2` 后缀自动配对。

## Output

```
output_dir/
├── index/{genome_name}/           ← BWA-MEM2 索引（按需构建）
└── align/
    ├── {sample}_sorted.bam
    ├── {sample}_sorted.bam.bai    ← 索引
    ├── {sample}_align.log         ← BWA-MEM2 输出日志
    └── {sample}_flagstat.tsv      ← samtools flagstat 比对率
```

## One-Shot Recipe

### 索引构建（首次，按基因组缓存）

```bash
bwa-mem2 index {genome} -p {output_dir}/index/{genome_name}/genome
```

### 单样本 PE 比对

```bash
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} {input_r2} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam

samtools index {output_dir}/align/{sample_name}_sorted.bam
samtools flagstat {output_dir}/align/{sample_name}_sorted.bam \
  > {output_dir}/align/{sample_name}_flagstat.tsv
```

### 单样本 SE 比对

```bash
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam

samtools index {output_dir}/align/{sample_name}_sorted.bam
samtools flagstat {output_dir}/align/{sample_name}_sorted.bam \
  > {output_dir}/align/{sample_name}_flagstat.tsv
```

### 比对率提取（flagstat: mapped / total）

```bash
grep "mapped" {output_dir}/align/{sample_name}_flagstat.tsv
# 例：99000 + 1000 mapped (99.0% : N/A) → 比对率 99.0%
```

## Alignment Rate 判定规则

| 条件 | 状态 |
|------|------|
| 比对率 ≥ 90% | `PASS` |
| 70% ≤ 比对率 < 90% | `WARN` |
| 比对率 < 70% | `FAIL` |

## Execution Protocol

比对预计运行时间 > 5 分钟（WGS 通常 > 30 分钟）时，使用以下四阶段流程。

### Phase 1: 后台启动

```bash
nohup bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} {input_r2} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam \
  2> {output_dir}/align/{sample_name}_align.log &

echo $! > {output_dir}/align/{sample_name}.pid
```

批量模式下逐个样本启动后台进程（WGS 数据内存占用大，不建议并行多样本）。

### Phase 2: 轮询检测

每隔 5 分钟检查进程状态：

```bash
PID=$(cat {output_dir}/align/{sample_name}.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/align/{sample_name}_align.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. BAM 文件存在且非空
ls -lh {output_dir}/align/{sample_name}_sorted.bam

# 2. BAM 完整性
samtools quickcheck {output_dir}/align/{sample_name}_sorted.bam

# 3. 坐标排序 + RG 标签确认
samtools view -H {output_dir}/align/{sample_name}_sorted.bam | grep -E "SO:coordinate|SM:{sample_name}"

# 4. 统计比对率（flagstat）
grep "mapped" {output_dir}/align/{sample_name}_flagstat.tsv
```

验证通过后，进入 Phase 4 汇报。

### Phase 4: 向用户汇报

成功时：

```
✅ {sample_name} 比对完成
- 工具: BWA-MEM2
- 比对率: {rate}%
- 状态: PASS / WARN / FAIL
- BAM 文件: {path} ({size})
下一步: 可以继续运行 variant-calling 进行变异检测。
```

失败时：

```
❌ {sample_name} 比对失败
- 错误信息: [从 align.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Common Pitfalls

1. **输入路径含空格或中文** → 使用 `realpath` 转绝对路径
2. **索引路径错误** → `bwa-mem2 index` 用 `-p` 指定索引前缀，比对时使用同一前缀
3. **样本名含特殊字符** → 只用字母、数字、下划线（影响 RG 标签与下游一致性）
4. **PE 数据但只提供一个文件** → 检查 R1/R2 命名是否符合配对规则
5. **参考基因组版本不一致** → BAM 与下游 VCF/注释必须使用同一版本参考基因组
6. **内存不足** → bwa-mem2 峰值内存随 reads 复杂度波动（WGS 约 8-10 GB/线程组），
   降低 `-t` 或分染色体索引运行

## Verification Checklist

- [ ] `{sample}_sorted.bam` 存在且非空，`samtools quickcheck` 无报错
- [ ] BAM header 包含 `SO:coordinate` 和正确 RG 标签（`SM:{sample_name}`）
- [ ] `.bai` 索引文件存在
- [ ] flagstat 比对率已提取并按 PASS / WARN / FAIL 判定
- [ ] 输出 BAM 可直接作为 `variant-calling` 的输入
