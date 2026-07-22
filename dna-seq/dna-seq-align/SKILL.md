---
name: dna-seq-align
description: Use when aligning DNA-seq FASTQ files to a reference genome using BWA-MEM2. Performs QC (FastP) and alignment, outputs sorted BAM.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, alignment, bwa-mem2, fastp, bam]
    related_skills: [dna-seq, dna-seq-vc]
---

# DNA-seq Step 1: QC + Alignment

## Overview

对 raw FASTQ 进行和比对。

- 比对工具：**BWA-MEM2**
- 输出：坐标排序 BAM
- 按需构建基因组索引，缓存于 `output_dir/index/{genome_name}/`

## When to Use

- 进行DNA测序的比对时
- 承接 DNA测序 的 FASTQ 输出 sorted BAM

**不适用于：**
- RNA-seq（使用 `rna-seq-align`）
- 已有排序 BAM，跳过比对（直接建议用户使用 `dna-seq-vc` 进行变异分析）

## Data Bus: sample_info.csv

`sample_info.csv` 位于 `output_dir/` 根目录，是流程唯一数据总线。

Align 步骤在此文件上**追加**以下列：

| 列名 | 说明 |
|------|------|
| `bam_data` | 排序后 BAM 文件路径 |
| `align_rate` | 比对率 |
| `align_status` | PASS / WARN / FAIL |

**行为规则：**
- CSV 不存在时，扫描 `input_dir` 识别样本，新建 CSV，再追加 align 列
- CSV 存在时，读取已有行，追加 align 列
- 已有列不覆盖

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `input_r1` | R1 FASTQ.gz 路径 |
| `input_r2` | R2 FASTQ.gz 路径（PE 数据需要，SE 省略） |
| `sample_name` | 样本名称 |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `threads` | 最大线程数 |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `input_dir` | 包含多个样本子文件夹的根目录 |
| `sample_list` | 样本名列表文件（一行一个） |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `threads` | 最大线程数 |

### 目录结构约定

```
input_dir/
├── sample1/
│   ├── sample1_1.fastq.gz
│   └── sample1_2.fastq.gz   # PE 数据需要，SE 省略
├── sample2/
│   ├── sample2_R1.fastq.gz
│   └── sample2_R2.fastq.gz
└── ...
```

## Output

### 目录结构

```
output_dir/
├── sample_info.csv                    ← 数据总线（根目录）
├── index/
│   └── {genome_name}/                  ← 索引文件（按需构建）
└── align/
    ├── sample1_sorted.bam
    ├── sample1_align.log
    ├── sample1_fastp.json
    ├── sample2_sorted.bam
    └── sample2_align.log
```

### sample_info.csv 示例

```csv
sample_name,input_r1,input_r2,bam_data,align_rate,align_status
sample1,/data/raw/sample1_1.fastq.gz,/data/raw/sample1_2.fastq.gz,/data/align/sample1_sorted.bam,0.98,PASS
sample2,/data/raw/sample2_R1.fastq.gz,/data/raw/sample2_R2.fastq.gz,/data/align/sample2_sorted.bam,0.95,WARN
```

## One-Shot Recipe

### BWA-MEM2 命令

#### 单样本 PE

```bash

# 比对
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {index_dir}/genome \
  {output_dir}/align/{sample_name}_clean_1.fastq.gz \
  {output_dir}/align/{sample_name}_clean_2.fastq.gz | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam
```

#### 单样本 SE

```bash

# 比对
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {index_dir}/genome \
  {output_dir}/align/{sample_name}_clean_1.fastq.gz | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam
```

## Execution Protocol

当比对预计运行时间 > 5 分钟时（WGS 数据通常 > 30 分钟），使用以下流程：

### Phase 1: 后台启动

```bash
nohup bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {index_dir}/genome \
  {input_r1} {input_r2} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam \
  2> {output_dir}/align/{sample_name}_align.log &

echo $! > {output_dir}/align/{sample_name}.pid
```

批量模式下，逐个样本启动后台进程（WGS 数据内存占用大，不建议并行多样本）。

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

# 4. 统计比对率
samtools view -c -F 4 {output_dir}/align/{sample_name}_sorted.bam  # mapped reads
samtools view -c {output_dir}/align/{sample_name}_sorted.bam        # total reads
```

验证通过后，更新 `sample_info.csv`。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ {sample_name} 比对完成
- 工具: BWA-MEM2
- 比对率: {align_rate}%
- 状态: PASS / WARN / FAIL
- BAM 文件: {path} ({size})
- sample_info.csv 已更新
下一步: 可以继续运行 dna-seq-vc 进行变异检测。
```

失败时：
```
❌ {sample_name} 比对失败
- 错误信息: [从 align.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Index Building

### BWA-MEM2 索引构建

```bash
bwa-mem2 index {genome_path} -p {index_dir}/genome
```

## Alignment Status 判定规则

| 条件 | align_status |
|------|-------------|
| align_rate ≥ 90% | `PASS` |
| 70% ≤ align_rate < 90% | `WARN` |
| align_rate < 70% | `FAIL` |

## Common Pitfalls

1. **输入路径含空格或中文** → 使用 `realpath` 转绝对路径
2. **索引路径错误** → BWA-MEM2 使用 `-R` 指定 read group，`-p` 指定索引前缀
3. **样本名含特殊字符** → 只用字母、数字、下划线
4. **PE 数据但只提供一个文件** → 检查 R1/R2 命名是否正确

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本行
- [ ] 该行含 `bam_data`、`align_rate`、`align_status`
- [ ] `bam_data` 指向的文件存在且为坐标排序 BAM
- [ ] `samtools quickcheck {bam_data}` 无报错
- [ ] BAM header 包含 `SO:coordinate` 和正确 RG 标签
