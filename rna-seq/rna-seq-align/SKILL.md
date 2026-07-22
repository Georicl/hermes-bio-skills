---
name: rna-seq-align
description: Use when running RNA-seq step 2: alignment of clean FASTQ files to a reference genome using HISAT2 (default) or STAR. Appends alignment results to sample_info.csv.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, alignment, hisat2, star, bam]
    related_skills: [rna-seq-qc, rna-seq-normalize, rna-seq-dea, rna-seq-pipeline]
---
# RNA-seq Step 2: Alignment

## Overview

RNA-seq 流程的第二步，将质控后的 clean FASTQ 文件比对到参考基因组。

- 支持两种比对工具：**HISAT2**（默认）和 **STAR**
- 按需构建基因组索引，缓存于 `output_dir/index/{genome_name}/{aligner}/`
- 支持 GTF/GFF 注释，构建带 splice sites 的索引
- 输出排序后 BAM 文件和比对统计日志
- **输出范式：不生成独立 JSON 报告，结果直接追加到 `sample_info.csv` 对应列**

## When to Use

- RNA-seq 流程第二步，承接 `rna-seq-qc` 的 clean data 进行比对
- 从中间阶段开始（如果已有 clean reads，直接做比对）

**不适用于：**
- 已有排序 BAM 文件，直接从标准化开始
- 使用除 HISAT2 / STAR 之外的其他比对工具

## Data Bus: sample_info.csv

`sample_info.csv` 是流程唯一的数据总线，位于 `output_dir/` 根目录。

Align 步骤在此文件上**追加**以下列：

| 列名 | 说明 |
|------|------|
| `bam_data` | 排序后 BAM 文件路径 |
| `align_rate` | 比对率（HISAT2 整体比对率 / STAR 唯一比对率） |
| `align_status` | PASS / WARN / FAIL |

**行为规则：**
- CSV 不存在时，扫描用户提供的 `input_dir`，按子目录识别样本，新建 CSV（写入 `sample_name`、`input_r1`、`input_r2`），再追加 align 列
- CSV 存在时，读取已有行，有 `clean_r1/r2` 则使用，无则使用 `input_r1/r2`（跳过 QC 时即代表 clean data），追加 align 列
- 已有列不覆盖
- 比对工具日志（`align.log` / `Log.final.out`）保留在样本子目录下，不写入 CSV

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `input_r1` | R1 FASTQ.gz 路径（clean data） |
| `input_r2` | R2 FASTQ.gz 路径（PE 数据需要，SE 省略） |
| `sample_name` | 样本名称 |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `annotation` | GTF/GFF 注释文件路径（可选；用于构建 splice-aware 索引） |
| `aligner` | 比对工具：`hisat2`（默认）或 `star` |
| `threads` | 最大线程数 |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `input_dir` | 包含多个样本子文件夹的根目录 |
| `sample_list` | 样本名列表文件（一行一个） |
| `output_dir` | 输出根目录 |
| `genome` | 参考基因组文件路径 |
| `annotation` | GTF/GFF 注释文件路径（可选） |
| `aligner` | 比对工具：`hisat2`（默认）或 `star` |
| `threads` | 最大线程数 |

#### 目录结构约定

批量模式下，`input_dir` 目录结构必须为：

```
input_dir/
├── sample1/
│   ├── sample1_1.fastq.gz
│   └── sample1_2.fastq.gz   # PE 数据需要，SE 省略
├── sample2/
│   ├── sample2_R1.fastq.gz
│   └── sample2_R2.fastq.gz  # 命名约定不限，*.fastq.gz 均可
└── ...
```

**文件名自动配对规则：**

脚本通过以下模式自动识别双端测序的一对文件：
- `_R1` / `_R2`
- `_1` / `_2`
- `.1` / `.2`
- 大小写不敏感

对于每个样本子目录，文件自动配对为 R1/R2，单端数据（SE）则只有 R1, 如果没有识别到以上特征但是又是双端测序, 请询问用户命名是什么样的。

`sample_list` 格式为纯文本，一行一个样本名：

```
sample1
sample2
sample3
```

## Output

### 目录结构

```
output_dir/
├── sample_info.csv                    ← 数据总线（根目录）
├── index/
│   └── {genome_name}/{aligner}/            ← 索引文件（按需构建）
└── align/
    ├── sample1_sorted.bam
    ├── sample1_align.log
    ├── sample2_sorted.bam
    └── sample2_align.log

```

### sample_info.csv 示例（Align 完成后）

```csv
sample_name,input_r1,input_r2,qc_status,clean_r1,clean_r2,bam_data,align_rate,align_status
sample1,/data/raw/sample1_1.fastq.gz,/data/raw/sample1_2.fastq.gz,PASS,/data/clean/sample1/clean_1.fastq.gz,/data/clean/sample1/clean_2.fastq.gz,/data/align/sample1_sorted.bam,0.96,PASS
sample2,/data/raw/sample2_R1.fastq.gz,/data/raw/sample2_R2.fastq.gz,WARN,/data/clean/sample2/clean_R1.fastq.gz,/data/clean/sample2/clean_R2.fastq.gz,/data/align/sample2_sorted.bam,0.90,WARN
```

（跳过 QC 直接启动时，`qc_status`、`clean_r1/r2` 列不存在或不完整，属正常情况。）

### HISAT2 命令（默认）

#### 单样本 PE

```bash
hisat2 \
  -p {threads} \
  -x {index_dir}/genome \
  -1 {input_r1} \
  -2 {input_r2} \
  --new-summary \
  --rg-id={sample_name} \
  --rg=SM:{sample_name} \
  2> {output_dir}/align/{sample_name}_align.log | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam
```

#### 单样本 SE

```bash
hisat2 \
  -p {threads} \
  -x {index_dir}/genome \
  -U {input_r1} \
  --new-summary \
  --rg-id={sample_name} \
  --rg=SM:{sample_name} \
  2> {output_dir}/align/{sample_name}_align.log | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam
```

### STAR 命令

#### 单样本 PE

```bash
STAR \
  --runMode alignReads \
  --genomeDir {index_dir} \
  --readFilesIn {input_r1} {input_r2} \
  --readFilesCommand zcat \
  --outSAMattrRGline ID:{sample_name},SM:{sample_name} \
  --outSAMtype BAM SortedByCoordinate \
  --runThreadN {threads} \
  --outFileNamePrefix {output_dir}/align/{sample_name}_
```

#### 单样本 SE

```bash
STAR \
  --runMode alignReads \
  --genomeDir {index_dir} \
  --readFilesIn {input_r1} \
  --readFilesCommand zcat \
  --outSAMattrRGline ID:{sample_name},SM:{sample_name} \
  --outSAMtype BAM SortedByCoordinate \
  --runThreadN {threads} \
  --outFileNamePrefix {output_dir}/align/{sample_name}_
```

## Execution Protocol

当比对预计运行时间 > 5 分钟时（多样本或大基因组），使用以下流程：

### Phase 1: 后台启动

使用 Bash 工具 `is_background: true` 启动比对命令，或使用 nohup：

```bash
# HISAT2 示例
nohup hisat2 \
  -p {threads} \
  -x {index_dir}/genome \
  -1 {input_r1} -2 {input_r2} \
  --new-summary \
  --rg-id={sample_name} --rg=SM:{sample_name} \
  2> {output_dir}/align/{sample_name}_align.log | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam &

echo $! > {output_dir}/align/{sample_name}.pid
```

批量模式下，为每个样本启动后台进程，或串行执行（取决于内存）。

### Phase 2: 轮询检测

每隔 2-5 分钟检查进程状态：

```bash
PID=$(cat {output_dir}/align/{sample_name}.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/align/{sample_name}_align.log
else
  echo "Process completed"
fi
```

批量模式下，检查所有样本 PID 是否全部结束。

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. BAM 文件存在且非空
ls -lh {output_dir}/align/{sample_name}_sorted.bam

# 2. BAM 完整性
samtools quickcheck {output_dir}/align/{sample_name}_sorted.bam

# 3. 坐标排序确认
samtools view -H {output_dir}/align/{sample_name}_sorted.bam | grep "SO:coordinate"

# 4. 解析比对率（HISAT2）
grep "overall alignment rate" {output_dir}/align/{sample_name}_align.log

# 4b. 解析比对率（STAR）
grep "Uniquely mapped reads %" {output_dir}/align/{sample_name}_Log.final.out
```

验证通过后，更新 `sample_info.csv`（追加 `bam_data`、`align_rate`、`align_status`）。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ {sample_name} 比对完成
- 工具: HISAT2 / STAR
- 比对率: {align_rate}%
- 状态: PASS / WARN / FAIL
- BAM 文件: {path} ({size})
- sample_info.csv 已更新
下一步: 可以继续运行 rna-seq-normalize 进行表达定量。
```

失败时：
```
❌ {sample_name} 比对失败
- 错误信息: [从 align.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Alignment Status 判定规则

| aligner | 条件 | align_status |
|---------|------|-------------|
| HISAT2 | align_rate ≥ 90% | `PASS` |
| HISAT2 | 80% ≤ align_rate < 90% | `WARN` |
| HISAT2 | align_rate < 80% | `FAIL` |
| STAR | uniquely_aligned ≥ 80% | `PASS` |
| STAR | 60% ≤ uniquely_aligned < 80% | `WARN` |
| STAR | uniquely_aligned < 60% | `FAIL` |

## CSV 初始化脚本（Align 直接启动时）

当 `sample_info.csv` 不存在时，调用以下方法扫描 `input_dir` 生成 CSV：

```python
import csv
import re
import sys
from pathlib import Path

def find_read_pairs(files):
    """
    给定一个样本目录下的所有 *.fastq.gz 文件，
    自动识别哪两个文件是一对（PE），哪个是单独的（SE）。
    支持任意命名约定：_R1/_R2, _1/_2, .1/.2 等，大小写不敏感。
    返回 (r1_path, r2_path) 或 (r1_path, None)。
    """
    groups = {}  # base_prefix -> {pair_key -> file_path}

    for f in files:
        name = f.stem  # 去除 .fastq.gz
        path = str(f)

        # 匹配 pair 后缀：_R1, _1, .1, -R1, -1 等
        m = re.search(r'([._-]*(R?)([12]))(\D.*)?$', name, re.IGNORECASE)
        if m:
            prefix = name[:m.start()]
            pair_key = m.group(2).upper() + m.group(3)  # R1/R2 或 1/2
        else:
            prefix = name
            pair_key = ''

        if prefix not in groups:
            groups[prefix] = {}
        groups[prefix][pair_key] = path

    # 收集所有 base_prefix
    prefixes = sorted(groups.keys())
    if not prefixes:
        return None, None

    # 优先选取含 R1/R2 或 1/2 的组
    for prefix in prefixes:
        keys = list(groups[prefix].keys())
        r1_key = next((k for k in keys if k.upper() in ('R1', '1')), None)
        r2_key = next((k for k in keys if k.upper() in ('R2', '2')), None)

        r1 = groups[prefix].get(r1_key) if r1_key else None
        r2 = groups[prefix].get(r2_key) if r2_key else None

        if r1:
            return r1, r2

    return None, None


def init_sample_info_from_dir(input_dir, csv_path, sample_list=None):
    """
    扫描 input_dir 下所有子目录，从子目录名识别样本名，
    在子目录内自动配对 *.fastq.gz 文件，
    生成 sample_info.csv（含 sample_name + input_r1/r2 列）。
    """
    input_dir = Path(input_dir)
    rows = []

    if sample_list:
        sample_names = [s.strip() for s in open(sample_list)]
        subdirs = [input_dir / s for s in sample_names]
    else:
        subdirs = sorted([d for d in input_dir.iterdir() if d.is_dir()])

    for subdir in subdirs:
        sample_name = subdir.name
        files = sorted(subdir.glob("*.fastq.gz"))
        r1, r2 = find_read_pairs(files)

        rows.append({
            'sample_name': sample_name,
            'input_r1': r1 or '',
            'input_r2': r2 or '',
        })

    if rows:
        fieldnames = ['sample_name', 'input_r1', 'input_r2']
        with open(csv_path, 'w', newline='') as f:
            writer = csv.DictWriter(f, fieldnames=fieldnames)
            writer.writeheader()
            writer.writerows(rows)
        print(f"Created {csv_path} with {len(rows)} samples")
    else:
        print(f"No sample subdirectories found in {input_dir}")


if __name__ == "__main__":
    # 用法: python init_sample_info.py {input_dir} {csv_path} [sample_list]
    input_dir   = sys.argv[1]
    csv_path    = sys.argv[2]
    sample_list = sys.argv[3] if len(sys.argv) > 3 else None
    init_sample_info_from_dir(input_dir, csv_path, sample_list)
```

## CSV 更新脚本（Align 完成后）

比对完成后，调用以下方法更新 `sample_info.csv`：

```python
import csv
import sys
from pathlib import Path

def parse_hisat2_log(log_path):
    with open(log_path) as f:
        lines = f.readlines()
    total_reads, aligned_reads = 0, 0
    for line in lines:
        if "reads; of these:" in line:
            total_reads = int(line.split()[0].replace(",", ""))
        if "overall alignment rate" in line:
            rate = float(line.split("%")[0].replace(",", ""))
            aligned_reads = int(total_reads * rate / 100) if total_reads else 0
            break
    return total_reads, aligned_reads

def parse_star_log(log_path):
    data = {}
    with open(log_path) as f:
        for line in f:
            parts = line.strip().split("|")
            if len(parts) == 2:
                key, val = parts[0].strip(), parts[1].strip()
                try:
                    data[key] = int(val.replace(",", ""))
                except ValueError:
                    try:
                        data[key] = float(val.replace("%", ""))
                    except ValueError:
                        pass
    total = data.get("Number of input reads", 0)
    unique = data.get("Uniquely mapped reads", 0)
    return total, unique

def judge_alignment(total, aligned, aligner):
    rate = aligned / total if total > 0 else 0
    if aligner == "hisat2":
        if rate >= 0.90:
            return "PASS", rate
        elif rate >= 0.80:
            return "WARN", rate
        else:
            return "FAIL", rate
    else:  # star
        if rate >= 0.80:
            return "PASS", rate
        elif rate >= 0.60:
            return "WARN", rate
        else:
            return "FAIL", rate

def update_sample_info(csv_path, sample_name, bam_path,
                      total_reads, aligned_reads, aligner):
    file_exists = Path(csv_path).exists()
    rows = []
    if file_exists:
        with open(csv_path, newline='') as f:
            rows = list(csv.DictReader(f))

    matched = [r for r in rows if r.get('sample_name') == sample_name]
    row = matched[0] if matched else {'sample_name': sample_name}
    if row not in rows:
        rows.append(row)

    status, rate = judge_alignment(total_reads, aligned_reads, aligner)
    row['bam_data'] = bam_path
    row['align_rate'] = round(rate, 4)
    row['align_status'] = status

    fieldnames = list(row.keys())
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)
    print(f"[{status}] {sample_name} align_rate={rate:.4f} -> {csv_path}")


if __name__ == "__main__":
    # 用法: python update_align.py {csv_path} {sample_name} {aligner} {log_path} {bam_path}
    csv_path    = sys.argv[1]
    sample_name = sys.argv[2]
    aligner     = sys.argv[3]
    log_path    = sys.argv[4]
    bam_path    = sys.argv[5]

    if aligner == "hisat2":
        total, aligned = parse_hisat2_log(log_path)
    else:
        total, aligned = parse_star_log(log_path)

    update_sample_info(csv_path, sample_name, bam_path,
                      total, aligned, aligner)
```

## Index Building (按需)

### HISAT2 索引构建

#### 无注释

```bash
hisat2-build -p {threads} {genome_path} {index_dir}/genome
```

#### 有注释（splice-aware）

```bash
hisat2_extract_splice_sites.py {annotation.gtf} > splice_sites.txt
hisat2_extract_exons.py {annotation.gtf} > exons.txt
hisat2-build -p {threads} --ss splice_sites.txt --exon exons.txt \
  {genome_path} {index_dir}/genome
```

### STAR 索引构建

```bash
STAR \
  --runMode genomeGenerate \
  --genomeDir {index_dir} \
  --genomeFastaFiles {genome_path} \
  {--sjdbGTFfile annotation.gtf if provided} \
  --runThreadN {threads}
```

## Common Pitfalls

1. **输入路径含空格或中文** → 比对工具可能报错，使用 `realpath` 转绝对路径
2. **索引路径错误** → HISAT2 使用 `-x index_name`（不含后缀），STAR 使用完整 `--genomeDir`
3. **STAR 索引磁盘占用** → 确保目标盘剩余空间 > 50GB
4. **samtools sort 失败** → 确保 samtools 版本 >= 1.10，输入是有效 SAM/BAM
5. **样本名含特殊字符** → 只用字母、数字、下划线
6. **STAR `--outFileNamePrefix` 末尾斜杠** → 前缀末尾的 `_` 不可省略
7. **HISAT2 log 解析失败** → 检查 log 是否完整（应有 "overall alignment rate"）
8. **无法自动配对** → 检查样本子目录下是否恰好 1 个或 2 个 *.fastq.gz 文件，多个文件时优先使用含 R1/R2/1/2 后缀的配对
9. **单端数据被误判为 PE** → 单端只有一个 *.fastq.gz 文件时，自动识别为 SE，不尝试配对

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本行
- [ ] 该行含 `bam_data`、`align_rate`、`align_status`
- [ ] `align_status` 为 PASS / WARN / FAIL 之一，`align_rate` 在 0-1 之间
- [ ] `bam_data` 指向的文件存在且为坐标排序 BAM
- [ ] `samtools quickcheck {bam_data}` 无报错
- [ ] BAM header 包含 `SO:coordinate`
- [ ] `align/{sample_name}_align.log`（HISAT2）或 `Log.final.out`（STAR）已生成
