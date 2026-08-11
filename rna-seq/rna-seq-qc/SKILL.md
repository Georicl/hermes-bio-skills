---
name: rna-seq-qc
description: Use when running RNA-seq quality control and filtering of raw FASTQ files using fastp. Outputs clean reads and appends QC results to sample_info.csv.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, qc, fastp, ngs]
    related_skills: [rna-seq-align, rna-seq-normalize, rna-seq-dea, rna-seq-pipeline]
---
# RNA-seq Step 1: Quality Control (fastp)

## Overview

RNA-seq 流程的第一步，对原始下机 FASTQ 文件进行质控。

使用 **fastp** 完成以下操作：
- 接头序列自动检测与去除
- 低质量碱基剪切（5'/3' 端）
- 短 reads 过滤
- 输出 clean reads 和 fastp 原生日志（JSON + HTML）

**输出范式：** 不生成独立的 JSON 报告，结果直接追加到 `sample_info.csv` 的对应列。

## When to Use

- RNA-seq 原始数据输入，需要确认质量
- 需要对 FASTQ 数据进行质控，并输出 clean data 供下游使用

**不适用于：**
- 已有 clean data，直接从比对开始
- 特别声明不使用 fastp 进行质控的情况

## Data Bus: sample_info.csv

`sample_info.csv` 是流程唯一的数据总线，位于 `output_dir/` 根目录。

QC 步骤在此文件上**追加**以下列：

| 列名 | 说明 |
|------|------|
| `qc_status` | PASS / WARN / FAIL |
| `clean_r1` | 过滤后 R1 路径 |
| `clean_r2` | 过滤后 R2 路径（SE 数据可为空） |

**行为规则：**
- CSV 不存在时，根据用户输入新建（写入 `sample_name`、`input_r1`、`input_r2` 及 QC 列）
- CSV 已存在时，找到对应样本行，追加 QC 列（已有列不覆盖）
- 工具原生日志（`fastp.json`、`fastp.html`）保留在样本子目录下，不写入 CSV

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `input_r1` | 原始 R1 FASTQ.gz 路径 |
| `input_r2` | 原始 R2 FASTQ.gz 路径（SE 数据可省略） |
| `sample_name` | 样本名称 |
| `output_dir` | 输出根目录 |
| `threads` | 最大线程数 |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `input_dir` | 包含多个样本子文件夹的根目录 |
| `sample_list` | 样本名列表文件（一行一个） |
| `output_dir` | 输出根目录 |
| `threads` | 最大线程数 |

#### 目录结构约定

批量模式下，`input_dir` 目录结构必须为：

```
input_dir/
├── sample1/
│   ├── raw_R1.fastq.gz
│   └── raw_R2.fastq.gz  # PE 数据需要，SE 省略
├── sample2/
│   ├── raw_R1.fastq.gz
│   └── raw_R2.fastq.gz
└── ...
```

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
├── sample_info.csv            
└── qc/
    └── {sample_name}/
        ├── clean_R1.fastq.gz
        ├── clean_R2.fastq.gz   
        ├── fastp.json          
        └── fastp.html
```

### sample_info.csv 示例

```csv
sample_name,input_r1,input_r2,qc_status,clean_r1,clean_r2
sample1,/data/raw/sample1_raw_R1.fastq.gz,/data/raw/sample1_raw_R2.fastq.gz,PASS,/data/clean/sample1/clean_R1.fastq.gz,/data/clean/sample1/clean_R2.fastq.gz
sample2,/data/raw/sample2_raw_R1.fastq.gz,/data/raw/sample2_raw_R2.fastq.gz,WARN,/data/clean/sample2/clean_R1.fastq.gz,/data/clean/sample2/clean_R2.fastq.gz
```

### fastp 命令

#### PE data

```bash
fastp \
  --in1 {input_r1} \
  --in2 {input_r2} \
  --out1 {output_dir}/qc/{sample_name}/clean_R1.fastq.gz \
  --out2 {output_dir}/qc/{sample_name}/clean_R2.fastq.gz \
  --json {output_dir}/qc/{sample_name}/fastp.json \
  --html {output_dir}/qc/{sample_name}/fastp.html \
  --detect_adapter_for_pe \
  --cut_front \
  --cut_tail \
  --thread {threads}
```

#### SE data

```bash
fastp \
  --in1 {input_r1} \
  --out1 {output_dir}/qc/{sample_name}/clean_R1.fastq.gz \
  --json {output_dir}/qc/{sample_name}/fastp.json \
  --html {output_dir}/qc/{sample_name}/fastp.html \
  --thread {threads}
```

## QC Status 判定规则

| 条件 | qc_status |
|------|------------|
| Q30 ≥ 90% 且 clean reads 比例 ≥ 80% | `PASS` |
| Q30 80-90% 或 clean reads 比例 60-80% | `WARN` |
| Q30 < 80% 或 clean reads 比例 < 60% | `FAIL` |

## CSV 更新脚本

fastp 运行完成后，调用以下 Python 方法更新 `sample_info.csv`：

```python
import csv
import json
import sys
from pathlib import Path

def update_sample_info(csv_path, sample_name, status,
                      clean_r1, clean_r2,
                      total_reads, clean_reads, q30_rate):
    """读取已有 CSV 或新建，写入 QC 相关列"""
    file_exists = Path(csv_path).exists()
    rows = []

    if file_exists:
        with open(csv_path, newline='') as f:
            reader = csv.DictReader(f)
            rows = list(reader)

    # 查找或新建该样本行
    matched = [r for r in rows if r.get('sample_name') == sample_name]
    if matched:
        row = matched[0]
    else:
        row = {'sample_name': sample_name}
        rows.append(row)

    # 追加 QC 列（已有列不覆盖）
    row['qc_status'] = status
    row['clean_r1'] = clean_r1
    row['clean_r2'] = clean_r2

    # 写入 CSV
    fieldnames = list(row.keys())
    with open(csv_path, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"[{status}] {sample_name} -> {csv_path}")


def parse_fastp_and_judge(json_report, sample_name):
    """解析 fastp JSON，返回 status + 统计信息"""
    with open(json_report) as f:
        data = json.load(f)

    summary = data.get("summary", {}).get("after_filtering", {})
    total = data["summary"]["before_filtering"]["total_reads"]
    clean = summary.get("total_reads", 0)
    q30 = summary.get("q30_rate", 0)
    clean_rate = clean / total if total > 0 else 0

    # 判定
    if q30 >= 0.90 and clean_rate >= 0.80:
        status = "PASS"
    elif q30 >= 0.80 and clean_rate >= 0.60:
        status = "WARN"
    else:
        status = "FAIL"

    return status, clean, total, q30, clean_rate


if __name__ == "__main__":
    # 用法: python update_sample_info.py {csv_path} {sample_name} {fastp_json}
    csv_path  = sys.argv[1]
    sample_name = sys.argv[2]
    fastp_json = sys.argv[3]

    status, clean_reads, total_reads, q30_rate, clean_rate = \
        parse_fastp_and_judge(fastp_json, sample_name)

    clean_r1 = fastp_json.replace("fastp.json", "clean_R1.fastq.gz")
    clean_r2 = fastp_json.replace("fastp.json", "clean_R2.fastq.gz")

    update_sample_info(
        csv_path, sample_name, status,
        clean_r1, clean_r2,
        total_reads, clean_reads, q30_rate
    )
```

**调用方式：**

```bash
python update_sample_info.py \
    {output_dir}/sample_info.csv \
    {sample_name} \
    {output_dir}/qc/{sample_name}/fastp.json
```

批量模式下，对每个样本分别运行上述命令即可。

## Common Pitfalls

1. **输入路径含空格或中文** → fastp 可能报错，使用 `realpath` 转绝对路径
2. **PE 数据未加 `--detect_adapter_for_pe`** → 默认不自动检测接头，可能导致接头残留
3. **JSON 解析失败** → fastp 未正常结束，检查 `fastp.html` 是否生成
4. **样本名含特殊字符** → 只用字母、数字、下划线
5. **batch 模式下 sample_list 包含不存在的目录** → 跳过并警告，不中断其他样本
6. **CSV 被其他进程占用写入中** → 使用文件锁或重试机制

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本对应的行
- [ ] 该行 `qc_status` 为 PASS / WARN / FAIL 之一
- [ ] `clean_r1` / `clean_r2` 路径指向的文件存在且大小 > 0
- [ ] `qc/{sample_name}/fastp.json` 和 `fastp.html` 已生成
- [ ] `fastp.json` 可被 Python `json.load()` 正常解析