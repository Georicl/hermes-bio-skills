---
name: rna-seq-normalize
description: Use when running RNA-seq step 3 expression quantification from aligned BAM files using featureCounts, followed by TMM normalization via edgeR. Outputs raw counts matrix and TMM-normalized matrix, updates sample_info.csv.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, normalize, r, featurecount]
    related_skills: [rna-seq-qc, rna-seq-align, rna-seq-dea, rna-seq-pipeline]
---

# RNA-seq Step 3: Expression Quantification + Normalization

## Overview

RNA-seq 流程第三步，对排序后的 BAM 文件进行表达定量和标准化。

- **定量工具**：featureCounts（Rsubread 包）
- **标准化方法**：TMM（edgeR）
- **输出**：raw counts 矩阵 + TMM 标准化矩阵

## When to Use

- 承接 `rna-seq-align` 输出的 sorted BAM
- 需要生成表达矩阵供下游差异分析使用

**不适用于：**
- 已有表达矩阵，直接从差异分析开始
- 单样本定量（featureCounts 需要多样本）

## Data Bus: sample_info.csv

`sample_info.csv` 是流程唯一的数据总线，位于 `output_dir/` 根目录。

Normalize 步骤在此文件上**追加**以下列：

| 列名 | 说明 |
|------|------|
| `raw_matrix` | raw counts 矩阵路径 |
| `tmm_matrix` | TMM 标准化矩阵路径 |
| `norm_status` | PASS / FAIL |

**行为规则：**
- CSV 不存在时，扫描 `input_dir` 识别样本，新建 CSV，再追加 normalize 列
- CSV 存在时，读取已有行，追加 normalize 列
- 已有列不覆盖

## Input

### 模式一：单样本模式

| 参数 | 说明 |
|------|------|
| `bam_files` | BAM 文件路径列表 |
| `gtf` | GTF 注释文件路径 |
| `sample_info` | sample_info.csv 路径 |
| `outputdir` | 输出目录根目录 |
| `strandness` | 链特异性参数（0/1/2） |

### 模式二：批量模式

| 参数 | 说明 |
|------|------|
| `inputdir` | 项目根目录（包含 `sample_info.csv`） |
| `gtf` | GTF 注释文件路径 |
| `outputdir` | 输出目录根目录，默认为 `{inputdir}`，后续文件输出至 `{outputdir}/normalize/` |
| `strandness` | 链特异性参数 |

BAM文件路径从 `bam_data` 列读取。

## Output  

统一输出目录：`{outputdir}/normalize/`

| 文件 | 说明 |
|------|------|
| `expression_raw_matrix.csv` | genes × samples raw counts（供下游DE使用） |
| `expression_tmm_matrix.csv` | genes × samples TMM normalized（供PCA/聚类） |
| `raw_counts.txt` | featureCounts 原生输出（含注释行） |
| `raw_counts.txt.summary` | featureCounts 质量摘要 |
| `normalize.log` | 可追溯日志 |

示例目录结构：

```
outputdir/
├── sample_info.csv
└── normalize/
    ├── expression_raw_matrix.csv
    ├── expression_tmm_matrix.csv
    ├── raw_counts.txt
    ├── raw_counts.txt.summary
    └── normalize.log
```

### sample_info.csv 追加列  

| 列名 | 说明 |
|------|------|
| `raw_matrix` | raw counts 矩阵相对路径 |
| `tmm_matrix` | TMM 矩阵相对路径 |
| `norm_status` | done / failed |

示例：

```csv
sample_name,...,qc_status,clean_r1,clean_r2,bam_data,align_rate,align_status,raw_matrix,tmm_matrix,norm_status
sample1,/path/to/...,PASS,/path/to/...,/path/to/...,/path/to/...,0.98,PASS,normalize/expression_raw_matrix.csv,normalize/expression_tmm_matrix.csv,done
sample2,/path/to/...,PASS,/path/to/...,/path/to/...,/path/to/...,0.95,PASS,normalize/expression_raw_matrix.csv,normalize/expression_tmm_matrix.csv,done
```

## One-Shot Recipe

### Step 1. featureCounts 定量

```bash
featureCounts \
  -a {gtf} \
  -o {outputdir}/normalize/raw_counts.txt \
  --countReadPairs \
  -t exon \
  -O \
  -g gene_id \
  -s {strandness} \
  {bam_files_joined}
```

参数说明：
- `-a`：GTF 注释文件
- `-o`：输出文件路径
- `--countReadPairs`：paired-end 模式，每对 reads 计为 1 个 fragment
- `-t exon`：只计数 exon 特征
- `-O`：允许 reads 重叠多个特征
- `-g gene_id`：使用 gene_id 属性分组
- `-s`：链特异性（0=unstranded, 1= stranded, 2=reverse stranded）

### Step 2. 构建表达矩阵

```python
import pandas as pd
import os

# 读取 featureCounts 输出
raw = pd.read_csv(f"{outputdir}/normalize/raw_counts.txt", sep='\t', skiprows=1)

# 提取样本列（跳过前6列：Geneid, Chr, Start, End, Length, EffectiveLength）
sample_cols = raw.columns[6:]
counts_df = raw[['Geneid'] + list(sample_cols)]
counts_df = counts_df.rename(columns={'Geneid': 'gene_id'})
counts_df = counts_df.set_index('gene_id')

# 保存 raw counts 矩阵
counts_df.to_csv(f"{outputdir}/normalize/expression_raw_matrix.csv")
```

### Step 3. TMM 标准化（edgeR）

```r
library(edgeR)

# 读取 raw counts
counts <- read.csv("{outputdir}/normalize/expression_raw_matrix.csv", row.names=1)

# 创建 DGEList
dge <- DGEList(counts=counts)

# TMM 标准化
dge <- calcNormFactors(dge, method="TMM")

# 提取标准化后的 counts
tmm_counts <- cpm(dge, normalized.lib.sizes=TRUE, log=FALSE)

# 保存
write.csv(tmm_counts, "{outputdir}/normalize/expression_tmm_matrix.csv")
```

### Step 4. 更新 sample_info.csv

```python
import pandas as pd

sample_info = pd.read_csv(f"{inputdir}/sample_info.csv")

# 追加 normalize 列
sample_info['raw_matrix'] = f"{outputdir}/normalize/expression_raw_matrix.csv"
sample_info['tmm_matrix'] = f"{outputdir}/normalize/expression_tmm_matrix.csv"
sample_info['norm_status'] = 'done'

sample_info.to_csv(f"{inputdir}/sample_info.csv", index=False)
```

### Step 5. 写日志

```python
with open(f"{outputdir}/normalize/normalize.log", 'w') as f:
    f.write(f"featureCounts completed\n")
    f.write(f"Total genes: {len(counts_df)}\n")
    f.write(f"Total samples: {len(sample_cols)}\n")
    f.write(f"TMM normalization completed\n")
```

## Execution Protocol

当样本数 > 10 或基因数 > 30000 时，featureCounts 运行时间可能超过 5 分钟，使用以下流程：

### Phase 1: 后台启动

```bash
nohup featureCounts \
  -a {gtf} \
  -o {outputdir}/normalize/raw_counts.txt \
  --countReadPairs \
  -t exon -O -g gene_id \
  -s {strandness} \
  {bam_files_joined} \
  > {outputdir}/normalize/normalize.log 2>&1 &

echo $! > {outputdir}/normalize/normalize.pid
```

### Phase 2: 轮询检测

每隔 2-3 分钟检查进程状态：

```bash
PID=$(cat {outputdir}/normalize/normalize.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {outputdir}/normalize/normalize.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. raw_counts.txt 存在且非空
ls -lh {outputdir}/normalize/raw_counts.txt

# 2. 检查基因数和样本数
head -1 {outputdir}/normalize/raw_counts.txt | awk -F'\t' '{print "Samples:", NF-6}'
wc -l {outputdir}/normalize/raw_counts.txt | awk '{print "Genes:", $1-1}'

# 3. 检查 summary 文件
ls -lh {outputdir}/normalize/raw_counts.txt.summary
```

验证通过后，继续执行 Step 2-5（Python/R 脚本）。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ 表达定量与标准化完成
- 工具: featureCounts + edgeR TMM
- 基因数: {n_genes}
- 样本数: {n_samples}
- 状态: PASS
- 输出文件:
  - raw_matrix: {outputdir}/normalize/expression_raw_matrix.csv
  - tmm_matrix: {outputdir}/normalize/expression_tmm_matrix.csv
- sample_info.csv 已更新
下一步: 可以继续运行 rna-seq-dea 进行差异表达分析。
```

失败时：
```
❌ 表达定量失败
- 错误信息: [从 normalize.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Common Pitfalls

1. **链特异性参数错误** → 确认测序文库类型（unstranded/stranded/reverse stranded），设置正确的 `-s` 参数
2. **GTF 与 BAM 参考基因组不一致** → 确保 GTF 和 BAM 使用相同版本的参考基因组
3. **样本名含特殊字符** → 只用字母、数字、下划线，避免空格和中文
4. **PE 数据但只提供一个 BAM** → 检查 BAM 文件列表是否完整
5. **内存不足** → 大样本量时 featureCounts 可能 OOM，建议分批处理或增加内存

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本行
- [ ] 该行含 `raw_matrix`、`tmm_matrix`、`norm_status`
- [ ] `normalize/expression_raw_matrix.csv` 存在且为 genes × samples 矩阵
- [ ] `normalize/expression_tmm_matrix.csv` 存在且为 genes × samples 矩阵
- [ ] `raw_counts.txt.summary` 已生成
- [ ] 基因数和样本数与预期一致
