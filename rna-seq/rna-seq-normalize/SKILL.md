---
name: rna-seq-normalize
description: Use when running RNA-seq step 3 expression quantification from aligned BAM files using featureCounts, followed by TMM normalization via edgeR. Outputs raw counts matrix and TMM-normalized matrix, updates sample_info.csv.
version: 1.0.0
author: Yang Xiang
metadata: 
  hermes:
    tags: [rna-seq, normalize, r, featurecount]
    related_skills: [rna-seq-qc, rna-seq-align, rna-seq-dea, rna-seq-pipeline]
---

# RNA-seq Step3: Normalization

## Overview

RNA-seq流程第三步，对对齐后的BAM文件进行**表达定量**，输出：
- `expression_raw_matrix.csv` — genes × samples raw counts（直接供下游DE使用）
- `expression_tmm_matrix.csv` — genes × samples TMM normalized（PCA/聚类/样本间比较）

## When to Use  

- RNA-seq 流程第三步，承接 `rna-seq-align` 的BAM文件进行表达定量  

- 从中间阶段开始（已有BAM文件，直接做定量） 
- 需要切换annotation或参考基因组  

**不适用于：**
- 已有表达矩阵，直接从DE开始  
- 使用除featureCounts之外的定量工具  

## Input  

### 模式一: 从 sample_info.csv 读取:  

| 参数 | 说明 |
|------|------|
| `inputdir` | 项目根目录（包含 `sample_info.csv`） |
| `gtf` | 参考基因组 GTF 文件路径 |
| `paired` | 是否paired-end，默认为 True |
| `strandness` | 链特异性：0=无链特异性，1=正义链，2=反义链 |
| `outputdir` | 输出目录根目录，默认为 `{inputdir}`，后续文件输出至 `{outputdir}/normalization/` |

### 模式二：直接指定BAM列表

| 参数 | 说明 |
|------|------|
| `bam` | BAM文件路径列表（跳过CSV读取） |
| `gtf` | 参考基因组GTF文件路径 |
| `paired` | 是否paired-end，默认为 True |
| `strandness` | 链特异性 |
| `outputdir` | 输出目录 |

### sample_info.csv 格式

```csv
sample_name,bam_data,qc_status,clean_r1,clean_r2
sample1,/path/to/sample1_sorted.bam,PASS,/path/to/clean_R1.fastq.gz,/path/to/clean_R2.fastq.gz
sample2,/path/to/sample2_sorted.bam,PASS,/path/to/clean_R1.fastq.gz,/path/to/clean_R2.fastq.gz
```

BAM文件路径从 `bam_data` 列读取。

## Output  

统一输出目录：`{outputdir}/normalization/`

| 文件 | 说明 |
|------|------|
| `expression_raw_matrix.csv` | genes × samples raw counts（供下游DE使用） |
| `expression_tmm_matrix.csv` | genes × samples TMM normalized（供PCA/聚类） |
| `raw_counts.txt` | featureCounts 原生输出（含注释行） |
| `raw_counts.txt.summary` | featureCounts 质量摘要 |
| `normalization.log` | 可追溯日志 |

示例目录结构：

```
outputdir/
├── sample_info.csv
└── normalization/
    ├── expression_raw_matrix.csv
    ├── expression_tmm_matrix.csv
    ├── raw_counts.txt
    ├── raw_counts.txt.summary
    └── normalization.log
```

### sample_info.csv 追加列  

标准化完成后，追加以下列：

```csv
sample_name,bam_data,qc_status,clean_r1,clean_r2,raw_matrix,tmm_matrix,norm_status
sample1,/path/to/...,PASS,/path/to/...,/path/to/...,normalization/expression_raw_matrix.csv,normalization/expression_tmm_matrix.csv,done
sample2,/path/to/...,PASS,/path/to/...,/path/to/...,normalization/expression_raw_matrix.csv,normalization/expression_tmm_matrix.csv,done
```

## One-Shot Recipe

### Step1. 读取 BAM 列表  

```python
import pandas as pd

sample_info = pd.read_csv(f"{inputdir}/sample_info.csv")
bam_files = sample_info['bam_data'].tolist()
sample_names = sample_info['sample_name'].tolist()
```

### Step 2. featureCounts 表达定量

```bash
featureCounts \
 -a {gtf}
 -o {outputdir}/normalization/raw_counts.txt \
 --countReadPairs \
 -t exon \
 -R \
 -O \
 -g gene_id \
 { "-p -B" if paired else "" } \
  -s {strandness} \
  {" ".join(bam_files)}
```

**参数说明：**
- `--countReadPairs`：paired-end 模式，每对 reads 计为 1
- `-p -B`：仅计数 proper pair（both ends mapped）
- `-t exon -g gene_id`：按 exon 计数，输出 gene_id
- `-s`：链特异性（0=无，1=正义，2=反义）

### Step 3. 提取并整理矩阵

```python
import pandas as pd

# 读取 featureCounts 结果（跳过前两行注释）
raw = pd.read_csv(f"{outputdir}/normalization/raw_counts.txt", sep='\t', skiprows=2)
raw = raw.rename(columns={'Geneid': 'gene_id'})

# 清理 gene_id（去除版本号，如 ENSG00000227232.5 → ENSG00000227232）
raw['gene_id'] = raw['gene_id'].str.split('.').str[0]

# 提取样本列
meta_cols = ['gene_id']
sample_cols = [c for c in raw.columns if c not in meta_cols]
counts_df = raw[['gene_id'] + sample_cols].set_index('gene_id')

# 保存 raw matrix
counts_df.to_csv(f"{outputdir}/normalization/expression_raw_matrix.csv")
```

### Step 4. TMM 标准化（edgeR）

```python
import pandas as pd
import rpy2.robjects as ro
from rpy2.robjects import pandas2ri

pandas2ri.activate()

ro.r('''
library(edgeR)
''')

ro.globalenv['counts_matrix'] = counts_df

ro.r('''
dge <- DGEList(counts=counts_matrix)
dge <- calcNormFactors(dge, method="TMM")
tmm_matrix <- cpm(dge, normalized=TRUE)
''')

tmm_df = pandas2ri.rpy2py(ro.globalenv['tmm_matrix'])
tmm_df.index = counts_df.index
tmm_df.columns = counts_df.columns

tmm_df.to_csv(f"{outputdir}/normalization/expression_tmm_matrix.csv")
```

### Step 5. 更新 sample_info.csv

```python
sample_info['raw_matrix'] = f"{outputdir}/normalization/expression_raw_matrix.csv"
sample_info['tmm_matrix'] = f"{outputdir}/normalization/expression_tmm_matrix.csv"
sample_info['norm_status'] = 'done'
sample_info.to_csv(f"{inputdir}/sample_info.csv", index=False)
```

### Step 6. 写日志

```python
from datetime import datetime

log_content = f"""=== Normalization Log ===
Time: {datetime.now().isoformat()}
Input BAMs: {len(bam_files)}
GTF: {gtf}
Paired-end: {paired}
Strandness: {strandness}
Samples: {", ".join(sample_names)}
FeatureCounts: raw_counts.txt
Normalization: edgeR TMM
Raw matrix: expression_raw_matrix.csv
TMM matrix: expression_tmm_matrix.csv
"""

with open(f"{outputdir}/normalization/normalization.log", 'w') as f:
    f.write(log_content)
```

## Execution Protocol

当样本数量 > 5 或基因组较大时，featureCounts 运行时间可能超过 5 分钟，使用以下流程：

### Phase 1: 后台启动

```bash
nohup featureCounts \
  -a {gtf} \
  -o {outputdir}/normalization/raw_counts.txt \
  --countReadPairs -t exon -R -O -g gene_id \
  -s {strandness} \
  {"-p -B" if paired else ""} \
  {" ".join(bam_files)} \
  > {outputdir}/normalization/normalization.log 2>&1 &

echo $! > {outputdir}/normalization/normalize.pid
```

### Phase 2: 轮询检测

每隔 2-3 分钟检查进程状态：

```bash
PID=$(cat {outputdir}/normalization/normalize.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {outputdir}/normalization/normalization.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. raw_counts.txt 存在且非空
ls -lh {outputdir}/normalization/raw_counts.txt

# 2. summary 文件存在
ls -lh {outputdir}/normalization/raw_counts.txt.summary

# 3. 检查矩阵维度（Python 快速验证）
python -c "
import pandas as pd
raw = pd.read_csv('{outputdir}/normalization/raw_counts.txt', sep='\t', skiprows=2)
print(f'Genes: {len(raw)}, Samples: {len(raw.columns) - 6}')
print(f'Zero genes: {(raw.iloc[:, 6:].sum(axis=1) == 0).sum()}')
"
```

验证通过后，继续执行 TMM 标准化（Step 4-6），更新 `sample_info.csv`。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ 表达定量与标准化完成
- 工具: featureCounts + edgeR TMM
- 基因数: {n_genes}
- 样本数: {n_samples}
- 全零基因数: {n_zero}
- 输出矩阵: expression_raw_matrix.csv, expression_tmm_matrix.csv
- sample_info.csv 已更新
下一步: 可以继续运行 rna-seq-dea 进行差异分析。
```

失败时：
```
❌ 表达定量失败
- 错误信息: [从 normalization.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议]
```

---

## Common Pitfalls

1. **GTF 版本号问题** — gene_id 带版本号（`.1`、`.5`）需 strip，否则与下游DE的gene list不匹配
2. **链特异性参数错误** — 必须与aligner的 `--rna-strandness` 参数一致；混淆strand会导致30-50%计数错误
3. **Multi-mapping over-counting** — `-O` 需配合 `--countReadPairs` 使用，否则同一read被分配给多个gene时会重复计数
4. **Paired-end proper pair** — `-p -B` 要求both ends mapped且proper pair；单独`-p`允许single-end fragment
5. **edgeR via rpy2** — 需要R + edgeR环境；若不可用，可改用Python `sklearn` + 手动TMM实现
6. **featureCounts 多样本顺序** — 输出矩阵的sample列顺序与输入BAM文件顺序一致，确保与sample_info.csv一一对应

## Verification Checklist

- [ ] `expression_raw_matrix.csv` 和 `expression_tmm_matrix.csv` 均存在
- [ ] 两个矩阵维度一致（genes × samples）
- [ ] gene_id 无版本号（不含 `.` 后缀）
- [ ] 无全零行（`zero_genes = (raw.sum(axis=1) == 0).sum()`，应很少）
- [ ] TMM 值范围合理（通常在 0.1–1000 之间，log2 scale）
- [ ] `sample_info.csv` 已追加 `raw_matrix`、`tmm_matrix`、`norm_status` 列
- [ ] `normalization.log` 存在且内容完整