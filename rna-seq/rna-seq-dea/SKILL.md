---
name: rna-seq-dea
description: Use when performing differential expression analysis (DEA) on RNA-seq raw count data using PyDESeq2. Supports multi-threading, dynamic group assignment, and generates result tables and visualization plots in group-specific directories.
version: 1.1.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, dea, pydeseq2, python, differential-expression]
    related_skills: [rna-seq-qc, rna-seq-align, rna-seq-normalize, rna-seq-pipeline]
---

# RNA-seq Step 4: Differential Expression Analysis (DEA)

## Overview

RNA-seq 流程第四步，对表达定量后的 **Raw Counts** 进行差异表达分析（DEA）。
核心使用 **PyDESeq2**，支持多线程加速，输出：
- `dea_results.csv` — 包含 log2FoldChange, pvalue, padj 等统计信息的完整结果表。
- `dea_significant.csv` — 经过阈值筛选的显著差异基因。
- 可视化图表 — 包括 Volcano Plot (火山图) 和 MA Plot。

## When to Use

- RNA-seq 流程第四步，承接 `rna-seq-normalize` 输出的 `expression_raw_matrix.csv`。
- 需要在不同实验组（如 treated vs control）之间进行差异比较。

**不适用于：**
- 使用标准化后的数据（FPKM/TPM）进行 DESeq2 分析。
- 单细胞数据差异分析。

## Input

### 参数配置

| 参数 | 说明 | 默认值 |
|------|------|------|
| `inputdir` | 项目根目录（包含 `sample_info.csv`） | - |
| `design_factor` | 分组列名（若 `sample_info.csv` 中不存在，Agent 将根据输入创建） | `condition` |
| `reference_level` | 对照组名称（Base level） | `control` |
| `contrast_level` | 实验组名称（Comparison level） | `treated` |
| `threads` | CPU 线程数，用于 PyDESeq2 加速 | `1` |
| `padj_cutoff` | 显著性校正后 P 值阈值 | `0.05` |
| `log2fc_cutoff` | Log2 Fold Change 阈值 | `1.0` |
| `outputdir` | 输出目录根目录，结果输出至 `{outputdir}/dea/{contrast_level}_vs_{reference_level}/` | `{inputdir}` |

### sample_info.csv 与动态分组

1. **预设分组**：如果 `sample_info.csv` 已包含 `design_factor` 列，直接使用。
2. **动态分组**：如果用户手动指定样本分组（如 "A,B 为对照，C,D 为实验"），Agent 需先在 `sample_info.csv` 中添加或更新对应的分组列。

## Output

### 目录结构

```
outputdir/
└── dea/
    └── {contrast_level}_vs_{reference_level}/
        ├── dea_results.csv
        ├── dea_significant.csv
        ├── volcano_plot.png
        ├── ma_plot.png
        └── dea.log
```

### 输出文件说明

| 文件 | 说明 |
|------|------|
| `dea_results.csv` | 完整的差异分析结果表 |
| `dea_significant.csv` | 筛选后的显著差异基因表 |
| `volcano_plot.png` | 火山图 |
| `ma_plot.png` | MA 图 |
| `dea.log` | 运行日志与统计摘要 |

### sample_info.csv 更新

分析完成后，更新 `dea_status` 和 `dea_results` 列（记录对应对比组的路径）：

```csv
sample_name,...,dea_status,dea_results
sample1,...,PASS,dea/treated_vs_control/dea_results.csv
```

## One-Shot Recipe

### Step 1. 准备数据与动态分组

```python
import pandas as pd
import os

# 读取 sample_info
sample_info = pd.read_csv(f"{inputdir}/sample_info.csv")

# 动态分组逻辑：如果 design_factor 不存在，根据用户定义的样本映射添加
# 示例：groups = {"sample1": "control", "sample2": "treated", ...}
if design_factor not in sample_info.columns:
    sample_info[design_factor] = sample_info['sample_name'].map(groups)
    sample_info.to_csv(f"{inputdir}/sample_info.csv", index=False)

metadata = sample_info.set_index('sample_name')

# 加载 Counts
raw_matrix_path = os.path.join(inputdir, sample_info['raw_matrix'].iloc[0])
counts = pd.read_csv(raw_matrix_path, index_col=0).T
counts = counts.astype(int)
metadata = metadata.loc[counts.index]
```

### Step 2. 运行 DESeq2 (多线程)

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 初始化，指定 n_cpus
dds = DeseqDataSet(
    counts=counts, 
    metadata=metadata, 
    design_factors=design_factor,
    n_cpus=threads,
    refit_cooks=True
)
dds.deseq2()

# 统计分析，指定 n_cpus
stat_res = DeseqStats(
    dds, 
    contrast=[design_factor, contrast_level, reference_level],
    n_cpus=threads
)
stat_res.summary()
res_df = stat_res.results_df
```

### Step 3. 结果保存至分组目录

```python
group_dir = f"{outputdir}/dea/{contrast_level}_vs_{reference_level}"
os.makedirs(group_dir, exist_ok=True)

# 筛选
signif_df = res_df[(res_df['padj'] < padj_cutoff) & (res_df['log2FoldChange'].abs() > log2fc_cutoff)]

# 保存
res_df.to_csv(f"{group_dir}/dea_results.csv")
signif_df.to_csv(f"{group_dir}/dea_significant.csv")
```

### Step 4. 可视化 (MA Plot 示例)

```python
import matplotlib.pyplot as plt

# MA Plot
plt.figure(figsize=(10, 8))
plt.scatter(res_df['baseMean'], res_df['log2FoldChange'], c='grey', s=10, alpha=0.5)
plt.xscale('log')
plt.axhline(0, color='red', linestyle='--')
plt.xlabel('Mean of Normalized Counts')
plt.ylabel('log2 Fold Change')
plt.title(f'MA Plot: {contrast_level} vs {reference_level}')
plt.savefig(f"{group_dir}/ma_plot.png")
```

### Step 5. 更新状态与日志

```python
# 更新 sample_info.csv
sample_info['dea_status'] = 'PASS'
sample_info['dea_results'] = f"dea/{contrast_level}_vs_{reference_level}/dea_results.csv"
sample_info.to_csv(f"{inputdir}/sample_info.csv", index=False)

# 写日志
with open(f"{group_dir}/dea.log", 'w') as f:
    f.write(f"Contrast: {contrast_level} vs {reference_level}\n")
    f.write(f"Threads: {threads}\n")
    f.write(f"Total Genes: {len(res_df)}\n")
```

## Execution Protocol

当基因数 > 20000 或样本数 > 10 时，PyDESeq2 运行时间可能超过 5 分钟，使用以下流程：

### Phase 1: 后台启动

```bash
nohup python run_deseq2.py \
  --counts {raw_matrix_path} \
  --metadata {inputdir}/sample_info.csv \
  --design {design_factor} \
  --contrast {contrast_level} {reference_level} \
  --threads {threads} \
  --output {outputdir}/dea/{contrast_level}_vs_{reference_level}/ \
  > {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea_run.log 2>&1 &

echo $! > {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea.pid
```

### Phase 2: 轮询检测

每隔 2-3 分钟检查进程状态：

```bash
PID=$(cat {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea_run.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. dea_results.csv 存在且非空
ls -lh {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea_results.csv

# 2. dea_significant.csv 存在
ls -lh {outputdir}/dea/{contrast_level}_vs_{reference_level}/dea_significant.csv

# 3. 可视化文件存在
ls -lh {outputdir}/dea/{contrast_level}_vs_{reference_level}/volcano_plot.png
ls -lh {outputdir}/dea/{contrast_level}_vs_{reference_level}/ma_plot.png

# 4. 快速统计（Python）
python -c "
import pandas as pd
res = pd.read_csv('{outputdir}/dea/{contrast_level}_vs_{reference_level}/dea_results.csv', index_col=0)
sig = res[(res['padj'] < {padj_cutoff}) & (res['log2FoldChange'].abs() > {log2fc_cutoff})]
up = (sig['log2FoldChange'] > 0).sum()
down = (sig['log2FoldChange'] < 0).sum()
print(f'Total genes: {len(res)}')
print(f'Significant: {len(sig)} (up: {up}, down: {down})')
"
```

验证通过后，更新 `sample_info.csv`（追加 `dea_status`、`dea_results`）。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ 差异分析完成
- 工具: PyDESeq2
- 对比: {contrast_level} vs {reference_level}
- 总基因数: {n_genes}
- 显著差异基因: {n_sig} (padj < {padj_cutoff}, |log2FC| > {log2fc_cutoff})
- 上调: {n_up} | 下调: {n_down}
- 输出目录: {outputdir}/dea/{contrast_level}_vs_{reference_level}/
- sample_info.csv 已更新
下一步: 可进行 GO/KEGG 富集分析（r-enrich-go / r-enrich-kegg）。
```

失败时：
```
❌ 差异分析失败
- 错误信息: [从 dea_run.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议，如检查分组样本数、内存占用等]
```

---

## Common Pitfalls

1. **多线程内存占用** — `threads` 过高可能导致 OOM，尤其在基因数和样本量巨大时。建议 4-8 线程。
2. **分组覆盖** — 动态添加分组时，确保不覆盖已有的重要列。
3. **对照组不存在** — 确保 `reference_level` 在 `design_factor` 列中至少有 2 个样本。
4. **路径深度** — 输出路径包含变量，确保文件名不含非法字符（如 `/` 或 `\ `）。

## Verification Checklist

- [ ] 输出目录 `dea/{group}/` 已创建并包含 5 个核心文件。
- [ ] `n_cpus` 已正确传递给 `DeseqDataSet` 和 `DeseqStats`。
- [ ] `sample_info.csv` 中的 `design_factor` 列已正确填充（若为动态创建）。
- [ ] `volcano_plot.png` 和 `ma_plot.png` 比例正常。
- [ ] `dea_results.csv` 中的 Fold Change 方向正确（实验组 vs 对照组）。
