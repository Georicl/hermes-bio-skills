---
name: rna-seq-dea
description: Use when performing differential expression analysis (DEA) on RNA-seq raw count data using PyDESeq2. Supports multi-threading, dynamic group assignment, and generates result tables and visualization plots in group-specific directories.
version: 1.1.0
author: Yang Xiang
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
