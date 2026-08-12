---
name: pydeseq2
description: >
  Use when performing differential expression analysis on RNA-seq count data with PyDESeq2.
  Covers size factor normalization, dispersion estimation, Wald test, BH FDR correction,
  and complex experimental designs (batch, tissue, interaction terms). Requires INTEGER
  raw counts only. Handles non-standard gene IDs and small sample sizes common in aquatic studies.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [pydeseq2, deseq2, differential-expression, rna-seq, statistics, aquatic-genomics]
    related_skills: [bulk-rnaseq, pathway-enrichment, pysam, polars]
---

# PyDESeq2: RNA-seq Differential Expression Analysis

## Overview

PyDESeq2 is a pure-Python implementation of the R package DESeq2 providing the
complete differential expression workflow: size factor normalization, dispersion
estimation, negative binomial GLM fitting, Wald test, and Benjamini-Hochberg
FDR correction. It supports multi-factor experimental designs including batch
effects, tissue types, and interaction terms.

PyDESeq2 addresses several pain points in transcriptomics of aquatic non-model
organisms:
1. **Non-standard gene IDs**: de novo assembled transcripts typically use
   Trinity-style IDs (e.g. `TRINITY_DN12345_c0_g1`); PyDESeq2 does not depend on
   any specific ID format.
2. **Small sample sizes**: n=2-3 replicates are common in aquatic research
   (limited by sample availability and budget); PyDESeq2's empirical Bayes
   dispersion shrinkage retains reasonable statistical power with small samples.
3. **Pure-Python workflow**: no R environment needed, seamless integration with
   pandas/numpy, ideal for end-to-end Python pipelines.

## When to Use

- Differential expression analysis on **raw count matrices** from RNA-seq
- Normalizing sequencing depth differences (size factor normalization)
- Complex experimental designs with batch effects, multiple factors, or interactions
- Transcriptome DE analysis of non-model aquatic species (non-standard gene IDs,
  small sample sizes)
- A pure-Python environment is required, avoiding R/Python switching

**Not suitable for:**
- **TPM / FPKM / RPKM normalized data** (PyDESeq2 strictly requires integer raw counts)
- Single-cell RNA-seq differential expression (use scanpy / scVI)
- Gene set enrichment itself (use pathway-enrichment)
- Expression quantification / read counting (use pysam / featureCounts / htseq-count)

## Installation

```bash
# pip install recommended
pip install pydeseq2

# or via conda
conda install -c bioconda -c conda-forge pydeseq2

# verify
python -c "from pydeseq2.dds import DeseqDataSet; print('PyDESeq2 安装成功')"

# optional dependencies (for visualization and parallel computing)
pip install matplotlib seaborn  # 绘图
pip install polars              # 高效数据处理（大规模结果表）
```

## Workflow

### Step 1. Data preparation and input validation

PyDESeq2 **strictly requires integer counts** — the most common error source.

```python
import pandas as pd
import numpy as np

# ── 读取 count 矩阵 ──
# 行：基因 ID（支持任意字符串，如 Trinity ID、自定义 contig 名）
# 列：样本名
counts_df = pd.read_csv("expression_raw_matrix.csv", index_col=0)

# ── 关键验证：必须是整数 ──
# 如果数据是浮点数（如 TPM/FPKM），STOP！不能用于 PyDESeq2
if counts_df.values.dtype.kind == 'f':
    # 检查是否为接近整数的浮点数（某些工具输出 float 格式的整数）
    if np.allclose(counts_df.values, np.round(counts_df.values)):
        counts_df = counts_df.round().astype(int)
        print("已将浮点数转换为整数")
    else:
        raise ValueError(
            "count 矩阵包含非整数值！"
            "PyDESeq2 严格要求整数 raw counts。"
            "如果输入是 TPM/FPKM/RPKM，请返回上游步骤获取原始 counts。"
        )

# ── 读取样本元数据（用户提供的分组信息文件，非数据总线）──
metadata = pd.read_csv("metadata.csv", index_col="sample_name")

# 确保样本顺序一致
metadata = metadata.loc[counts_df.columns]

print(f"基因数: {counts_df.shape[0]}")
print(f"样本数: {counts_df.shape[1]}")
print(f"分组: {metadata['condition'].value_counts().to_dict()}")
print(f"基因 ID 示例: {list(counts_df.index[:3])}")
```

### Step 2. Simple two-group comparison (the most basic scenario)

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 构建 DeseqDataSet
# design_factors: 元数据中用于分组的列名
dds = DeseqDataSet(
    counts=counts_df.T,       # 注意：PyDESeq2 要求 样本 x 基因
    metadata=metadata,
    design_factors="condition",
    refit_cooks=True,         # Cook's distance 异常值重新拟合
)

# 运行完整的 DESeq2 流程
# 包含：size factor 估计 -> 离散度估计 -> GLM 拟合 -> Wald 检验
dds.deseq2()

# 提取统计结果
# contrast 格式：[因子名, 比较组（numerator）, 参考组（denominator）]
stat_res = DeseqStats(
    dds,
    contrast=["condition", "treated", "control"],
)

# 运行 Wald 检验并计算 p 值
stat_res.summary()

# 获取结果 DataFrame
results_df = stat_res.results_df
print(results_df.head())
# 列包括：baseMean, log2FoldChange, lfcSE, stat, pvalue, padj

# 统计显著差异基因
sig = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"].abs() > 1)]
up = (sig["log2FoldChange"] > 0).sum()
down = (sig["log2FoldChange"] < 0).sum()
print(f"显著差异基因: {len(sig)} (上调: {up}, 下调: {down})")
```

### Step 3. Complex experimental designs (batch effects + interactions)

Aquatic research often involves multiple tissues, time points, or cross-batch
designs.

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ── 场景：控制批次效应 ──
# 样本来自两个不同的测序批次（batch），需要消除批次对结果的影响
dds_batch = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors=["batch", "condition"],  # 先批次后条件
    refit_cooks=True,
)
dds_batch.deseq2()

# 提取条件效应（已校正批次）
stat_batch = DeseqStats(
    dds_batch,
    contrast=["condition", "treated", "control"],
)
stat_batch.summary()
results_batch = stat_batch.results_df

# ── 场景：交互作用模型 ──
# 研究"温度"和"盐度"对基因表达的交互影响
# 设计公式等价于 R 中的 ~ temperature + salinity + temperature:salinity
dds_interact = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors=["temperature", "salinity", "temperature:salinity"],
    refit_cooks=True,
)
dds_interact.deseq2()

# 提取交互项效应
stat_interact = DeseqStats(
    dds_interact,
    contrast=["temperature:salinity", "high_high", "low_low"],
)
stat_interact.summary()
results_interact = stat_interact.results_df
```

### Step 4. Special handling for small sample sizes

n=2-3 replicates are very common in aquatic research and need extra care.

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 小样本时的注意事项：
# 1. refit_cooks=True 在小样本下可能失败（样本不足以重新拟合）
# 2. 离散度估计的收缩效应在小样本下更为重要

# 推荐配置（小样本 n=2-3）
dds_small = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors="condition",
    refit_cooks=False,        # 小样本时关闭 Cook's 重新拟合
    min_mu=0.5,               # 最小均值阈值（减少低表达基因噪音）
    min_disp=1e-8,            # 最小离散度
)

dds_small.deseq2()

# 使用 Wald 检验（小样本下比 LRT 更稳定）
stat_small = DeseqStats(
    dds_small,
    contrast=["condition", "treated", "control"],
    cooks_filter=True,        # 仍然标记 Cook's distance 异常值
)
stat_small.summary()
results_small = stat_small.results_df

# 小样本建议：使用更宽松的阈值作为初筛
sig_relaxed = results_small[
    (results_small["padj"] < 0.1)
    & (results_small["log2FoldChange"].abs() > 1)
]
print(f"宽松阈值下显著基因: {len(sig_relaxed)}")
print(f"（小样本建议 padj < 0.1 作为初筛，后续实验验证）")
```

### Step 5. Post-processing and output

```python
import pandas as pd
import os

# 保存完整结果
results_df.to_csv("dea_results.csv")

# 筛选显著差异基因
sig_df = results_df[
    (results_df["padj"] < 0.05)
    & (results_df["log2FoldChange"].abs() > 1)
].copy()

# 按 log2FoldChange 绝对值排序（最重要的基因排前面）
sig_df = sig_df.sort_values("log2FoldChange", key=abs, ascending=False)

# 添加上/下调标记
sig_df["direction"] = sig_df["log2FoldChange"].apply(
    lambda x: "up" if x > 0 else "down"
)

# 保存
sig_df.to_csv("dea_significant.csv")

# 如果使用 polars 处理大规模结果（> 50,000 基因）
import polars as pl
results_pl = pl.read_csv("dea_results.csv")
sig_pl = results_pl.filter(
    (pl.col("padj") < 0.05)
    & (pl.col("log2FoldChange").abs() > 1)
)
sig_pl.write_csv("dea_significant_polars.csv")

# 基因 ID 保持原样输出（如 TRINITY_DN12345_c0_g1）
print(f"结果中基因 ID 示例: {list(results_df.index[:5])}")
print(f"padj 为 NaN 的基因数: {results_df['padj'].isna().sum()}")
# NaN 通常因为低表达被独立过滤，属于正常现象
```

### Step 6. Quality assessment visualization

```python
import matplotlib.pyplot as plt
import numpy as np

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# ── 1. 火山图（Volcano Plot） ──
ax = axes[0, 0]
# 基础散点（灰色：不显著）
not_sig = results_df[
    (results_df["padj"] >= 0.05) | (results_df["log2FoldChange"].abs() <= 1)
]
ax.scatter(not_sig["log2FoldChange"], -np.log10(not_sig["padj"]),
           c="grey", s=5, alpha=0.3)
# 上调（红色）
up = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"] > 1)]
ax.scatter(up["log2FoldChange"], -np.log10(up["padj"]), c="red", s=8, alpha=0.5)
# 下调（蓝色）
down = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"] < -1)]
ax.scatter(down["log2FoldChange"], -np.log10(down["padj"]), c="blue", s=8, alpha=0.5)
ax.axhline(-np.log10(0.05), color="black", linestyle="--", alpha=0.3)
ax.axvline(1, color="black", linestyle="--", alpha=0.3)
ax.axvline(-1, color="black", linestyle="--", alpha=0.3)
ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(adjusted p-value)")
ax.set_title("Volcano Plot")

# ── 2. MA Plot ──
ax = axes[0, 1]
ax.scatter(np.log10(results_df["baseMean"] + 1), results_df["log2FoldChange"],
           c="grey", s=5, alpha=0.3)
ax.axhline(0, color="red", linestyle="--")
ax.set_xlabel("log10(baseMean + 1)")
ax.set_ylabel("log2 Fold Change")
ax.set_title("MA Plot")

# ── 3. p 值分布直方图 ──
ax = axes[1, 0]
valid_p = results_df["pvalue"].dropna()
ax.hist(valid_p, bins=50, color="steelblue", edgecolor="white", alpha=0.8)
ax.set_xlabel("p-value")
ax.set_ylabel("Frequency")
ax.set_title("P-value Distribution")
# 均匀的 p 值分布提示可能需要更多重复或更大测序深度

# ── 4. Size Factors 分布 ──
ax = axes[1, 1]
# 从 dds 对象中提取 size factors
size_factors = dds.obsm["size_factors"]
sample_names = counts_df.columns.tolist()
ax.bar(range(len(sample_names)), size_factors, color="steelblue")
ax.set_xticks(range(len(sample_names)))
ax.set_xticklabels(sample_names, rotation=45, ha="right")
ax.set_ylabel("Size Factor")
ax.set_title("Size Factors (library size normalization)")
ax.axhline(1.0, color="red", linestyle="--", alpha=0.5)

plt.tight_layout()
plt.savefig("dea_qc_plots.png", dpi=150, bbox_inches="tight")
plt.close()
print("质控图表已保存至 dea_qc_plots.png")
```

### Step 7. Multi-threaded acceleration

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 对于大规模数据集（> 20,000 基因），使用多线程加速
dds_mt = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors="condition",
    n_cpus=8,            # 使用 8 个 CPU 核心
    refit_cooks=True,
)
dds_mt.deseq2()

stat_mt = DeseqStats(
    dds_mt,
    contrast=["condition", "treated", "control"],
    n_cpus=8,            # DeseqStats 也支持多线程
)
stat_mt.summary()
```

## Common Pitfalls

1. **Input data is not integer** → PyDESeq2 strictly requires raw counts
   (integers). TPM/FPKM/RPKM are continuous values and **cannot** be used as
   input. If an upstream tool outputs float-formatted integers, convert with
   `counts_df.round().astype(int)`; for true TPM/FPKM, go back upstream for
   counts.

2. **Unstable dispersion estimation in small samples** → with n=2, dispersion
   estimation relies heavily on the shrinkage prior and may be unreliable.
   Suggestions: (a) at least 3 biological replicates; (b) use
   `refit_cooks=False`; (c) relax the padj threshold to 0.1 for initial
   screening.

3. **Group order in the contrast parameter** → `contrast=["condition", "A", "B"]`
   computes A vs B (A is the numerator, B the denominator/reference). log2FC > 0
   means A is up-regulated relative to B. Ensure the direction is correct,
   otherwise the up/down call is inverted.

4. **Sample order mismatch between metadata and counts** → PyDESeq2 does not
   auto-align sample order. Ensure the metadata row index matches the `counts.T`
   row index (i.e. sample names) exactly. Use
   `metadata = metadata.loc[counts_df.columns]` to align explicitly.

5. **Many NaN padj values** → this is normal independent filtering: genes with
   too-low expression have too little statistical power and DESeq2 sets their
   padj to NaN. It does not indicate an error.

6. **Non-standard gene IDs complicate downstream annotation** → PyDESeq2 does
   not restrict ID formats, but Trinity-style IDs must be mapped to standard
   databases (via BLAST annotation) after DE analysis. Keep gene IDs as-is in
   the output and convert before downstream enrichment.

7. **Cook's distance outlier handling** → `refit_cooks=True` refits genes flagged
   as outliers. With small samples it may warn or fail; set `refit_cooks=False`
   in that case.

8. **Interaction-term contrast syntax** → interaction contrasts must match the
   internally generated column names exactly. Inspect the design matrix columns
   in `dds.obsm` after `dds.deseq2()` to confirm.

## Verification Checklist

- [ ] Count matrix contains **positive integers** (not TPM/FPKM, not negative)
- [ ] Metadata row index matches counts column names **exactly** (order and content)
- [ ] design_factors column exists in metadata, with at least 2 samples per group
- [ ] Group names in contrast **exactly match** the actual group names
- [ ] Result DataFrame contains standard columns: baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
- [ ] P-value distribution histogram shows no abnormal skew (peak near 0, otherwise relatively uniform)
- [ ] Size factors within a reasonable range (0.5-2.0 preferred; extremes suggest large sample quality differences)
- [ ] Number of significant genes reasonable (too few may mean insufficient samples; too many may mean uncorrected batch effects)
- [ ] log2FoldChange direction consistent with expectation (up/down calls correct)
