---
name: seaborn
description: >
  Use when creating statistical visualizations for genomics data on top of matplotlib.
  Produces publication-ready figures including volcano plots, clustered heatmaps
  (expression level or expression pattern with log2 + Z-score), violin/box plots, pair plots,
  and faceted comparisons for aquatic biology genomics research.
  Integrates with pydeseq2, polars, and scikit-learn outputs.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [seaborn, visualization, genomics, statistics, python]
    related_skills: [matplotlib, pydeseq2, polars, scikit-learn, pathway-enrichment, population-genetics, metagenomics, population-genomics-pipeline]
---

# seaborn — Statistical Visualization for Genomics

## Overview

Seaborn is a statistical visualization library built on matplotlib that provides a
concise high-level API for the charts commonly used in genomics. In aquatic biology
genomics it is used for differential expression visualization (volcano plots,
heatmaps), gene co-expression analysis, expression distribution comparison across
species/tissues/seasons, and multi-omics correlation exploration.

Core strengths:
- Built-in statistical aggregation (confidence intervals, regression fits)
- Colorblind-safe palettes
- Seamless integration with pandas/polars DataFrames
- FacetGrid for multi-dimensional faceted comparison

> **R alternative**: publication-grade statistical plots can also be produced in the
> R ecosystem — heatmaps, volcano plots, violin plots, bar charts, and ADMIXTURE
> population-structure plots are available in [`scientific/r-ggplot2`](../r-ggplot2/SKILL.md)
> (with matching sub-modules).

## When to Use

- Plotting pydeseq2 differential expression results as volcano plots (log2FC vs -log10(padj)).
- Visualizing distribution differences of gene expression (violin/box plots).
- Plotting clustered heatmaps of gene co-expression.
- Visualizing multi-omics correlation matrices (pair plots).
- Faceted comparison across species, tissue, or season dimensions (FacetGrid).

**Not suitable for:**
- Scenarios requiring precise control of every figure element (use matplotlib).
- Genome browser-style track plots (use matplotlib subplots).
- Geospatial visualization (use matplotlib + cartopy).

## Installation

```bash
pip install seaborn
```

Dependencies: matplotlib, pandas, numpy. polars is recommended for data preprocessing.

## Workflow

### 1. Volcano Plot — differential expression visualization

Consume `dea_results.csv` from pydeseq2 and plot log2FC vs -log10(padj).

```python
import polars as pl
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np

# 读取差异分析结果
df = pl.read_csv("dea/treated_vs_control/dea_results.csv")

# 添加显著性标签和 -log10(padj)
df = df.with_columns([
    pl.col("padj").clip(lower_bound=1e-300).log10().neg().alias("neglog10padj"),
    pl.when(
        (pl.col("padj") < 0.05) & (pl.col("log2FoldChange") > 1)
    ).then(pl.lit("Up"))
    .when(
        (pl.col("padj") < 0.05) & (pl.col("log2FoldChange") < -1)
    ).then(pl.lit("Down"))
    .otherwise(pl.lit("NS"))
    .alias("sig")
])

# 转换为 pandas 以兼容 seaborn
pdf = df.to_pandas()

# 绘制火山图
fig, ax = plt.subplots(figsize=(8, 8))
palette = {"NS": "#BBBBBB", "Up": "#E41A1C", "Down": "#377EB8"}

for label, color in palette.items():
    subset = pdf[pdf["sig"] == label]
    ax.scatter(
        subset["log2FoldChange"], subset["neglog10padj"],
        c=color, s=8, alpha=0.6, label=label, edgecolors="none"
    )

# 阈值参考线
ax.axhline(-np.log10(0.05), ls="--", lw=0.8, color="grey")
ax.axvline(-1, ls="--", lw=0.8, color="grey")
ax.axvline(1, ls="--", lw=0.8, color="grey")

ax.set_xlabel("log$_2$ Fold Change", fontsize=12)
ax.set_ylabel("$-$log$_{10}$ adjusted P-value", fontsize=12)
ax.legend(frameon=False)
sns.despine()
fig.savefig("volcano_plot.pdf", bbox_inches="tight")
```

### 2. Heatmap — gene expression visualization

Heatmaps have two fundamentally different scenarios with entirely different
preprocessing pipelines:

| | (A) Expression level heatmap | (B) Expression pattern heatmap |
|---|---|---|
| **Purpose** | Show absolute expression levels | Compare relative expression patterns across conditions |
| **Question** | "Which genes are highly/lowly expressed?" | "Which genes change similarly across conditions?" |
| **Input** | TMM-normalized FPKM | TMM-normalized FPKM or raw counts |
| **Preprocessing** | **None** — use TMM-FPKM directly | `log2(x+1)` → row-wise Z-score |
| **Color means** | Absolute expression magnitude | Relative change pattern (up/down) |

#### Scenario A: Expression level heatmap (no transformation)

Use TMM-normalized FPKM directly. Color reflects **absolute expression magnitude**.

```python
import polars as pl
import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

# ── 1. 读取 TMM 归一化 FPKM 表达矩阵（来自 bulk-rnaseq Step 4.5，或任意等效矩阵：行=基因、列=样本） ──
expr = pl.read_csv("expression_tmm_fpkm_matrix.csv", has_header=True)
gene_col = "gene_id"

# ── 2. 选取高变基因（方差 top 50） ──
sample_cols = [c for c in expr.columns if c != gene_col]
gene_var = (
    expr.select(sample_cols).to_pandas().var(axis=1)
    .sort_values(ascending=False)
)
top_genes = gene_var.head(50).index.tolist()

heatmap_data = (
    expr.filter(pl.col(gene_col).is_in(top_genes))
    .to_pandas().set_index(gene_col)
)

# ── 3. 绘制热图 — 颜色 = 表达量 (FPKM) ──
sns.set_theme(style="ticks", font="Arial", font_scale=1.2,
              rc={"figure.dpi": 300, "savefig.dpi": 300})

g = sns.clustermap(
    heatmap_data,
    method="ward",
    metric="euclidean",
    cmap="magma",                     # sequential colormap: low = dark, high = bright
    figsize=(12, 16),
    xticklabels=True,
    yticklabels=False,
    linewidths=0,
    dendrogram_ratio=(0.1, 0.05),
    cbar_pos=(0.02, 0.85, 0.03, 0.1),
    cbar_kws={"label": "FPKM (TMM)"}
)
g.ax_heatmap.set_xlabel("Samples")
g.ax_heatmap.set_ylabel("Genes")
g.savefig("heatmap_expression.pdf", bbox_inches="tight")
g.savefig("heatmap_expression.tiff", dpi=300, bbox_inches="tight")
```

#### Scenario B: Expression pattern heatmap (log2 + Z-score)

Apply `log2(x+1)` first to stabilize variance, then row-wise Z-score; the color
reflects the relative change pattern.

```python
import numpy as np
import pandas as pd
import polars as pl
import seaborn as sns
import matplotlib.pyplot as plt

# ── 1. 读取表达矩阵（TMM 归一化 FPKM 或 raw counts；任意来源，行=基因、列=样本） ──
expr = pl.read_csv("expression_tmm_fpkm_matrix.csv", has_header=True)
gene_col = "gene_id"
sample_cols = [c for c in expr.columns if c != gene_col]

# ── 2. ★ log2(x+1) 转换 ★ ──
# counts/FPKM 具有均值-方差依赖性：高表达基因方差天然更大。
# log2 压缩动态范围，使后续 Z-score 在不同基因间可比。
# 仅当输入已为 VST/rlog 数据时跳过此步。
expr_log = expr.with_columns(
    [(pl.col(c) + 1).log(base=2).alias(c) for c in sample_cols]
)

# ── 3. 选取高变基因（方差 top 500） ──
gene_var = (
    expr_log.select(sample_cols).to_pandas()
    .var(axis=1).sort_values(ascending=False)
)
top_genes = gene_var.head(500).index.tolist()

expr_filtered = (
    expr_log.filter(pl.col(gene_col).is_in(top_genes))
    .to_pandas().set_index(gene_col)
)

# ── 4. 行方向 Z-score 标准化（基因层面） ──
# log 转换后方差已稳定，Z-score 反映每个基因在不同样本间的
# 相对表达模式，而非绝对表达量级。
heatmap_data = expr_filtered.apply(
    lambda row: (row - row.mean()) / row.std(), axis=1
)
heatmap_data = heatmap_data.dropna()   # 移除方差为 0 的基因

# ── 5. 样本分组注释 ──
sample_groups = pd.DataFrame(
    {"Group": ["Ctrl"] * 3 + ["Treat"] * 3},
    index=heatmap_data.columns
)
group_colors = {"Ctrl": "#E41A1C", "Treat": "#377EB8"}
col_colors = sample_groups["Group"].map(group_colors)

# ── 6. 绘制聚类热图 ──
sns.set_theme(style="ticks", font="Arial", font_scale=1.2,
              rc={"figure.dpi": 300, "savefig.dpi": 300})

g = sns.clustermap(
    heatmap_data,
    method="ward",
    metric="euclidean",
    cmap="RdBu_r",                  # diverging colormap: red = up, blue = down
    center=0,                       # centered at Z-score = 0
    figsize=(12, 16),
    xticklabels=True,
    yticklabels=False,
    col_colors=col_colors,          # sample group color bar
    linewidths=0,
    dendrogram_ratio=(0.1, 0.05),
    cbar_pos=(0.02, 0.85, 0.03, 0.1),
    cbar_kws={"label": "Z-score"}
)
g.ax_heatmap.set_xlabel("Samples")
g.ax_heatmap.set_ylabel("Genes")
g.savefig("heatmap_pattern.pdf", bbox_inches="tight")
g.savefig("heatmap_pattern.tiff", dpi=300, bbox_inches="tight")
```

> **Note**: `apply(..., axis=1)` computes the Z-score for each row (gene)
> independently. For large datasets (> 5000 genes), use `scipy.stats.zscore`
> for better performance.

### 3. Violin / Box Plot — expression distribution comparison

Suitable for comparing gene expression distributions across tissues, species,
or seasons.

```python
import seaborn as sns
import matplotlib.pyplot as plt

# 不同季节的基因表达分布
# 数据格式：长表（gene, season, expression_value）
fig, axes = plt.subplots(1, 2, figsize=(14, 6))

# 左：Violin plot（展示分布形状）
sns.violinplot(
    data=pdf, x="season", y="expression",
    palette="Set2", inner="box", cut=0,
    ax=axes[0]
)
axes[0].set_title("Expression Distribution by Season")
axes[0].set_xlabel("")

# 右：Box plot + strip plot（展示中位数和离群点）
sns.boxplot(
    data=pdf, x="tissue", y="expression",
    palette="colorblind", showfliers=False,
    ax=axes[1]
)
sns.stripplot(
    data=pdf, x="tissue", y="expression",
    color="black", size=2, alpha=0.4, jitter=True,
    ax=axes[1]
)
axes[1].set_title("Expression Across Tissues")

sns.despine()
fig.tight_layout()
fig.savefig("expression_distribution.pdf", bbox_inches="tight")
```

### 4. Pair Plot — multi-omics correlation

Used to explore correlations across multiple omics layers (e.g., mRNA vs miRNA
vs methylation).

```python
import seaborn as sns

# 选取关键变量进行成对比较
vars_of_interest = ["mRNA_expr", "miRNA_expr", "methylation", "protein_abundance"]

g = sns.pairplot(
    pdf[vars_of_interest + ["species"]],
    hue="species",                # color by species
    diag_kind="kde",              # KDE on the diagonal
    plot_kws={"alpha": 0.5, "s": 15},
    diag_kws={"linewidth": 1.5},
    palette="colorblind"
)
g.figure.suptitle("Multi-Omics Correlation", y=1.02)
g.savefig("pairplot_multiomics.pdf", bbox_inches="tight")
```

### 5. FacetGrid — multi-dimensional faceted comparison

Suitable for comparing gene expression patterns across multiple species ×
multiple conditions simultaneously.

```python
import seaborn as sns
import matplotlib.pyplot as plt

# 不同鱼种 × 不同胁迫条件下的应激基因表达
g = sns.FacetGrid(
    pdf,
    col="species",           # columns: species
    row="condition",         # rows: stress condition
    hue="gene_family",       # color: gene family
    palette="colorblind",
    height=4,
    aspect=1.2,
    margin_titles=True
)
g.map_dataframe(sns.lineplot, x="time_hours", y="expression", marker="o")
g.add_legend()
g.set_axis_labels("Time (hours)", "Expression (FPKM)")
g.figure.suptitle("Stress Response Gene Expression", y=1.02)
g.savefig("facetgrid_stress_response.pdf", bbox_inches="tight")
```

### 6. Publication-grade style configuration

```python
# 全局主题设置（在脚本开头调用一次）
sns.set_theme(
    style="ticks",           # 简洁的刻度线风格
    font="Arial",            # 出版常用字体
    font_scale=1.2,
    rc={
        "figure.dpi": 300,
        "savefig.dpi": 300,
        "axes.linewidth": 1.0,
        "xtick.major.width": 0.8,
        "ytick.major.width": 0.8,
        "axes.labelsize": 12,
        "axes.titlesize": 13,
    }
)

# 色盲安全调色板
SAFE_PALETTE = sns.color_palette("colorblind")
# 或使用自定义调色板
CUSTOM_PALETTE = ["#E41A1C", "#377EB8", "#4DAF4A", "#984EA3", "#FF7F00"]
```

---

## Common Pitfalls

1. **Genes with NaN padj** — pydeseq2 may output NaN padj for low-expression genes.
   Filter them before plotting, or use `clip(lower_bound=...)` to avoid
   -log10(NaN) errors.

2. **clustermap memory usage** — hierarchical clustering becomes very slow and
   memory-hungry beyond 5000 rows. Filter highly variable genes first
   (e.g., top 500-1000 by variance).

3. **FacetGrid legend position** — `add_legend()` places the legend outside on the
   right by default and may be clipped with many columns. Adjust with
   `bbox_to_anchor`, or save with `bbox_inches="tight"`.

4. **Colorblind safety** — journals usually require colorblind-safe palettes.
   Always use built-in safe schemes such as `"colorblind"` or `"Set2"`, and avoid
   `"jet"` or `"rainbow"`.

5. **seaborn and polars compatibility** — seaborn uses the pandas API internally;
   convert polars DataFrames with `.to_pandas()` before passing them in. For large
   datasets, aggregate with polars first, then convert.

6. **violinplot `cut` parameter** — the default `cut=2` extends the KDE beyond the
   data range. For gene expression data set `cut=0` to avoid negative values
   (expression cannot be negative).

7. **Confusing expression level vs. expression pattern heatmaps** — these are two
   fundamentally different analyses. The expression level heatmap uses
   TMM-normalized FPKM directly (color = absolute expression); the expression
   pattern heatmap requires `log2(x+1)` + row-wise Z-score (color = relative change).
   Applying Z-score to an expression level heatmap destroys absolute magnitude
   information; applying no transformation to a pattern heatmap lets highly
   expressed genes dominate clustering. Always decide the biological question
   first, then choose the scenario.

8. **Missing log2 transformation in Scenario B** — applying Z-score directly to raw
   counts or FPKM is a common error. The mean-variance dependence of RNA-seq data
   causes highly expressed genes to dominate clustering. Required order:
   FPKM/counts → `log2(x+1)` → row-wise Z-score. Skip log only when the input is
   already variance-stabilized (VST/rlog).

---

## Verification Checklist

- [ ] Volcano plot axis labels include math expressions (log$_2$, $-$log$_{10}$)
- [ ] Volcano plot threshold reference lines correct (padj=0.05 → Y≈1.3, log2FC=±1)
- [ ] Heatmap scenario determined: (A) expression level vs. (B) expression pattern
- [ ] Input data from `bulk-rnaseq`: TMM-normalized FPKM or raw counts
- [ ] (A) no log or Z-score applied — color represents absolute FPKM
- [ ] (A) sequential colormap used (e.g., magma/viridis)
- [ ] (B) `log2(x+1)` applied (unless input already VST/rlog)
- [ ] (B) Z-score normalization is row-wise (gene level)
- [ ] (B) diverging colormap (RdBu_r) centered at 0
- [ ] Colorblind-safe palette
- [ ] PDF vector output, DPI ≥ 300
- [ ] NaN values filtered or replaced before plotting
- [ ] polars DataFrames converted to pandas before passing to seaborn
- [ ] Faceted plot legend not clipped
- [ ] `sns.despine()` called to remove top and right spines
