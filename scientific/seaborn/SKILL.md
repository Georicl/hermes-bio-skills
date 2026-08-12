---
name: seaborn
description: >
  Use when creating statistical visualizations for genomics data on top of matplotlib.
  Produces publication-ready figures including volcano plots, clustered heatmaps
  (expression level or expression pattern with log2 + Z-score), violin/box plots, pair plots,
  and faceted comparisons for aquatic biology genomics research.
  Integrates with pydeseq2, polars, and scikit-learn outputs.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [seaborn, visualization, genomics, statistics, python]
    related_skills: [matplotlib, pydeseq2, polars, scikit-learn, pathway-enrichment, population-genetics, metagenomics, population-genomics-pipeline]
---

# seaborn — Statistical Visualization for Genomics

## Overview

Seaborn 是基于 matplotlib 的统计可视化库，提供简洁的高级 API 绘制基因组学中常用图表。
在水生生物基因组学中，适用于差异表达结果可视化（火山图、热图）、基因共表达分析、
跨物种/组织/季节的表达分布比较，以及多组学相关性探索。

核心优势：
- 内置统计聚合（置信区间、回归拟合）
- 色盲安全调色板（colorblind-safe palettes）
- 与 pandas/polars DataFrame 无缝衔接
- FacetGrid 实现多维度分面比较

> **R 替代方案**：出版级统计图表亦可用 R 生态实现——热图、火山图、小提琴图、柱状图、
> ADMIXTURE 群体结构图见 [`scientific/r-ggplot2`](../r-ggplot2/SKILL.md)（含对应子模块）。

## When to Use

- 需要将 pydeseq2 差异分析结果绘制为火山图（log2FC vs -log10(padj)）。
- 需要展示基因表达量的分布差异（violin/box plot）。
- 需要绘制基因共表达热图（clustered heatmap）。
- 需要进行多组学数据的相关性矩阵可视化（pair plot）。
- 需要按物种、组织、季节等维度进行分面比较（FacetGrid）。

**不适用于：**
- 需要精确控制每一个图形元素位置的场景（使用 matplotlib）。
- 基因组浏览器风格的轨道图（使用 matplotlib subplot）。
- 地理空间数据可视化（使用 matplotlib + cartopy）。

## Installation

```bash
pip install seaborn
```

依赖：matplotlib、pandas、numpy。推荐配合 polars 进行数据预处理。

## Workflow

### 1. 火山图 — 差异表达可视化

承接 pydeseq2 输出的 `dea_results.csv`，绘制 log2FC vs -log10(padj) 火山图。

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

### 2. 热图 — 基因表达可视化

热图有两种完全不同的场景，预处理流程截然不同：

| | (A) 表达量热图 | (B) 表达模式热图 |
|---|---|---|
| **目的** | 展示基因绝对表达水平高低 | 比较基因在不同条件下的相对变化模式 |
| **问题** | “哪些基因高表达/低表达？” | “哪些基因的变化趋势相似？” |
| **输入** | TMM 归一化 FPKM | TMM 归一化 FPKM 或 raw counts |
| **预处理** | **无需转换** — 直接使用 TMM-FPKM | `log2(x+1)` → 行方向 Z-score |
| **颜色含义** | 绝对表达量大小 | 相对变化模式（上调/下调） |

#### Scenario A: 表达量热图（无转换）

直接使用 TMM 归一化 FPKM，颜色反映绝对表达水平。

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
    cmap="magma",                     # 顺序色标：低表达=暗，高表达=亮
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

#### Scenario B: 表达模式热图（log2 + Z-score）

先 `log2(x+1)` 稳定方差，再行方向 Z-score，颜色反映相对变化模式。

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
    cmap="RdBu_r",                  # 发散色标：红=上调，蓝=下调
    center=0,                       # 以 Z-score=0 为中心
    figsize=(12, 16),
    xticklabels=True,
    yticklabels=False,
    col_colors=col_colors,          # 样本分组色带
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

> **注意**：`apply(..., axis=1)` 对每行（基因）独立计算 Z-score。
> 大数据集 (> 5000 基因) 可用 `scipy.stats.zscore` 提升性能。

### 3. Violin / Box Plot — 表达分布比较

适用于跨组织、跨物种、跨季节的基因表达量分布比较。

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

### 4. Pair Plot — 多组学相关性

用于探索多个组学层之间的相关性（如 mRNA vs miRNA vs 甲基化）。

```python
import seaborn as sns

# 选取关键变量进行成对比较
vars_of_interest = ["mRNA_expr", "miRNA_expr", "methylation", "protein_abundance"]

g = sns.pairplot(
    pdf[vars_of_interest + ["species"]],
    hue="species",                # 按物种着色
    diag_kind="kde",              # 对角线为核密度估计
    plot_kws={"alpha": 0.5, "s": 15},
    diag_kws={"linewidth": 1.5},
    palette="colorblind"
)
g.figure.suptitle("Multi-Omics Correlation", y=1.02)
g.savefig("pairplot_multiomics.pdf", bbox_inches="tight")
```

### 5. FacetGrid — 多维度分面比较

适用于同时比较多个物种 × 多个条件下的基因表达模式。

```python
import seaborn as sns
import matplotlib.pyplot as plt

# 不同鱼种 × 不同胁迫条件下的应激基因表达
g = sns.FacetGrid(
    pdf,
    col="species",           # 列：物种
    row="condition",         # 行：胁迫条件
    hue="gene_family",       # 颜色：基因家族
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

### 6. 出版级样式配置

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

1. **padj 为 NaN 的基因** — pydeseq2 对低表达基因的 padj 可能输出 NaN，绘图前必须过滤
   或使用 `clip(lower_bound=...)` 避免 -log10(NaN) 报错。

2. **clustermap 内存占用** — 超过 5000 行时 `clustermap` 计算层次聚类会非常慢且占用
   大量内存。建议先筛选高变基因（如方差 top 500-1000）。

3. **FacetGrid 图例位置** — `add_legend()` 默认放在图外右侧，多列时可能被截断。
   使用 `bbox_to_anchor` 手动调整，或保存时用 `bbox_inches="tight"`。

4. **色盲安全** — 出版期刊通常要求色盲安全调色板。始终使用 `"colorblind"` 或
   `"Set2"` 等内置安全方案，避免 `"jet"` 或 `"rainbow"`。

5. **seaborn 与 polars 兼容性** — seaborn 内部使用 pandas API，传入 polars DataFrame
   前需要调用 `.to_pandas()` 转换。对于大数据集，先用 polars 完成聚合再转换。

6. **violinplot 的 cut 参数** — 默认 `cut=2` 会将核密度估计延伸到数据范围之外。
   基因表达数据中设为 `cut=0` 可避免负值区域出现（表达量不可能为负）。

7. **混淆表达量热图与表达模式热图** — 这是两种完全不同的分析。表达量热图
   直接使用 TMM 归一化 FPKM（颜色=绝对表达量），表达模式热图需要 `log2(x+1)` + 行方向
   Z-score（颜色=相对变化模式）。对表达量热图做 Z-score 会破坏绝对量级信息；
   对模式热图不做转换会让高表达基因主导聚类。必须先确定生物学问题再选择场景。

8. **场景 B 缺少 log2 转换** — 直接对 raw counts 或 FPKM 做 Z-score 是常见错误。
   RNA-seq 数据的均值-方差依赖性导致高表达基因主导聚类。必须：
   FPKM/counts → `log2(x+1)` → 行方向 Z-score。仅当输入已为 VST/rlog 时可跳过 log。

---

## Verification Checklist

- [ ] 火山图的 X/Y 轴标签包含数学表达式（log$_2$、$-$log$_{10}$）
- [ ] 火山图阈值参考线位置正确（padj=0.05 → Y≈1.3, log2FC=±1）
- [ ] 热图场景已确定：(A) 表达量 vs. (B) 表达模式
- [ ] 输入数据来自 `bulk-rnaseq`：TMM 归一化 FPKM 或 raw counts
- [ ] (A) 未进行 log 或 Z-score — 颜色代表绝对 FPKM
- [ ] (A) 使用顺序色标（如 magma/viridis）
- [ ] (B) 已进行 `log2(x+1)` 转换（除非输入已为 VST/rlog）
- [ ] (B) Z-score 标准化为行方向（基因层面）
- [ ] (B) 使用发散色标（RdBu_r）并以 0 为中心
- [ ] 调色板为色盲安全（colorblind-safe）
- [ ] 输出为 PDF 矢量格式，DPI ≥ 300
- [ ] NaN 值已在绘图前过滤或替换
- [ ] polars DataFrame 已转换为 pandas 后传入 seaborn
- [ ] 分面图的图例未被截断
- [ ] `sns.despine()` 已调用以移除顶部和右侧边框
