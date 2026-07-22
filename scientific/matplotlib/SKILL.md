---
name: matplotlib
description: >
  Use when building foundational or highly customized plots for genomics publication,
  including Manhattan plots, genome browser-style tracks, multi-panel figures with
  GridSpec, and geographic sampling maps. Provides fine-grained control over every
  figure element for aquatic biology research.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [matplotlib, visualization, genomics, publication, python]
    related_skills: [seaborn, biopython, polars, phylogenetics, population-genomics-pipeline]
---

# matplotlib — Foundational Plotting for Genomics

## Overview

Matplotlib 是 Python 最基础且最灵活的绑图库，提供对图形每一个元素的精确控制。
在水生生物基因组学中，适用于绘制 Manhattan plot（GWAS 关联信号）、基因组浏览器风格
轨道图、多面板出版级拼图（GridSpec）、采样地点地理分布图（配合 cartopy），
以及物种丰度分布等自定义可视化。

核心优势：
- 完全控制每个图形元素（位置、颜色、字体、标注）
- GridSpec 实现复杂多面板布局
- 支持 PDF/SVG 矢量输出，字体嵌入
- 与 cartopy 集成绘制地理空间图

## When to Use

- 绘制 Manhattan plot（染色体 × -log10(p) 关联信号图）。
- 绘制基因组浏览器风格的多轨道图（多 subplot 共享 X 轴）。
- 需要 GridSpec 进行复杂多面板排版（如 2×3 + 共享 colorbar）。
- 需要在图上添加自定义标注（箭头、文本框、FancyArrowPatch）。
- 绘制采样地点地图（配合 cartopy）。
- 绘制深度剖面图或物种丰度分布图。

**不适用于：**
- 统计聚合类图表（violin、box、pair plot）— 使用 seaborn 更简洁。
- 聚类热图 — 使用 seaborn clustermap。
- 交互式可视化 — 使用 plotly 或 bokeh。

## Installation

```bash
pip install matplotlib
```

可选依赖（按需安装）：
```bash
pip install cartopy    # 地理空间绑图
pip install adjustText # 自动避让文本标注
```

## Workflow

### 1. Manhattan Plot — GWAS 关联信号

展示全基因组范围内的显著关联位点。

```python
import polars as pl
import matplotlib.pyplot as plt
import numpy as np

# 读取 GWAS 结果：CHR, BP, P
df = pl.read_csv("gwas_results.csv")
df = df.with_columns(
    pl.col("P").clip(lower_bound=1e-300).log10().neg().alias("neglog10p")
)
pdf = df.to_pandas()

# 为每条染色体分配交替颜色
chroms = pdf["CHR"].unique()
color_map = {c: ("#377EB8" if i % 2 == 0 else "#999999")
             for i, c in enumerate(sorted(chroms))}
pdf["color"] = pdf["CHR"].map(color_map)

# 计算每条染色体的累积偏移（使所有点排在同一 X 轴上）
chrom_offsets = {}
cumulative = 0
for c in sorted(chroms):
    chrom_offsets[c] = cumulative
    cumulative += pdf[pdf["CHR"] == c]["BP"].max()
pdf["x"] = pdf.apply(lambda row: row["BP"] + chrom_offsets[row["CHR"]], axis=1)

# 绘制
fig, ax = plt.subplots(figsize=(16, 5))
ax.scatter(pdf["x"], pdf["neglog10p"], c=pdf["color"], s=6, alpha=0.7, edgecolors="none")

# 全基因组显著性阈值
ax.axhline(-np.log10(5e-8), ls="--", lw=0.8, color="red", label="Genome-wide (5e-8)")
ax.axhline(-np.log10(1e-5), ls=":", lw=0.8, color="orange", label="Suggestive (1e-5)")

# X 轴刻度标注为染色体编号
tick_positions = [pdf[pdf["CHR"] == c]["x"].median() for c in sorted(chroms)]
ax.set_xticks(tick_positions)
ax.set_xticklabels(sorted(chroms), fontsize=8)
ax.set_xlabel("Chromosome")
ax.set_ylabel("$-$log$_{10}$(P-value)")
ax.legend(frameon=False, loc="upper right")
ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)

fig.savefig("manhattan_plot.pdf", bbox_inches="tight")
```

### 2. 基因组浏览器风格轨道图

多 subplot 共享 X 轴，展示不同注释轨道。

```python
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
import numpy as np

# 示例：展示一个基因座上的多轨道信息
fig, axes = plt.subplots(
    4, 1, figsize=(14, 8), sharex=True,
    gridspec_kw={"height_ratios": [1, 2, 2, 1], "hspace": 0.05}
)

region_start, region_end = 1_500_000, 1_600_000

# 轨道 1：基因结构
ax = axes[0]
# 外显子（方块）和内含子（连线）
exons = [(1_520_000, 1_525_000), (1_540_000, 1_548_000), (1_570_000, 1_575_000)]
for start, end in exons:
    ax.add_patch(FancyBboxPatch(
        (start, 0.3), end - start, 0.4,
        boxstyle="round,pad=0", facecolor="#377EB8", edgecolor="black", linewidth=0.5
    ))
# 内含子连线
for i in range(len(exons) - 1):
    ax.plot([exons[i][1], exons[i+1][0]], [0.5, 0.5], "k-", lw=0.8)
ax.set_ylabel("Gene", fontsize=9, rotation=0, ha="right", va="center")
ax.set_xlim(region_start, region_end)
ax.set_ylim(0, 1)
ax.set_yticks([])

# 轨道 2：ChIP-seq 信号（填充曲线）
ax = axes[1]
x = np.linspace(region_start, region_end, 1000)
signal = np.random.exponential(2, len(x)) * np.sin(x / 5000) ** 2
ax.fill_between(x, signal, alpha=0.5, color="#E41A1C")
ax.set_ylabel("ChIP-seq", fontsize=9, rotation=0, ha="right", va="center")

# 轨道 3：ATAC-seq 信号
ax = axes[2]
atac_signal = np.random.exponential(1.5, len(x)) * np.cos(x / 3000) ** 2
ax.fill_between(x, atac_signal, alpha=0.5, color="#4DAF4A")
ax.set_ylabel("ATAC-seq", fontsize=9, rotation=0, ha="right", va="center")

# 轨道 4：SNP 密度（柱状图）
ax = axes[3]
bins = np.linspace(region_start, region_end, 50)
snp_counts = np.random.poisson(5, len(bins) - 1)
ax.bar(bins[:-1], snp_counts, width=np.diff(bins)[0], color="#FF7F00", alpha=0.7, edgecolor="none")
ax.set_ylabel("SNPs", fontsize=9, rotation=0, ha="right", va="center")
ax.set_xlabel(f"Position on Chr1 ({region_start:,}–{region_end:,})")

# 格式化 X 轴刻度为 Mb
ax.xaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v/1e6:.2f} Mb"))

for a in axes:
    a.spines["top"].set_visible(False)
    a.spines["right"].set_visible(False)

fig.savefig("genome_tracks.pdf", bbox_inches="tight")
```

### 3. GridSpec 多面板出版拼图

复杂布局：如 2×2 主图 + 底部 colorbar。

```python
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
import numpy as np

fig = plt.figure(figsize=(12, 10), constrained_layout=True)
gs = GridSpec(2, 2, figure=fig, hspace=0.3, wspace=0.3)

# 左上：散点图
ax1 = fig.add_subplot(gs[0, 0])
ax1.scatter(np.random.randn(200), np.random.randn(200), s=10, alpha=0.5)
ax1.set_title("PCA: PC1 vs PC2")

# 右上：折线图
ax2 = fig.add_subplot(gs[0, 1])
ax2.plot(range(10), np.cumsum(np.random.randn(10)), "o-")
ax2.set_title("Cumulative Variance")

# 左下：柱状图
ax3 = fig.add_subplot(gs[1, 0])
ax3.bar(["Sp.A", "Sp.B", "Sp.C", "Sp.D"], [120, 85, 200, 150], color="#377EB8")
ax3.set_title("DEG Counts by Species")

# 右下：热图
ax4 = fig.add_subplot(gs[1, 1])
data = np.random.randn(10, 10)
im = ax4.imshow(data, cmap="RdBu_r", aspect="auto")
ax4.set_title("Correlation Matrix")
fig.colorbar(im, ax=ax4, fraction=0.046, pad=0.04)

fig.savefig("multipanel_figure.pdf", bbox_inches="tight")
```

### 4. 采样地点地图（配合 cartopy）

水生生物研究中展示采样站位的地理位置。

```python
import matplotlib.pyplot as plt
import cartopy.crs as ccrs
import cartopy.feature as cfeature

# 采样站位坐标
stations = {
    "渤海": (119.5, 38.5),
    "黄海": (122.0, 35.0),
    "东海": (123.5, 29.0),
    "南海": (114.0, 18.5),
}

fig, ax = plt.subplots(
    figsize=(10, 8),
    subplot_kw={"projection": ccrs.PlateCarree()}
)
ax.set_extent([105, 135, 10, 45], crs=ccrs.PlateCarree())

# 添加地理要素
ax.add_feature(cfeature.LAND, facecolor="#F5F5DC")
ax.add_feature(cfeature.OCEAN, facecolor="#D6EAF8")
ax.add_feature(cfeature.COASTLINE, linewidth=0.8)
ax.add_feature(cfeature.BORDERS, linewidth=0.5, linestyle=":")

# 标注采样站位
for name, (lon, lat) in stations.items():
    ax.plot(lon, lat, "o", color="#E41A1C", markersize=10,
            transform=ccrs.PlateCarree(), zorder=5)
    ax.annotate(
        name, (lon, lat),
        textcoords="offset points", xytext=(8, 8),
        fontsize=10, transform=ccrs.PlateCarree()
    )

ax.set_title("Sampling Locations")
fig.savefig("sampling_map.pdf", bbox_inches="tight")
```

### 5. 深度剖面与物种丰度分布

水生环境梯度数据的可视化。

```python
import matplotlib.pyplot as plt
import numpy as np

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 6))

# 左：温度/盐度深度剖面
depths = np.array([0, 5, 10, 20, 50, 100, 200, 500])
temp = np.array([25, 24, 22, 18, 12, 8, 5, 3])
salinity = np.array([33, 33.2, 33.5, 34, 34.5, 34.8, 35, 35.1])

ax1.plot(temp, -depths, "o-", color="#E41A1C", label="Temperature (°C)")
ax1.plot(salinity, -depths, "s--", color="#377EB8", label="Salinity (PSU)")
ax1.set_xlabel("Value")
ax1.set_ylabel("Depth (m)")
ax1.legend(frameon=False)
ax1.set_title("Depth Profile")

# 右：物种丰度分布（对数正态）
species = [f"Sp.{chr(65+i)}" for i in range(12)]
abundance = np.sort(np.random.lognormal(3, 1.5, 12))[::-1]
colors = plt.cm.viridis(np.linspace(0.2, 0.8, len(species)))

ax2.barh(species, abundance, color=colors, edgecolor="white")
ax2.set_xscale("log")
ax2.set_xlabel("Abundance (log scale)")
ax2.set_title("Species Abundance Distribution")
ax2.invert_yaxis()

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

fig.tight_layout()
fig.savefig("depth_abundance.pdf", bbox_inches="tight")
```

### 6. rcParams 与出版级配置

```python
import matplotlib.pyplot as plt

# 全局出版级配置（在脚本开头调用一次）
plt.rcParams.update({
    # 字体
    "font.family": "Arial",
    "font.size": 11,
    "mathtext.fontset": "stix",         # 数学公式字体

    # 图形
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "figure.constrained_layout.use": True,

    # 坐标轴
    "axes.linewidth": 1.0,
    "axes.labelsize": 12,
    "axes.titlesize": 13,
    "axes.spines.top": False,           # 默认隐藏顶部边框
    "axes.spines.right": False,         # 默认隐藏右侧边框

    # 刻度
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "xtick.direction": "out",
    "ytick.direction": "out",

    # PDF 字体嵌入（出版必需）
    "pdf.fonttype": 42,                 # TrueType 字体（可编辑）
    "ps.fonttype": 42,

    # 图例
    "legend.frameon": False,
    "legend.fontsize": 10,
})
```

---

## Common Pitfalls

1. **PDF 字体未嵌入** — 期刊要求字体可编辑。必须设置 `pdf.fonttype = 42`（TrueType），
   否则字体被栅格化导致无法在 PDF 编辑器中编辑。

2. **constrained_layout vs tight_layout** — 两者不能同时使用。推荐 `constrained_layout`，
   它在创建图形时自动计算布局，而 `tight_layout` 在保存时计算，多面板场景下更可靠。

3. **Manhattan plot 性能** — 当 SNP 数量超过 100 万时，`scatter` 会非常慢。
   使用 `rasterized=True` 将散点栅格化以减小 PDF 文件大小。

4. **共享 X 轴时的刻度** — `sharex=True` 时中间行的 X 轴刻度标签会被自动隐藏。
   若需要显示，手动调用 `ax.tick_params(labelbottom=True)`。

5. **cartopy 投影变换** — 在 `ax.plot()` 中必须传入 `transform=ccrs.PlateCarree()`
   指定数据坐标系，否则经纬度坐标不会正确投影到地图上。

6. **annotate 与坐标变换** — `ax.annotate()` 默认使用数据坐标。如果标注文字被裁切，
   检查 `clip_on=False` 或使用 `fig.canvas.draw()` 后获取实际边界。

---

## Verification Checklist

- [ ] `pdf.fonttype = 42` 已设置（TrueType 字体嵌入）
- [ ] 图形使用 `constrained_layout=True` 或 `bbox_inches="tight"` 保存
- [ ] 多面板图的子图编号（A, B, C）位置一致
- [ ] Manhattan plot 染色体交替着色，X 轴标注染色体编号
- [ ] 基因组轨道图共享 X 轴，`sharex=True` 正确传递
- [ ] 地图投影中所有数据点传入 `transform=ccrs.PlateCarree()`
- [ ] 输出 PDF 文件大小合理（< 10 MB，若含大量散点需 `rasterized=True`）
- [ ] 所有坐标轴标签包含单位
- [ ] 隐藏了顶部和右侧边框（spines）
