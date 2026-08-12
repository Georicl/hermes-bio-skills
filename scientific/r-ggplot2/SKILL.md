---
name: r-ggplot2
description: >
  Use when generating publication-ready data visualizations with R ggplot2.
  Supports dynamic plot generation for any chart type and pre-built specialized plots.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [ggplot2, r, visualization, data-plotting, publication-ready]
    related_skills: [r-ggplot2/heatmap, r-ggplot2/volcano, r-ggplot2/bar, r-ggplot2/violin, r-ggplot2/pop-structure, seaborn, matplotlib]
---

# r-ggplot2 — R Data Visualization Skill

## Overview

This skill generates publication-ready figures using R ggplot2. Load this skill when you need to visualize any type of data plot in R. For specialized plot types (heatmap, volcano), you can optionally load the corresponding sub-skill directly, or let this skill handle it generically.

> **Python alternative**: the same chart types can also be produced in the Python
> ecosystem — statistical plots (volcano, violin, heatmap) via
> [`scientific/seaborn`](../seaborn/SKILL.md), deep-customization plots (Manhattan,
> genome browser tracks, multi-panel) via [`scientific/matplotlib`](../matplotlib/SKILL.md).
> The two language stacks are interchangeable alternatives; choose by user environment/language preference.

## Quick Start

### Load this skill

```
skill_view(name="r-ggplot2")
```

### Load command reference (for syntax lookup)

```
skill_view(name="r-ggplot2/references/ggplot2-commands")
```

### Load pre-built specialized sub-skills (optional)

```
skill_view(name="r-ggplot2/heatmap")
skill_view(name="r-ggplot2/volcano")
```

## Workflow

### Step 1 — Understand the plot type and data structure

Ask the user:
- What type of plot do you need? (scatter, bar, heatmap, volcano, etc.)
- What does your data look like? (provide a sample or describe columns)
- Which journal are you targeting? (determines color style and dimensions)

### Step 2 — Check for pre-built sub-skill

If the user explicitly requested one of the pre-built types (heatmap, volcano), offer to load the corresponding sub-skill for more detailed, publication-grade guidance.

Otherwise, proceed with dynamic generation.

### Step 3 — Generate ggplot2 code

Use the `ggplot2-commands.md` reference to assemble the correct:
- `geom_*()` for the plot type
- `aes()` mappings
- `scale_color_*()` / `scale_fill_*()` for colors
- `theme()` adjustments for publication styling
- `ggsave()` for export

### Step 4 — Verify and export

- Run the code and confirm the plot renders correctly
- Check font rendering (especially for Chinese/special characters)
- Export at correct DPI and dimensions for the target journal

## Publication Standards

### Output dimensions (cm)

| Type | Width |
|------|-------|
| Single column | 8.3 |
| 1.5 column | 12.0 |
| Double column | 15.92 |
| Full page | 24.0 |

Height is typically proportional — use `ggsave()` with `width` and `height` in cm.

### DPI settings

| Format | DPI |
|-------|-----|
| PDF / SVG (vector) | no DPI needed |
| PNG / TIFF (raster) | 300 minimum |
| Nature style | 300 |
| Cell Press | 300 |
| Science | 300 |

### Font guidelines

```r
# For publication, use PostScript-compatible fonts
# For Chinese characters, use showtext:
library(showtext)
showtext_auto()
font_add("Arial", regular = "Arial.ttf", bold = "Arial_Bold.ttf")
```

## Data Preprocessing

Before plotting, ensure data is in the right shape:

```r
# For heatmaps — see r-ggplot2/heatmap sub-skill for full guidance
# Scenario A: Expression level heatmap — use TMM-normalized FPKM directly, NO transformation
# Scenario B: Expression pattern heatmap — log2 + row-wise Z-score
data_log <- log2(data + 1)              # variance stabilization
data_z <- t(scale(t(data_log)))         # row-wise Z-score

# Pivot longer for ggplot2 (most geoms expect long format)
library(tidyr)
data_long <- pivot_longer(data, cols = everything(),
                          names_to = "variable", values_to = "value")

# Group statistics
library(dplyr)
data_sum <- data %>%
  group_by(group) %>%
  summarize(mean = mean(value), sd = sd(value))
```

## Supported Plot Types

This skill handles any ggplot2-supported plot type. Common ones:

| Plot | geom | Use case |
|------|------|----------|
| Scatter | `geom_point()` | Correlation, gene expression |
| Line | `geom_line()` | Time series, trajectory |
| Bar | `geom_col()` | Comparison between groups |
| Boxplot | `geom_boxplot()` | Distribution |
| Violin | `geom_violin()` | Distribution with density |
| Heatmap | `geom_tile()` | Matrix data, gene expression |
| Volcano | `geom_point()` + annotation | DEG visualization |
| Density | `geom_density()` / `geom_density_2d()` | Distribution |
| Ribbon/Area | `geom_ribbon()` | Confidence intervals |

## Pitfalls

- **Aes confusion**: Parameters inside `aes()` are mapped to data; parameters outside are fixed values. Mixing them is a common source of broken plots.
- **Factor order**: Categorical variables default to alphabetical order. Use `factor(..., levels = c(...))` to control order.
- **Chinese characters**: Without proper font setup, Chinese labels render as empty boxes. Use `showtext` package.
- **Legend duplication**: Adding multiple color/fill scales without clearing the old legend causes duplicates.
- **Heatmap preprocessing**: Two distinct scenarios — (A) expression level uses TMM-normalized FPKM
  directly (no log, no Z-score); (B) expression pattern uses `log2(x+1)` then row-wise
  Z-score. Always decide the biological question first. See `r-ggplot2/heatmap` sub-skill.

## Verification Steps

After generating code:
1. Plot renders without error in RStudio or R console
2. Labels are readable (correct font, size ≥ 6pt)
3. Colors are distinguishable in print (test with grayscale conversion)
4. Dimensions match target journal requirements
5. Export format correct (PDF for vector, TIFF/PNG for raster at 300+ DPI)