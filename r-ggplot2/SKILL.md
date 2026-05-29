---
name: r-ggplot2
description: R ggplot2 based data visualization for publication-level figures. Supports dynamic plot generation for any chart type and pre-built specialized plots (heatmap, volcano, PCA, GO enrichment).
category: data-viz
---

# r-ggplot2 — R Data Visualization Skill

## Overview

This skill generates publication-ready figures using R ggplot2. Load this skill when you need to visualize any type of data plot in R. For specialized plot types (heatmap, volcano, PCA, GO enrichment), you can optionally load the corresponding sub-skill directly, or let this skill handle it generically.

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
skill_view(name="r-ggplot2/pca")
skill_view(name="r-ggplot2/go-enrichment")
```

## Workflow

### Step 1 — Understand the plot type and data structure

Ask the user:
- What type of plot do you need? (scatter, bar, heatmap, volcano, etc.)
- What does your data look like? (provide a sample or describe columns)
- Which journal are you targeting? (determines color style and dimensions)

### Step 2 — Check for pre-built sub-skill

If the user explicitly requested one of the pre-built types (heatmap, volcano, PCA, GO enrichment), offer to load the corresponding sub-skill for more detailed, publication-grade guidance.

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
# Z-score normalization for heatmaps
data_z <- scale(data)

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
| PCA | `geom_point()` + ellipse | Dimensionality reduction |
| GO Enrichment | `geom_point()` / `geom_col()` | Functional enrichment |
| Density | `geom_density()` / `geom_density_2d()` | Distribution |
| Ribbon/Area | `geom_ribbon()` | Confidence intervals |

## Pitfalls

- **Aes confusion**: Parameters inside `aes()` are mapped to data; parameters outside are fixed values. Mixing them is a common source of broken plots.
- **Factor order**: Categorical variables default to alphabetical order. Use `factor(..., levels = c(...))` to control order.
- **Chinese characters**: Without proper font setup, Chinese labels render as empty boxes. Use `showtext` package.
- **Legend duplication**: Adding multiple color/fill scales without clearing the old legend causes duplicates.
- **Z-score for heatmaps**: Always clarify whether rows or columns should be normalized independently.

## Verification Steps

After generating code:
1. Plot renders without error in RStudio or R console
2. Labels are readable (correct font, size ≥ 6pt)
3. Colors are distinguishable in print (test with grayscale conversion)
4. Dimensions match target journal requirements
5. Export format correct (PDF for vector, TIFF/PNG for raster at 300+ DPI)