---
name: r-ggplot2/heatmap
description: >
  Use when generating gene expression heatmaps (Y=Genes, X=Samples),
  microarray, or similar omics data. Produces publication-ready figures with Z-score
  normalization, clustering, and annotation bars.
version: 1.0.0
author: Yang Xiang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [heatmap, gene-expression, ggplot2, r, pheatmap]
    related_skills: [r-ggplot2]
---

# r-ggplot2/heatmap — Gene Expression Heatmap Skill

## Overview

A heatmap displays gene expression patterns across samples, using color intensity to
represent expression levels. For large matrices (> 50 genes), dedicated packages
(pheatmap, ComplexHeatmap) outperform ggplot2. This skill provides both approaches
and guides you to choose the right one.

## When to Use

- **Input**: A matrix with genes as rows, samples as columns (or a long-format table).
- **Optional**: Group annotation columns (e.g., Ctrl vs Treatment, time points).
- **Output**: PDF + TIFF pair at 15.92 × 10 cm (or proportional height), 300 DPI for TIFF.

## Which Package to Use

| Scenario | Recommended Package |
|----------|---------------------|
| < 50 genes, simple heatmap | ggplot2 (`geom_tile`) |
| > 50 genes, needs clustering | pheatmap |
| Complex, multi-panel, annotate | ComplexHeatmap |
| Interactive / web | plotly / heatmaply |

ggplot2 approach is shown below. For pheatmap, see §5.

---

## Workflow

### Step 1 — Prepare data (wide matrix)

```r
library(dplyr)
library(tidyr)

# Ensure genes as row names, samples as columns
mat <- df %>%
  column_to_rownames(var = "gene") %>%   # gene as rownames
  as.matrix()

# Z-score normalization (row-wise: each gene across samples)
mat_z <- t(scale(t(mat)))                # scale each row (gene)
mat_z <- na.omit(mat_z)
```

> **Z-score direction**: Row-wise normalization (gene as row) means each gene's
> expression is centered to its own mean. Column-wise normalization compares genes
> within each sample. Always clarify which axis to normalize.

### Step 2 — ggplot2 approach (≤ 50 genes)

```r
library(ggplot2)
library(reshape2)
library(viridis)

# Pivot to long format
df_long <- mat_z %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(cols = -gene, names_to = "sample", values_to = "expr")

# Plot
p <- ggplot(df_long, aes(x = sample, y = gene, fill = expr)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(
    colors = rev(brewer.pal(11, "RdBu")),
    limits = c(-2, 2),
    name = "Z-score"
  ) +
  labs(x = "", y = "") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    panel.grid = element_blank(),
    legend.key.height = unit(0.5, "cm")
  ) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0))

ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

### Step 3 — Annotate groups (optional)

```r
# Sample group annotation bar
annotation_col <- data.frame(
  Group = c(rep("Ctrl", 3), rep("Treat", 3))
)
rownames(annotation_col) <- colnames(mat_z)

annotation_colors <- list(
  Group = c(Ctrl = "#E41A1C", Treat = "#377EB8")
)

# Use pheatmap for annotation support (see §5)
```

### Step 4 — Clustering with pheatmap

```r
library(pheatmap)

p <- pheatmap(
  mat_z,
  cluster_rows = TRUE,      # cluster genes
  cluster_cols = TRUE,       # cluster samples
  clustering_method = "ward.D2",
  cutree_rows = 3,           # number of gene clusters
  cutree_cols = 2,          # number of sample clusters
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  annotation_legend = TRUE,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 7,
  fontsize_col = 9,
  color = rev(brewer.pal(11, "RdBu")),
  breaks = seq(-2, 2, length.out = 11),
  border_color = NA,
  legend = TRUE
)

# Export
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Complete One-Shot Script (ggplot2, ≤ 50 genes)

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)

# 1. Prepare data
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()
mat_z <- na.omit(t(scale(t(mat))))

# 2. Pivot to long format
df_long <- mat_z %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(cols = -gene, names_to = "sample", values_to = "expr")

# 3. Plot
p <- ggplot(df_long, aes(x = sample, y = gene, fill = expr)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_gradientn(
    colors = rev(brewer.pal(11, "RdBu")),
    limits = c(-2, 2),
    name = "Z-score"
  ) +
  labs(x = "", y = "") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    panel.grid = element_blank()
  )

ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Complete One-Shot Script (pheatmap, > 50 genes)

```r
library(pheatmap)
library(dplyr)

# 1. Prepare data
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()
mat_z <- na.omit(t(scale(t(mat))))

# 2. Annotation
annotation_col <- data.frame(
  Group = c(rep("Ctrl", 3), rep("Treat", 3))
)
rownames(annotation_col) <- colnames(mat_z)

annotation_colors <- list(
  Group = c(Ctrl = "#E41A1C", Treat = "#377EB8")
)

# 3. Plot with clustering
p <- pheatmap(
  mat_z,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  clustering_method = "ward.D2",
  cutree_rows = 3,
  cutree_cols = 2,
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_rownames = TRUE,
  show_colnames = TRUE,
  fontsize_row = 7,
  fontsize_col = 9,
  color = rev(brewer.pal(11, "RdBu")),
  breaks = seq(-2, 2, length.out = 11),
  border_color = NA
)

# 4. Export
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Pitfalls

1. **Z-score normalization direction**: `scale()` normalizes columns by default.
   For gene-wise Z-score, use `t(scale(t(mat)))` — transpose first, then scale, then transpose back.
   If you normalize the wrong axis, genes cluster by sample groups instead of co-expression patterns.
2. **NA handling**: `scale()` produces NA if a row has zero variance. Use `na.omit()` before
   plotting or the heatmap will fail silently with empty tiles.
3. **Brewer palette limits**: `brewer.pal(11, "RdBu")` gives exactly 11 colors. Set `breaks`
   to match (e.g., `seq(-2, 2, length.out = 11)`) or the color mapping will misalign.
4. **Gene label readability**: > 50 genes with 8pt labels creates an unreadable plot.
   Use `fontsize_row = 6-7` in pheatmap, or filter to top variable genes.
5. **Dendrogram vs. annotation bar**: When cutting a clustered heatmap, the row order no
   longer matches the original gene order. Always report the clustering method (e.g., ward.D2)
   in figure legends.
6. **ggplot2 performance**: `geom_tile()` redraws the entire plot at export resolution.
   For matrices > 100 rows, switch to pheatmap — ggplot2 can take 30+ seconds or crash.

---

## Verification Checklist

- [ ] Matrix is genes × samples (genes as rows)
- [ ] Z-score normalization applied correctly (each gene centered to mean = 0, sd = 1)
- [ ] Color scale is symmetric: red = high, blue = low, white = 0 (diverging palette)
- [ ] Sample labels readable (angled at 45° if many samples)
- [ ] Gene labels readable (font size appropriate for number of genes)
- [ ] Legend shows Z-score with correct range and midpoint at 0
- [ ] Figure exports as `fig.pdf` + `fig.tiff`, 15.92 cm wide, 300 DPI for TIFF
- [ ] Clustering method reported in figure legend if applicable