---
name: r-ggplot2/heatmap
description: >
  Use when generating gene expression heatmaps (Y=Genes, X=Samples),
  microarray, or similar omics data. Supports two distinct scenarios:
  (A) Expression level heatmap — absolute expression, no transformation;
  (B) Expression pattern heatmap — log2 + Z-score for relative patterns.
  Produces publication-ready figures with clustering and annotation bars.
  Supports ggplot2 (small gene sets), ComplexHeatmap (recommended), and pheatmap.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [heatmap, gene-expression, ggplot2, ComplexHeatmap, r, log-transformation, z-score]
    related_skills: [r-ggplot2, seaborn]
---

# r-ggplot2/heatmap — Gene Expression Heatmap Skill

## Overview

A heatmap displays gene expression patterns across samples, using color intensity to
represent expression values. **There are two fundamentally different heatmap types**
with different preprocessing requirements — choosing the wrong one will misrepresent
your data. For large matrices (> 50 genes), dedicated packages
(ComplexHeatmap, pheatmap) outperform ggplot2.

## When to Use

- **Input**: A matrix with genes as rows, samples as columns.
  - From `bulk-rnaseq`: raw counts (`expression_raw_matrix.csv`)
    or TMM-normalized FPKM (`expression_tmm_fpkm_matrix.csv`).
  - **Generic input convention**: any TMM-normalized FPKM expression matrix works
    directly (rows = genes, columns = samples), regardless of the file name — just
    make sure the value type matches the chosen scenario.
- **Python alternative**: the same heatmap scenarios are covered in the clustermap
  section of [`scientific/seaborn`](../seaborn/SKILL.md) (identical preprocessing logic).
- **Optional**: Group annotation columns (e.g., Ctrl vs Treatment, time points).
- **Output**: PDF + TIFF pair at 15.92 × 10 cm (or proportional height), 300 DPI for TIFF.

### Two Heatmap Scenarios — Choose the Right One

| | (A) Expression Level | (B) Expression Pattern |
|---|---|---|
| **Purpose** | Show absolute expression levels | Compare relative expression patterns across conditions |
| **Question** | "Which genes are highly/lowly expressed?" | "Which genes change similarly across conditions?" |
| **Input** | TMM-normalized FPKM | TMM-normalized FPKM or raw counts |
| **Preprocessing** | **None** — use values directly | `log2(x+1)` → row-wise Z-score |
| **Color means** | Absolute expression magnitude | Relative change pattern (up/down) |
| **Clustering** | Optional | Typically yes (reveals co-expression) |

## Which Package to Use

| Scenario | Recommended Package |
|----------|---------------------|
| < 50 genes, simple heatmap | ggplot2 (`geom_tile`) |
| > 50 genes, clustering + annotation | **ComplexHeatmap** (recommended) |
| Legacy alternative | pheatmap |
| Interactive / web | plotly / heatmaply |

ggplot2 approach is shown in §2. **ComplexHeatmap** (§3) is the recommended approach
for publication-quality heatmaps with clustering and annotations.

---

## Workflow

### Step 1 — Prepare data (choose scenario A or B)

#### Scenario A: Expression Level Heatmap (no transformation)

Use TMM-normalized FPKM directly. Color reflects **absolute expression magnitude**.

```r
library(dplyr)

# Read TMM-normalized FPKM from bulk-rnaseq
mat <- df %>%
  column_to_rownames(var = "gene") %>%
  as.matrix()

# No log, no Z-score — use values directly
# Color will represent actual FPKM levels
```

> **When to use Scenario A**: When you want to show which genes are highly expressed
> vs. lowly expressed across samples. The color directly represents expression level
> (e.g., high FPKM = intense color). This is appropriate for showing absolute expression.

#### Scenario B: Expression Pattern Heatmap (log2 + Z-score)

Apply `log2(x+1)` then row-wise Z-score. Color reflects **relative expression pattern**.

```r
library(dplyr)

# Read expression matrix (TMM-normalized FPKM or raw counts)
mat <- df %>%
  column_to_rownames(var = "gene") %>%
  as.matrix()

# Step 1a: log2 transformation — stabilize variance
# Counts/FPKM exhibit mean-variance dependence: variance scales with expression level.
# log2(x+1) compresses dynamic range so Z-score is comparable across genes.
mat_log <- log2(mat + 1)    # +1 pseudo-count avoids log2(0) = -Inf

# Step 1b: row-wise Z-score — center each gene to its own mean
# After log transformation, Z-score reflects relative PATTERN, not absolute level.
mat_z <- t(scale(t(mat_log)))    # scale each row (gene)
mat_z <- na.omit(mat_z)
```

> **When to use Scenario B**: When you want to compare which genes have similar
> up/down patterns across conditions (e.g., co-expression analysis). Z-score makes
> each gene comparable by centering to its own mean — color shows deviation from
> the gene's average, not absolute expression.
>
> **Why log2(x+1) before Z-score?**
> RNA-seq data follows a negative binomial distribution where variance ∝ mean.
> Without log transformation, `scale()` normalizes by raw standard deviation,
> which is dominated by expression magnitude rather than biological variation.
> `log2(x+1)` stabilizes variance, making Z-score comparable across genes.
>
> **Skip log only if** input is already variance-stabilized:
> DESeq2 `vst()` / `rlog()`, edgeR `cpm(log=TRUE)`, or limma `voom()`.

> **Z-score direction**: Row-wise normalization (gene as row) means each gene's
> expression is centered to its own mean. Always clarify which axis to normalize.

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

### Step 3 — ComplexHeatmap (recommended, > 50 genes)

> **Why ComplexHeatmap?** Superior annotation system (both column AND row annotations),
> better clustering control, grid-based rendering (publication-quality), and active maintenance.
> ComplexHeatmap uses `grid` graphics — **not** base R or ggplot2.
> Use `pdf()` / `tiff()` + `dev.off()` for export. `ggsave()` will produce blank output.

```r
library(ComplexHeatmap)
library(circlize)

# ── Column (sample) annotations ──
col_anno <- data.frame(
  Group = factor(c(rep("Ctrl", 3), rep("Treat", 3)), levels = c("Ctrl", "Treat"))
)
rownames(col_anno) <- colnames(mat_z)

anno_colors <- list(
  Group = c(Ctrl = "#E41A1C", Treat = "#377EB8")
)

# ── Row (gene) annotations (optional) ──
row_anno <- data.frame(
  Pathway = c(rep("Metabolism", 10), rep("Signaling", 15), rep("Other", 25))
)
rownames(row_anno) <- rownames(mat_z)

row_anno_colors <- list(
  Pathway = c(Metabolism = "#4DAF4A", Signaling = "#984EA3", Other = "#FF7F00")
)

# ── Color palette for Z-score ──
# Diverging palette centered at 0: blue (low) → white (mid) → red (high)
heat_colors <- colorRamp2(c(-2, 0, 2), c("#377EB8", "#FFFFFF", "#E41A1C"))

# ── Build heatmap ──
ht <- Heatmap(
  mat_z,
  name = "Z-score",                              # legend title
  col = heat_colors,

  # Clustering
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",

  # Row (gene) labels
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 7),
  row_names_side = "right",                       # labels on right side

  # Column (sample) labels
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,

  # Annotations
  top_annotation = HeatmapAnnotation(
    df = col_anno,
    col = anno_colors,
    annotation_height = unit(5, "mm")
  ),
  right_annotation = rowAnnotation(
    df = row_anno,
    col = row_anno_colors,
    annotation_width = unit(5, "mm")
  ),

  # Cell appearance
  rect_gp = gpar(col = NA),                       # no cell borders
  border_gp = gpar(col = "black", lwd = 1),

  # Heatmap size control
  heatmap_width = unit(12, "cm"),
  heatmap_height = unit(15, "cm")
)

# ── Export: PDF (vector) ──
pdf("fig.pdf", width = 15.92 / 2.54, height = 18 / 2.54)
draw(ht, annotation_legend_side = "right")
dev.off()

# ── Export: TIFF (raster, 300 DPI) ──
tiff("fig.tiff", width = 15.92 / 2.54, height = 18 / 2.54,
     units = "in", res = 300, compression = "lzw")
draw(ht, annotation_legend_side = "right")
dev.off()
```

> **ComplexHeatmap tips**:
> - Use `colorRamp2()` for precise color mapping with defined breakpoints.
> - `draw()` must be called inside the graphics device (`pdf()`/`tiff()`) block.
> - For > 200 genes, set `show_row_names = FALSE` to avoid label overlap.
> - Add `row_dend_side = "left"` or `column_dend_side = "top"` to customize dendrogram position.

---

## Complete One-Shot Script (ggplot2, ≤ 50 genes)

### Scenario A: Expression Level (no transformation)

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)

# 1. Prepare data: TMM-FPKM directly, NO log, NO Z-score
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()

# 2. Pivot to long format
df_long <- mat %>%
  as.data.frame() %>%
  tibble::rownames_to_column("gene") %>%
  pivot_longer(cols = -gene, names_to = "sample", values_to = "expr")

# 3. Plot — color = expression level (FPKM)
p <- ggplot(df_long, aes(x = sample, y = gene, fill = expr)) +
  geom_tile(color = "white", linewidth = 0.3) +
  scale_fill_viridis_c(name = "FPKM (TMM)", option = "magma") +
  labs(x = "", y = "") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    panel.grid = element_blank()
  )

ggsave("fig_expression.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig_expression.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

### Scenario B: Expression Pattern (log2 + Z-score)

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(RColorBrewer)

# 1. Prepare data: matrix → log2 → Z-score
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()
mat_log <- log2(mat + 1)                  # log transformation first
mat_z <- na.omit(t(scale(t(mat_log))))    # then row-wise Z-score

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

ggsave("fig_pattern.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig_pattern.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Complete One-Shot Script (ComplexHeatmap, > 50 genes)

### Scenario A: Expression Level (no transformation)

```r
library(ComplexHeatmap)
library(circlize)
library(dplyr)

# 1. Prepare data: TMM-FPKM directly, NO log, NO Z-score
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()

# 2. Column annotations
col_anno <- data.frame(
  Group = factor(c(rep("Ctrl", 3), rep("Treat", 3)), levels = c("Ctrl", "Treat"))
)
rownames(col_anno) <- colnames(mat)
anno_colors <- list(Group = c(Ctrl = "#E41A1C", Treat = "#377EB8"))

# 3. Build + export — color = expression level (FPKM)
ht <- Heatmap(
  mat,
  name = "FPKM (TMM)",
  col = colorRamp2(
    c(0, quantile(mat, 0.75), max(mat)),
    c("#000000", "#FF8C00", "#FFFF00")     # sequential: black → orange → yellow
  ),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  show_row_names = (nrow(mat) <= 200),
  row_names_gp = gpar(fontsize = 7),
  row_names_side = "right",
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,
  top_annotation = HeatmapAnnotation(df = col_anno, col = anno_colors,
                                     annotation_height = unit(5, "mm")),
  rect_gp = gpar(col = NA),
  heatmap_width = unit(12, "cm"),
  heatmap_height = unit(15, "cm")
)

pdf("fig_expression.pdf", width = 15.92 / 2.54, height = 18 / 2.54)
draw(ht, annotation_legend_side = "right")
dev.off()

tiff("fig_expression.tiff", width = 15.92 / 2.54, height = 18 / 2.54,
     units = "in", res = 300, compression = "lzw")
draw(ht, annotation_legend_side = "right")
dev.off()
```

### Scenario B: Expression Pattern (log2 + Z-score)

```r
library(ComplexHeatmap)
library(circlize)
library(dplyr)

# 1. Prepare data: matrix → log2 → Z-score
mat <- df %>% column_to_rownames(var = "gene") %>% as.matrix()
mat_log <- log2(mat + 1)
mat_z <- na.omit(t(scale(t(mat_log))))

# 2. Column (sample) annotations
col_anno <- data.frame(
  Group = factor(c(rep("Ctrl", 3), rep("Treat", 3)), levels = c("Ctrl", "Treat"))
)
rownames(col_anno) <- colnames(mat_z)
anno_colors <- list(Group = c(Ctrl = "#E41A1C", Treat = "#377EB8"))

# 3. Build + export
ht <- Heatmap(
  mat_z,
  name = "Z-score",
  col = colorRamp2(c(-2, 0, 2), c("#377EB8", "#FFFFFF", "#E41A1C")),
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  clustering_method_rows = "ward.D2",
  clustering_method_columns = "ward.D2",
  show_row_names = (nrow(mat_z) <= 200),
  row_names_gp = gpar(fontsize = 7),
  row_names_side = "right",
  show_column_names = TRUE,
  column_names_gp = gpar(fontsize = 9),
  column_names_rot = 45,
  top_annotation = HeatmapAnnotation(df = col_anno, col = anno_colors,
                                     annotation_height = unit(5, "mm")),
  rect_gp = gpar(col = NA),
  heatmap_width = unit(12, "cm"),
  heatmap_height = unit(15, "cm")
)

pdf("fig_pattern.pdf", width = 15.92 / 2.54, height = 18 / 2.54)
draw(ht, annotation_legend_side = "right")
dev.off()

tiff("fig_pattern.tiff", width = 15.92 / 2.54, height = 18 / 2.54,
     units = "in", res = 300, compression = "lzw")
draw(ht, annotation_legend_side = "right")
dev.off()
```

---

## Pitfalls

1. **Confusing expression level vs. pattern heatmap**: These are two fundamentally
   different analyses. Expression level heatmap uses TMM-normalized FPKM directly (color = absolute
   expression). Expression pattern heatmap uses `log2(x+1)` + row-wise Z-score (color =
   relative change). Applying Z-score to an expression level heatmap destroys the absolute
   magnitude information. Applying no transformation to a pattern heatmap lets highly
   expressed genes dominate clustering. Always decide the biological question first.
2. **Skipping log transformation before Z-score (Scenario B)**: Directly applying
   `scale()` to raw counts or FPKM is a critical error. Without `log2(x+1)`, the
   mean-variance dependence causes highly expressed genes to dominate clustering.
   Always: raw/FPKM → `log2(x+1)` → `scale()` (row-wise). Only skip log if input
   is already variance-stabilized (DESeq2 VST/rlog, edgeR cpm log).
3. **Z-score normalization direction**: `scale()` normalizes columns by default.
   For gene-wise Z-score, use `t(scale(t(mat)))` — transpose first, then scale, then transpose back.
   If you normalize the wrong axis, genes cluster by sample groups instead of co-expression patterns.
4. **NA handling**: `scale()` produces NA if a row has zero variance (common after log
   transformation of constant genes). Use `na.omit()` before plotting or the heatmap will
   fail silently with empty tiles.
5. **Brewer palette limits**: `brewer.pal(11, "RdBu")` gives exactly 11 colors. Set `breaks`
   to match (e.g., `seq(-2, 2, length.out = 11)`) or the color mapping will misalign.
   With ComplexHeatmap, prefer `colorRamp2()` for continuous color mapping.
6. **Gene label readability**: > 50 genes with 8pt labels creates an unreadable plot.
   Use `row_names_gp = gpar(fontsize = 6-7)` in ComplexHeatmap, or filter to top variable genes.
   For > 200 genes, set `show_row_names = FALSE`.
7. **Dendrogram vs. annotation bar**: When cutting a clustered heatmap, the row order no
   longer matches the original gene order. Always report the clustering method (e.g., ward.D2)
   in figure legends.
8. **ggplot2 performance**: `geom_tile()` redraws the entire plot at export resolution.
   For matrices > 100 rows, switch to ComplexHeatmap — ggplot2 can take 30+ seconds or crash.
9. **ComplexHeatmap + ggsave = blank file**: ComplexHeatmap uses `grid` graphics.
   `ggsave()` captures ggplot2 objects only. Always use `pdf()` / `tiff()` + `dev.off()`
   with `draw()` called inside the device block.
10. **ComplexHeatmap `draw()` placement**: `draw(ht)` must be called AFTER opening the
   graphics device (`pdf()`/`tiff()`) and BEFORE `dev.off()`. Calling `draw()` outside
   the device block renders to screen only; the file will be empty.

---

## Verification Checklist

- [ ] **Scenario identified**: Expression level (A) vs. expression pattern (B)
- [ ] Input data type matches scenario: TMM-normalized FPKM from `bulk-rnaseq`
- [ ] (A) No log or Z-score applied — color represents absolute FPKM
- [ ] (B) `log2(x+1)` applied BEFORE Z-score
- [ ] (B) Z-score normalization applied row-wise (each gene centered to mean = 0, sd = 1)
- [ ] (A) Sequential color palette (e.g., magma/viridis) for expression levels
- [ ] (B) Diverging color palette (e.g., RdBu) centered at 0 for Z-score
- [ ] Sample labels readable (angled at 45° if many samples)
- [ ] Gene labels readable (font size appropriate; hidden if > 200)
- [ ] Column (sample) and/or row (gene) annotations included where applicable
- [ ] Figure exports as `fig.pdf` + `fig.tiff`, 15.92 cm wide, 300 DPI for TIFF
- [ ] Clustering method (ward.D2) reported in figure legend if applicable
- [ ] `draw()` called inside `pdf()`/`tiff()` device block (ComplexHeatmap)