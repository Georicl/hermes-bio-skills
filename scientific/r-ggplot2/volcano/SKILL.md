---
name: r-ggplot2/volcano
description: >
  Use when generating differential expression volcano plots (DEG visualization) from RNA-seq
  or similar omics data. Produces publication-ready figures with significance (P-value /
  adjusted P-value) on Y-axis and fold change on X-axis, with optional gene labeling.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [differential-expression, volcano-plot, ggplot2, r]
    related_skills: [r-ggplot2, seaborn]
---

# r-ggplot2/volcano — Volcano Plot Skill

## Overview

A volcano plot combines statistical significance (-log10 P-value) with biological relevance
(fold change) to visualize differential expression results. Points above the significance
thresholds in both dimensions are typically labeled as DEGs.

## When to Use

- **Input**: A table with at minimum `gene` (or `symbol`), `log2FC`, and `PValue` columns.
  Works with DESeq2, edgeR, limma, or any DEG tool output.
- **Optional columns**: `padj` (adjusted P-value), `Sig` (significance label: Up/Down/NS),
  `baseMean` (for point size).
- **Output**: PDF + TIFF pair at 15.92 × 12 cm, 300 DPI for TIFF.

## Workflow

### Step 1 — Prepare data

```r
library(dplyr)

df <- df %>%
  mutate(
    neglog10p = -log10(PValue),
    Sig = case_when(
      log2FC > 1  & PValue < 0.05 ~ "Up",
      log2FC < -1 & PValue < 0.05 ~ "Down",
      TRUE                         ~ "NS"
    )
  )
```

> **Thresholds**: FC > 2 (log2FC > 1) and P < 0.05 are typical. Adjust to your field standard.

### Step 2 — Build the plot

```r
library(ggplot2)

p <- ggplot(df, aes(x = log2FC, y = neglog10p, color = Sig)) +
  geom_point(size = 1.5, alpha = 0.6) +
  # Significance cutoffs
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  # Color scale — Up = red, Down = blue, NS = grey
  scale_color_manual(
    values = c("NS" = "grey70", "Up" = "#E41A1C", "Down" = "#377EB8"),
    name = NULL
  ) +
  # Axis labels with math expressions
  labs(
    x = expression(log[2] ~ Fold ~ Change),
    y = expression(-log[10] ~ PValue)
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = c(0.92, 0.85),
    aspect.ratio = 1
  )
```

### Step 3 — Label top DEGs (optional)

```r
# Label top N up- and down-regulated genes
top_genes <- df %>%
  filter(Sig != "NS") %>%
  group_by(Sig) %>%
  slice_max(order_by = neglog10p, n = 5) %>%
  pull(gene)

p <- p +
  geom_text_repel(              # requires ggrepel
    data = df %>% filter(gene %in% top_genes),
    aes(label = gene),
    size = 2.5,
    max.overlaps = 20,
    min.segment.length = 0
  )
```

### Step 4 — Export

```r
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Complete One-Shot Script

```r
library(ggplot2)
library(dplyr)
library(ggrepel)   # for gene labels

# 1. Annotate significance
df <- df %>%
  mutate(
    neglog10p = -log10(PValue),
    Sig = case_when(
      log2FC > 1 & PValue < 0.05 ~ "Up",
      log2FC < -1 & PValue < 0.05 ~ "Down",
      TRUE                        ~ "NS"
    )
  )

# 2. Identify top genes to label
top_genes <- df %>%
  filter(Sig != "NS") %>%
  group_by(Sig) %>%
  slice_max(order_by = neglog10p, n = 5) %>%
  pull(gene)

# 3. Plot
p <- ggplot(df, aes(x = log2FC, y = neglog10p, color = Sig)) +
  geom_point(size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40", linewidth = 0.4) +
  geom_text_repel(
    data = df %>% filter(gene %in% top_genes),
    aes(label = gene),
    size = 2.5,
    max.overlaps = 20,
    min.segment.length = 0
  ) +
  scale_color_manual(values = c("NS" = "grey70", "Up" = "#E41A1C", "Down" = "#377EB8")) +
  labs(x = expression(log[2] ~ Fold ~ Change), y = expression(-log[10] ~ PValue)) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10, color = "black"),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = c(0.92, 0.85),
    aspect.ratio = 1
  )

# 4. Export
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Pitfalls

1. **P-value axis direction**: `-log10(0.05) = 1.3` on Y-axis means P = 0.05 is at 1.3, not at 0.
   Higher is more significant — Y-axis never goes negative.
2. **log2FC sign convention**: Verify your DEG tool uses log2 (not log10 or natural log).
   A 2-fold change = log2FC of 1 or -1, not 2.
3. **Label overcrowding**: Too many gene labels create a messy plot. Use `slice_max` to pick
   the top N per direction (Up/Down), or increase `max.overlaps`.
4. **baseMean for point size**: If you have `baseMean` from DESeq2, mapping it to `size`
   reveals expression level, but use `scale_size_area()` to prevent tiny points.
5. **Aspect ratio**: `aspect.ratio = 1` keeps the FC and P-value scales visually comparable.
   This is standard for volcano plots — do not stretch to fill page.

---

## Verification Checklist

- [ ] X-axis labeled as `log2 Fold Change`, Y-axis as `-log10 PValue`
- [ ] Dashed cutoff lines at the correct thresholds (P = 0.05, |log2FC| = 1)
- [ ] Up genes colored red, Down genes colored blue, NS genes grey
- [ ] Legend shows only "Up" and "Down" (no NS if suppressed)
- [ ] Top DEG genes labeled without overlapping
- [ ] Figure exports as `fig.pdf` + `fig.tiff`, 15.92 × 12 cm, 300 DPI for TIFF
- [ ] Plot renders as square (1:1 aspect ratio)