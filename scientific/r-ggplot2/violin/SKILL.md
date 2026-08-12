---
name: r-ggplot2/violin
description: >
  Use when generating violin plots with overlayed jitter points and significance
  brackets (asterisks marked with black horizontal lines connecting groups). For
  expression distribution comparison between groups.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [bioinformatics, violin-plot, significance, ggplot2, r, ggprism]
    related_skills: [r-ggplot2, r-ggplot2/bar]
---

# r-ggplot2/violin — Violin Plot with Significance

## Overview

A violin plot shows the distribution shape of each group, with jittered points overlaid
to display individual data points. Significance brackets (black horizontal lines with
asterisks) mark statistical test results between groups.

## When to Use

- **Input**: A table with `group` and `value` columns (long format, one row per observation).
- **Significance**: A table with pairwise comparisons (group1, group2, pvalue).
- **Output**: PDF + TIFF pair at 15.92 × 10 cm, 300 DPI for TIFF.

---

## Workflow

### Step 1 — Prepare data

```r
library(dplyr)

# Significance table
sig_df <- data.frame(
  group1 = c("Ctrl", "Ctrl", "Treat"),
  group2 = c("Treat1", "Treat2", "Treat2"),
  pvalue = c(0.001, 0.02, 0.0001)
) %>%
  mutate(signif = case_when(
    pvalue < 0.0001 ~ "****",
    pvalue < 0.001  ~ "***",
    pvalue < 0.01   ~ "**",
    pvalue < 0.05   ~ "*",
    TRUE            ~ "ns"
  ))
```

### Step 2 — Build the violin plot

```r
library(ggplot2)

p <- ggplot(df, aes(x = group, y = value, fill = group)) +
  geom_violin(width = 0.6, trim = TRUE, scale = "width", color = "black", linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.5, color = "black") +  # individual points
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, color = "black", linewidth = 0.3) +  # mean line
  scale_fill_nejm() +                              # ggsci palette
  labs(x = "", y = "Expression", fill = "Group") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none")
```

### Step 3 — Add significance brackets with ggprism

```r
library(ggprism)

p <- p +
  add_pvalue(
    sig_df,
    x = "group1",
    y = "group2",
    step_increase = 0.08,
    map_signif_level = FALSE,
    label = "signif",
    size = 3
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
library(ggprism)
library(cowplot)

# 1. Significance
sig_df <- data.frame(
  group1 = c("Ctrl", "Ctrl"),
  group2 = c("Treat1", "Treat2"),
  pvalue = c(0.001, 0.02)
) %>%
  mutate(signif = ifelse(pvalue < 0.01, "**", "*"))

# 2. Plot
p <- ggplot(df, aes(x = group, y = value, fill = group)) +
  geom_violin(width = 0.6, trim = TRUE, scale = "width", color = "black", linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.5, color = "black") +
  stat_summary(fun = mean, geom = "crossbar", width = 0.4, color = "black", linewidth = 0.3) +
  scale_fill_nejm() +
  labs(x = "", y = "Expression") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +   # headroom for brackets
  add_pvalue(sig_df, x = "group1", y = "group2",
             step_increase = 0.08, label = "signif", size = 3)

# 3. Export
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Without ggprism (manual annotation)

```r
y_max <- max(df$value)
y_bracket <- y_max + 0.5
y_text <- y_bracket + 0.3

p <- ggplot(df, aes(x = group, y = value, fill = group)) +
  geom_violin(width = 0.6, trim = TRUE, color = "black", linewidth = 0.3) +
  geom_jitter(width = 0.15, size = 1.2, alpha = 0.5, color = "black") +
  # Manual bracket: Ctrl (x=1) vs Treat1 (x=2)
  annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1, y = y_bracket - 0.1, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2, y = y_bracket - 0.1, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_text, label = "**", size = 3) +
  scale_fill_nejm() +
  labs(x = "", y = "Expression") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none") +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2)))
```

---

## Pitfalls

1. **Y-axis headroom**: Always add `scale_y_continuous(expand = expansion(mult = c(0, 0.2)))`
   — without it, brackets extend beyond the plot boundary.
2. **Violin trimming**: `trim = TRUE` cuts violin tails at the data range; `trim = FALSE` extends
   to the theoretical distribution. Use `trim = TRUE` for biological data.
3. **Jitter overlap**: Too many points with `alpha = 0.3` can create a solid fill. Use
   `alpha = 0.5-0.6` and `size = 1-1.5` for clarity.
4. **Mean crossbar vs. median line**: `stat_summary(fun = mean)` shows the mean. Use
   `fun = median` if you prefer the median instead.
5. **Multiple comparisons**: When comparing more than 2 groups, use `step_increase` and ensure
   the brackets stack diagonally — never horizontally at the same height.
6. **Box plot overlay**: Optionally add `geom_boxplot(width = 0.15, outlier.shape = NA)` inside
   the violin to show quartile lines without overlap.

---

## Verification Checklist

- [ ] Violin shapes reflect actual data distribution
- [ ] Individual data points overlaid (jitter), not hidden inside the violin
- [ ] Mean marked (crossbar or line)
- [ ] Significance brackets are horizontal black lines with asterisks
- [ ] Y-axis has sufficient headroom for all brackets
- [ ] Multiple comparisons stack at different heights (step_increase working)
- [ ] Figure exports as `fig.pdf` + `fig.tiff`, 15.92 × 10 cm, 300 DPI for TIFF