---
name: r-ggplot2/bar
description: >
  Use when generating grouped bar charts with error bars and significance brackets
  (asterisks marked with black horizontal lines connecting groups). For gene expression,
  qPCR, or any comparative group data.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [bioinformatics, bar-chart, significance, ggplot2, r, ggprism]
    related_skills: [r-ggplot2, r-ggplot2/volcano]
---

# r-ggplot2/bar — Grouped Bar Chart with Significance

## Overview

A grouped bar chart displays mean values per group with error bars (SD/SEM) and
significance brackets — horizontal black lines with asterisks (*, **, ***, ****)
between groups. This skill uses `ggprism` for proper significance bracket placement.

## When to Use

- **Input**: A table with `group`, `value` columns, or pre-aggregated `mean`, `sd`, `n`.
- **Significance**: A separate table or column with pairwise comparisons (group1, group2, pvalue).
- **Output**: PDF + TIFF pair at 15.92 × 10 cm, 300 DPI for TIFF.

---

## Workflow

### Step 1 — Prepare data

```r
library(dplyr)

# Aggregated summary stats
df_sum <- df %>%
  group_by(group) %>%
  summarize(
    mean = mean(value),
    sd = sd(value),
    n = n(),
    sem = sd / sqrt(n)
  )

# Significance table (one row per comparison)
sig_df <- data.frame(
  group1 = c("Ctrl", "Ctrl", "Treat"),
  group2 = c("Treat1", "Treat2", "Treat2"),
  pvalue = c(0.001, 0.02, 0.0001)
) %>%
  mutate(signif = case_when(
    pvalue < 0.0001 ~ "****",
    pvalue < 0.001  ~ "***",
    pvalue < 0.01  ~ "**",
    pvalue < 0.05  ~ "*",
    TRUE           ~ "ns"
  ))
```

### Step 2 — Build the bar plot

```r
library(ggplot2)

p <- ggplot(df_sum, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.4, position = position_dodge(0.7)) +
  geom_errorbar(
    aes(ymin = mean - sd, ymax = mean + sd),
    width = 0.25, position = position_dodge(0.7), linewidth = 0.4
  ) +
  scale_fill_nejm() +                            # ggsci palette
  labs(x = "", y = "Expression", fill = "Group") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none")
```

### Step 3 — Add significance brackets with ggprism

```r
library(ggprism)

# Add brackets to the plot
p <- p +
  add_pvalue(
    sig_df,
    x = "group1",
    y = "group2",
    step_increase = 0.08,
    map_signif_level = FALSE,   # use our own asterisk column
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

# 1. Data
df_sum <- df %>%
  group_by(group) %>%
  summarize(mean = mean(value), sd = sd(value), .groups = "drop")

sig_df <- data.frame(
  group1 = c("Ctrl", "Ctrl"),
  group2 = c("Treat1", "Treat2"),
  pvalue = c(0.001, 0.02)
) %>%
  mutate(signif = ifelse(pvalue < 0.01, "**", "*"))

# 2. Plot
p <- ggplot(df_sum, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.4, position = position_dodge(0.7)) +
  geom_errorbar(
    aes(ymin = mean - sd, ymax = mean + sd),
    width = 0.25, position = position_dodge(0.7), linewidth = 0.4
  ) +
  scale_fill_nejm() +
  labs(x = "", y = "Expression") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none") +
  add_pvalue(sig_df, x = "group1", y = "group2",
             step_increase = 0.08, label = "signif", size = 3)

# 3. Export
ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

---

## Without ggprism (manual annotation)

If you prefer not to use `ggprism`, draw brackets manually:

```r
# Find y positions for each comparison
y_max <- max(df_sum$mean + df_sum$sd)
y_bracket <- y_max + 0.5
y_text <- y_bracket + 0.3

p <- ggplot(df_sum, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.6, color = "black", linewidth = 0.4) +
  geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.25, linewidth = 0.4) +
  # Manual bracket for Ctrl vs Treat1 (groups at x=1 and x=2)
  annotate("segment", x = 1, xend = 2, y = y_bracket, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("segment", x = 1, xend = 1, y = y_bracket - 0.1, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("segment", x = 2, xend = 2, y = y_bracket - 0.1, yend = y_bracket, color = "black", linewidth = 0.5) +
  annotate("text", x = 1.5, y = y_text, label = "**", size = 3) +
  scale_fill_nejm() +
  labs(x = "", y = "Expression") +
  theme_cowplot(font_size = 10) +
  theme(legend.position = "none")
```

---

## Pitfalls

1. **Y-axis range**: Brackets placed above the highest bar can exceed the plot boundary.
   Always extend Y-axis range with `scale_y_continuous(expand = expansion(mult = c(0, 0.2)))`.
2. **Step increase**: With multiple comparisons, `step_increase` prevents overlapping brackets.
   Start with `step_increase = 0.08` and adjust based on number of comparisons.
3. **x-axis position**: `add_pvalue` uses factor levels as x/y coordinates. Ensure group levels
   match exactly what's in the significance table.
4. **Brackets vs. bars overlap**: When two groups have very different heights, the bracket may
   float awkwardly. Use `y.position` manually to set a sensible bracket height.
5. **ns label**: Set `map_signif_level = FALSE` and use your own `signif` column to show "ns"
   for non-significant comparisons instead of the p-value number.

---

## Verification Checklist

- [ ] Bars represent mean, error bars represent SD/SEM
- [ ] Significance brackets drawn as horizontal black lines (not curved)
- [ ] Asterisks correctly placed (**** < 0.0001, *** < 0.001, ** < 0.01, * < 0.05)
- [ ] Y-axis has enough headroom above highest bar for brackets
- [ ] Bar fill uses journal-appropriate palette (ggsci)
- [ ] Figure exports as `fig.pdf` + `fig.tiff`, 15.92 × 10 cm, 300 DPI for TIFF