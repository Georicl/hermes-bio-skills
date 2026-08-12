# ggplot2 Commands Reference

Quick lookup for building publication-ready figures in R. Organized by grammar component, in the order you write code.

---

## 1. Basic Structure

```
ggplot(df, aes(x, y)) +
  geom_*() +
  scale_*() +
  theme_*()
```

---

## 2. aes() — Mapping Variables to Visual Properties

**Inside `aes()`** = map to data variable. **Outside `aes()`** = fixed value. This is the most common source of broken plots.

```r
# Typical mappings
aes(x = gene, y = expression, color = group, shape = type, size = value)

# WRONG: fixed value inside aes()
aes(x = time, y = expression, color = "red")      # "red" becomes a category!

# CORRECT: fixed value outside aes()
aes(x = time, y = expression) + geom_point(color = "red")
```

Common aesthetics: `x`, `y`, `color`, `fill`, `size`, `shape`, `linetype`, `alpha`, `group`

---

## 3. geom_*() by Plot Type

### 3.1 Scatter

```r
geom_point(size = 2, shape = 21, alpha = 0.6, stroke = 0.5)
# shape: 16=filled circle, 21=hollow circle, 1=open circle
```

### 3.2 Line / Trend

```r
geom_line(size = 0.5)
geom_smooth(method = "lm", se = TRUE, span = 0.75, color = "black")
# method: "lm", "loess", "glm", "gam"
# se = show confidence interval (shaded ribbon)
```

### 3.3 Bar / Column

```r
geom_col(width = 0.7, position = "stack")    # stacked
geom_col(width = 0.7, position = "dodge")    # grouped
geom_bar(width = 0.7, position = "fill")    # proportion
# geom_col() uses pre-aggregated values; geom_bar() counts observations
```

### 3.4 Boxplot / Violin

```r
geom_boxplot(width = 0.5, outlier.shape = 21, outlier.size = 2)
geom_violin(width = 0.7, trim = TRUE, scale = "width")
geom_jitter(width = 0.3, size = 0.5, alpha = 0.4)   # overlay on boxplot
```

### 3.5 Density / Histogram

```r
geom_density(bw = "nrd0", adjust = 1, trim = FALSE)
geom_density_2d(linetype = "dashed")
geom_histogram(binwidth = 0.5, bins = 30)
```

### 3.6 Ribbon / Area

```r
geom_ribbon(aes(ymin = lower, ymax = upper, fill = group), alpha = 0.3)
geom_area(aes(y = value, fill = group), position = "stack", alpha = 0.5)
```

### 3.7 Error bars

```r
geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = 0.3)
geom_pointrange(aes(ymin = lower, ymax = upper))
```

---

## 4. scale_*() — Colors and Fills

### 4.1 Discrete (categorical groups)

```r
# Manual palette
scale_color_manual(values = c("WT" = "#E41A1C", "KO" = "#377EB8", "Het" = "#4DAF4A"))

# Brewer palettes (sequential, diverging, qualitative)
scale_fill_brewer(palette = "Set2")    # fill version
scale_color_brewer(palette = "Dark2")

# Viridis (perceptually uniform, colorblind-safe)
scale_color_viridis_d(option = "D")   # discrete
scale_fill_viridis_c(option = "plasma") # continuous
```

### 4.3 ggsci — Scientific Journal Palettes

The `ggsci` package provides palettes inspired by scientific journals (Nature, Lancet, AAAS, etc.). Install with `install.packages("ggsci")`.

```r
library(ggsci)

# Discrete palettes — journal-inspired
scale_color_nejm()         # Nature Medicine blue
scale_color_lancet()       # Lancet red
scale_color_aaas()         # AAAS/Science blue
scale_color_jco()          # JCO (Journal of Clinical Oncology)
scale_color_futurama()     # Futurama blue
scale_color_startrek()     # Star Trek uniform
scale_color_simpsons()     # Simpsons yellow

# Continuous palettes
scale_color_material(c("red", "blue"))  # Material Design
scale_fill_material(c("purple", "green"))

# Apply globally without rewriting scale_*() each time
scale_color_nejm()    # replaces scale_color_manual with NEJM palette
```

Common journal palette assignments:

| Journal | Palette |
|---------|---------|
| Nature | `scale_color_nejm()` |
| Lancet | `scale_color_lancet()` |
| Science | `scale_color_aaas()` |
| JCO / JCI | `scale_color_jco()` |

### 4.3 Continuous (numeric values)

```r
scale_color_gradient(low = "#E41A1C", high = "#377EB8")
scale_color_gradient2(low = "blue", mid = "white", high = "red", midpoint = 0)
scale_color_gradientn(colors = rev(brewer.pal(11, "RdBu")))

# Viridis (recommended for publication)
scale_color_viridis_c(option = "plasma", begin = 0, end = 1)
```

### 4.4 Date / Time

```r
scale_x_date(date_breaks = "2 weeks", date_labels = "%m/%d")
```

---

## 5. labs() / annotate() — Labels and Text

```r
# Axis labels, title, legend titles
labs(
  title = "Gene Expression Across Conditions",
  subtitle = "n = 3 biological replicates",
  x = expression(log[2] ~ Fold ~ Change),
  y = expression(-log[10] ~ PValue),
  color = "Condition",
  fill = "",
  size = ""
)

# Manual text annotation
annotate("text", x = 1.5, y = 5, label = "***", size = 5)
annotate("segment", x = 0.5, xend = 1, y = 4, yend = 4, color = "black")
annotate("rect", xmin = 0, xmax = 2, ymin = 0, ymax = 2, fill = "lightblue", alpha = 0.2)
```

Math expressions use `expression()`. Common ones:
```r
expression(log[2] ~ FC)           # log2 FC
expression(-log[10] ~ P)          # -log10 P
expression(paste(italic(R)^2, " = ", 0.95))
```

---

## 6. theme_*() — Figure Styling

### 6.0 cowplot — Publication-Ready Theme

The `cowplot` package (`install.packages("cowplot")`) provides a clean, minimal theme optimized for publications and multi-panel figures.

```r
library(cowplot)

# Replace any theme with this one-liner
theme_set(cowplot::theme_cowplot(font_size = 10, font_family = "Arial"))

# Common variants
theme_cowplot(font_size = 10)          # default, clean
theme_cowplot(font_size = 10, rel_small = 8)   # smaller labels
theme_cowplot(font_size = 10, rel_large = 14)  # larger title

# Available in theme_cowplot:
#   - White background
#   - Grey grid lines (subtle, toggleable)
#   - No border around panel
#   - Sans-serif Arial font
#   - Proper spacing for multi-panel (plot_grid compatibility)
```

**Combine with other customizations:**

```r
library(cowplot)

p <- ggplot(df, aes(x = log2FC, y = -log10(PValue), color = Sig)) +
  geom_point(size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "grey40") +
  scale_color_nejm() +
  labs(x = expression(log[2] ~ Fold ~ Change),
       y = expression(-log[10] ~ PValue)) +
  theme_cowplot(font_size = 10) +           # base cowplot theme
  theme(legend.position = c(0.92, 0.85),   # then layer custom tweaks on top
        aspect.ratio = 1)

# Multi-panel with plot_grid (cowplot's grid arrange)
plot_grid(p1, p2, p3, labels = c("A", "B", "C"), nrow = 1)
ggsave("fig_combined.pdf", width = 15.92, height = 6, unit = "cm")
```

### 6.1 Base themes

```r
theme_bw()        # white background, grid lines
theme_classic()  # no grid, classic axes (often used in publications)
theme_minimal()  # minimal, no axes
```

### 6.2 Fine-grained theming with theme()

```r
theme(
  # Axes
  axis.text = element_text(size = 10, color = "black"),
  axis.text.x = element_text(angle = 45, hjust = 1),
  axis.title = element_text(size = 11, face = "bold"),
  axis.line = element_line(color = "black", linewidth = 0.5),
  axis.ticks = element_line(color = "black", linewidth = 0.3),

  # Panel
  panel.grid = element_blank(),          # remove grid lines
  panel.grid.major = element_line(color = "grey90", linewidth = 0.3),
  panel.background = element_rect(fill = "white", color = "black"),
  panel.border = element_rect(fill = NA, color = "black", linewidth = 0.5),

  # Legend
  legend.position = "right",             # "none", "top", "bottom", "left"
  legend.position = c(0.85, 0.85),        # or coordinates (0-1)
  legend.title = element_text(size = 10, face = "bold"),
  legend.text = element_text(size = 9),
  legend.key.size = unit(0.5, "cm"),
  legend.spacing.x = unit(0.3, "cm"),

  # Plot title and subtitle
  plot.title = element_text(size = 12, face = "bold", hjust = 0),
  plot.subtitle = element_text(size = 9, color = "grey40"),
  plot.caption = element_text(size = 8, hjust = 1),
  plot.margin = margin(t = 5, r = 5, b = 5, l = 5, unit = "mm"),

  # Aspect ratio
  aspect.ratio = 1      # square; use 0.7 for wide, 1.3 for tall
)
```

### 6.3 Common pitfalls

```r
# Font for Chinese characters (required for Chinese labels)
library(showtext)
showtext_auto()
font_add("Arial", regular = "Arial.ttf", bold = "Arial_Bold.ttf")
theme(text = element_text(family = "Arial"))
```

---

## 7. guides() — Legend Control

```r
# Control legend appearance
guides(color = guide_legend(ncol = 2, byrow = TRUE, title.position = "top"))
guides(fill = "none", color = "none")      # suppress unwanted legends
guide_legend(title = "Group", keywidth = 0.5, keyheight = 0.5)
```

---

## 8. facet_*() — Multi-panel Plots

```r
facet_wrap(~group, ncol = 3, scales = "free_y")
facet_grid(rows = vars(condition), cols = vars(time), scales = "free")
```

---

## 9. Coordinate Systems

```r
coord_cartesian(clip = "off")              # default
coord_flip()                              # flip x/y axes
coord_polar(theta = "x")                  # radar/pie
coord_fixed(ratio = 1)                     # 1:1 aspect ratio
```

---

## 10. ggsave() — Export

```r
# Vector + raster pair — submit both
ggsave("fig.pdf", width = 15.92, height = 16, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 16, unit = "cm", dpi = 300)

# Override device
ggsave("fig.pdf", device = cairo_pdf, width = 15.92, height = 16, unit = "cm")
```

Journal dimensions (width in cm):

| Column type | Width |
|-------------|-------|
| Single      | 8   |
| 1.5         | 12.0  |
| Double      | 15.92 |
| Full page   | 21.0  |

---

## 11. Complete Examples

### 11.1 Volcano Plot (DEG visualization)

```r
ggplot(df, aes(x = log2FC, y = -log10(PValue), color = Sig)) +
  geom_point(size = 1.5, alpha = 0.6) +
  geom_hline(yintercept = 1.3, linetype = "dashed", color = "grey40") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
  scale_color_manual(
    values = c("NS" = "grey70", "Up" = "#E41A1C", "Down" = "#377EB8"),
    name = NULL
  ) +
  labs(
    x = expression(log[2] ~ Fold ~ Change),
    y = expression(-log[10] ~ PValue)
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    axis.title = element_text(size = 11, face = "bold"),
    legend.position = c(0.92, 0.85),
    aspect.ratio = 1
  )

ggsave("fig.pdf", width = 15.92, height = 12, unit = "cm")
ggsave("fig.tiff", width = 15.92, height = 12, unit = "cm", dpi = 300)
```

### 11.2 Grouped Bar + Error Bars

```r
df_sum <- df %>%
  group_by(group) %>%
  summarize(mean = mean(value), sd = sd(value))

ggplot(df_sum, aes(x = group, y = mean, fill = group)) +
  geom_col(width = 0.6, position = position_dodge(0.7), color = "black", linewidth = 0.3) +
  geom_errorbar(
    aes(ymin = mean - sd, ymax = mean + sd),
    width = 0.25, position = position_dodge(0.7), linewidth = 0.4
  ) +
  scale_fill_brewer(palette = "Set2") +
  labs(x = "", y = "Expression", fill = "Group") +
  theme_classic() +
  theme(
    axis.text = element_text(size = 10),
    panel.border = element_rect(linewidth = 0.5, fill = NA)
  )
```

### 11.3 Heatmap (ggplot2 approach — consider pheatmap/ComplexHeatmap for large matrices)

```r
df_wide <- pivot_longer(df, cols = -gene, names_to = "sample", values_to = "expr")
df_z <- df_wide %>% group_by(gene) %>% mutate(value = scale(value))

ggplot(df_z, aes(x = sample, y = gene, fill = value)) +
  geom_tile(color = "white", linewidth = 0.2) +
  scale_fill_gradientn(
    colors = rev(brewer.pal(11, "RdBu")),
    limits = c(-2, 2)
  ) +
  labs(fill = "Z-score") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 8),
    panel.grid = element_blank()
  )
```

---

## 12. Data Transformation

Always reshape to long format before plotting with ggplot2:

```r
library(tidyr)
df_long <- pivot_longer(df, cols = starts_with("sample"), names_to = "sample", values_to = "value")

library(dplyr)
df_z <- df %>% group_by(gene) %>% mutate(z = scale(value))
df_sum <- df %>% group_by(group) %>% summarize(mean = mean(value), sd = sd(value), .groups = "drop")
```

---

## 13. Patchwork — Multi-Panel Figure Assembly

The `patchwork` package (`install.packages("patchwork")`) assembles multiple ggplot2 plots into one figure using intuitive operators. Simpler and more readable than `gridExtra::grid.arrange()`.

```r
library(patchwork)

# Basic: glue two plots side by side
p1 + p2

# Stack vertically
p1 / p2

# Combine with annotations
p1 + p2 + plot_annotation(
  title = "Title",
  subtitle = "Subtitle",
  caption = "**",   # bold for significance
  theme = theme_cowplot(font_size = 10)
)

# Arrange with explicit layout
p1 | (p2 / p3)          # p2 above p3, to the right of p1
(p1 | p2 | p3) / p4     # 3 on top, 1 on bottom

# Add panel labels (A, B, C...)
p1 + p2 + p3 + plot_annotation(tag_levels = "A")

# Add shared legend
p1 + p2 + plot_layout(guides = "collect")

# Control widths / heights explicitly
p1 | p2 | p3 + plot_layout(widths = c(1, 1, 1.5))   # third panel wider

# Nested layout
wrap_plots(list(p1, p2, p3, p4), byrow = TRUE, ncol = 2)
```

**Common use with cowplot:**

```r
library(cowplot)
library(patchwork)

p1 <- ggplot(df1, aes(x, y)) + geom_point() + theme_cowplot(font_size = 10)
p2 <- ggplot(df2, aes(x, y)) + geom_col() + theme_cowplot(font_size = 10)

combined <- p1 + p2 +
  plot_annotation(tag_levels = "A") &
  theme_cowplot(font_size = 10)

ggsave("fig_combined.pdf", combined, width = 15.92, height = 8, unit = "cm")
ggsave("fig_combined.tiff", combined, width = 15.92, height = 8, unit = "cm", dpi = 300)
```

**Operator reference:**

| Operator | Layout |
|----------|--------|
| `p1 + p2` | Side by side (same row) |
| `p1 / p2` | Stacked (p1 above p2) |
| `p1 \| p2` | Side by side (alias for `+`) |
| `(p1 \| p2) / p3` | Grouped: p1 and p2 share a row, p3 below |
| `plot_spacer()` | Empty placeholder slot |