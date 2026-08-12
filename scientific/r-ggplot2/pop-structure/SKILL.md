---
name: r-ggplot2/pop-structure
description: >
  Use when generating population structure stacked bar plots from ADMIXTURE or similar
  ancestry inference results. Takes a label file (sample IDs) plus a directory of Q files
  (one per K value), then produces a single multi-population, multi-K facet plot in one
  call. Suitable for visualizing genetic ancestry structure across populations and K values
  simultaneously.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
category: data-viz
metadata:
  hermes:
    tags: [population-structure, stacked-bar, ggplot2, r]
    related_skills: [r-ggplot2, population-genetics, population-genomics-pipeline]
---

# r-ggplot2/pop-structure — Population Structure Stacked Bar Plot

## Overview

A population structure plot shows the proportional ancestry composition of each
individual. One plot handles **all K values × all populations** simultaneously via
`facet_grid(K_label ~ pop)` — rows = K values, columns = populations. No patchwork
required; sample labels are auto-derived from the sample ID prefix.

## When to Use

- **Input**: A label file (one sample ID per line) + a directory of ADMIXTURE Q files
  named `{q_prefix}.{k}.Q` (e.g., `all_results.2.Q`, `all_results.3.Q`).
- **K range**: User specifies K values to plot, e.g., `2:7` for K=2 through K=7.
- **Population detection**: The population label is auto-extracted from each sample ID
  as the prefix before the first numeric character (e.g., `JND_01` → `JND`, `POP-A_05` → `POP-A`).
- **Output**: PDF + TIFF pair at 15.92 cm wide; height = 3 cm per K row
  (e.g., K=2:7 in one column → height = 18 cm). TIFF at 300 DPI.
- **Common sources**: ADMIXTURE .Q files, STRUCTURE, ANGSD realSFS.

---

## Workflow

### Step 1 — Verify inputs

```r
# label_file: path to a text file with one sample ID per line
# q_dir:      directory containing Q files
# q_prefix:   filename prefix (e.g., "all_71_LD100_20_02no-scaffold")
# k_range:    integer sequence, e.g., 2:7 or c(2,3,4,5,6,7)

q_dir    <- "/path/to/admixture-results"
q_prefix <- ""
label_file <- "/path/to/admixture-results/samples_label.txt"
k_range  <- 2:7
```

### Step 2 — Plot

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(ggsci)
library(cowplot)

p <- get_admixture_plot_combined(label_file, q_dir, q_prefix, k_range)
print(p)
```

### Step 3 — Export

```r
# Height: 3 cm per K row. K=2:7 (6 rows) → height = 18 cm.
# For single-population K=2:7 → height = 18 cm.
# For two populations with K=2:7 → still height = 18 cm (K dimension only).
ggsave("pop_structure.pdf", p, width = 15.92, height = 18, unit = "cm")
ggsave("pop_structure.tiff", p, width = 15.92, height = 18, unit = "cm", dpi = 300)
```

---

## Complete One-Shot Script

```r
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(ggsci)
library(cowplot)

# ── User inputs ────────────────────────────────────────────────────
q_dir     <- "/path/to/admixture-results"
q_prefix  <- ""
label_file <- "/path/to/admixture-results/samples_label.txt"
k_range  <- 2:7       # e.g., K = 2, 3, 4, 5, 6, 7
# ──────────────────────────────────────────────────────────────────

get_admixture_plot_combined <- function(label_file, q_dir, q_prefix, k_range) {

  # 1. Read sample label file
  if (!file.exists(label_file)) stop(paste("找不到标签文件:", label_file))
  all_samples <- readLines(label_file) %>% trimws()
  all_samples <- all_samples[all_samples != ""]

  data_list <- list()

  # 2. Loop over K values, read each Q file
  for (k in k_range) {
    q_file <- file.path(q_dir, paste0(q_prefix, ".", k, ".Q"))
    if (!file.exists(q_file)) {
      warning(paste("[WARNING] Can not found Q file，Skip K =", k))
      next
    }

    q_data <- read.table(q_file, header = FALSE)
    colnames(q_data) <- paste0("Ancestry_", 1:k)
    q_data$sample_id <- all_samples

    # Auto-detect population from sample ID prefix (non-digits before first digit)
    # e.g., "JND_01" → "JND", "POP-A_05" → "POP-A"
    raw_pop <- str_extract(all_samples, "^[^0-9]+")
    q_data$pop <- sub("[_,-]$", "", raw_pop)

    # Reshape to long format
    q_long <- q_data %>%
      pivot_longer(
        cols = starts_with("Ancestry_"),
        names_to = "Cluster",
        values_to = "Proportion"
      ) %>%
      mutate(K_label = paste0("K = ", k))

    data_list[[as.character(k)]] <- q_long
  }

  total_df <- bind_rows(data_list)
  if (nrow(total_df) == 0) stop("Fail to read Q matrix！")

  # Sort: by population, then by sample within population
  total_df <- total_df %>%
    arrange(pop, sample_id) %>%
    mutate(
      pop = factor(pop, levels = unique(pop)),
      sample_id = factor(sample_id, levels = unique(sample_id)),
      K_label = factor(K_label, levels = paste0("K = ", k_range))
    )

  # 3. Plot — facet_grid: rows = K values, columns = populations
  p <- ggplot(total_df, aes(x = sample_id, y = Proportion, fill = Cluster)) +
    geom_bar(stat = "identity", position = "fill", width = 1, color = NA) +
    facet_grid(K_label ~ pop, scales = "free_x", space = "free_x") +
    scale_x_discrete(expand = c(0, 0)) +
    scale_fill_npg() +                              
    labs(x = NULL, y = "Ancestry Proportion") +
    theme_cowplot() +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      axis.title.x = element_blank(),
      axis.ticks.y = element_blank(),
      axis.text.y = element_blank(),
      axis.title.y = element_text(face = "bold", size = 12),
      panel.grid = element_blank(),
      strip.background = element_rect(fill = "grey95", color = NA),
      strip.text = element_text(face = "bold", size = 11, color = "black"),
      strip.text.y = element_text(angle = 0),
      panel.spacing.x = unit(4, "pt"),   # 群体（列）之间保留间隙
      panel.spacing.y = unit(0, "pt"),   # K 值（行）之间无间隙
      legend.position = "none"
    )

  return(p)
}

# Generate plot
final_plot <- get_admixture_plot_combined(label_file, q_dir, q_prefix, k_range)
print(final_plot)

# Export — height = 3 cm per K row
n_k <- length(k_range)
height_cm <- n_k * 3

ggsave("pop_structure.pdf", final_plot,
       width = 15.92, height = height_cm, unit = "cm")
ggsave("pop_structure.tiff", final_plot,
       width = 15.92, height = height_cm, unit = "cm", dpi = 300)
```

---

## Key Design Decisions

| Aspect | Detail |
|--------|--------|
| **Facet layout** | `facet_grid(K_label ~ pop)` — rows = K values, columns = populations |
| **Population detection** | Regex `^[^0-9]+` extracts prefix; trailing `_` or `-` stripped |
| **Sample ordering** | Arranged by `pop`, then `sample_id` within population (not reordered per K) |
| **Bar color** | `scale_fill_npg()` (ggsci Nature) — clean, colorblind-friendly |
| **Bar border** | `color = NA` — no border (cleaner look for dense samples) |
| **K label format** | `"K = 2"` with spaces (matching `paste0("K = ", k)`) |
| **Strip text** | Population labels on top (column facets); K values on right (row facets, horizontal) |

---

## Color Palette Options

`scale_fill_npg()` (Nature Publishing Group palette) is the default.
To change, replace `scale_fill_npg()` with one of:

| Palette | Function | Notes |
|---------|----------|-------|
| Nature | `scale_fill_npg()` | Default — clean, professional |
| IGV | `scale_fill_igv()` | Alternative, slightly brighter |
| Lancet | `scale_fill_lancet()` | Medical/bio/journal style |
| AAAS/Science | `scale_fill_aaas()` | High contrast |
| Manual | `scale_fill_manual(values = c(...))` | Custom colors, specify one per Cluster |

```r
# Example: manual palette for 4 ancestry components
p <- p + scale_fill_manual(values = c("#E64B35", "#4DBBD5", "#00A087", "#3C5488"))
```

---

## Height Reference Table

| K range | Height (cm) |
|---------|------------|
| K = 2:3 | 6 |
| K = 2:5 | 12 |
| K = 2:7 | 18 |
| K = 2:10 | 27 |
| Single K | 3 |

> Height is derived from the K dimension only (number of rows in the facet grid).
> Population columns do not affect height — only width.

---

## Pitfalls

1. **Label file encoding**: Ensure the label file uses Unix line endings (`\n`), not Windows (`\r\n`).
   Use `readLines()` which handles both, but verify no empty lines at end.
2. **Sample ID mismatch**: Q file row count must match label file line count. If `nrow(q_data) != length(all_samples)`,
   the ordering will be wrong. Add a check: `stopifnot(nrow(q_data) == length(all_samples))`.
3. **Population detection regex**: `^[^0-9]+` may fail for sample IDs like `1POP001` (digit first).
   Inspect the first few `raw_pop` values and adjust regex if needed.
4. **Missing Q files**: If some K values are missing, the `for` loop skips them with a warning.
   Ensure all K values from `min(k_range)` to `max(k_range)` have corresponding files.
5. **K label mismatch**: If you manually set K labels (e.g., `"K=2"` instead of `"K = 2"`),
   `factor()` levels will not match and facets will be empty. Always use `paste0("K = ", k)`.
6. **Height too large for display**: For K=2:10 (9 rows) at 3 cm/K = 27 cm. This is fine for PDF/TIFF
   but may not display well in RStudio preview. Use `ggsave()` directly to check output.
7. **Sample ordering across K**: Samples are sorted globally once before plotting.
   This means the order is consistent across all K subplots, which is the correct behavior.

---

## Verification Checklist

- [ ] Label file and Q files load without errors
- [ ] `nrow(q_data) == length(all_samples)` for every K
- [ ] Population labels auto-extracted correctly (check first 5 `pop` values)
- [ ] K labels show as "K = 2", "K = 3" etc. in row facets
- [ ] Bars fill 100% (position = "fill"), no gaps
- [ ] Each population column has its own x-axis scale (`scales = "free_x"`)
- [ ] Y-axis ticks hidden (clean look), panel grid removed
- [ ] Bar border hidden (`color = NA`)
- [ ] Same Cluster uses same color across all K values
- [ ] Exports as `pop_structure.pdf` + `pop_structure.tiff` at correct height for K range