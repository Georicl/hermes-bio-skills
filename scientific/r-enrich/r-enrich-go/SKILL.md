---
name: r-enrich-go
description: >
  Use when running Gene Ontology (GO) enrichment analysis on a differential gene list
  from omics data (RNA-seq, microarray, etc.). Uses clusterProfiler::enrichGO with an
  OrgDb from r-enrich-orgdb. Supports BP, CC, MF ontologies with BH-adjusted p-values.
  Produces publication-ready dotplot, barplot, cnetplot, emapplot and results tables.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [go-enrichment, clusterprofiler, enrichplot, dotplot, barplot, cnetplot, gene-ontology, r]
    related_skills: [r-enrich-orgdb, r-enrich-kegg, r-ggplot2, pathway-enrichment]
---

# r-enrich/r-enrich-go — GO Enrichment Analysis

## Overview

Starting from a differential gene list, perform Gene Ontology enrichment analysis to
reveal the functional enrichment of differentially expressed genes across the three
ontologies: Biological Process (BP), Cellular Component (CC), and Molecular Function (MF).

Core capabilities:
- Hypergeometric enrichment analysis via `clusterProfiler::enrichGO()`
- Full and significant enrichment result tables
- Publication-grade figures (dotplot, barplot, cnetplot, emapplot)

Depends on the OrgDb package name produced by the prerequisite skill `r-enrich-orgdb`.

## When to Use

- Interpreting the functional distribution of differential genes after DE analysis
  (DESeq2, edgeR, limma)
- Identifying biological processes (BP), cellular components (CC), or molecular
  functions (MF) significantly enriched among differential genes
- Generating standard publication figures for GO enrichment analysis

**Not suitable for:**
- KEGG pathway enrichment (use `r-enrich-kegg`)
- GSEA gene set enrichment (use `clusterProfiler::gseGO()`)
- Custom enrichment without an OrgDb (use `clusterProfiler::enricher()`)
- GO annotation lookup for gene IDs only (use `select()` on the OrgDb)

## Input

### Required

| Parameter | Description | Example |
|-----------|-------------|---------|
| `gene_file` | Differential gene file, CSV or TSV, must include a header row | `/path/to/de_genes.csv` |
| `gene_col` | Column name containing the gene IDs | `"gene_id"` |
| `orgdb_name` | OrgDb package name from r-enrich-orgdb | `"org.Hs.eg.db"` |
| `key_type` | Gene ID type passed to enrichGO keyType | `"ENTREZID"` |

### Optional

| Parameter | Description | Default |
|-----------|-------------|---------|
| `ont` | GO ontology | `"BP"` |
| `pvalue_cutoff` | Enrichment p-value cutoff | `0.05` |
| `qvalue_cutoff` | BH-adjusted p-value cutoff | `0.2` |
| `p_adjust_method` | Multiple testing correction method | `"BH"` |
| `min_gs_size` | Minimum gene count per GO term | `10` |
| `max_gs_size` | Maximum gene count per GO term | `500` |
| `output_dir` | Output directory | `"."` |

### ont values

| Value | Meaning |
|-------|---------|
| `"BP"` | Biological Process |
| `"CC"` | Cellular Component |
| `"MF"` | Molecular Function |
| `"ALL"` | Run all three separately, one output set each |

### Input file format

CSV example (comma-separated):
```csv
gene_id,log2FoldChange,pvalue
BRCA1,2.3,0.001
TP53,-1.8,0.003
EGFR,1.5,0.012
```

TSV example (tab-separated):
```
gene_id	log2FoldChange	pvalue
BRCA1	2.3	0.001
TP53	-1.8	0.003
```

## Output

### Directory structure

```
{output_dir}/
├── go_{ont}_enrichment_results.csv     # full enrichment results
├── go_{ont}_enrichment_significant.csv # significant terms (qvalue < cutoff)
├── go_{ont}_dotplot.pdf               # dotplot (PDF vector)
├── go_{ont}_dotplot.tiff              # dotplot (300 DPI TIFF)
├── go_{ont}_barplot.pdf               # barplot
├── go_{ont}_barplot.tiff              # barplot
├── go_{ont}_cnetplot.pdf              # (optional) gene-concept network
├── go_{ont}_cnetplot.tiff             # (optional)
├── go_{ont}_emapplot.pdf              # (optional) enrichment map
└── go_{ont}_emapplot.tiff             # (optional)
```

When `ont = "ALL"`, one set is produced for each of BP/CC/MF; the `{ont}` in file
names becomes `BP`, `CC`, `MF` respectively.

### Output file descriptions

| File | Description |
|------|-------------|
| `go_{ont}_enrichment_results.csv` | Full result table with columns: ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count |
| `go_{ont}_enrichment_significant.csv` | Rows with `p.adjust < qvalue_cutoff` only |
| `go_{ont}_dotplot.pdf/.tiff` | Dotplot: Y axis = GO terms, X axis = GeneRatio, color = p.adjust, dot size = Count |
| `go_{ont}_barplot.pdf/.tiff` | Barplot: Y axis = GO terms, X axis = Count, color = p.adjust |
| `go_{ont}_cnetplot.pdf/.tiff` | Gene-concept network showing which genes map to which GO terms (generated only when 3-10 significant terms exist) |
| `go_{ont}_emapplot.pdf/.tiff` | Enrichment map showing the semantic similarity network among GO terms (generated only when 5-50 significant terms exist) |

## Workflow

```
Step 1: Load R packages (clusterProfiler, enrichplot, ggplot2, dplyr) + OrgDb
Step 2: Read the gene file, extract the gene list by gene_col
Step 3: enrichGO() performs the enrichment analysis
Step 4: Export result tables (full + significant subset)
Step 5: dotplot() — dotplot (top 30 terms)
Step 6: barplot() — barplot (top 30 terms)
Step 7: cnetplot() — gene-concept network (conditional: 3 ≤ significant terms ≤ 10)
Step 8: emapplot() — enrichment map (conditional: 5 ≤ significant terms ≤ 50)
```

## One-Shot Recipe

```r
# ── User Inputs ──
gene_file       <- "de_genes.csv"
gene_col        <- "gene_id"
orgdb_name      <- "org.Hs.eg.db"
key_type        <- "ENTREZID"
ont             <- "BP"
pvalue_cutoff   <- 0.05
qvalue_cutoff   <- 0.2
p_adjust_method <- "BH"
min_gs_size     <- 10
max_gs_size     <- 500
output_dir      <- "."

# ── 1. Load libraries ──
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(dplyr)

# Load OrgDb (assumed already installed via r-enrich-orgdb)
library(orgdb_name, character.only = TRUE)
orgdb <- get(orgdb_name)

# ── 2. Read gene list ──
# Detect delimiter: CSV or TSV
first_line <- readLines(gene_file, n = 2)
sep <- if (length(grep("\t", first_line[2])) > 1) "\t" else ","

gene_df <- read.table(gene_file, header = TRUE, sep = sep,
                       stringsAsFactors = FALSE, quote = "", comment.char = "")
stopifnot(gene_col %in% colnames(gene_df))

gene_list <- unique(na.omit(gene_df[[gene_col]]))
message(sprintf("Loaded %d unique genes from column '%s'", length(gene_list), gene_col))

# ── 3. Helper: run enrichment for one ontology ──
run_go_enrich <- function(gene_list, orgdb, key_type, ont, pvalue_cutoff,
                           qvalue_cutoff, p_adjust_method, min_gs_size,
                           max_gs_size, output_dir, tag) {
  
  ego <- enrichGO(
    gene          = gene_list,
    OrgDb         = orgdb,
    keyType       = key_type,
    ont           = ont,
    pvalueCutoff  = pvalue_cutoff,
    qvalueCutoff  = qvalue_cutoff,
    pAdjustMethod = p_adjust_method,
    minGSSize     = min_gs_size,
    maxGSSize     = max_gs_size,
    readable      = FALSE
  )
  
  # ── 4. Export results ──
  ego_df <- as.data.frame(ego)
  write.csv(ego_df,
    file      = file.path(output_dir, sprintf("go_%s_enrichment_results.csv", tag)),
    row.names = FALSE)
  
  ego_sig <- ego_df %>% filter(p.adjust < qvalue_cutoff)
  write.csv(ego_sig,
    file      = file.path(output_dir, sprintf("go_%s_enrichment_significant.csv", tag)),
    row.names = FALSE)
  
  n_total <- nrow(ego_df)
  n_sig   <- nrow(ego_sig)
  message(sprintf("[%s] Total enriched terms: %d", tag, n_total))
  message(sprintf("[%s] Significant (q < %.2f): %d", tag, qvalue_cutoff, n_sig))
  
  # Early exit if nothing enriched
  if (n_sig == 0) {
    message(sprintf("[%s] No significant GO terms found. Skipping plots.", tag))
    return(ego_sig)
  }
  
  n_show <- min(n_sig, 30)
  fig_h  <- max(10, n_show * 0.25)
  
  # ── 5. Dotplot ──
  p_dot <- dotplot(ego, showCategory = n_show,
                    font.size = 10, title = sprintf("GO %s Enrichment", ont)) +
    theme_minimal() +
    theme(
      axis.text.y    = element_text(size = 9),
      axis.text.x    = element_text(size = 10),
      plot.title     = element_text(size = 12, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file.path(output_dir, sprintf("go_%s_dotplot.pdf", tag)),
         p_dot, width = 15.92, height = fig_h, unit = "cm")
  ggsave(file.path(output_dir, sprintf("go_%s_dotplot.tiff", tag)),
         p_dot, width = 15.92, height = fig_h, unit = "cm", dpi = 300)
  
  # ── 6. Barplot ──
  p_bar <- barplot(ego, showCategory = n_show,
                    font.size = 10, title = sprintf("GO %s Enrichment", ont)) +
    theme_minimal() +
    theme(
      axis.text.y    = element_text(size = 9),
      axis.text.x    = element_text(size = 10),
      plot.title     = element_text(size = 12, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(file.path(output_dir, sprintf("go_%s_barplot.pdf", tag)),
         p_bar, width = 15.92, height = fig_h, unit = "cm")
  ggsave(file.path(output_dir, sprintf("go_%s_barplot.tiff", tag)),
         p_bar, width = 15.92, height = fig_h, unit = "cm", dpi = 300)
  
  # ── 7. Optional: Cnetplot (gene-concept network) ──
  # Effective when 3-10 significant terms exist, shows gene-term relationships
  if (n_sig >= 3 && n_sig <= 10) {
    tryCatch({
      p_cnet <- cnetplot(ego, showCategory = min(5, n_sig),
                          circular = FALSE, colorEdge = TRUE,
                          node_label = "all", cex_label_gene = 0.6,
                          cex_label_category = 0.8)
      
      ggsave(file.path(output_dir, sprintf("go_%s_cnetplot.pdf", tag)),
             p_cnet, width = 18, height = 16, unit = "cm")
      ggsave(file.path(output_dir, sprintf("go_%s_cnetplot.tiff", tag)),
             p_cnet, width = 18, height = 16, unit = "cm", dpi = 300)
      message(sprintf("[%s] Cnetplot saved.", tag))
    }, error = function(e) {
      message(sprintf("[%s] Cnetplot failed: %s", tag, e$message))
    })
  }
  
  # ── 8. Optional: Emapplot (enrichment map) ──
  # Shows semantic similarity network among enriched GO terms
  if (n_sig >= 5 && n_sig <= 50) {
    tryCatch({
      ego_sim <- pairwise_termsim(ego)
      n_ema <- min(30, n_sig)
      p_ema <- emapplot(ego_sim, showCategory = n_ema,
                         cex_label_category = 0.8, layout = "kk")
      
      ggsave(file.path(output_dir, sprintf("go_%s_emapplot.pdf", tag)),
             p_ema, width = 16, height = 14, unit = "cm")
      ggsave(file.path(output_dir, sprintf("go_%s_emapplot.tiff", tag)),
             p_ema, width = 16, height = 14, unit = "cm", dpi = 300)
      message(sprintf("[%s] Emapplot saved.", tag))
    }, error = function(e) {
      message(sprintf("[%s] Emapplot failed: %s", tag, e$message))
    })
  }
  
  return(ego_sig)
}

# ── 9. Execute ──
if (ont == "ALL") {
  ontologies <- c("BP", "CC", "MF")
} else {
  ontologies <- ont
}

results <- list()
for (o in ontologies) {
  message(sprintf("\n===== Processing: GO %s =====", o))
  results[[o]] <- run_go_enrich(
    gene_list, orgdb, key_type, o,
    pvalue_cutoff, qvalue_cutoff, p_adjust_method,
    min_gs_size, max_gs_size,
    output_dir, tag = o
  )
}

message("\nGO enrichment analysis complete.")
```

## Common Pitfalls

1. **Gene ID type mismatch** → `keyType` must match the identifier type in the
   `gene_col` column. If genes are SYMBOLs but `keyType = "ENTREZID"`, `enrichGO()`
   returns zero results. Convert ID types with `bitr()` first.
2. **Zero enrichment results** → check whether `pvalueCutoff` and `qvalueCutoff`
   are too strict. For exploratory analysis, relax to
   `pvalue_cutoff = 0.1, qvalue_cutoff = 0.3`.
3. **Background gene set too small** → `enrichGO()` uses all GO-annotated genes in
   the OrgDb as background. If a custom-built OrgDb has insufficient coverage,
   results will be sparse. Ensure the gene2go file covers enough genes.
4. **Dotplot Y axis truncation** → GO term labels overlap when `showCategory > 30`.
   Limit to top 20-30 terms, or increase `fig_h`.
5. **Cnetplot fails with a single term** → `cnetplot()` needs at least 2 terms to
   draw edges. Already guarded by the `n_sig >= 3` condition.
6. **Emapplot performance** → `pairwise_termsim()` computes semantic similarity
   between terms and becomes slow when significant terms exceed 100. Already
   limited to `showCategory = 30`.
7. **CJK character rendering** → if GO term descriptions contain Chinese
   characters, PDF output may render as blank boxes. Use the `showtext` package to
   load a CJK font, or switch to Arial Unicode MS.

## Verification Checklist

- [ ] Gene list loaded correctly from CSV/TSV, `gene_col` column identified correctly
- [ ] `enrichGO()` returns non-empty results (`nrow(ego) > 0`)
- [ ] GO terms sorted by GeneRatio in descending order (most meaningful terms on top)
- [ ] `go_{ont}_enrichment_results.csv` contains columns: ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count
- [ ] `go_{ont}_enrichment_significant.csv` contains only rows with `p.adjust < qvalue_cutoff`
- [ ] Dotplot: Y axis = GO terms, X axis = GeneRatio, dot color = p.adjust, size = Count
- [ ] Barplot: Y axis = GO terms, X axis = Count, bar color = p.adjust
- [ ] Cnetplot: nodes include both genes and GO terms, edges represent membership (when condition met)
- [ ] Emapplot: shows the semantic similarity network among terms (when condition met)
- [ ] All figures exported in PDF + TIFF dual formats, TIFF at 300 DPI
- [ ] Figure height adapts to term count (~0.25 cm/term)
- [ ] `ont = "ALL"` produces one independent file set for each of BP/CC/MF
