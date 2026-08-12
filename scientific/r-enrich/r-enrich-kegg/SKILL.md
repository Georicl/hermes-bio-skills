---
name: r-enrich-kegg
description: >
  Use when running KEGG pathway enrichment analysis on a differential gene list from
  omics data. Supports Mode A: enrichKEGG() for species with KEGG organism codes (e.g. hsa, mmu);
  Mode B: enricher() with local gene2pathway TERM2GENE data for non-model species without
  KEGG codes. Uses OrgDb from r-enrich-orgdb. Produces publication-ready dotplot, barplot,
  cnetplot and results tables.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [kegg-enrichment, clusterprofiler, pathview, dotplot, barplot, pathway, r, enricher]
    related_skills: [r-enrich-orgdb, r-enrich-go, r-ggplot2, pathway-enrichment]
---

# r-enrich/r-enrich-kegg — KEGG Pathway Enrichment Analysis

## Overview

Starting from a differential gene list, perform KEGG pathway enrichment analysis to
identify metabolic and signaling pathways significantly enriched among the
differential genes.

Two modes:
- **Mode A — species with a KEGG organism code** (e.g. hsa, mmu, sce): uses
  `clusterProfiler::enrichKEGG()`, which retrieves pathway information directly
  from the KEGG online database. Supports `pathview` pathway coloring.
- **Mode B — species without a KEGG code** (non-model species): uses
  `clusterProfiler::enricher()` with TERM2GENE/TERM2NAME built from a local
  gene2pathway annotation file. No dependency on the KEGG online database and no
  ENTREZID conversion required.

Core capabilities:
- Mode A: `enrichKEGG()` + `bitr()` ENTREZID conversion + optional `pathview`
  pathway coloring
- Mode B: `enricher()` + local TERM2GENE/TERM2NAME, native gene IDs used directly
- Publication-grade figures (dotplot, barplot, cnetplot)

Depends on the OrgDb package name produced by `r-enrich-orgdb` (Mode A uses it for
`bitr()` ID conversion).

## When to Use

- Identifying KEGG metabolic and signaling pathways enriched among differential
  genes after DE analysis
- Mode A: model species (human, mouse, rat, zebrafish, Arabidopsis, etc.) present
  in the KEGG database
- Mode B: non-model species (custom genomes) without a KEGG organism code, but the
  user has a local gene2pathway annotation file
- Mode A + pathview: logFC data is available and up/down regulation should be
  shown on KEGG pathway maps

**Not suitable for:**
- GO functional enrichment (use `r-enrich-go`)
- Enrichment of custom non-KEGG pathways (`enricher()` can do it, but it is out of
  scope for this skill)

## Input

### Mode selection

| Parameter | Description |
|-----------|-------------|
| `mode` | `"A"` (default) or `"B"` |

### Mode A — enrichKEGG (species code available)

| Parameter | Description | Example |
|-----------|-------------|---------|
| `gene_file` | Differential gene file, CSV or TSV, with header row | `/path/to/de_genes.csv` |
| `gene_col` | Gene ID column name | `"gene_id"` |
| `orgdb_name` | OrgDb package name from r-enrich-orgdb, used for bitr() ID conversion | `"org.Hs.eg.db"` |
| `key_type` | Input gene ID type | `"SYMBOL"` |
| `kegg_organism` | KEGG organism code (3-4 lowercase letters) | `"hsa"` |

### Mode B — enricher (no species code, local annotation file)

| Parameter | Description | Example |
|-----------|-------------|---------|
| `gene_file` | Differential gene file, CSV or TSV, with header row | `/path/to/de_genes.csv` |
| `gene_col` | Gene ID column name | `"gene_id"` |
| `kegg_file` | gene2pathway annotation file, tab-separated | `/path/to/gene2pathway.txt` |
| `pathway_desc_file` | (optional) pathway description file, tab-separated (PATHWAY, DESCRIPTION) | `/path/to/pathway_desc.txt` |

> **Key difference**: Mode B does not need `orgdb_name`, `key_type`, or
> `kegg_organism`. Gene IDs are used in their original format with no `bitr()`
> conversion. `enricher()` does not require ENTREZID.

### Common optional parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `pvalue_cutoff` | Enrichment p-value cutoff | `0.05` |
| `qvalue_cutoff` | BH-adjusted p-value cutoff | `0.2` |
| `p_adjust_method` | Multiple testing correction method | `"BH"` |
| `min_gs_size` | Minimum gene count per pathway | `10` |
| `max_gs_size` | Maximum gene count per pathway | `500` |
| `output_dir` | Output directory | `"."` |

### Mode A exclusive parameters (pathview)

| Parameter | Description | Default |
|-----------|-------------|---------|
| `use_pathview` | Whether to generate pathway coloring figures with pathview | `FALSE` |
| `logfc_col` | logFC column name (required when use_pathview=TRUE) | `NULL` |

### KEGG organism code reference (Mode A)

| Code | Species |
|------|---------|
| `hsa` | Homo sapiens (human) |
| `mmu` | Mus musculus (mouse) |
| `rno` | Rattus norvegicus (rat) |
| `sce` | Saccharomyces cerevisiae (yeast) |
| `ath` | Arabidopsis thaliana |
| `dme` | Drosophila melanogaster |
| `dre` | Danio rerio (zebrafish) |
| `cel` | Caenorhabditis elegans |
| `bta` | Bos taurus (cow) |
| `ssc` | Sus scrofa (pig) |

Full list: https://www.genome.jp/kegg/catalog/org_list.html

### gene2pathway format (Mode B)

The same file is shared with `r-enrich-orgdb` Mode B.

**2-column format** (simplest; pathway description falls back to the PATHWAY ID):
```
GID	PATHWAY
gene_001	path:00010
gene_002	path:00010
gene_001	path:00020
gene_003	path:00020
```

**3-column format** (recommended; includes descriptions, TERM2NAME auto-extracted):
```
GID	PATHWAY	DESCRIPTION
gene_001	path:00010	Glycolysis / Gluconeogenesis
gene_002	path:00010	Glycolysis / Gluconeogenesis
gene_001	path:00020	Citrate cycle (TCA cycle)
gene_003	path:00020	Citrate cycle (TCA cycle)
```

**pathway_desc_file format** (optional, 2 columns, no gene IDs):
```
PATHWAY	DESCRIPTION
path:00010	Glycolysis / Gluconeogenesis
path:00020	Citrate cycle (TCA cycle)
path:03010	Ribosome
```

### Input gene file format

Same as r-enrich-go: CSV or TSV with a header row.

```csv
gene_id,log2FoldChange,pvalue
BRCA1,2.3,0.001
TP53,-1.8,0.003
EGFR,1.5,0.012
```

## Output

### Directory structure

```
{output_dir}/
├── kegg_enrichment_results.csv        # full enrichment results
├── kegg_enrichment_significant.csv    # significant terms (qvalue < cutoff)
├── kegg_dotplot.pdf                   # dotplot
├── kegg_dotplot.tiff                  # dotplot (300 DPI)
├── kegg_barplot.pdf                   # barplot
├── kegg_barplot.tiff                  # barplot
├── kegg_cnetplot.pdf                  # (optional) gene-pathway network
├── kegg_cnetplot.tiff                 # (optional)
└── pathview/                          # (Mode A + use_pathview=TRUE only)
    ├── {organism}{pathway_id}.png
    └── {organism}{pathway_id}.pathview.png
```

### Output file descriptions

| File | Description |
|------|-------------|
| `kegg_enrichment_results.csv` | Full result table with columns: ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count |
| `kegg_enrichment_significant.csv` | Rows with `p.adjust < qvalue_cutoff` only |
| `kegg_dotplot.pdf/.tiff` | Dotplot: Y axis = pathway names, X axis = GeneRatio, color = p.adjust, size = Count |
| `kegg_barplot.pdf/.tiff` | Barplot: Y axis = pathway names, X axis = Count, color = p.adjust |
| `kegg_cnetplot.pdf/.tiff` | Gene-pathway network (generated only when 2-8 significant pathways exist) |
| `pathview/*.png` | (Mode A only) KEGG pathway coloring figures |

## Workflow

### Mode A — enrichKEGG (species code available)

```
Step 1: Load R packages + OrgDb
Step 2: Read the gene file
Step 3: bitr() conversion to ENTREZID
Step 4: enrichKEGG() performs the enrichment analysis
Step 5: Export result tables
Step 6: dotplot / barplot / cnetplot visualization
Step 7: optional pathview() pathway coloring
```

### Mode B — enricher (no species code, local TERM2GENE)

```
Step 1: Load R packages (clusterProfiler, enrichplot, ggplot2, dplyr)
Step 2: Read the gene file, extract the gene list (native IDs, no conversion)
Step 3: Read the gene2pathway file, build TERM2GENE and TERM2NAME
Step 4: enricher() performs the enrichment analysis
Step 5: Export result tables
Step 6: dotplot / barplot / cnetplot visualization
```

> Mode B does not use `bitr()`, `OrgDb`, `kegg_organism`, or `pathview`.

## One-Shot Recipe

### Parameter declaration (choose one)

```r
# ── Mode A: enrichKEGG ──
mode            <- "A"
gene_file       <- "de_genes.csv"
gene_col        <- "gene_id"
orgdb_name      <- "org.Hs.eg.db"
key_type        <- "SYMBOL"
kegg_organism   <- "hsa"
use_pathview    <- FALSE
logfc_col       <- "log2FoldChange"

# ── Mode B: enricher (local gene2pathway) ──
# mode            <- "B"
# gene_file       <- "de_genes.csv"
# gene_col        <- "gene_id"
# kegg_file       <- "gene2pathway.txt"
# pathway_desc_file <- NULL   # Optional: path to pathway description file
```

### Execution code

```r
# ── Common parameters ──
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

# ── 2. Read gene list ──
first_line <- readLines(gene_file, n = 2)
sep <- if (length(grep("\t", first_line[2])) > 1) "\t" else ","

gene_df <- read.table(gene_file, header = TRUE, sep = sep,
                       stringsAsFactors = FALSE, quote = "", comment.char = "")
stopifnot(gene_col %in% colnames(gene_df))

gene_input <- unique(na.omit(gene_df[[gene_col]]))

# ═══════════════════════════════════════════
# Mode A: enrichKEGG (KEGG organism code)
# ═══════════════════════════════════════════
if (mode == "A") {
  
  # Load OrgDb
  library(orgdb_name, character.only = TRUE)
  orgdb <- get(orgdb_name)
  
  message(sprintf("Mode A: %d unique genes, key_type = '%s', organism = '%s'",
                  length(gene_input), key_type, kegg_organism))
  
  # Convert to ENTREZID
  id_map <- bitr(
    gene_input,
    fromType = key_type,
    toType   = "ENTREZID",
    OrgDb    = orgdb
  )
  
  gene_use <- unique(id_map$ENTREZID)
  message(sprintf("Converted %d / %d genes to ENTREZID",
                  length(gene_use), length(gene_input)))
  
  if (length(gene_use) == 0) {
    stop("bitr() returned zero ENTREZ IDs. Check key_type and gene_col values.")
  }
  if (length(gene_use) < length(gene_input) * 0.5) {
    warning(sprintf("Low conversion rate: %.1f%%.",
                    length(gene_use)/length(gene_input)*100))
  }
  
  # enrichKEGG
  ekegg <- enrichKEGG(
    gene          = gene_use,
    organism      = kegg_organism,
    pvalueCutoff  = pvalue_cutoff,
    qvalueCutoff  = qvalue_cutoff,
    pAdjustMethod = p_adjust_method,
    minGSSize     = min_gs_size,
    maxGSSize     = max_gs_size
  )
}

# ═══════════════════════════════════════════
# Mode B: enricher (local gene2pathway)
# ═══════════════════════════════════════════
if (mode == "B") {
  
  message(sprintf("Mode B: %d unique genes, kegg_file = '%s'",
                  length(gene_input), kegg_file))
  
  # Read gene2pathway annotation
  kegg_raw <- read.table(kegg_file, header = FALSE, sep = "\t",
                          stringsAsFactors = FALSE, quote = "", comment.char = "")
  ncol_kegg <- ncol(kegg_raw)
  stopifnot(ncol_kegg >= 2)
  
  # TERM2GENE: pathway_id → gene_id
  term2gene <- kegg_raw[, c(2, 1)]
  colnames(term2gene) <- c("PATHWAY", "GENE")
  term2gene <- unique(term2gene)
  
  message(sprintf("TERM2GENE: %d pathways, %d unique gene-pathway pairs",
                  length(unique(term2gene$PATHWAY)), nrow(term2gene)))
  
  # TERM2NAME: pathway_id → description
  if (ncol_kegg >= 3) {
    # 3-column file: GID, PATHWAY, DESCRIPTION — extract description
    term2name <- unique(kegg_raw[, c(2, 3)])
    colnames(term2name) <- c("PATHWAY", "DESCRIPTION")
  } else if (!is.null(pathway_desc_file)) {
    # Separate description file
    term2name <- read.table(pathway_desc_file, header = FALSE, sep = "\t",
                             stringsAsFactors = FALSE, quote = "", comment.char = "")
    colnames(term2name) <- c("PATHWAY", "DESCRIPTION")
  } else {
    # Fallback: use pathway ID as description
    term2name <- data.frame(
      PATHWAY     = unique(term2gene$PATHWAY),
      DESCRIPTION = unique(term2gene$PATHWAY),
      stringsAsFactors = FALSE
    )
  }
  
  # enricher — uses native gene IDs (no ENTREZID conversion)
  ekegg <- enricher(
    gene          = gene_input,
    TERM2GENE     = term2gene,
    TERM2NAME     = term2name,
    pvalueCutoff  = pvalue_cutoff,
    qvalueCutoff  = qvalue_cutoff,
    pAdjustMethod = p_adjust_method,
    minGSSize     = min_gs_size,
    maxGSSize     = max_gs_size
  )
  
  # enricher's background is all genes in TERM2GENE; notify user
  total_bg_genes <- length(unique(term2gene$GENE))
  matched_genes  <- length(intersect(gene_input, term2gene$GENE))
  message(sprintf("Background gene universe: %d genes", total_bg_genes))
  message(sprintf("Input genes matched to annotation: %d / %d",
                  matched_genes, length(gene_input)))
}

# ═══════════════════════════════════════════
# Shared: Export & Visualization
# ═══════════════════════════════════════════

# Export results
ekegg_df <- as.data.frame(ekegg)
write.csv(ekegg_df,
  file      = file.path(output_dir, "kegg_enrichment_results.csv"),
  row.names = FALSE)

ekegg_sig <- ekegg_df %>% filter(p.adjust < qvalue_cutoff)
write.csv(ekegg_sig,
  file      = file.path(output_dir, "kegg_enrichment_significant.csv"),
  row.names = FALSE)

n_total <- nrow(ekegg_df)
n_sig   <- nrow(ekegg_sig)
message(sprintf("Enriched pathways: %d total, %d significant (q < %.2f)",
                n_total, n_sig, qvalue_cutoff))

if (n_sig == 0) {
  stop("No significant KEGG pathways. Try relaxing qvalue_cutoff or pvalue_cutoff.")
}

n_show <- min(n_sig, 30)
fig_h  <- max(10, n_show * 0.28)

title_str <- if (mode == "A") {
  sprintf("KEGG Pathway Enrichment (%s)", kegg_organism)
} else {
  "KEGG Pathway Enrichment (custom annotation)"
}

# Dotplot
p_dot <- dotplot(ekegg, showCategory = n_show,
                  font.size = 10, title = title_str) +
  theme_minimal() +
  theme(
    axis.text.y    = element_text(size = 9),
    axis.text.x    = element_text(size = 10),
    plot.title     = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "kegg_dotplot.pdf"),
       p_dot, width = 15.92, height = fig_h, unit = "cm")
ggsave(file.path(output_dir, "kegg_dotplot.tiff"),
       p_dot, width = 15.92, height = fig_h, unit = "cm", dpi = 300)

# Barplot
p_bar <- barplot(ekegg, showCategory = n_show,
                  font.size = 10, title = title_str) +
  theme_minimal() +
  theme(
    axis.text.y    = element_text(size = 9),
    axis.text.x    = element_text(size = 10),
    plot.title     = element_text(size = 12, face = "bold"),
    legend.position = "right"
  )

ggsave(file.path(output_dir, "kegg_barplot.pdf"),
       p_bar, width = 15.92, height = fig_h, unit = "cm")
ggsave(file.path(output_dir, "kegg_barplot.tiff"),
       p_bar, width = 15.92, height = fig_h, unit = "cm", dpi = 300)

# Cnetplot (gene-pathway network)
if (n_sig >= 2 && n_sig <= 8) {
  tryCatch({
    p_cnet <- cnetplot(ekegg, showCategory = min(5, n_sig),
                        circular = FALSE, colorEdge = TRUE,
                        node_label = "all", cex_label_gene = 0.5,
                        cex_label_category = 0.8)
    
    ggsave(file.path(output_dir, "kegg_cnetplot.pdf"),
           p_cnet, width = 18, height = 16, unit = "cm")
    ggsave(file.path(output_dir, "kegg_cnetplot.tiff"),
           p_cnet, width = 18, height = 16, unit = "cm", dpi = 300)
    message("Cnetplot saved.")
  }, error = function(e) {
    message(sprintf("Cnetplot failed: %s", e$message))
  })
}

# ═══════════════════════════════════════════
# Mode A only: Pathview
# ═══════════════════════════════════════════
if (mode == "A" && use_pathview) {
  library(pathview)
  
  stopifnot(logfc_col %in% colnames(gene_df))
  
  id_map_full <- merge(
    id_map,
    gene_df[, c(gene_col, logfc_col)],
    by.x = key_type,
    by.y = gene_col
  )
  
  logfc_entrez <- setNames(
    id_map_full[[logfc_col]],
    id_map_full$ENTREZID
  )
  logfc_entrez <- logfc_entrez[!is.na(logfc_entrez)]
  logfc_entrez <- logfc_entrez[!duplicated(names(logfc_entrez))]
  
  pathview_dir <- file.path(output_dir, "pathview")
  dir.create(pathview_dir, showWarnings = FALSE, recursive = TRUE)
  
  top_pathways <- ekegg_sig$ID[1:min(5, n_sig)]
  
  for (pid in top_pathways) {
    pathview(
      gene.data  = logfc_entrez,
      pathway.id = pid,
      species    = kegg_organism,
      out.suffix = pid,
      kegg.native = TRUE,
      kegg.dir   = pathview_dir,
      res        = 300,
      low        = list(gene = "blue"),
      mid        = list(gene = "white"),
      high       = list(gene = "red"),
      limit      = list(gene = c(-3, 3)),
      node.sum   = "mean"
    )
    message(sprintf("Pathview generated: %s", pid))
    Sys.sleep(0.5)
  }
  
  message(sprintf("Pathview PNG files saved in: %s", pathview_dir))
}

message(sprintf("\nKEGG enrichment analysis complete (Mode %s).", mode))
```

## Mode A vs Mode B comparison

| Feature | Mode A (enrichKEGG) | Mode B (enricher) |
|---------|---------------------|-------------------|
| Applicable species | Model species in KEGG | Any species (local annotation) |
| Key parameter | `kegg_organism` | `kegg_file` (gene2pathway) |
| Gene ID requirement | ENTREZID required | Native IDs accepted |
| ID conversion | `bitr()` + OrgDb | Not needed |
| OrgDb dependency | Required | Not needed |
| Background gene set | KEGG database whole genome | All genes in TERM2GENE |
| Pathway coloring | `pathview` | Not supported |
| Network dependency | Required (KEGG API) | Not needed |

## Common Pitfalls

1. **Mode A: enrichKEGG requires ENTREZID** → regardless of the input ID type,
   `enrichKEGG()` only accepts ENTREZID. Always convert with `bitr()` first.
2. **Mode A: KEGG organism code case sensitivity** → the code must be lowercase
   (`"hsa"`, not `"HSA"`). Uppercase codes silently return zero results.
3. **Mode A: low bitr() conversion rate** → if fewer than 50% of genes convert to
   ENTREZID, the `key_type` does not match the actual ID type.
4. **Mode B: TERM2GENE column order** → in `enricher()`, the first TERM2GENE column
   is the term (pathway ID) and the second is the gene. gene2pathway files usually
   have GID first and PATHWAY second; the code already swaps the column order.
5. **Mode B: gene ID mismatch between gene2pathway and input** → `enricher()`
   matches by exact strings. Gene ID formats in gene2pathway must exactly match the
   `gene_col` column of the input gene file, including case.
6. **Mode B: default background is all annotated genes** → `enricher()` uses all
   genes appearing in TERM2GENE as the background universe. This is usually
   reasonable, but if the annotation file covers only a subset of genes, enrichment
   significance may be affected.
7. **Mode B: missing pathway descriptions** → if only the 2-column gene2pathway is
   provided, pathway descriptions fall back to the PATHWAY ID. Provide the
   3-column file (GID, PATHWAY, DESCRIPTION) for readable figures.

## Verification Checklist

- [ ] Mode A: `bitr()` converts IDs successfully (`id_map` rows > 0; conversion rate > 50% recommended)
- [ ] Mode B: TERM2GENE built correctly (first column PATHWAY, second column GENE)
- [ ] Mode B: input gene ID format matches TERM2GENE genes (match count > 0)
- [ ] `enrichKEGG()` / `enricher()` returns non-empty results (`nrow(ekegg) > 0`)
- [ ] `kegg_enrichment_results.csv` contains columns: ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count
- [ ] `kegg_enrichment_significant.csv` contains only rows with `p.adjust < qvalue_cutoff`
- [ ] Dotplot: pathway names readable with no truncation, X axis = GeneRatio, dot color = p.adjust, size = Count
- [ ] Barplot: Y axis = pathway names, X axis = Count, bar color = p.adjust
- [ ] Cnetplot: nodes include both genes and pathways (when condition met)
- [ ] All figures exported in PDF + TIFF dual formats, TIFF at 300 DPI
- [ ] Figure height adapts to pathway count (~0.28 cm/pathway)
- [ ] Mode A + pathview: `pathview/*.png` exists, red = up-regulated, blue = down-regulated
