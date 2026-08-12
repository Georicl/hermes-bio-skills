---
name: r-enrich-orgdb
description: >
  Use when building or loading a species OrgDb database for enrichment analysis.
  Supports Mode A: load a pre-built Bioconductor OrgDb package (e.g. org.Hs.eg.db);
  Mode B: build a custom OrgDb from local gene2go and gene2pathway annotation files
  using AnnotationForge::makeOrgPackage(). Required prerequisite for r-enrich-go and
  r-enrich-kegg.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [orgdb, annotationforge, annotationdbi, go, kegg, enrichment, r]
    related_skills: [r-enrich-go, r-enrich-kegg, pathway-enrichment]
---

# r-enrich/r-enrich-orgdb — Build or Load OrgDb Database

## Overview

Prerequisite step for enrichment analysis: provide a species OrgDb database for
downstream `clusterProfiler::enrichGO()` calls.

Core capabilities:
- **Mode A — load an existing OrgDb**: the user already has a Bioconductor OrgDb
  package (e.g. `org.Hs.eg.db`); install and load it, then return the package name
  string.
- **Mode B — build from annotation files**: the user provides local GO annotation
  (gene2go) and KEGG pathway mapping (gene2pathway) files; build an OrgDb package
  from scratch with `AnnotationForge::makeOrgPackage()`, install it, and return the
  package name string.

The artifact (the `orgdb_name` string) is consumed directly by downstream
`r-enrich-go` and `r-enrich-kegg`.

## When to Use

- GO/KEGG enrichment is needed but no OrgDb package exists for the species
- Enrichment for non-model species requires building an OrgDb from local annotation files
- A Bioconductor OrgDb package exists (e.g. org.Hs.eg.db, org.Mm.eg.db) and needs loading

**Not suitable for:**
- Gene ID conversion only (use `clusterProfiler::bitr()` with an existing OrgDb)
- `enricher()` with custom TERM2GENE data directly (no OrgDb construction involved)

## Input

### Mode selection

| Parameter | Description |
|-----------|-------------|
| `mode` | `"load"` (Mode A) or `"build"` (Mode B) |

### Mode A — Load Existing OrgDb

| Parameter | Description | Example |
|-----------|-------------|---------|
| `pkg_name` | OrgDb package name (string) | `"org.Hs.eg.db"` |

### Mode B — Build from Annotation Files

| Parameter | Description | Example |
|-----------|-------------|---------|
| `go_file` | gene2go annotation file path, tab-separated | `/path/to/gene2go.txt` |
| `kegg_file` | (optional) gene2pathway mapping file path, tab-separated. Used only to build the complete gene set; KEGG pathway data is NOT embedded in the OrgDb | `/path/to/gene2pathway.txt` |
| `tax_id` | NCBI taxonomy ID (integer) | `9606` |
| `genus` | Genus name (capitalized) | `"Homo"` |
| `species` | Species name (lowercase) | `"sapiens"` |
| `gene_info_file` | (optional) gene info table with GID, SYMBOL, GENENAME | `/path/to/gene_info.txt` |
| `chromosome_file` | (optional) chromosome mapping with GID, CHROMOSOME | `/path/to/chr.txt` |
| `output_dir` | Directory for the built OrgDb package | `"."` |

### Annotation file formats

**gene2go (required, 3 columns)**:
```
GID	GO	EVIDENCE
gene_001	GO:0008150	IEA
gene_001	GO:0003674	ISS
gene_002	GO:0005575	IEA
```

**gene2pathway (optional, 2 columns, only used to build the complete gene set; KEGG pathway data is NOT embedded in the OrgDb)**:
```
GID	PATHWAY
gene_001	path:00010
gene_002	path:00020
```

**gene_info (optional, 3 columns; if not provided, GIDs are auto-extracted from gene2go/kegg as placeholders)**:
```
GID	SYMBOL	GENENAME
gene_001	BRCA1	BRCA1 DNA repair associated
gene_002	TP53	tumor protein p53
```

**chromosome (optional, 2 columns; if not provided, filled with "Unknown")**:
```
GID	CHROMOSOME
gene_001	chr17
gene_002	chr17
```

## Output

| Artifact | Description |
|----------|-------------|
| `orgdb_name` (string) | Name of the installed OrgDb package, passed directly to `enrichGO(OrgDb = orgdb_name)` |
| Mode B extra artifact | `{output_dir}/org.{Genus}.{species}.eg.db.tar.gz` — the built source package |

## Workflow

### Mode A — Load Existing OrgDb

```
Step 1: BiocManager::install(pkg_name)  — install the OrgDb package if missing
Step 2: library(pkg_name, character.only = TRUE) — load it
Step 3: verify — keytypes() / keys() check the available gene count
Step 4: return the pkg_name string
```

### Mode B — Build from Annotation Files

```
Step 1: read and validate gene2go — confirm 3 columns (GID, GO, EVIDENCE)
Step 2: read and validate gene2pathway — confirm 2 columns (GID, PATHWAY)
Step 3: build the gene_info data frame — extract all unique GIDs
         - read gene_info_file and validate columns if provided
         - otherwise use GID as SYMBOL and GENENAME placeholders
Step 4: build the chromosome data frame
         - read chromosome_file and validate if provided
         - otherwise fill all with "Unknown"
Step 5: AnnotationForge::makeOrgPackage() builds the package
Step 6: install.packages() installs the built .tar.gz package
Step 7: library() loads it + verify
Step 8: return the pkg_name string
```

**Auto-generated package name format**: `org.{genus}.{species}.eg.db`
(e.g. `org.Homo.sapiens.eg.db`)

## One-Shot Recipe

### Mode A — Load Existing OrgDb

```r
# ── User Inputs ──
pkg_name <- "org.Hs.eg.db"

# ── 1. Install BiocManager if needed ──
if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager", repos = "https://cran.r-project.org")
}

# ── 2. Install OrgDb if missing ──
if (!requireNamespace(pkg_name, quietly = TRUE)) {
  BiocManager::install(pkg_name, update = FALSE, ask = FALSE)
}

# ── 3. Load ──
library(pkg_name, character.only = TRUE)
message(sprintf("OrgDb loaded: %s", pkg_name))

# ── 4. Verify ──
orgdb <- get(pkg_name)
cat("Key types:", keytypes(orgdb), "\n")
cat("Total genes:", length(keys(orgdb, keytype = "ENTREZID")), "\n")

# ── 5. Return (orgdb_name is the string consumed by downstream skills) ──
orgdb_name <- pkg_name
```

### Mode B — Build from Annotation Files

```r
# ── User Inputs ──
go_file       <- "gene2go.txt"
kegg_file     <- "gene2pathway.txt"
tax_id        <- 9606
genus         <- "Homo"
species       <- "sapiens"
gene_info_file <- NULL         # Optional: path or NULL
chromosome_file <- NULL        # Optional: path or NULL
output_dir    <- "."

# ── 1. Load AnnotationForge ──
if (!requireNamespace("AnnotationForge", quietly = TRUE)) {
  if (!requireNamespace("BiocManager", quietly = TRUE)) {
    install.packages("BiocManager", repos = "https://cran.r-project.org")
  }
  BiocManager::install("AnnotationForge", update = FALSE, ask = FALSE)
}
library(AnnotationForge)

# ── 2. Read GO annotation ──
go_data <- read.table(go_file, header = FALSE, sep = "\t",
                       stringsAsFactors = FALSE, quote = "", comment.char = "")
colnames(go_data) <- c("GID", "GO", "EVIDENCE")
stopifnot(ncol(go_data) == 3)

# Deduplicate (makeOrgPackage rejects duplicate GID-GO pairs)
go_data <- unique(go_data)
cat(sprintf("GO entries: %d (after dedup)\n", nrow(go_data)))

# ── 3. Read KEGG annotation (optional, only for building complete gene set) ──
if (!is.null(kegg_file) && file.exists(kegg_file)) {
  kegg_data <- read.table(kegg_file, header = FALSE, sep = "\t",
                           stringsAsFactors = FALSE, quote = "", comment.char = "")
  colnames(kegg_data) <- c("GID", "PATHWAY")
  stopifnot(ncol(kegg_data) == 2)
  kegg_data <- unique(kegg_data)
  cat(sprintf("KEGG entries: %d (after dedup)\n", nrow(kegg_data)))
  kegg_gids <- kegg_data$GID
} else {
  kegg_gids <- character(0)
  cat("KEGG file not provided or not found, skipping\n")
}

# ── 4. Build gene_info ──
all_gids <- unique(c(go_data$GID, kegg_gids))
cat(sprintf("Total unique genes: %d\n", length(all_gids)))

if (!is.null(gene_info_file)) {
  gene_info <- read.table(gene_info_file, header = FALSE, sep = "\t",
                           stringsAsFactors = FALSE, quote = "", comment.char = "")
  colnames(gene_info) <- c("GID", "SYMBOL", "GENENAME")
  stopifnot(ncol(gene_info) == 3)
  # Only keep genes present in annotations
  gene_info <- gene_info[gene_info$GID %in% all_gids, ]
} else {
  gene_info <- data.frame(
    GID      = all_gids,
    SYMBOL   = all_gids,
    GENENAME = all_gids,
    stringsAsFactors = FALSE
  )
}

# ── 5. Build chromosome ──
if (!is.null(chromosome_file)) {
  chromosome <- read.table(chromosome_file, header = FALSE, sep = "\t",
                            stringsAsFactors = FALSE, comment.char = "")
  colnames(chromosome) <- c("GID", "CHROMOSOME")
  stopifnot(ncol(chromosome) == 2)
  chromosome <- chromosome[chromosome$GID %in% all_gids, ]
} else {
  chromosome <- data.frame(
    GID         = all_gids,
    CHROMOSOME  = "Unknown",
    stringsAsFactors = FALSE
  )
}

# ── 6. Build OrgDb package ──
pkg_name <- sprintf("org.%s.%s.eg.db", genus, species)

makeOrgPackage(
  gene_info   = gene_info,
  chromosome  = chromosome,
  go          = go_data,
  version     = "0.99.0",
  maintainer  = "User <user@example.com>",
  author      = "User",
  outputDir   = output_dir,
  tax_id      = tax_id,
  genus       = genus,
  species     = species,
  goTable     = "go"
)

# ── 7. Install ──
pkg_file <- list.files(output_dir, pattern = paste0(pkg_name, ".*\\.tar\\.gz$"),
                        full.names = TRUE)
stopifnot(length(pkg_file) == 1)

install.packages(pkg_file, repos = NULL, type = "source")
message(sprintf("OrgDb installed: %s", pkg_name))

# ── 8. Load and verify ──
library(pkg_name, character.only = TRUE)
orgdb <- get(pkg_name)
cat("Key types:", keytypes(orgdb), "\n")
cat("Total genes:", length(keys(orgdb, keytype = "ENTREZID")), "\n")

# ── 9. Return ──
orgdb_name <- pkg_name
message(sprintf("OrgDb ready: %s", orgdb_name))
```

## Common Pitfalls

1. **BiocManager not installed** → install with `install.packages("BiocManager")`
   first, then call `BiocManager::install()`. Fresh R environments have no
   BiocManager.
2. **gene2go format mismatch** → `makeOrgPackage()` expects exactly 3 columns
   (GID, GO, EVIDENCE). Extra columns or a different separator cause silent
   failures. Validate with `stopifnot(ncol(go_data) == 3)`.
3. **Duplicate GID-GO rows** → identical (GID, GO, EVIDENCE) rows raise warnings.
   Deduplicate with `go_data <- unique(go_data)` before building.
4. **Package name conflict** → if a package with the same name is already loaded,
   `install.packages(type = "source")` may fail. Restart R, or detach the old
   version with `detach()` before installing.
5. **KEGG data does not enter the OrgDb** → `makeOrgPackage()` does not embed KEGG
   pathway data into the OrgDb. The KEGG file is mainly used for GID deduplication
   in gene_info. KEGG enrichment uses the separate organism-code path.
6. **R library path write permission** → `install.packages()` writes to the user
   library directory. Ensure write permission, or specify `lib = .libPaths()[1]`.

## Verification Checklist

- [ ] `library(pkg_name, character.only = TRUE)` loads without errors
- [ ] `keytypes(orgdb)` returns the expected key types (ENTREZID, SYMBOL, GO, etc.)
- [ ] `keys(orgdb, keytype = "ENTREZID")` returns a non-zero gene count
- [ ] `select(orgdb, keys = head(keys(orgdb, "ENTREZID")), columns = "GO", keytype = "ENTREZID")` returns GO terms
- [ ] Mode B only: gene_info, go, chromosome data frame column names correct
- [ ] Mode B only: `file.exists(pkg_file)` returns TRUE
- [ ] Downstream skills (r-enrich-go, r-enrich-kegg) can reference `orgdb_name` directly without reloading
