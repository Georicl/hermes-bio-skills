---
name: r-enrich-orgdb
description: >
  Use when building or loading a species OrgDb database for enrichment analysis.
  Supports Mode A: load a pre-built Bioconductor OrgDb package (e.g. org.Hs.eg.db);
  Mode B: build a custom OrgDb from local gene2go and gene2pathway annotation files
  using AnnotationForge::makeOrgPackage(). Required prerequisite for r-enrich-go and
  r-enrich-kegg.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [orgdb, annotationforge, annotationdbi, go, kegg, enrichment, r]
    related_skills: [r-enrich-go, r-enrich-kegg, pathway-enrichment]
---

# r-enrich/r-enrich-orgdb — Build or Load OrgDb Database

## Overview

富集分析的前置步骤：提供物种 OrgDb 数据库，供下游 clusterProfiler 的 `enrichGO()` 使用。

核心能力：
- **Mode A — 加载已有 OrgDb**：用户已有 Bioconductor OrgDb 包（如 `org.Hs.eg.db`），直接安装并加载，返回包名字符串。
- **Mode B — 从注释文件构建**：用户提供本地的 GO 注释文件（gene2go）和 KEGG 通路映射文件（gene2pathway），使用 `AnnotationForge::makeOrgPackage()` 从零构建 OrgDb 包，安装后供下游使用。

产物（`orgdb_name` 字符串）被下游 `r-enrich-go` 和 `r-enrich-kegg` 直接消费。

## When to Use

- 需要进行 GO/KEGG 富集分析，但缺少物种对应的 OrgDb 包
- 非模式物种的富集分析，需要从本地注释文件构建 OrgDb
- Bioconductor 已有 OrgDb 包（如 org.Hs.eg.db, org.Mm.eg.db），需要加载到当前 R 环境

**不适用于：**
- 仅需基因 ID 转换（使用 `clusterProfiler::bitr()` 配合已有 OrgDb）
- 直接用 `enricher()` 配合 TERM2GENE 自定义数据（不涉及 OrgDb 构建）

## Input

### 选择模式

| 参数 | 说明 |
|------|------|
| `mode` | `"load"`（Mode A）或 `"build"`（Mode B） |

### Mode A — Load Existing OrgDb

| 参数 | 说明 | 示例 |
|------|------|------|
| `pkg_name` | OrgDb 包名（字符串） | `"org.Hs.eg.db"` |

### Mode B — Build from Annotation Files

| 参数 | 说明 | 示例 |
|------|------|------|
| `go_file` | gene2go 注释文件路径，Tab 分隔 | `/path/to/gene2go.txt` |
| `kegg_file` | （可选）gene2pathway 映射文件路径，Tab 分隔。仅用于构建完整基因集，KEGG 通路数据不会嵌入 OrgDb | `/path/to/gene2pathway.txt` |
| `tax_id` | NCBI 分类学 ID（整数） | `9606` |
| `genus` | 属名（首字母大写） | `"Homo"` |
| `species` | 种名（小写） | `"sapiens"` |
| `gene_info_file` | （可选）基因信息表，含 GID, SYMBOL, GENENAME | `/path/to/gene_info.txt` |
| `chromosome_file` | （可选）染色体映射，含 GID, CHROMOSOME | `/path/to/chr.txt` |
| `output_dir` | 构建的 OrgDb 包生成目录 | `"."` |

### 注释文件格式说明

**gene2go（必需，3 列）**：
```
GID	GO	EVIDENCE
gene_001	GO:0008150	IEA
gene_001	GO:0003674	ISS
gene_002	GO:0005575	IEA
```

**gene2pathway（可选，2 列，仅用于构建完整基因集，KEGG 通路数据不会嵌入 OrgDb）**：
```
GID	PATHWAY
gene_001	path:00010
gene_002	path:00020
```

**gene_info（可选，3 列，未提供时自动从 gene2go/kegg 提取 GID 作为占位符）**：
```
GID	SYMBOL	GENENAME
gene_001	BRCA1	BRCA1 DNA repair associated
gene_002	TP53	tumor protein p53
```

**chromosome（可选，2 列，未提供时填 "Unknown"）**：
```
GID	CHROMOSOME
gene_001	chr17
gene_002	chr17
```

## Output

| 产物 | 说明 |
|------|------|
| `orgdb_name`（字符串） | 已安装的 OrgDb 包名，直接传递给 `enrichGO(OrgDb = orgdb_name)` |
| Mode B 额外产物 | `{output_dir}/org.{Genus}.{species}.eg.db.tar.gz` — 构建的源码包 |

## Workflow

### Mode A — Load Existing OrgDb

```
Step 1: BiocManager::install(pkg_name)  — 安装 OrgDb 包（如未安装）
Step 2: library(pkg_name, character.only = TRUE) — 加载
Step 3: 验证 — keytypes() / keys() 检查可用基因数
Step 4: 返回 pkg_name 字符串
```

### Mode B — Build from Annotation Files

```
Step 1: 读取并验证 gene2go 文件 — 确认 3 列（GID, GO, EVIDENCE）
Step 2: 读取并验证 gene2pathway 文件 — 确认 2 列（GID, PATHWAY）
Step 3: 构建 gene_info 数据框 — 提取所有唯一 GID
         - 如提供了 gene_info_file，读取并验证列名
         - 未提供则自动用 GID 作为 SYMBOL 和 GENENAME 占位符
Step 4: 构建 chromosome 数据框
         - 如提供了 chromosome_file，读取并验证
         - 未提供则全部填 "Unknown"
Step 5: AnnotationForge::makeOrgPackage() 构建包
Step 6: install.packages() 安装构建的 .tar.gz 包
Step 7: library() 加载 + 验证
Step 8: 返回 pkg_name 字符串
```

**自动生成的包名格式**：`org.{genus}.{species}.eg.db`（如 `org.Homo.sapiens.eg.db`）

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

1. **BiocManager 未安装** → 先用 `install.packages("BiocManager")` 安装，再调用 `BiocManager::install()`。全新 R 环境没有 BiocManager。
2. **gene2go 格式不匹配** → `makeOrgPackage()` 期望恰好 3 列（GID, GO, EVIDENCE）。多余列或不同分隔符会导致静默失败。用 `stopifnot(ncol(go_data) == 3)` 校验。
3. **重复的 GID-GO 行** → 完全相同的 (GID, GO, EVIDENCE) 行会引发警告。构建前用 `go_data <- unique(go_data)` 去重。
4. **包名冲突** → 如果同名包已加载，`install.packages(type = "source")` 可能失败。重启 R 或在安装前用 `detach()` 卸载旧版本。
5. **KEGG 数据不进入 OrgDb** → `makeOrgPackage()` 不会将 KEGG pathway 数据嵌入 OrgDb。KEGG 文件当前主要用于 `gene_info` 的 GID 去重。KEGG 富集分析使用独立的 organism code 路径。
6. **R library 路径写权限** → `install.packages()` 写入用户 library 目录。确保有写权限，或指定 `lib = .libPaths()[1]`。

## Verification Checklist

- [ ] `library(pkg_name, character.only = TRUE)` 加载无错误
- [ ] `keytypes(orgdb)` 返回预期的 key type（ENTREZID, SYMBOL, GO 等）
- [ ] `keys(orgdb, keytype = "ENTREZID")` 返回非零基因数
- [ ] `select(orgdb, keys = head(keys(orgdb, "ENTREZID")), columns = "GO", keytype = "ENTREZID")` 能返回 GO term
- [ ] Mode B only: gene_info, go, chromosome 数据框列名正确
- [ ] Mode B only: `file.exists(pkg_file)` 返回 TRUE
- [ ] 下游技能（r-enrich-go, r-enrich-kegg）可直接引用 `orgdb_name` 无需重新加载
