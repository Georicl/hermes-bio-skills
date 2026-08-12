---
name: r-enrich-kegg
description: >
  Use when running KEGG pathway enrichment analysis on a differential gene list from
  omics data. Supports Mode A: enrichKEGG() for species with KEGG organism codes (e.g. hsa, mmu);
  Mode B: enricher() with local gene2pathway TERM2GENE data for non-model species without
  KEGG codes. Uses OrgDb from r-enrich-orgdb. Produces publication-ready dotplot, barplot,
  cnetplot and results tables.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [kegg-enrichment, clusterprofiler, pathview, dotplot, barplot, pathway, r, enricher]
    related_skills: [r-enrich-orgdb, r-enrich-go, r-ggplot2, pathway-enrichment]
---

# r-enrich/r-enrich-kegg — KEGG Pathway Enrichment Analysis

## Overview

从差异基因列表出发，进行 KEGG 通路富集分析，识别差异基因显著富集的代谢和信号通路。

两种模式：
- **Mode A — 有 KEGG 物种代码**（如 hsa, mmu, sce）：使用 `clusterProfiler::enrichKEGG()`，可直接从 KEGG 在线数据库获取通路信息。支持 `pathview` 通路图着色。
- **Mode B — 无 KEGG 物种代码**（非模式物种）：使用 `clusterProfiler::enricher()` + 本地 gene2pathway 注释文件构建的 TERM2GENE/TERM2NAME。不依赖 KEGG 在线数据库，也不需 ENTREZID 转换。

核心能力：
- Mode A: `enrichKEGG()` + `bitr()` ENTREZID 转换 + 可选 `pathview` 通路着色
- Mode B: `enricher()` + 本地 TERM2GENE/TERM2NAME，原生基因 ID 直接使用
- 输出出版物级可视化图表（dotplot, barplot, cnetplot）

依赖前置技能 `r-enrich-orgdb` 产出的 OrgDb 包名（Mode A 用于 `bitr()` ID 转换）。

## When to Use

- 差异表达分析完成后，识别差异基因富集的 KEGG 代谢和信号通路
- Mode A：模式物种（人、小鼠、大鼠、斑马鱼、拟南芥等），在 KEGG 数据库中有收录
- Mode B：非模式物种（自定义基因组），无 KEGG organism code，但用户有本地 gene2pathway 注释文件
- Mode A + pathview：有 logFC 数据，需要在 KEGG 通路图上着色展示上下调分布

**不适用于：**
- GO 功能富集分析（使用 `r-enrich-go`）
- 自定义非 KEGG 通路的富集（可用 `enricher()` 但不属于本技能范围）

## Input

### 模式选择

| 参数 | 说明 |
|------|------|
| `mode` | `"A"`（默认）或 `"B"` |

### Mode A — enrichKEGG（有物种代码）

| 参数 | 说明 | 示例 |
|------|------|------|
| `gene_file` | 差异基因文件，CSV 或 TSV，含标题行 | `/path/to/de_genes.csv` |
| `gene_col` | 基因 ID 列名 | `"gene_id"` |
| `orgdb_name` | OrgDb 包名，来自 r-enrich-orgdb，用于 bitr() ID 转换 | `"org.Hs.eg.db"` |
| `key_type` | 输入基因 ID 类型 | `"SYMBOL"` |
| `kegg_organism` | KEGG 物种代码（小写 3-4 字母） | `"hsa"` |

### Mode B — enricher（无物种代码，本地注释文件）

| 参数 | 说明 | 示例 |
|------|------|------|
| `gene_file` | 差异基因文件，CSV 或 TSV，含标题行 | `/path/to/de_genes.csv` |
| `gene_col` | 基因 ID 列名 | `"gene_id"` |
| `kegg_file` | gene2pathway 注释文件，Tab 分隔 | `/path/to/gene2pathway.txt` |
| `pathway_desc_file` | （可选）通路描述文件，Tab 分隔（PATHWAY, DESCRIPTION） | `/path/to/pathway_desc.txt` |

> **关键区别**：Mode B 不需要 `orgdb_name`、`key_type`、`kegg_organism` 参数。基因 ID 直接用原始格式，无需 `bitr()` 转换。`enricher()` 不限定 ENTREZID。

### 通用 Optional

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `pvalue_cutoff` | 富集 P 值阈值 | `0.05` |
| `qvalue_cutoff` | BH 矫正后 P 值阈值 | `0.2` |
| `p_adjust_method` | 多重检验矫正方法 | `"BH"` |
| `min_gs_size` | 通路最小基因数 | `10` |
| `max_gs_size` | 通路最大基因数 | `500` |
| `output_dir` | 输出目录 | `"."` |

### Mode A 专属参数（pathview）

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `use_pathview` | 是否用 pathview 生成通路着色图 | `FALSE` |
| `logfc_col` | logFC 列名（use_pathview=TRUE 时必需） | `NULL` |

### KEGG 物种代码参考（Mode A）

| 代码 | 物种 |
|------|------|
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

完整列表：https://www.genome.jp/kegg/catalog/org_list.html

### gene2pathway 格式说明（Mode B）

与 `r-enrich-orgdb` 的 Mode B 共用同一个文件。

**2 列格式**（最简，通路描述用 PATHWAY ID 本身）：
```
GID	PATHWAY
gene_001	path:00010
gene_002	path:00010
gene_001	path:00020
gene_003	path:00020
```

**3 列格式**（推荐，含通路描述，自动提取 TERM2NAME）：
```
GID	PATHWAY	DESCRIPTION
gene_001	path:00010	Glycolysis / Gluconeogenesis
gene_002	path:00010	Glycolysis / Gluconeogenesis
gene_001	path:00020	Citrate cycle (TCA cycle)
gene_003	path:00020	Citrate cycle (TCA cycle)
```

**pathway_desc_file 格式**（可选，2 列，文件不含基因 ID）：
```
PATHWAY	DESCRIPTION
path:00010	Glycolysis / Gluconeogenesis
path:00020	Citrate cycle (TCA cycle)
path:03010	Ribosome
```

### 输入基因文件格式

与 r-enrich-go 相同，CSV 或 TSV，含标题行。

```csv
gene_id,log2FoldChange,pvalue
BRCA1,2.3,0.001
TP53,-1.8,0.003
EGFR,1.5,0.012
```

## Output

### 目录结构

```
{output_dir}/
├── kegg_enrichment_results.csv        # 全部富集分析结果
├── kegg_enrichment_significant.csv    # 显著条目（qvalue < cutoff）
├── kegg_dotplot.pdf                   # 气泡图
├── kegg_dotplot.tiff                  # 气泡图（300 DPI）
├── kegg_barplot.pdf                   # 柱状图
├── kegg_barplot.tiff                  # 柱状图
├── kegg_cnetplot.pdf                  # （可选）基因-通路网络图
├── kegg_cnetplot.tiff                 # （可选）
└── pathview/                          # （仅 Mode A + use_pathview=TRUE）
    ├── {organism}{pathway_id}.png
    └── {organism}{pathway_id}.pathview.png
```

### 输出文件说明

| 文件 | 说明 |
|------|------|
| `kegg_enrichment_results.csv` | 全量结果表，含列：ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count |
| `kegg_enrichment_significant.csv` | 仅保留 `p.adjust < qvalue_cutoff` 的行 |
| `kegg_dotplot.pdf/.tiff` | 气泡图：纵轴通路名，横轴 GeneRatio，颜色 p.adjust，大小 Count |
| `kegg_barplot.pdf/.tiff` | 柱状图：纵轴通路名，横轴 Count，颜色 p.adjust |
| `kegg_cnetplot.pdf/.tiff` | 基因-通路网络图（仅当显著通路 2-8 个时生成） |
| `pathview/*.png` | （仅 Mode A）KEGG 通路着色图 |

## Workflow

### Mode A — enrichKEGG（有物种代码）

```
Step 1: 加载 R 包 + OrgDb
Step 2: 读取基因文件
Step 3: bitr() 转换为 ENTREZID
Step 4: enrichKEGG() 执行富集分析
Step 5: 导出结果表
Step 6: dotplot / barplot / cnetplot 可视化
Step 7: 可选 pathview() 通路着色
```

### Mode B — enricher（无物种代码，本地 TERM2GENE）

```
Step 1: 加载 R 包（clusterProfiler, enrichplot, ggplot2, dplyr）
Step 2: 读取基因文件，提取基因列表（原生ID，不转换）
Step 3: 读取 gene2pathway 文件，构建 TERM2GENE 和 TERM2NAME
Step 4: enricher() 执行富集分析
Step 5: 导出结果表
Step 6: dotplot / barplot / cnetplot 可视化
```

> Mode B 不使用 `bitr()`、`OrgDb`、`kegg_organism` 和 `pathview`。

## One-Shot Recipe

### 参数声明（二选一）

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

### 执行代码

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

## Mode A vs Mode B 对照

| 特性 | Mode A (enrichKEGG) | Mode B (enricher) |
|------|---------------------|-------------------|
| 适用物种 | KEGG 收录的模式物种 | 任意物种（本地注释） |
| 关键参数 | `kegg_organism` | `kegg_file`（gene2pathway） |
| 基因 ID 要求 | 必须 ENTREZID | 原生 ID 即可 |
| ID 转换 | `bitr()` + OrgDb | 不需要 |
| OrgDb 依赖 | 需要 | 不需要 |
| 背景基因集 | KEGG 数据库全基因组 | TERM2GENE 中所有基因 |
| 通路图着色 | `pathview` | 不支持 |
| 网络依赖 | 需要（KEGG API） | 不需要 |

## Common Pitfalls

1. **Mode A: enrichKEGG 必须用 ENTREZID** → 无论输入基因是什么 ID 类型，`enrichKEGG()` 只接受 ENTREZID。必须先用 `bitr()` 转换。
2. **Mode A: KEGG organism code 大小写** → 代码必须小写（`"hsa"` 而非 `"HSA"`）。大写代码静默返回零结果。
3. **Mode A: bitr() 转换率低** → 如果不到 50% 的基因被转换为 ENTREZID，说明 `key_type` 与实际 ID 类型不匹配。
4. **Mode B: TERM2GENE 列顺序** → `enricher()` 的 `TERM2GENE` 第一列是 term（通路 ID），第二列是 gene。gene2pathway 文件通常是 GID 在前、PATHWAY 在后，代码已自动交换列顺序。
5. **Mode B: gene2pathway 基因 ID 与输入不一致** → `enricher()` 直接按字符串匹配。gene2pathway 中的基因 ID 格式必须与输入基因文件的 `gene_col` 列完全一致，包括大小写。
6. **Mode B: 背景基因集默认是所有注释基因** → `enricher()` 以 TERM2GENE 中所有出现过的基因作为背景（universe）。这通常合理，但如果注释文件只覆盖了部分基因，可能影响富集显著性。
7. **Mode B: 通路描述缺失** → 如果只提供 2 列 gene2pathway，通路描述使用 PATHWAY ID 本身。建议提供 3 列文件（GID, PATHWAY, DESCRIPTION）使图表可读。

## Verification Checklist

- [ ] Mode A: `bitr()` 成功转换 ID（`id_map` 行数 > 0，建议转换率 > 50%）
- [ ] Mode B: TERM2GENE 构建正确（第一列 PATHWAY，第二列 GENE）
- [ ] Mode B: 输入基因与 TERM2GENE 中基因 ID 格式一致（匹配数 > 0）
- [ ] `enrichKEGG()` / `enricher()` 返回非空结果（`nrow(ekegg) > 0`）
- [ ] `kegg_enrichment_results.csv` 包含列：ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count
- [ ] `kegg_enrichment_significant.csv` 仅含 `p.adjust < qvalue_cutoff` 的行
- [ ] Dotplot：纵轴通路名可读无截断，横轴 GeneRatio，点颜色 p.adjust，大小 Count
- [ ] Barplot：纵轴通路名，横轴 Count，柱颜色 p.adjust
- [ ] Cnetplot：节点含基因和通路两类（条件满足时）
- [ ] 所有图表导出 PDF + TIFF 双格式，TIFF 300 DPI
- [ ] 图表高度随通路数自适应（~0.28 cm/通路）
- [ ] Mode A + pathview: `pathview/*.png` 存在，红=上调，蓝=下调
