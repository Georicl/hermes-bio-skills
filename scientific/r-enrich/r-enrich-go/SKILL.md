---
name: r-enrich-go
description: >
  Use when running Gene Ontology (GO) enrichment analysis on a differential gene list
  from omics data (RNA-seq, microarray, etc.). Uses clusterProfiler::enrichGO with an
  OrgDb from r-enrich-orgdb. Supports BP, CC, MF ontologies with BH-adjusted p-values.
  Produces publication-ready dotplot, barplot, cnetplot, emapplot and results tables.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [go-enrichment, clusterprofiler, enrichplot, dotplot, barplot, cnetplot, gene-ontology, r]
    related_skills: [r-enrich-orgdb, r-enrich-kegg, r-ggplot2, pathway-enrichment]
---

# r-enrich/r-enrich-go — GO Enrichment Analysis

## Overview

从差异基因列表出发，进行 Gene Ontology 富集分析，揭示差异基因在 Biological Process（BP）、Cellular Component（CC）、Molecular Function（MF）三个层面的功能富集情况。

核心能力：
- 基于 `clusterProfiler::enrichGO()` 进行超几何检验富集分析
- 输出完整和显著的富集结果表格
- 生成出版物级可视化图表（dotplot, barplot, cnetplot, emapplot）

依赖前置技能 `r-enrich-orgdb` 产出的 OrgDb 包名。

## When to Use

- 差异表达分析（DESeq2, edgeR, limma）完成后，解释差异基因的功能分布
- 需要识别差异基因显著富集的生物学过程（BP）、细胞组分（CC）或分子功能（MF）
- 需要生成 GO 富集分析的标准出版图表

**不适用于：**
- KEGG 通路富集分析（使用 `r-enrich-kegg`）
- GSEA 基因集富集分析（使用 `clusterProfiler::gseGO()`）
- 不依赖 OrgDb 的自定义富集（使用 `clusterProfiler::enricher()`）
- 仅需要基因 ID 对应的 GO 注释（使用 `select()` 查询 OrgDb）

## Input

### Required

| 参数 | 说明 | 示例 |
|------|------|------|
| `gene_file` | 差异基因文件，CSV 或 TSV 格式，必须含标题行 | `/path/to/de_genes.csv` |
| `gene_col` | 基因 ID 所在的列名 | `"gene_id"` |
| `orgdb_name` | OrgDb 包名，来自 r-enrich-orgdb 的产物 | `"org.Hs.eg.db"` |
| `key_type` | 基因 ID 类型，传递给 enrichGO 的 keyType | `"ENTREZID"` |

### Optional

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `ont` | GO 本体类别 | `"BP"` |
| `pvalue_cutoff` | 富集 P 值阈值 | `0.05` |
| `qvalue_cutoff` | BH 矫正后 P 值阈值 | `0.2` |
| `p_adjust_method` | 多重检验矫正方法 | `"BH"` |
| `min_gs_size` | GO term 最小基因数 | `10` |
| `max_gs_size` | GO term 最大基因数 | `500` |
| `output_dir` | 输出目录 | `"."` |

### ont 取值说明

| 值 | 含义 |
|----|------|
| `"BP"` | Biological Process（生物学过程） |
| `"CC"` | Cellular Component（细胞组分） |
| `"MF"` | Molecular Function（分子功能） |
| `"ALL"` | 三者分别执行，各输出一份独立结果 |

### 输入文件格式

CSV 示例（逗号分隔）：
```csv
gene_id,log2FoldChange,pvalue
BRCA1,2.3,0.001
TP53,-1.8,0.003
EGFR,1.5,0.012
```

TSV 示例（Tab 分隔）：
```
gene_id	log2FoldChange	pvalue
BRCA1	2.3	0.001
TP53	-1.8	0.003
```

## Output

### 目录结构

```
{output_dir}/
├── go_{ont}_enrichment_results.csv     # 全部富集分析结果
├── go_{ont}_enrichment_significant.csv # 显著条目（qvalue < cutoff）
├── go_{ont}_dotplot.pdf               # 气泡图（PDF矢量图）
├── go_{ont}_dotplot.tiff              # 气泡图（300 DPI TIFF）
├── go_{ont}_barplot.pdf               # 柱状图
├── go_{ont}_barplot.tiff              # 柱状图
├── go_{ont}_cnetplot.pdf              # （可选）基因-概念网络图
├── go_{ont}_cnetplot.tiff             # （可选）
├── go_{ont}_emapplot.pdf              # （可选）富集网络图
└── go_{ont}_emapplot.tiff             # （可选）
```

若 `ont = "ALL"`，对 BP/CC/MF 各输出一份，文件名中的 `{ont}` 分别为 `BP`、`CC`、`MF`。

### 输出文件说明

| 文件 | 说明 |
|------|------|
| `go_{ont}_enrichment_results.csv` | 全量结果表，含列：ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count |
| `go_{ont}_enrichment_significant.csv` | 仅保留 `p.adjust < qvalue_cutoff` 的行 |
| `go_{ont}_dotplot.pdf/.tiff` | 气泡图：纵轴 GO term，横轴 GeneRatio，颜色对应 p.adjust，气泡大小对应 Count |
| `go_{ont}_barplot.pdf/.tiff` | 柱状图：纵轴 GO term，横轴 Count，颜色对应 p.adjust |
| `go_{ont}_cnetplot.pdf/.tiff` | 基因-概念网络图：展示哪些基因映射到哪些 GO term（仅当显著条目 3-10 个时生成） |
| `go_{ont}_emapplot.pdf/.tiff` | 富集网络图：展示 GO term 之间的语义相似性网络（仅当显著条目 5-50 个时生成） |

## Workflow

```
Step 1: 加载 R 包（clusterProfiler, enrichplot, ggplot2, dplyr） + OrgDb
Step 2: 读取基因文件，按 gene_col 提取基因列表
Step 3: enrichGO() 执行富集分析
Step 4: 导出结果表（完整 + 显著筛选）
Step 5: dotplot() — 气泡图（top 30 terms）
Step 6: barplot() — 柱状图（top 30 terms）
Step 7: cnetplot() — 基因-概念网络（条件触发：3 ≤ 显著条目 ≤ 10）
Step 8: emapplot() — 富集网络（条件触发：5 ≤ 显著条目 ≤ 50）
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

1. **基因 ID 类型不匹配** → `keyType` 必须与 `gene_col` 列中标识符类型一致。若基因是 SYMBOL 但 `keyType = "ENTREZID"`，`enrichGO()` 返回零结果。先用 `bitr()` 转换 ID 类型。
2. **零富集结果** → 检查 `pvalueCutoff` 和 `qvalueCutoff` 是否过严。探索性分析可放宽至 `pvalue_cutoff = 0.1, qvalue_cutoff = 0.3`。
3. **背景基因集过小** → `enrichGO()` 以 OrgDb 中所有带 GO 注释的基因为背景。若自定义构建的 OrgDb 覆盖不足，富集结果会很稀疏。确保 gene2go 文件涵盖足够多的基因。
4. **Dotplot 纵轴截断** → 当 `showCategory > 30` 时，GO term 标签重叠。限制为 top 20-30 个，或增大 `fig_h`。
5. **Cnetplot 单条目失败** → `cnetplot()` 至少需要 2 个 term 才能绘制边。已通过 `n_sig >= 3` 守卫条件规避。
6. **Emapplot 性能** → `pairwise_termsim()` 计算 term 间语义相似度，当显著条目 > 100 时很慢。已限制 `showCategory = 30`。
7. **中文字符渲染** → 若 GO term 描述含中文，PDF 输出可能显示为空格。使用 `showtext` 包加载中文字体，或切换到 Arial Unicode MS。

## Verification Checklist

- [ ] 基因列表从 CSV/TSV 正确加载，`gene_col` 列识别正确
- [ ] `enrichGO()` 返回非空结果（`nrow(ego) > 0`）
- [ ] GO term 按 GeneRatio 降序排列（最有意义的条目在上方）
- [ ] `go_{ont}_enrichment_results.csv` 包含列：ID, Description, GeneRatio, BgRatio, pvalue, p.adjust, qvalue, geneID, Count
- [ ] `go_{ont}_enrichment_significant.csv` 仅含 `p.adjust < qvalue_cutoff` 的行
- [ ] Dotplot：纵轴 GO term，横轴 GeneRatio，点颜色 = p.adjust，大小 = Count
- [ ] Barplot：纵轴 GO term，横轴 Count，柱颜色 = p.adjust
- [ ] Cnetplot：节点含基因和 GO term 两类，边表示归属关系（条件满足时）
- [ ] Emapplot：展示 term 间语义相似性网络（条件满足时）
- [ ] 所有图表导出为 PDF + TIFF 双格式，TIFF 分辨率 300 DPI
- [ ] 图表高度随 term 数量自适应（~0.25 cm/term）
- [ ] `ont = "ALL"` 时 BP/CC/MF 各生成一套独立文件
