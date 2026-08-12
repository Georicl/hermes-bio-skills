---
name: pathway-enrichment
description: >
  Use when performing gene set enrichment analysis (ORA, GSEA, ssGSEA) on
  aquatic organism transcriptomics data. Covers GO/KEGG/Reactome/WikiPathways
  via gseapy and g:Profiler, with LOCAL enrichment as the DEFAULT path for
  non-model organisms (build gene set libraries from gene2go/gene2pathway,
  custom GMT, OrgDb construction, proxy mapping via zebrafish/Daphnia/oyster,
  background universe from expressed genes). Produces ranked enrichment
  tables and publication-ready dot/bar/network plots.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [enrichment, gsea, ora, go, kegg, reactome, aquatic-biology, non-model-organism]
    related_skills: [pydeseq2, bulk-rnaseq, biopython, polars, seaborn, matplotlib, functional-annotation]
---

# Pathway Enrichment Analysis

## Overview

对水生生物转录组差异表达结果进行功能富集分析，揭示 DE 基因集合中显著过
度表达的生物学通路、功能模块和调控机制。本技能覆盖三种主流富集方法
（ORA、GSEA、ssGSEA），整合 gseapy 与 g:Profiler 双引擎，并为非模式
水生生物提供专门的 gene ID 映射策略。

核心能力：
- **ORA**（Over-Representation Analysis）：阈值筛选基因列表，Fisher 精确检验
- **GSEA**（Gene Set Enrichment Analysis）：排序基因列表，无需阈值
- **ssGSEA**（Single-Sample GSEA）：样本级通路活性评分
- **非模式生物适配**：proxy mapping、自定义 GMT、eggNOG 注释

## When to Use

- 已有 pydeseq2 或其他工具的差异表达结果，需要解读生物学功能
- 水生生物（鱼类、甲壳类、软体动物、藻类）的功能富集
- 需要对 ranked gene list（如 log2FC 排序）做无阈值 GSEA
- 非模式生物需要 gene ID 映射到模式生物同源基因
- 需要构建自定义基因集库（custom GMT）

**不适用于：**
- 差异表达分析本身（使用 `pydeseq2` 技能）
- 蛋白-蛋白互作网络分析（STRING + Cytoscape）
- WGCNA 共表达模块分析
- 纯基因组变异的功能注释（VEP / SnpEff）

## Workflow

### 分析决策树

```
有 DE 结果？
├── 非模式物种 / 无网络 / 已有注释文件 → 本地富集（默认推荐）
│   ├── 有 gene2go/gene2pathway 注释 → 构建本地 GMT → 本地 ORA/GSEA
│   └── R 生态 → 构建 OrgDb → enrichGO/enrichKEGG
├── 有阈值基因列表（padj < 0.05, |log2FC| > 1）
│   └── ORA → gseapy.enrichr() 或 g:Profiler（在线）
├── 有排序基因列表（全部基因 + log2FC）
│   └── GSEA → gseapy.prerank()
└── 有表达矩阵 + 想比较样本间通路活性
    └── ssGSEA → gseapy.ssgsea()
```

### Gene ID Mapping Strategy

水生生物研究中，多数物种缺乏直接数据库支持。以下是按物种类型分类的映射策略：

| 物种类型 | 代理物种 | 映射工具 | 示例 |
|---------|---------|---------|------|
| 硬骨鱼类 | 斑马鱼 (Danio rerio) | eggNOG-mapper / BLAST | 草鱼 → zebrafish |
| 甲壳类 | 水蚤 (Daphnia pulex) | eggNOG-mapper / InterProScan | 中华绒螯蟹 → Daphnia |
| 软体动物 | 太平洋牡蛎 (C. gigas) | eggNOG-mapper | 菲律宾蛤仔 → oyster |
| 藻类 | 衣藻 (Chlamydomonas) | eggNOG-mapper / Phytozome | 小球藻 → Chlamydomonas |

```python
# scripts/gene_id_mapper.py
"""
非模式水生生物 gene ID 映射工具。
使用 eggNOG-mapper 结果将自定义 gene ID 映射为模式生物 Entrez/Ensembl ID。
"""
import polars as pl
from pathlib import Path


def load_eggnog_mapping(eggnog_tsv: str) -> pl.DataFrame:
    """读取 eggNOG-mapper 输出，提取 query → ortholog 映射"""
    # eggNOG 输出包含 #query 和 eggNOG_OGs 列
    df = pl.read_csv(eggnog_tsv, separator="\t", comment_prefix="#")
    # 提取关键映射信息
    mapping = df.select(
        pl.col("query").alias("query_id"),
        pl.col("eggNOG_OGs").alias("orthogroup"),
        pl.col("Preferred_name").alias("gene_symbol"),
        pl.col("GOs").alias("go_terms"),
    )
    return mapping.filter(pl.col("gene_symbol").is_not_null())


def load_blast_best_hit(blast_tsv: str) -> pl.DataFrame:
    """从 BLAST 结果提取最佳命中（e-value 最低）"""
    cols = ["query", "subject", "pident", "length", "mismatch",
            "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"]
    df = pl.read_csv(blast_tsv, separator="\t", has_header=False, new_columns=cols)
    # 按 query 分组，取 e-value 最低的记录
    best_hits = (
        df.sort("evalue")
        .group_by("query", maintain_order=True)
        .first()
        .select(
            pl.col("query").alias("query_id"),
            pl.col("subject").alias("proxy_id"),
            pl.col("evalue"),
        )
    )
    return best_hits


def build_mapping_table(
    query_to_proxy: pl.DataFrame,
    proxy_annotation: pl.DataFrame,
    proxy_id_col: str = "gene_id",
) -> pl.DataFrame:
    """将 query ID 通过代理物种注释关联到功能数据库 ID"""
    return query_to_proxy.join(
        proxy_annotation,
        left_on="proxy_id",
        right_on=proxy_id_col,
        how="inner",
    )


def create_proxy_gene_list(
    de_results: pl.DataFrame,
    mapping_table: pl.DataFrame,
    query_col: str = "gene_id",
    proxy_col: str = "proxy_id",
    rank_col: str = "log2FoldChange",
) -> pl.DataFrame:
    """将 DE 结果的 query gene ID 转换为代理物种 ID，用于富集分析"""
    mapped = de_results.join(
        mapping_table.select(pl.col(query_col), pl.col(proxy_col)),
        on=query_col,
        how="inner",
    )
    # 去重：若多个 query 映射到同一 proxy，取 |log2FC| 最大的
    deduped = (
        mapped.sort(pl.col(rank_col).abs(), descending=True)
        .group_by(proxy_col, maintain_order=True)
        .first()
    )
    print(f"映射后: {len(deduped)} / {len(de_results)} genes 成功映射到代理物种")
    return deduped
```

### 本地富集路径（默认推荐）：自建基因集库 + 本地 ORA/GSEA

**原则**：一旦选定一条路径，就只使用该路径，不混用在线库与本地库。

对非模式物种，**默认推荐本地富集**：用户自行构建基因集库（GMT/OrgDb），
不依赖在线数据库（Enrichr / g:Profiler）和预置 organism code。
适合：无网络环境、物种无数据库支持、已有 gene2go / gene2pathway 注释文件。

#### 1. 从 gene2go 构建本地 GO 基因集库（GMT）

gene2go 注释文件（Tab 分隔，3 列：GID、GO、EVIDENCE）：

```
GID	GO	EVIDENCE
gene_001	GO:0008150	IEA
gene_001	GO:0003674	ISS
gene_002	GO:0005575	IEA
```

```python
import polars as pl

# 读取 gene2go（GID, GO, EVIDENCE），去重
# 重复的 (GID, GO) 行会导致基因集重复，务必 unique()
go_data = pl.read_csv("gene2go.txt", separator="\t", has_header=False,
                      new_columns=["GID", "GO", "EVIDENCE"])
go_data = go_data.unique()

# 按 GO term 聚合为基因集（GO:ID → [GID, ...]）
go_sets = go_data.group_by("GO").agg(pl.col("GID").alias("genes"))

# 写入 GMT 文件（GO:ID \t description \t gene1 gene2 ...）
with open("go_local.gmt", "w") as f:
    for row in go_sets.iter_rows():
        go_id, genes = row
        f.write(f"{go_id}\tGO local set\t" + "\t".join(genes) + "\n")
```

#### 2. 从 gene2pathway 构建本地通路基因集库（GMT）

gene2pathway（GID、PATHWAY，2 列），PATHWAY 为 KEGG 通路 ID（如 `path:00010`）：

```python
kegg_data = pl.read_csv("gene2pathway.txt", separator="\t", has_header=False,
                        new_columns=["GID", "PATHWAY"])
# 去掉 "path:" 前缀，规范化通路 ID
kegg_data = kegg_data.with_columns(
    pl.col("PATHWAY").str.replace("^path:", "").alias("PATHWAY")
)
kegg_sets = kegg_data.group_by("PATHWAY").agg(pl.col("GID").alias("genes"))

with open("kegg_local.gmt", "w") as f:
    for row in kegg_sets.iter_rows():
        pw_id, genes = row
        f.write(f"{pw_id}\tKEGG local set\t" + "\t".join(genes) + "\n")
```

#### 3. 本地 ORA / GSEA（gseapy 直接读取 GMT）

gseapy 的 `gene_sets` 参数支持本地 GMT 文件路径：

```python
import gseapy as gp

# ORA（本地 GO 库）——使用阈值筛选的显著基因列表
enr = gp.enrichr(
    gene_list=sig_genes,
    gene_sets="go_local.gmt",        # 本地 GMT 文件，替代 Enrichr 在线库
    outdir="enrichment/ora_local/",
    cutoff=0.05,
)

# GSEA（本地 KEGG 库）——使用全部基因排序列表
gsea = gp.prerank(
    rnk="enrichment/gene_rank.rnk",
    gene_sets="kegg_local.gmt",
    outdir="enrichment/gsea_local/",
    min_size=15, max_size=500,
    permutation_num=1000, seed=42,
)
```

> **背景基因集**：本地 ORA 同样要求背景 = 表达基因（expressed genes），
> 从 counts 矩阵提取，而非全基因组（见 Background Universe 一节）。

#### 4. R 生态实现：调用软件层技能 `scientific/r-enrich`

如果需要 R/clusterProfiler 生态的本地富集（OrgDb 构建、enrichGO/enrichKEGG、
cnetplot/emapplot 网络图、pathview 通路图着色），**调用软件层技能**
[`scientific/r-enrich`](../r-enrich/SKILL.md) 实现，本技能不重复实现 R 侧代码：

```
skill_view(name="scientific/r-enrich/r-enrich-orgdb")   # 从 gene2go 构建 OrgDb
skill_view(name="scientific/r-enrich/r-enrich-go")      # enrichGO 本地 GO 富集
skill_view(name="scientific/r-enrich/r-enrich-kegg")    # enrichKEGG / enricher 本地 KEGG 富集
```

> **本地 GMT vs OrgDb 选择**：
> - 已有 gene2go/gene2pathway 注释文件 → **Python 本地 GMT**（本节第 1-3 步，轻量，无 R 依赖）；
> - 需要 clusterProfiler 的 cnetplot/emapplot 网络图、pathview 通路图着色 → **R OrgDb**（调用 `scientific/r-enrich`）；
> - 同一分析只选择一条路径，不混用。

#### 5. 本地 KEGG 富集（无 KEGG 物种代码时）

KEGG 在线 API 依赖物种代码（如 hsa、dre），非模式物种无代码时，
使用本地基因集库执行 enricher 等价分析（enrichr + 本地 GMT，见上文第 3 节），
无需 KEGG REST API。

### ORA: Over-Representation Analysis

对阈值筛选后的显著 DE 基因列表进行超几何检验。

```python
# ORA 分析——使用 gseapy
import gseapy as gp

# 准备显著基因列表（从 pydeseq2 结果筛选）
import polars as pl

de_df = pl.read_csv("dea_results.csv")
sig_genes = (
    de_df
    .filter((pl.col("padj") < 0.05) & (pl.col("log2FoldChange").abs() > 1))
    .get_column("gene_symbol")  # 需要映射后的基因名
    .to_list()
)

# ORA 使用 Enrichr 库
enr = gp.enrichr(
    gene_list=sig_genes,
    gene_sets=["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"],
    organism="Danio_rerio",  # 代理物种（斑马鱼）
    outdir="enrichment/ora_results/",
    cutoff=0.05,
)

# 转换为 Polars DataFrame 便于后续处理
ora_df = pl.DataFrame(enr.results)
ora_df.write_csv("enrichment/ora_enrichment.csv")
print(f"ORA: {len(ora_df)} 通路被测试, {ora_df.filter(pl.col('Adjusted P-value') < 0.05).shape[0]} 显著")
```

```python
# ORA 分析——使用 g:Profiler（支持更多物种）
from gprofiler import GProfiler

gp_client = GProfiler(return_dataframe=True)

result = gp_client.profile(
    organism="drerio",  # 斑马鱼
    query=sig_genes,
    sources=["GO:BP", "GO:MF", "GO:CC", "KEGG", "REAC", "WP"],
    user_threshold=0.05,
    significance_threshold_method="fdr",
    no_evidences=False,
)

# g:Profiler 结果直接包含交集基因，便于下游可视化
result_df = pl.DataFrame(result)
result_df.write_csv("enrichment/gprofiler_ora.csv")
```

### GSEA: Gene Set Enrichment Analysis

无需阈值，使用全部基因的排序列表（按 log2FC 排序）。

```python
# GSEA prerank 分析
import gseapy as gp
import polars as pl

# 准备排序文件：gene_id → log2FC（去重后保留 |log2FC| 最大的）
de_df = pl.read_csv("dea_results.csv")
ranked = (
    de_df
    .filter(pl.col("log2FoldChange").is_not_null())
    .sort("log2FoldChange", descending=True)
    .select(pl.col("gene_symbol"), pl.col("log2FoldChange"))
    # 去重：GSEA 不允许重复 gene ID
    .unique(subset=["gene_symbol"], keep="first")
)

# 写入 .rnk 文件（GSEA 标准格式）
rnk_path = "enrichment/gene_rank.rnk"
ranked.write_csv(rnk_path, separator="\t", include_header=False)

# 运行 GSEA
gsea_results = gp.prerank(
    rnk=rnk_path,
    gene_sets=["GO_Biological_Process_2023", "KEGG_2021_Human", "Reactome_2022"],
    outdir="enrichment/gsea_results/",
    min_size=15,     # 基因集最小大小
    max_size=500,    # 基因集最大大小
    permutation_num=1000,  # 置换次数（正式分析用 1000+）
    seed=42,
    threads=8,
)

# 提取结果
gsea_df = pl.DataFrame(gsea_results.res2d)
gsea_df.write_csv("enrichment/gsea_enrichment.csv")

# 显著通路
sig_pathways = gsea_df.filter(pl.col("FDR q-val") < 0.25)
print(f"GSEA: {len(gsea_df)} 通路, {len(sig_pathways)} 显著 (FDR < 0.25)")
```

### ssGSEA: Single-Sample GSEA

计算每个样本在每个通路上的活性评分，适合比较不同处理组间的通路活性。

> **输入要求**：ssGSEA 对样本内基因进行排序评分，表达矩阵必须经过 **log 转换**
> （`log2(x+1)`）。未转换的 FPKM/CPM 值域跨几个数量级，高表达基因会主导排序，
> 导致通路活性评分失真。仅当输入已为 log 尺度（VST/rlog/log2-TPM）时可跳过。

```python
# ssGSEA：样本级通路活性评分
import gseapy as gp
import polars as pl
import numpy as np

# 读取 TMM 归一化 FPKM 表达矩阵（来自 bulk-rnaseq Step 4.5，或任意等效矩阵）
expr_df = pl.read_csv("expression_tmm_fpkm_matrix.csv")

# ★ log2(x+1) 转换 ★（ssGSEA 必需，避免高表达基因主导排序）
gene_col = "gene_id"
sample_cols = [c for c in expr_df.columns if c != gene_col]
expr_log = expr_df.with_columns(
    [(pl.col(c) + 1).log(base=2).alias(c) for c in sample_cols]
)

# 转为 pandas DataFrame（gseapy 要求）
# gene_id 作为 index，列名为 sample_id
expr_pd = expr_log.to_pandas().set_index(gene_col)

# 运行 ssGSEA
ssgsea_res = gp.ssgsea(
    data=expr_pd,
    gene_sets=["GO_Biological_Process_2023", "KEGG_2021_Human"],
    outdir="enrichment/ssgsea_results/",
    threads=8,
    min_size=15,
    max_size=500,
    no_plot=False,  # 生成热图
)

# 提取通路活性矩阵（samples × pathways）
scores_df = pl.DataFrame(ssgsea_res.res2d)
scores_df.write_csv("enrichment/ssgsea_scores.csv")
```

### Custom GMT Gene Sets (自定义基因集库)

当标准基因集库不满足需求时（如特定水生生物的应激响应通路），构建自定义 GMT：

```python
# 构建自定义 GMT 文件（用于 GSEA / ORA）
from pathlib import Path

def write_custom_gmt(
    gene_sets: dict[str, list[str]],
    output_path: str,
    description: str = "custom_aquatic_pathways",
) -> None:
    """
    写入 GMT 格式文件。
    gene_sets: {通路名: [基因ID列表]}
    """
    with open(output_path, "w") as f:
        for pathway_name, genes in gene_sets.items():
            # GMT 格式：通路名\t描述\t基因1\t基因2\t...
            line = f"{pathway_name}\t{description}\t" + "\t".join(genes)
            f.write(line + "\n")
    print(f"Custom GMT: {len(gene_sets)} 通路写入 {output_path}")

# 自定义应激通路示例
aquatic_stress_pathways = {
    "hypoxia_response": [
        "hif1a", "hif2a", "epo", "vegfa", "bnip3", "ldha", "pdk1",
        "adam8", "vegfab", "angptl4",
    ],
    "osmoregulation": [
        "aqp1", "aqp3", "nkcc1", "nkcc2", "ncc", "cftr", "atp1a1",
        "slc12a1", "slc12a3", "slc9a3",
    ],
    "immune_response_fish": [
        "tlr1", "tlr3", "tlr5", "tlr7", "tlr9", "myd88", "nfkb1",
        "tnfa", "il1b", "il6", "il10", "ifng",
    ],
    "thermal_stress": [
        "hspa1a", "hspa5", "hspb1", "hsp90aa1", "hsp90ab1",
        "dnaja1", "dnajb1", "bag3", "ddi2", "hspa13",
    ],
}

write_custom_gmt(
    aquatic_stress_pathways,
    "custom_aquatic_pathways.gmt",
    description="Aquatic organism stress response pathways",
)

# 在 GSEA 中使用自定义 GMT
gsea_custom = gp.prerank(
    rnk="enrichment/gene_rank.rnk",
    gene_sets="custom_aquatic_pathways.gmt",
    outdir="enrichment/gsea_custom/",
    min_size=5,
    permutation_num=1000,
    seed=42,
)
```

### Background Universe (背景基因集)

富集分析的背景基因集应仅包含在实验中**表达过的基因**，而非全基因组：

```python
# 构建表达基因背景集（用于 ORA 和 g:Profiler）
import polars as pl

counts = pl.read_csv("counts_matrix.csv")

# 至少在一个样本中表达的基因
count_cols = [c for c in counts.columns if c != "gene_id"]
expressed_genes = (
    counts
    .filter(
        # 至少一个样本 count > 0
        pl.any_horizontal([pl.col(c) > 0 for c in count_cols])
    )
    .get_column("gene_id")
    .to_list()
)

# 映射表达基因到代理物种 ID（使用前文 gene_id_mapper 逻辑）
# 此处需要先将 expressed_genes 通过 mapping_table 映射
# expressed_proxy_ids = mapping_table.filter(
#     pl.col("query_id").is_in(expressed_genes)
# ).get_column("proxy_id").unique().to_list()

# 在 g:Profiler 中使用背景集（若已映射）
# result_with_bg = gp_client.profile(
#     organism="drerio",
#     query=sig_genes,
#     background=expressed_proxy_ids,  # 映射后的背景基因 ID
#     sources=["GO:BP", "KEGG", "REAC"],
#     user_threshold=0.05,
# )
```

## Installation

### Conda 环境（推荐）

```bash
mamba create -n pathway-enrichment -y \
  -c bioconda -c conda-forge \
  gseapy gprofiler-official polars \
  biopython eggnog-mapper \
  seaborn matplotlib
mamba activate pathway-enrichment
```

> 所有依赖统一通过 bioconda + conda-forge 安装，避免 conda/pip 混用导致依赖冲突。

### 备选：仅 pip 环境

```bash
pip install gseapy gprofiler-official polars biopython seaborn matplotlib
# eggNOG-mapper 需另行安装：https://eggnogdb.embl.de/#/restful
```

## Gene Set Libraries

| 库 | 内容 | 来源 | gseapy 名称 |
|----|------|------|------------|
| GO:BP | 生物过程 | Gene Ontology | `GO_Biological_Process_2023` |
| GO:MF | 分子功能 | Gene Ontology | `GO_Molecular_Function_2023` |
| GO:CC | 细胞组分 | Gene Ontology | `GO_Cellular_Component_2023` |
| KEGG | 代谢/信号通路 | KEGG | `KEGG_2021_Human` |
| Reactome | 生化反应通路 | Reactome | `Reactome_2022` |
| WikiPathways | 社区注释通路 | WikiPathways | `WikiPathway_2023_Human` |
| MSigDB H | 标志性通路 | MSigDB | `MSigDB_Hallmark_2020` |
| MSigDB C2 | 经典通路集 | MSigDB | `MSigDB_C2` |

## Common Pitfalls

1. **使用全基因组作为 ORA 背景** → 背景基因集应仅为表达基因（expressed genes）。全基因组背景导致假阳性偏高。始终从 counts matrix 提取表达基因集。
2. **Gene ID 映射丢失率高** → 非模式生物通过 BLAST 映射到代理物种时，典型映射率 40-70%。丢失率过高时检查 BLAST e-value 阈值（建议 1e-5）或换用 eggNOG-mapper。
3. **GSEA 排序列表含重复基因** → prerank 不允许重复 gene ID，必须在 `.rnk` 文件前去重。`polars .unique(subset=["gene_symbol"], keep="first")` 可解决。
4. **基因集大小不当** → 过小的基因集（<5 基因）统计效力不足；过大（>500）则缺乏特异性。GSEA 的 `min_size=15, max_size=500` 是合理默认值。
5. **ORA 与 GSEA 结果不一致** → 这是正常的。ORA 受阈值选择影响大，GSEA 更稳健。两者互补使用，不要只依赖一种方法。
6. **g:Profiler 物种参数错误** → g:Profiler 使用短名（如 `drerio`, `dmel`, `celegans`），不是 NCBI taxonomy ID。查看支持物种：`GProfiler().get_version_info()`。
7. **ssGSEA 内存溢出** → 大规模表达矩阵 + 大基因集库时 ssGSEA 可能 OOM。建议先用小基因集测试，或分批运行。
8. **自定义 GMT 格式错误** → GMT 要求 tab 分隔，每行为 `通路名\t描述\t基因1\t基因2...`。不要有额外空行或 BOM 字符。

## Verification Checklist

### 数据准备

- [ ] DE 结果表包含 gene_id、log2FC、padj 列
- [ ] Gene ID 已映射到代理物种（非模式生物必须）
- [ ] 背景基因集从表达基因构建（非全基因组）
- [ ] GSEA 排序列表无重复 gene ID
- [ ] 代理物种选择正确（硬骨鱼→zebrafish，甲壳类→Daphnia）

### ORA 分析

- [ ] 显著通路数合理（通常 10-200 条，取决于 DE 基因数）
- [ ] Adjusted P-value < 0.05 的通路生物学上可解释
- [ ] 检查 Intersection_size / Query_size 比例，异常大或异常小需要排查

### GSEA 分析

- [ ] NES（Normalized Enrichment Score）正负方向与生物学预期一致
- [ ] FDR q-val < 0.25 的通路（GSEA 常用阈值）
- [ ] Leading edge genes 是否包含已知关键基因

### ssGSEA 分析

- [ ] 通路活性矩阵维度正确（samples × pathways）
- [ ] 处理组与对照组间已知差异通路确实有分值差异
- [ ] 热图聚类与实验设计一致

### 映射与注释专项

- [ ] 映射率记录在案（如"65% of query genes mapped to zebrafish"）
- [ ] 使用了正确的 BUSCO/eggNOG lineage
- [ ] 自定义 GMT 文件格式正确、基因名统一
- [ ] 本地富集路径：gene2go/gene2pathway 注释已转换为 GMT，且 (GID, GO) 去重
- [ ] 本地富集路径：背景基因集 = 表达基因（非全基因组）
