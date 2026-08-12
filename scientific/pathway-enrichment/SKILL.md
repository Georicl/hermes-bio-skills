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
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [enrichment, gsea, ora, go, kegg, reactome, aquatic-biology, non-model-organism]
    related_skills: [pydeseq2, bulk-rnaseq, biopython, polars, seaborn, matplotlib, functional-annotation]
---

# Pathway Enrichment Analysis

## Overview

Perform functional enrichment analysis on differential expression results from
aquatic organism transcriptomics to reveal biological pathways, functional
modules, and regulatory mechanisms significantly over-represented in the DE gene
set. This skill covers three mainstream enrichment methods (ORA, GSEA, ssGSEA),
integrates the gseapy and g:Profiler engines, and provides specialized gene ID
mapping strategies for non-model aquatic organisms.

Core capabilities:
- **ORA** (Over-Representation Analysis): threshold-filtered gene lists, Fisher's exact test
- **GSEA** (Gene Set Enrichment Analysis): ranked gene lists, no threshold needed
- **ssGSEA** (Single-Sample GSEA): sample-level pathway activity scores
- **Non-model organism adaptation**: proxy mapping, custom GMT, eggNOG annotation

## When to Use

- DE results from pydeseq2 or other tools exist and biological interpretation is needed
- Functional enrichment for aquatic organisms (fish, crustaceans, mollusks, algae)
- Threshold-free GSEA on ranked gene lists (e.g. sorted by log2FC)
- Gene ID mapping to model-organism orthologs for non-model organisms
- Building custom gene set libraries (custom GMT)

**Not suitable for:**
- Differential expression analysis itself (use the `pydeseq2` skill)
- Protein-protein interaction network analysis (STRING + Cytoscape)
- WGCNA co-expression module analysis
- Functional annotation of genomic variants (VEP / SnpEff)

## Workflow

### Analysis decision tree

```
DE results available?
├── Non-model species / no network / annotation files available → LOCAL enrichment (default, recommended)
│   ├── gene2go/gene2pathway available → build local GMT → local ORA/GSEA
│   └── R ecosystem → build OrgDb → enrichGO/enrichKEGG
├── Threshold gene list (padj < 0.05, |log2FC| > 1)
│   └── ORA → gseapy.enrichr() or g:Profiler (online)
├── Ranked gene list (all genes + log2FC)
│   └── GSEA → gseapy.prerank()
└── Expression matrix + comparing pathway activity between samples
    └── ssGSEA → gseapy.ssgsea()
```

### Gene ID Mapping Strategy

Most aquatic species lack direct database support. Mapping strategies by
species type:

| Species type | Proxy species | Mapping tool | Example |
|--------------|---------------|--------------|---------|
| Teleost fish | Zebrafish (Danio rerio) | eggNOG-mapper / BLAST | Grass carp → zebrafish |
| Crustaceans | Water flea (Daphnia pulex) | eggNOG-mapper / InterProScan | Chinese mitten crab → Daphnia |
| Mollusks | Pacific oyster (C. gigas) | eggNOG-mapper | Manila clam → oyster |
| Algae | Chlamydomonas | eggNOG-mapper / Phytozome | Chlorella → Chlamydomonas |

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

### Local enrichment path (default, recommended): self-built gene set libraries + local ORA/GSEA

**Principle**: once a path is chosen, use only that path — never mix online
libraries with local libraries.

For non-model species, **local enrichment is the default recommendation**: build
gene set libraries (GMT/OrgDb) yourself, without relying on online databases
(Enrichr / g:Profiler) or preset organism codes. Suitable for: no network
access, species without database support, gene2go / gene2pathway annotation
files available.

#### 1. Build a local GO gene set library (GMT) from gene2go

gene2go annotation file (tab-separated, 3 columns: GID, GO, EVIDENCE):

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

#### 2. Build a local pathway gene set library (GMT) from gene2pathway

gene2pathway (GID, PATHWAY, 2 columns), PATHWAY is the KEGG pathway ID (e.g. `path:00010`):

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

#### 3. Local ORA / GSEA (gseapy reads GMT directly)

gseapy's `gene_sets` parameter accepts local GMT file paths:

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

> **Background gene set**: local ORA also requires background = expressed genes,
> extracted from the counts matrix, not the whole genome (see the Background
> Universe section).

#### 4. R ecosystem implementation: call the software-layer skill `scientific/r-enrich`

If R/clusterProfiler-based local enrichment is needed (OrgDb construction,
enrichGO/enrichKEGG, cnetplot/emapplot network plots, pathview pathway
coloring), **call the software-layer skill**
[`scientific/r-enrich`](../r-enrich/SKILL.md) instead of re-implementing R code
here:

```
skill_view(name="scientific/r-enrich/r-enrich-orgdb")   # 从 gene2go 构建 OrgDb
skill_view(name="scientific/r-enrich/r-enrich-go")      # enrichGO 本地 GO 富集
skill_view(name="scientific/r-enrich/r-enrich-kegg")    # enrichKEGG / enricher 本地 KEGG 富集
```

> **Local GMT vs OrgDb choice**:
> - gene2go/gene2pathway annotation files available → **Python local GMT** (steps 1-3 in this section, lightweight, no R dependency);
> - cnetplot/emapplot network plots or pathview pathway coloring needed → **R OrgDb** (call `scientific/r-enrich`);
> - use only one path per analysis, never mix.

#### 5. Local KEGG enrichment (no KEGG species code)

The KEGG online API depends on species codes (e.g. hsa, dre). For non-model
species without a code, run the enricher-equivalent analysis with a local gene
set library (enrichr + local GMT, see step 3 above), no KEGG REST API needed.

### ORA: Over-Representation Analysis

Hypergeometric test on the threshold-filtered significant DE gene list.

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

Threshold-free, using the ranked list of all genes (sorted by log2FC).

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

Compute per-sample pathway activity scores, suitable for comparing pathway
activity between treatment groups.

> **Input requirement**: ssGSEA ranks genes within each sample; the expression
> matrix must be **log-transformed** (`log2(x+1)`). Untransformed FPKM/CPM spans
> several orders of magnitude and highly expressed genes dominate the ranking,
> distorting pathway activity scores. Skip log only when the input is already on
> a log scale (VST/rlog/log2-TPM).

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

### Custom GMT Gene Sets

Build a custom GMT when standard libraries do not fit (e.g. stress response
pathways of a specific aquatic species):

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

### Background Universe

The enrichment background gene set should contain only genes **expressed in the
experiment**, not the whole genome:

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

### Conda environment (recommended)

```bash
mamba create -n pathway-enrichment -y \
  -c bioconda -c conda-forge \
  gseapy gprofiler-official polars \
  biopython eggnog-mapper \
  seaborn matplotlib
mamba activate pathway-enrichment
```

> Install all dependencies via bioconda + conda-forge to avoid conda/pip mixing
> dependency conflicts.

### Alternative: pip-only environment

```bash
pip install gseapy gprofiler-official polars biopython seaborn matplotlib
# eggNOG-mapper 需另行安装：https://eggnogdb.embl.de/#/restful
```

## Gene Set Libraries

| Library | Content | Source | gseapy name |
|---------|---------|--------|-------------|
| GO:BP | Biological process | Gene Ontology | `GO_Biological_Process_2023` |
| GO:MF | Molecular function | Gene Ontology | `GO_Molecular_Function_2023` |
| GO:CC | Cellular component | Gene Ontology | `GO_Cellular_Component_2023` |
| KEGG | Metabolic/signaling pathways | KEGG | `KEGG_2021_Human` |
| Reactome | Biochemical reaction pathways | Reactome | `Reactome_2022` |
| WikiPathways | Community-annotated pathways | WikiPathways | `WikiPathway_2023_Human` |
| MSigDB H | Hallmark pathways | MSigDB | `MSigDB_Hallmark_2020` |
| MSigDB C2 | Classic pathway sets | MSigDB | `MSigDB_C2` |

## Common Pitfalls

1. **Using the whole genome as the ORA background** → the background should only
   be expressed genes. A whole-genome background inflates false positives.
   Always extract the expressed gene set from the counts matrix.
2. **High gene ID mapping loss** → BLAST mapping of non-model organisms to proxy
   species typically maps 40-70%. If the loss is too high, check the BLAST
   e-value threshold (1e-5 recommended) or switch to eggNOG-mapper.
3. **Duplicate genes in the GSEA ranked list** → prerank disallows duplicate
   gene IDs; deduplicate before writing the .rnk file. Use polars
   `.unique(subset=["gene_symbol"], keep="first")`.
4. **Inappropriate gene set sizes** → too-small sets (<5 genes) lack statistical
   power; too-large (>500) lack specificity. `min_size=15, max_size=500` are
   reasonable defaults for GSEA.
5. **ORA and GSEA results disagree** → this is normal. ORA is sensitive to
   threshold choice; GSEA is more robust. Use both as complements, never rely on
   a single method.
6. **Wrong g:Profiler species parameter** → g:Profiler uses short names (e.g.
   `drerio`, `dmel`, `celegans`), not NCBI taxonomy IDs. Check
   `GProfiler().get_version_info()` for supported species.
7. **ssGSEA out of memory** → large expression matrices + large gene set
   libraries can OOM. Test with a small gene set first, or run in batches.
8. **Malformed custom GMT** → GMT must be tab-separated with each line
   `pathway_name\tdescription\tgene1\tgene2...`. No extra blank lines or BOM
   characters.

## Verification Checklist

### Data preparation

- [ ] DE result table contains gene_id, log2FC, padj columns
- [ ] Gene IDs mapped to proxy species (required for non-model organisms)
- [ ] Background gene set built from expressed genes (not the whole genome)
- [ ] GSEA ranked list has no duplicate gene IDs
- [ ] Proxy species chosen correctly (teleost fish → zebrafish, crustaceans → Daphnia)

### ORA analysis

- [ ] Significant pathway count reasonable (typically 10-200 depending on DE gene count)
- [ ] Pathways with Adjusted P-value < 0.05 are biologically interpretable
- [ ] Intersection_size / Query_size ratios checked for abnormally large or small values

### GSEA analysis

- [ ] NES direction consistent with biological expectation
- [ ] FDR q-val < 0.25 (common GSEA threshold)
- [ ] Leading edge genes include known key genes

### ssGSEA analysis

- [ ] Pathway activity matrix dimensions correct (samples × pathways)
- [ ] Known differential pathways between treatment and control do show score differences
- [ ] Heatmap clustering consistent with the experimental design

### Mapping and annotation specifics

- [ ] Mapping rate recorded (e.g. "65% of query genes mapped to zebrafish")
- [ ] Correct BUSCO/eggNOG lineage used
- [ ] Custom GMT file format correct, gene names consistent
- [ ] Local enrichment path: gene2go/gene2pathway converted to GMT, (GID, GO) deduplicated
- [ ] Local enrichment path: background gene set = expressed genes (not the whole genome)
