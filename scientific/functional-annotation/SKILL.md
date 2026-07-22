---
name: functional-annotation
description: >
  Use when assigning functional annotations (GO terms, KEGG pathways, protein domains,
  ortholog groups) to predicted genes or transcripts from non-model organisms.
  Covers InterProScan (protein domains + GO), eggNOG-mapper (orthology-based annotation),
  Blast2GO (BLAST + GO mapping), and Trinotate (transcriptome-specific annotation).
  Produces annotation tables ready for pathway-enrichment downstream analysis.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [functional-annotation, interproscan, eggnog-mapper, blast2go, trinotate, go, kegg, pfam]
    related_skills: [pathway-enrichment, biopython, busco-assessment, sequence-alignment, polars]
---

# Functional Annotation: GO, KEGG & Protein Domain Assignment

## Overview

为非模式生物的预测基因或转录本分配功能注释，包括 GO terms、KEGG 通路、蛋白质结构域和直系同源群。本技能覆盖四种主流注释工具，并将结果整合为统一的注释表，直接作为 `pathway-enrichment` 技能的 gene ID 映射输入。

核心能力：
- **eggNOG-mapper v2**：基于直系同源群的快速注释，直接获得 GO/KEGG/COG
- **InterProScan**：扫描 13+ 蛋白质数据库（Pfam, SMART, PROSITE, PANTHER, Gene3D, TIGRFAM 等），分配 GO terms 和蛋白结构域
- **Trinotate**：转录组专用注释流水线，整合 BLAST、HMMER、SignalP、tmHMM，输出 SQLite 报告
- **Blast2GO**：BLAST 比对 + GO 映射 + 注释（GUI + CLI），适合备选方案

**非模式生物关键点：** 这些工具不依赖物种特异性数据库。eggNOG-mapper 通过直系同源群映射 GO/KEGG，InterProScan 基于蛋白结构域分配 GO——两者均为物种无关的注释策略。典型注释率为 40-70%，这是正常现象而非错误。

## When to Use

- 基因组或转录组组装后，对预测基因进行功能注释
- 非模式生物需要 GO terms、KEGG 通路、蛋白结构域注释
- 为 `pathway-enrichment` 富集分析构建 gene ID 映射表
- Trinity 转录组组装后需要系统性注释（Trinotate）
- 需要比较多种注释工具的结果以提高覆盖率
- 需要 ortholog group 信息用于比较基因组学

**不适用于：**
- 组装完整性评估（使用 `busco-assessment` 技能）
- 差异表达分析（使用 `pydeseq2` 技能）
- 富集分析本身（使用 `pathway-enrichment` 技能）
- 基因组结构注释（基因预测使用 BRAK / Augustus，超出本技能范围）
- 变异位点的功能注释（使用 VEP / SnpEff）

## Installation

### eggNOG-mapper（推荐首选）

```bash
mamba create -n functional-annotation -y \
  -c bioconda -c conda-forge \
  eggnog-mapper polars biopython
mamba activate functional-annotation

# 下载 eggNOG 数据库（首次使用必须）
download_eggnog_data.py --data_dir /path/to/eggnog_db
```

> eggNOG-mapper 数据库约 15-30 GB。建议存放在共享存储路径，多项目复用。

### InterProScan

```bash
# InterProScan 需要单独下载（约 15 GB），通常通过系统包管理
# 方法一：conda（依赖较重，建议独立环境）
mamba install -c bioconda interproscan

# 方法二：手动下载安装（推荐，避免 conda 依赖冲突）
wget https://ftp.ebi.ac.uk/pub/software/unix/ipscan/interproscan/5/interproscan-5-current-64-bit.tar.gz
tar -xzf interproscan-5-current-64-bit.tar.gz
cd interproscan-5-*
python3 setup.py -f interproscan.properties
```

> InterProScan 依赖 Java 8、Python 3 以及多个本地二进制。手动安装时确认 `interproscan.sh` 可正常执行。

### Trinotate

```bash
mamba install -c bioconda trinotate
```

### Blast2GO (OmicsBox CLI)

```bash
# Blast2GO 为 Java 应用，从 omicsbox.com 下载（学术用途 CLI 免费）
# CLI 模式需要 commandLineRunner 包
# 替代：使用 diamond + blast2go 命令行管道
mamba install -c bioconda diamond  # 加速 BLAST 步骤
```

## Workflow

### 分析决策路由

| 场景 | 工具 | 原因 |
|------|------|------|
| 快速全基因组规模注释 | eggNOG-mapper | 速度最快，覆盖 GO/KEGG/COG |
| 全面蛋白结构域分析 | InterProScan | 13+ 数据库，最全面的 domain 覆盖 |
| 转录组注释（Trinity 输出） | Trinotate | 整合 BLAST + HMMER + SignalP + tmHMM |
| 需要 KEGG 通路分配 | eggNOG-mapper | 直接输出 KEGG pathway 映射 |
| 构建 pathway-enrichment 的 proxy mapping | eggNOG-mapper + polars | 生成标准化映射表 |
| 非标准物种、eggNOG 无覆盖 | InterProScan + BLAST 近缘物种 | 不依赖 ortholog 群 |

### Step 1: eggNOG-mapper（首选，快速注释）

eggNOG-mapper v2 通过 Diamond 将 query 蛋白映射到 eggNOG ortholog groups，推导 GO/KEGG/COG 注释。

```bash
# 指定分类范围以提高精度（推荐）
emapper.py \
  -i predicted_proteins.fasta \
  --itype proteins \
  --cpu 8 \
  --output eggnog_results \
  --data_dir /path/to/eggnog_db \
  --tax_scope metazoa \
  --decorate_gff predicted_genes.gff \
  --excel
```

```python
import polars as pl

df = pl.read_csv(
    "eggnog_results.emapper.annotations",
    separator="\t", comment_prefix="#", infer_schema_length=5000,
)
eggnog_df = df.select(
    pl.col("query").alias("query_id"),
    pl.col("eggNOG_OGs").alias("eggnog_og"),
    pl.col("COG_category").alias("cog_category"),
    pl.col("Description").alias("description"),
    pl.col("Preferred_name").alias("gene_symbol"),
    pl.col("GOs").alias("go_terms"),
    pl.col("KEGG_Pathway").alias("kegg_pathways"),
    pl.col("Pfam").alias("pfam_domains"),
)
eggnog_df.write_csv("eggnog_annotation.csv")

total = len(eggnog_df)
go_n = eggnog_df.filter(pl.col("go_terms") != "-").shape[0]
kegg_n = eggnog_df.filter(pl.col("kegg_pathways") != "-").shape[0]
print(f"GO: {go_n / total:.1%}, KEGG: {kegg_n / total:.1%} ({total} genes)")
```

### Step 2: InterProScan（全面蛋白结构域分析）

InterProScan 扫描蛋白序列 against Pfam、SMART、PROSITE、PANTHER、Gene3D、TIGRFAM、SUPERFAMILY、CATH-Gene3D、PRINTS、ProDom、UniRule、HAMAP、SFLD 等 13+ 数据库。

```bash
# 基本运行（-goterms 获取 GO terms，-iprlookup 获取 InterPro 描述，-pa 获取 Pathway）
interproscan.sh \
  -i predicted_proteins.fasta \
  -o interproscan_results.tsv \
  -f tsv \
  -goterms -iprlookup -pa \
  -cpu 8

# 仅使用 Pfam + SMART（加速，内存需求低）
interproscan.sh \
  -i predicted_proteins.fasta \
  -o interproscan_pfam_smart.tsv \
  -f tsv -goterms -iprlookup \
  -appl Pfam,SMART \
  -cpu 8
```

```python
import polars as pl


def load_interproscan_results(ips_tsv: str) -> pl.DataFrame:
    """解析 InterProScan TSV 输出（15 列，无 header）"""
    cols = [
        "query_id", "md5", "length", "analysis", "signature_acc",
        "signature_desc", "start", "stop", "score", "status",
        "date", "interpro_acc", "interpro_desc", "go_terms",
        "pathways",
    ]
    return pl.read_csv(
        ips_tsv, separator="\t", has_header=False,
        new_columns=cols, infer_schema_length=10000,
    )


def summarize_per_gene(ips_df: pl.DataFrame) -> pl.DataFrame:
    """按 gene 汇总：合并 Pfam domains 和 GO terms"""
    pfam_per_gene = (
        ips_df.filter(pl.col("analysis") == "Pfam")
        .group_by("query_id")
        .agg(pl.col("signature_acc").unique().alias("pfam_domains"))
    )
    go_per_gene = (
        ips_df.filter(pl.col("go_terms").is_not_null() & (pl.col("go_terms") != "-"))
        .group_by("query_id")
        .agg(pl.col("go_terms").explode().unique().alias("go_terms"))
    )
    return pfam_per_gene.join(go_per_gene, on="query_id", how="outer_coalesce")


ips_df = load_interproscan_results("interproscan_results.tsv")
ips_summary = summarize_per_gene(ips_df)
ips_summary.write_csv("interproscan_annotation.csv")
print(ips_df.group_by("analysis").len().sort("len", descending=True))
```

### Step 3: Trinotate（转录组专用注释流水线）

Trinotate 是面向 Trinity 转录组组装的一站式注释流水线，整合多个注释工具并将结果汇入 SQLite 数据库。

```bash
# 1. 初始化 SQLite 数据库
Trinotate --create --sqlite Trinotate.sqlite

# 2. BLASTX + BLASTP（Diamond 加速）
diamond blastx -d /path/to/uniprot_sprot.dmnd -q Trinity.fasta \
  -o blastx.outfmt6 --evalue 1e-5 --max-target-seqs 1 --outfmt 6 --threads 8
diamond blastp -d /path/to/uniprot_sprot.dmnd -q Trinity.transdecoder.pep \
  -o blastp.outfmt6 --evalue 1e-5 --max-target-seqs 1 --outfmt 6 --threads 8

# 3. HMMER 蛋白结构域搜索
hmmscan --cpu 8 --domtblout pfam.domtblout /path/to/Pfam-A.hmm Trinity.transdecoder.pep

# 4. SignalP + tmHMM（可选）
signalp -fasta Trinity.transdecoder.pep -output_signalp signalp.out
tmhmm Trinity.transdecoder.pep > tmhmm.out

# 5. 载入 SQLite 并生成报告
Trinotate --sqlite Trinotate.sqlite \
  --gene_trans_map Trinity.gene_trans_map \
  --transcript_fasta Trinity.fasta \
  --transdecoder_pep Trinity.transdecoder.pep \
  --blastx blastx.outfmt6 --blastp blastp.outfmt6 \
  --hmmer pfam.domtblout --signalp signalp.out --tmhmm tmhmm.out
Trinotate Trinotate.sqlite report > trinotate_annotation_report.xls
```

```python
import polars as pl

trinotate_df = pl.read_csv(
    "trinotate_annotation_report.xls", separator="\t", infer_schema_length=10000,
)
annotation = trinotate_df.select(
    pl.col("#gene_id").alias("query_id"),
    pl.col("sprot_TopHit").alias("uniprot_hit"),
    pl.col("Gene Ontology (all)").alias("go_terms"),
    pl.col("Pfam").alias("pfam_domains"),
    pl.col("SignalP").alias("signal_peptide"),
    pl.col("Tmhmm").alias("transmembrane"),
    pl.col("eggnog").alias("eggnog_annot"),
)
annotation.write_csv("trinotate_annotation.csv")
```

### Step 4: Blast2GO（备选方案）

当 eggNOG-mapper 覆盖率不足或目标物种缺乏 ortholog 群覆盖时，使用 BLAST + GO mapping 作为补充。

```bash
# Diamond BLASTP against nr（代替传统 BLAST 提速 100x+）
diamond blastp -d /path/to/nr.dmnd -q predicted_proteins.fasta \
  -o blastp_nr.outfmt6 --evalue 1e-5 --max-target-seqs 20 \
  --outfmt 6 qseqid sseqid pident length mismatch gapopen \
           qstart qend sstart send evalue bitscore stitle \
  --threads 8
```

```python
# BLAST best-hit 提取（后续可通过 UniProt GAF 文件映射 GO terms）
import polars as pl

cols = [
    "query_id", "subject_id", "pident", "length", "mismatch",
    "gapopen", "qstart", "qend", "sstart", "send", "evalue",
    "bitscore", "subject_title",
]
blast_df = pl.read_csv(
    "blastp_nr.outfmt6", separator="\t", has_header=False, new_columns=cols,
)
best_hits = (
    blast_df.sort("evalue")
    .group_by("query_id", maintain_order=True)
    .first()
    .filter((pl.col("evalue") < 1e-5) & (pl.col("pident") >= 30.0))
)
print(f"BLAST best hits: {len(best_hits)}")
best_hits.select("query_id", "subject_id", "evalue", "pident").write_csv("blast_best_hits.csv")
```

### Step 5: 多工具结果合并（polars）

将 eggNOG-mapper 和 InterProScan 的注释结果合并为统一注释表，提高 GO 和 domain 覆盖率。

```python
import polars as pl


def merge_annotations(
    eggnog_df: pl.DataFrame,
    interproscan_df: pl.DataFrame,
) -> pl.DataFrame:
    """合并 eggNOG + InterProScan 注释，GO terms 取并集提高覆盖率。"""
    eggnog_std = eggnog_df.select(
        pl.col("query_id"), pl.col("gene_symbol"),
        pl.col("go_terms").alias("eggnog_go"),
        pl.col("kegg_pathways"),
        pl.col("pfam_domains").alias("eggnog_pfam"),
        pl.col("eggnog_og"), pl.col("description"),
    )
    interpro_std = interproscan_df.select(
        pl.col("query_id"),
        pl.col("pfam_domains").alias("ips_pfam"),
        pl.col("go_terms").alias("ips_go"),
    )
    merged = eggnog_std.join(interpro_std, on="query_id", how="left")

    # GO terms 取并集
    merged = merged.with_columns(
        pl.when(pl.col("eggnog_go").is_not_null() & pl.col("ips_go").is_not_null())
        .then(pl.concat_list([
            pl.col("eggnog_go").str.split(","),
            pl.col("ips_go").explode(),
        ]).explode().unique().str.join(","))
        .otherwise(
            pl.coalesce([pl.col("eggnog_go"), pl.col("ips_go").cast(pl.Utf8)])
        )
        .alias("go_terms")
    ).with_columns(
        pl.coalesce([pl.col("eggnog_pfam"), pl.col("ips_pfam")]).alias("pfam_domains")
    )
    return merged.select(
        "query_id", "gene_symbol", "go_terms", "kegg_pathways",
        "pfam_domains", "eggnog_og", "description",
    )


eggnog_df = pl.read_csv("eggnog_annotation.csv")
ips_df = pl.read_csv("interproscan_annotation.csv")
final_annotation = merge_annotations(eggnog_df, ips_df)
final_annotation.write_csv("merged_annotation.csv")

# 覆盖率统计
total = len(final_annotation)
for col, label in [("go_terms", "GO"), ("kegg_pathways", "KEGG"), ("pfam_domains", "Pfam")]:
    n = final_annotation.filter(pl.col(col).is_not_null() & (pl.col(col) != "-")).shape[0]
    print(f"  {label}: {n} ({n / total:.1%})")
```

### Step 6: 构建 Gene ID Mapping 表（供 pathway-enrichment 使用）

将注释结果转化为 `pathway-enrichment` 所需的 gene ID 映射格式。

```python
import polars as pl


def build_enrichment_mapping(
    annotation_df: pl.DataFrame,
    de_results: pl.DataFrame,
    query_col: str = "gene_id",
) -> pl.DataFrame:
    """构建 query gene ID → gene_symbol 映射，供 gseapy / g:Profiler 使用。"""
    mapping = annotation_df.select(
        pl.col("query_id"), pl.col("gene_symbol"),
        pl.col("go_terms"), pl.col("kegg_pathways"),
    ).filter(pl.col("gene_symbol").is_not_null())

    mapped_de = de_results.join(
        mapping, left_on=query_col, right_on="query_id", how="inner",
    )
    # 同一 gene_symbol 对应多个 query 时，取 |log2FC| 最大的
    deduped = (
        mapped_de.sort(pl.col("log2FoldChange").abs(), descending=True)
        .group_by("gene_symbol", maintain_order=True)
        .first()
    )
    print(f"映射: {len(de_results)} → {len(mapped_de)} → {len(deduped)} unique symbols")
    return deduped


annotation = pl.read_csv("merged_annotation.csv")
de_results = pl.read_csv("dea_results.csv")
mapping_table = build_enrichment_mapping(annotation, de_results)
mapping_table.write_csv("enrichment_gene_mapping.csv")

# 生成 ranked gene list（GSEA 输入）
ranked = (
    mapping_table.select(pl.col("gene_symbol"), pl.col("log2FoldChange"))
    .sort("log2FoldChange", descending=True)
)
ranked.write_csv("gene_rank.rnk", separator="\t", include_header=False)
```

### 标准化输出格式

所有注释结果最终合并为以下统一格式的注释表：

| 列名 | 类型 | 说明 | 来源 |
|------|------|------|------|
| `query_id` | str | 原始 gene/transcript ID | 所有工具 |
| `gene_symbol` | str | 基因符号（如 `hspa1a`） | eggNOG Preferred_name |
| `go_terms` | str | GO terms，逗号分隔 | eggNOG + InterProScan 并集 |
| `kegg_pathways` | str | KEGG 通路 ID，逗号分隔 | eggNOG KEGG_Pathway |
| `pfam_domains` | str | Pfam 结构域 ID，逗号分隔 | eggNOG + InterProScan |
| `eggnog_og` | str | eggNOG ortholog group | eggNOG |
| `description` | str | 功能描述文本 | eggNOG Description |

## Common Pitfalls

1. **注释率低误认为失败** → 非模式生物的注释率通常 40-70%，这是正常范围。eggNOG-mapper 覆盖率取决于物种在 eggNOG 数据库中的代表性。低覆盖率时应补充 InterProScan 结果。

2. **eggNOG-mapper 数据库路径错误** → `--data_dir` 必须指向已下载并解压的 eggNOG 数据库目录。首次使用需运行 `download_eggnog_data.py`，数据库约 15-30 GB。

3. **InterProScan Java 版本不兼容** → InterProScan 5 需要 Java 8 或 Java 11。使用 Java 17+ 可能导致启动失败。确认 `java -version` 输出匹配。

4. **InterProScan 内存不足** → 大规模蛋白集（>100,000 条序列）需要 16+ GB 内存。可通过 `--appl` 参数限制分析的数据库数量来降低内存需求。

5. **eggNOG 的 `--tax_scope` 参数被忽略** → 指定 `--tax_scope` 可以限制 ortholog 搜索范围，提高注释精度。对水生动物建议使用 `metazoa` 或 `vertebrata`。

6. **Trinotate SQLite 报告未包含所有注释步骤** → Trinotate 要求每个步骤（BLAST、HMMER、SignalP 等）单独加载到 SQLite。遗漏任一步骤会导致报告中缺少相应注释列。

7. **GO terms 去重不彻底** → 多个工具可能分配相同的 GO term。合并时必须对 GO terms 去重，否则下游富集分析会出现重复计数。使用 polars 的 `.unique()` 处理。

8. **BLAST e-value 阈值过松** → 使用 BLAST 做功能注释转移时，e-value 阈值建议 1e-5 或更严格。过松的阈值（如 1e-3）会引入假阳性注释。

9. **gene_symbol 存在一对多映射** → 一个 query 可能匹配多个 ortholog，导致 gene_symbol 含逗号分隔的多个值。构建富集分析映射表时必须拆分或选择最佳匹配。

10. **未记录工具版本和数据库版本** → eggNOG 数据库和 InterProScan 数据库版本定期更新，注释结果可能因版本不同而不同。论文中须报告工具版本和数据库版本。

## Verification Checklist

### 数据准备

- [ ] 输入蛋白质 FASTA 文件格式正确（无特殊字符、无空序列）
- [ ] eggNOG 数据库已下载且路径正确
- [ ] InterProScan 安装完整且 `interproscan.sh --version` 可正常输出

### eggNOG-mapper

- [ ] `.emapper.annotations` 文件已生成且行数与输入基因数一致
- [ ] `eggNOG_OGs` 列非空（至少部分基因有 ortholog group 分配）
- [ ] GO terms 和 KEGG pathways 列已提取
- [ ] 注释率已记录（如"58% of genes received GO annotation"）

### InterProScan

- [ ] TSV 输出文件行数合理（通常 > 输入基因数，因一个基因可有多个 domain hit）
- [ ] `go_terms` 和 `interpro_acc` 列有内容
- [ ] 使用了 `-goterms` 和 `-iprlookup` 标志以获取 GO terms 和 InterPro 描述

### Trinotate（如使用）

- [ ] SQLite 数据库包含 BLAST、HMMER 等所有加载步骤的结果
- [ ] annotation report 已生成且包含关键注释列
- [ ] signal peptide 和 transmembrane 预测结果已纳入

### 合并与映射

- [ ] 合并后注释表包含 7 列标准化格式（query_id, gene_symbol, go_terms, kegg_pathways, pfam_domains, eggnog_og, description）
- [ ] GO terms 已去重（eggNOG + InterProScan 并集）
- [ ] gene ID mapping 表中 gene_symbol 无重复（已去重）
- [ ] 映射率已记录并与 `pathway-enrichment` 技能的预期输入匹配
- [ ] ranked gene list（.rnk）无重复 gene_symbol，按 log2FC 降序排列
