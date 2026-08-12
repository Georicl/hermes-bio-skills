---
name: functional-annotation
description: >
  Use when assigning functional annotations (GO terms, KEGG pathways, protein domains,
  ortholog groups) to predicted genes or transcripts from non-model organisms.
  Covers InterProScan (protein domains + GO), eggNOG-mapper (orthology-based annotation),
  Blast2GO (BLAST + GO mapping), and Trinotate (transcriptome-specific annotation).
  Produces annotation tables ready for pathway-enrichment downstream analysis.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [functional-annotation, interproscan, eggnog-mapper, blast2go, trinotate, go, kegg, pfam]
    related_skills: [pathway-enrichment, biopython, busco-assessment, sequence-alignment, polars]
---

# Functional Annotation: GO, KEGG & Protein Domain Assignment

## Overview

Assign functional annotations (GO terms, KEGG pathways, protein domains, and
ortholog groups) to predicted genes or transcripts from non-model organisms.
This skill covers four mainstream annotation tools and integrates their results
into a unified annotation table that serves directly as the gene ID mapping
input for the `pathway-enrichment` skill.

Core capabilities:
- **eggNOG-mapper v2**: fast orthology-based annotation yielding GO/KEGG/COG
- **InterProScan**: scans 13+ protein databases (Pfam, SMART, PROSITE, PANTHER,
  Gene3D, TIGRFAM, etc.) assigning GO terms and protein domains
- **Trinotate**: transcriptome-specific annotation pipeline integrating BLAST,
  HMMER, SignalP, tmHMM, with a SQLite report
- **Blast2GO**: BLAST + GO mapping + annotation (GUI + CLI), a backup option

**Key point for non-model organisms:** these tools do not depend on
species-specific databases. eggNOG-mapper maps GO/KEGG via ortholog groups and
InterProScan assigns GO via protein domains — both species-agnostic annotation
strategies. A typical annotation rate of 40-70% is normal, not an error.

## When to Use

- Annotating predicted genes after genome or transcriptome assembly
- Non-model organisms needing GO terms, KEGG pathways, and protein domain
  annotations
- Building gene ID mapping tables for `pathway-enrichment` analysis
- Systematic annotation after Trinity transcriptome assembly (Trinotate)
- Comparing multiple annotation tools to improve coverage
- Ortholog group information for comparative genomics

**Not suitable for:**
- Assembly completeness assessment (use the `busco-assessment` skill)
- Differential expression analysis (use the `pydeseq2` skill)
- Enrichment analysis itself (use the `pathway-enrichment` skill)
- Genome structural annotation (gene prediction uses BRAKER/Augustus, out of scope)
- Functional annotation of variants (use VEP / SnpEff)

## Installation

### eggNOG-mapper (recommended first choice)

```bash
mamba create -n functional-annotation -y \
  -c bioconda -c conda-forge \
  eggnog-mapper polars biopython
mamba activate functional-annotation

# 下载 eggNOG 数据库（首次使用必须）
download_eggnog_data.py --data_dir /path/to/eggnog_db
```

> The eggNOG-mapper database is about 15-30 GB. Store it on shared storage for
> reuse across projects.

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

> InterProScan depends on Java 8, Python 3 and several native binaries. When
> installing manually, confirm `interproscan.sh` runs correctly.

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

### Analysis decision routing

| Scenario | Tool | Reason |
|----------|------|--------|
| Fast genome-scale annotation | eggNOG-mapper | Fastest, covers GO/KEGG/COG |
| Comprehensive protein domain analysis | InterProScan | 13+ databases, broadest domain coverage |
| Transcriptome annotation (Trinity output) | Trinotate | Integrates BLAST + HMMER + SignalP + tmHMM |
| KEGG pathway assignment needed | eggNOG-mapper | Direct KEGG pathway mapping output |
| Building proxy mapping for pathway-enrichment | eggNOG-mapper + polars | Standardized mapping table |
| Non-standard species, no eggNOG coverage | InterProScan + BLAST against relatives | Does not rely on ortholog groups |

### Step 1: eggNOG-mapper (preferred, fast annotation)

eggNOG-mapper v2 maps query proteins to eggNOG ortholog groups via Diamond and
derives GO/KEGG/COG annotations.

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

### Step 2: InterProScan (comprehensive protein domain analysis)

InterProScan scans protein sequences against 13+ databases: Pfam, SMART,
PROSITE, PANTHER, Gene3D, TIGRFAM, SUPERFAMILY, CATH-Gene3D, PRINTS, ProDom,
UniRule, HAMAP, SFLD.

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

### Step 3: Trinotate (transcriptome-specific annotation pipeline)

Trinotate is a one-stop annotation pipeline for Trinity transcriptome
assemblies, integrating multiple annotation tools into a SQLite database.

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

### Step 4: Blast2GO (backup option)

Use BLAST + GO mapping as a supplement when eggNOG-mapper coverage is
insufficient or the target species lacks ortholog group coverage.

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

### Step 5: Merge multi-tool results (polars)

Merge eggNOG-mapper and InterProScan annotations into a unified table to raise
GO and domain coverage.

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

### Step 6: Build the gene ID mapping table (for pathway-enrichment)

Convert annotation results into the gene ID mapping format required by
`pathway-enrichment`.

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

### Standardized output format

All annotation results are merged into the following unified annotation table:

| Column | Type | Description | Source |
|--------|------|-------------|--------|
| `query_id` | str | Original gene/transcript ID | all tools |
| `gene_symbol` | str | Gene symbol (e.g. `hspa1a`) | eggNOG Preferred_name |
| `go_terms` | str | GO terms, comma-separated | eggNOG + InterProScan union |
| `kegg_pathways` | str | KEGG pathway IDs, comma-separated | eggNOG KEGG_Pathway |
| `pfam_domains` | str | Pfam domain IDs, comma-separated | eggNOG + InterProScan |
| `eggnog_og` | str | eggNOG ortholog group | eggNOG |
| `description` | str | Functional description text | eggNOG Description |

## Common Pitfalls

1. **Mistaking a low annotation rate for failure** → 40-70% is the normal range
   for non-model organisms. eggNOG-mapper coverage depends on the species'
   representation in the eggNOG database. Supplement with InterProScan when
   coverage is low.

2. **Wrong eggNOG-mapper database path** → `--data_dir` must point to the
   downloaded and extracted eggNOG database directory. First use requires
   `download_eggnog_data.py`; the database is 15-30 GB.

3. **InterProScan Java version incompatibility** → InterProScan 5 needs Java 8
   or Java 11. Java 17+ may fail to start. Confirm `java -version` matches.

4. **InterProScan out of memory** → large protein sets (>100,000 sequences)
   need 16+ GB RAM. Limit the analyzed databases with `--appl` to reduce memory.

5. **eggNOG `--tax_scope` ignored** → specifying `--tax_scope` restricts the
   ortholog search scope and improves annotation precision. For aquatic animals,
   use `metazoa` or `vertebrata`.

6. **Trinotate SQLite report missing annotation steps** → Trinotate requires
   each step (BLAST, HMMER, SignalP, etc.) to be loaded into SQLite separately.
   Skipping any step leaves the corresponding annotation columns missing.

7. **GO terms not fully deduplicated** → multiple tools may assign the same GO
   term. Deduplicate GO terms when merging, otherwise downstream enrichment
   counts duplicates. Use polars `.unique()`.

8. **BLAST e-value threshold too relaxed** → for BLAST-based function transfer,
   use an e-value of 1e-5 or stricter. Relaxed thresholds (e.g. 1e-3) introduce
   false-positive annotations.

9. **One-to-many gene_symbol mappings** → one query may match multiple
   orthologs, producing comma-separated gene_symbol values. Split or select the
   best match when building enrichment mapping tables.

10. **Tool and database versions not recorded** → eggNOG and InterProScan
    databases update periodically and annotation results may differ across
    versions. Report tool and database versions in papers.

## Verification Checklist

### Data preparation

- [ ] Input protein FASTA format correct (no special characters, no empty sequences)
- [ ] eggNOG database downloaded and path correct
- [ ] InterProScan installation complete; `interproscan.sh --version` runs

### eggNOG-mapper

- [ ] `.emapper.annotations` generated with row count matching input gene count
- [ ] `eggNOG_OGs` column non-empty (at least some genes assigned ortholog groups)
- [ ] GO terms and KEGG pathways columns extracted
- [ ] Annotation rate recorded (e.g. "58% of genes received GO annotation")

### InterProScan

- [ ] TSV output row count reasonable (usually > input gene count, one gene can have multiple domain hits)
- [ ] `go_terms` and `interpro_acc` columns populated
- [ ] `-goterms` and `-iprlookup` flags used for GO terms and InterPro descriptions

### Trinotate (if used)

- [ ] SQLite database contains results from all loaded steps (BLAST, HMMER, etc.)
- [ ] Annotation report generated with key annotation columns
- [ ] Signal peptide and transmembrane predictions included

### Merging and mapping

- [ ] Merged annotation table has the 7 standardized columns (query_id, gene_symbol, go_terms, kegg_pathways, pfam_domains, eggnog_og, description)
- [ ] GO terms deduplicated (eggNOG + InterProScan union)
- [ ] gene_symbol deduplicated in the gene ID mapping table
- [ ] Mapping rate recorded and matching the expected input of the `pathway-enrichment` skill
- [ ] Ranked gene list (.rnk) has no duplicate gene_symbol and is sorted by log2FC descending
