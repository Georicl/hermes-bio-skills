---
name: busco-assessment
description: >
  Use when assessing the completeness of genome assemblies, transcriptome assemblies,
  or predicted gene sets using BUSCO v5. Covers lineage dataset selection, running
  BUSCO in genome/transcriptome/proteins mode, interpreting Complete/Single/Duplicated/
  Fragmented/Missing metrics, batch comparison across assemblies, and result aggregation
  with polars.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [busco, assembly-quality, completeness, benchmarking, genome, transcriptome]
    related_skills: [comparative-genomics, biopython, polars, sequence-alignment, transcriptome-assembly]
---

# BUSCO: Assembly & Annotation Completeness Assessment

## Overview

BUSCO (Benchmarking Universal Single-Copy Orthologs) is the standard tool for
assessing the completeness of genome assemblies, transcriptome assemblies, and
predicted gene sets. The core principle: each lineage has a set of highly
conserved single-copy orthologs that appear exactly once in the vast majority of
species in that lineage. BUSCO quantifies assembly quality by searching for the
presence of these conserved genes in the target sequences.

The assessment produces five metric classes:

| Metric | Meaning | Expectation |
|--------|---------|-------------|
| Complete (C) | Complete matches to conserved genes | Higher is better |
| Single-copy (S) | Present as a single copy | Higher is better |
| Duplicated (D) | Present as multiple copies | Lower is better in genomes |
| Fragmented (F) | Only partial matches | Lower is better |
| Missing (M) | Not found at all | Lower is better |

**Quality interpretation (rule of thumb):**
- C > 90%: excellent assembly quality
- C 70%-90%: acceptable assembly quality
- C < 70%: poor assembly quality, needs optimization

## When to Use

- Assessing contig/scaffold completeness after a new genome assembly
- Assessing transcript completeness after de novo transcriptome assembly
  (Trinity, rnaSPAdes)
- Assessing predicted gene set completeness after gene prediction
  (BRAKER, Augustus)
- Comparing assembly quality across assemblers (different k-mers, different tools)
- Assessing the impact of sequencing depth or error-correction strategies
- Batch-comparing BUSCO results across samples/species

**Not suitable for:**
- Assembly accuracy assessment (base error rate needs Merqury or QUAST)
- Assembly continuity assessment (N50/L50 needs assembly-stats or QUAST)
- Contamination detection (needs BlobTools or Kraken2)
- Functional annotation (needs eggNOG-mapper or InterProScan)

## Installation

```bash
# 推荐：mamba 创建独立环境（统一 bioconda + conda-forge 频道）
mamba create -n busco -y \
  -c bioconda -c conda-forge \
  busco=5

mamba activate busco

# 验证安装
busco --version
```

> BUSCO v5 relies on Metaeuk (eukaryotic protein search) and Augustus (gene
> prediction) and has a large dependency footprint. Use a dedicated conda
> environment to avoid conflicts with other tools.

### Offline mode: pre-download lineage datasets

```bash
# 查看所有可用 lineage 数据集
busco --list-datasets

# 下载指定 lineage（离线运行必需）
busco --download actinopterygii_odb10
busco --download vertebrata_odb10

# 离线运行时指定本地路径
# --offline --download_path ./busco_downloads/
```

## Workflow

### Step 1: Select the correct lineage dataset

Lineage selection directly affects assessment accuracy. Choose the taxonomic
level **closest** to the target species.

| Taxonomic group | Lineage dataset | Species count | Applicable scenario |
|-----------------|-----------------|---------------|---------------------|
| Teleost fish | `actinopterygii_odb10` | ~50 | Fish genomes/transcriptomes |
| All vertebrates | `vertebrata_odb10` | ~80 | General vertebrates |
| Arthropods (incl. crustaceans) | `arthropoda_odb10` | ~200 | Shrimp, crab, insects |
| Mollusks | `mollusca_odb10` | ~60 | Shellfish, cephalopods |
| Green algae | `chlorophyta_odb10` | ~30 | Chlorophyta |
| All eukaryotes | `eukaryota_odb10` | ~300 | Universal fallback |
| Metazoa | `metazoa_odb10` | ~100 | General animals |
| Fungi | `fungi_odb10` | ~300 | Fungi |

**Non-model organism tip:** if the closest lineage contains few species (e.g.
`chlorophyta_odb10` with only ~30), run `eukaryota_odb10` as a broader reference
and interpret the intersection of the two.

```bash
# 查看某个 lineage 包含的具体物种列表
busco --list-datasets 2>/dev/null | grep -A 500 "actinopterygii_odb10"
```

### Step 2: Run BUSCO

#### Genome mode

Assess genome assembly completeness.

```bash
# 基因组模式：输入为 FASTA 格式的组装文件
busco \
  -i genome_assembly.fasta \
  -m genome \
  -l actinopterygii_odb10 \
  -o busco_genome_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

#### Transcriptome mode

Assess de novo transcriptome assembly (Trinity etc.) completeness.

```bash
# 转录组模式
busco \
  -i trinity_assembly.fasta \
  -m transcriptome \
  -l actinopterygii_odb10 \
  -o busco_transcriptome_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

#### Proteins mode

Assess the completeness of a predicted protein set.

```bash
# 蛋白质模式：输入为预测的蛋白质 FASTA
busco \
  -i predicted_proteins.fasta \
  -m proteins \
  -l actinopterygii_odb10 \
  -o busco_proteins_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

**Mode selection guide:**

| Input data | Mode | Key difference |
|------------|------|----------------|
| Genome assembly (FASTA) | `genome` | Runs Augustus for gene prediction |
| Transcriptome assembly (FASTA) | `transcriptome` | Direct Metaeuk search |
| Protein set (FASTA) | `proteins` | Protein sequence alignment only |

### Step 3: Interpret BUSCO results

After the run, the result summary is in the `short_summary.*.txt` file.

```python
from pathlib import Path

def read_busco_summary(summary_file: str) -> dict:
    """解析 BUSCO short_summary 文件，返回各指标。"""
    lines = Path(summary_file).read_text().splitlines()
    metrics = {}
    for line in lines:
        if "Complete BUSCOs" in line and "Complete and single-copy" not in line:
            metrics["complete"] = int(line.strip().split()[0])
        elif "Complete and single-copy" in line:
            metrics["single_copy"] = int(line.strip().split()[0])
        elif "Complete and duplicated" in line:
            metrics["duplicated"] = int(line.strip().split()[0])
        elif "Fragmented" in line:
            metrics["fragmented"] = int(line.strip().split()[0])
        elif "Missing" in line:
            metrics["missing"] = int(line.strip().split()[0])
        elif "Total BUSCO groups" in line:
            metrics["total"] = int(line.strip().split()[0])
    # 计算百分比
    total = metrics.get("total", 1)
    for key in ["complete", "single_copy", "duplicated", "fragmented", "missing"]:
        if key in metrics:
            metrics[f"{key}_pct"] = round(metrics[key] / total * 100, 1)
    return metrics

# 示例：读取并打印结果
result = read_busco_summary("busco_genome_result/short_summary.busco_genome_result.txt")
print(f"Complete: {result['complete_pct']}% (S:{result['single_copy_pct']}% D:{result['duplicated_pct']}%)")
print(f"Fragmented: {result['fragmented_pct']}%")
print(f"Missing: {result['missing_pct']}%")
```

**Meaning of the Duplicated proportion:**
- Genome mode: high D usually means unmerged heterozygous regions (haplotig
  redundancy); purge duplicates with purge_dups or purge_haplotigs first, then
  re-assess
- Transcriptome mode: high D may be multiple splice isoforms of the same gene —
  normal
- Proteins mode: high D may come from gene family expansion or mis-prediction

### Step 4: Batch comparison across assemblies

Use polars to aggregate multiple BUSCO runs into a comparison table.

```python
import polars as pl
from pathlib import Path

def aggregate_busco_results(busco_dirs: list[str]) -> pl.DataFrame:
    """汇总多个 BUSCO 目录的 short_summary 文件为比较表。"""
    rows = []
    for d in busco_dirs:
        summary_files = list(Path(d).glob("short_summary*.txt"))
        if not summary_files:
            continue
        for sf in summary_files:
            lines = sf.read_text().splitlines()
            metrics = {"sample": Path(d).name}
            for line in lines:
                if "Complete BUSCOs" in line and "Complete and single-copy" not in line:
                    metrics["complete"] = int(line.strip().split()[0])
                elif "Complete and single-copy" in line:
                    metrics["single_copy"] = int(line.strip().split()[0])
                elif "Complete and duplicated" in line:
                    metrics["duplicated"] = int(line.strip().split()[0])
                elif "Fragmented" in line:
                    metrics["fragmented"] = int(line.strip().split()[0])
                elif "Missing" in line:
                    metrics["missing"] = int(line.strip().split()[0])
                elif "Total BUSCO groups" in line:
                    metrics["total"] = int(line.strip().split()[0])
            rows.append(metrics)
    df = pl.DataFrame(rows)
    # 计算百分比列
    if "total" in df.columns:
        df = df.with_columns([
            (pl.col("complete") / pl.col("total") * 100).round(1).alias("complete_pct"),
            (pl.col("single_copy") / pl.col("total") * 100).round(1).alias("single_pct"),
            (pl.col("duplicated") / pl.col("total") * 100).round(1).alias("dup_pct"),
            (pl.col("fragmented") / pl.col("total") * 100).round(1).alias("frag_pct"),
            (pl.col("missing") / pl.col("total") * 100).round(1).alias("miss_pct"),
        ])
    return df

# 使用示例：比较不同组装软件的结果
busco_dirs = [
    "busco_spades_result",
    "busco_trinity_result",
    "busco_rnaspades_result",
]
comparison = aggregate_busco_results(busco_dirs)
comparison.write_csv("busco_comparison.csv")
print(comparison.select([
    "sample", "complete_pct", "single_pct",
    "dup_pct", "frag_pct", "miss_pct",
]))
```

### Step 5: Multi-lineage joint assessment

For non-model organisms, run multiple lineages simultaneously to cross-validate
assembly completeness.

```python
import subprocess
from pathlib import Path

lineages = ["actinopterygii_odb10", "vertebrata_odb10", "eukaryota_odb10"]
input_fasta = "genome_assembly.fasta"
threads = 8

results = {}
for lineage in lineages:
    out_dir = f"busco_{lineage}"
    cmd = [
        "busco",
        "-i", input_fasta,
        "-m", "genome",
        "-l", lineage,
        "-o", out_dir,
        "-c", str(threads),
        "--offline",
        "--download_path", "./busco_downloads/",
    ]
    print(f"Running BUSCO with lineage: {lineage} ...")
    subprocess.run(cmd, check=True)

    # 解析结果
    summary_files = list(Path(out_dir).glob("short_summary*.txt"))
    if summary_files:
        lines = summary_files[0].read_text().splitlines()
        for line in lines:
            if "Complete BUSCOs" in line and "single-copy" not in line:
                results[lineage] = int(line.strip().split()[0])
                break

# 比较不同 lineage 的评估结果
for lineage, complete in results.items():
    print(f"  {lineage}: {complete} complete BUSCOs")
```

## Common Pitfalls

1. **Lineage mismatch distorts assessment** → always choose the taxonomic branch
   closest to the target species. A distant lineage (e.g. `eukaryota_odb10` for a
   fish genome) inflates completeness because the conserved gene set does not
   match the species' actual gene content. Prefer the closest lineage and use
   `eukaryota_odb10` only as a supplementary reference.

2. **High genome Duplicated proportion not de-duplicated** → high D (>10-15%)
   usually indicates haplotig redundancy. Purge redundant contigs with
   `purge_dups` or `purge_haplotigs` first, then re-run BUSCO on the purged
   assembly and report the post-purge results.

3. **Out of memory during BUSCO runs** → the Augustus gene prediction stage needs
   a lot of memory for large genomes (>2 Gb). Allocate 64+ GB for large fish or
   crustacean genomes, or use `--limit` to cap the number of sequences analyzed
   by Augustus.

4. **Wrong lineage path in offline mode** → `--offline` must be paired with
   `--download_path` pointing to the directory containing lineage data. The
   structure should be `download_path/lineage_name/` containing `ancestral`,
   `hmms` and other subdirectories.

5. **Mixing transcriptome and genome modes** → the two use different search
   strategies (Metaeuk vs Augustus) and results are not directly comparable.
   Always use the same mode when comparing assemblies.

6. **Duplicated interpretation in polyploids** → naturally high Duplicated
   proportions in polyploid species (e.g. carp, salmon) are normal biology, not
   assembly redundancy. Interpret together with the species' ploidy level.

7. **Augustus species model mismatch** → genome mode uses the lineage-bundled
   model by default. If a trained species-specific model exists, specify it via
   `--augustus_species` to improve gene prediction accuracy.

8. **BUSCO and lineage versions not recorded** → different BUSCO/lineage versions
   have different ortholog sets and results are not directly comparable. Papers
   must report the BUSCO version (e.g. v5.7.1) and lineage version (e.g.
   `actinopterygii_odb10`).

## Verification Checklist

- [ ] BUSCO version recorded (`busco --version`)
- [ ] Lineage dataset matches the taxonomic level of the target species
- [ ] Run mode (genome/transcriptome/proteins) matches the input data type
- [ ] `short_summary.*.txt` generated and contains the five metrics
- [ ] Complete percentage within the expected range for the taxon
- [ ] Duplicated proportion reasonable in genome mode (non-polyploid < 10-15%)
- [ ] For polyploids, Duplicated proportion consistent with known ploidy
- [ ] Batch comparisons use the same BUSCO version and the same lineage
- [ ] BUSCO version number and lineage version stated in papers/reports
