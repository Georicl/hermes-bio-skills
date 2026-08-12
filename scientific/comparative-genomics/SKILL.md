---
name: comparative-genomics
description: >
  Use when performing comparative genomics across multiple species: ortholog
  identification (OrthoFinder), gene family expansion/contraction (CAFE),
  synteny detection and visualization (MCScanX + JCVI), whole genome
  duplication detection via Ks distribution, and gene duplication dating.
  Covers the full pipeline from all-vs-all protein alignment to publication-
  ready synteny plots.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [comparative-genomics, orthofinder, cafe, mcscanx, synteny, gene-family, ortholog]
    related_skills: [biopython, busco-assessment, phylogenetics, polars, sequence-alignment]
---

# Comparative Genomics: Orthologs, Gene Families & Synteny

## Overview

Comparative genomics analysis covering the complete workflow from protein
sequences to ortholog inference, gene family evolution, synteny analysis, and
whole-genome duplication detection.

| Step | Operation | Tool | Output |
|------|------|------|------|
| 1 | All-vs-all protein alignment | DIAMOND blastp | blastp result file |
| 2 | Ortholog group inference | OrthoFinder | Orthogroups + gene trees |
| 3 | Gene family evolution | CAFE | Expanded/contracted family list |
| 4 | Synteny detection | MCScanX (Python) | collinear blocks |
| 5 | Synteny visualization | JCVI | dotplot / dual synteny plot |
| 6 | WGD detection | wgd v2 / PAML | Ks distribution plot |

**Core scenarios:**
- Ortholog identification across species and functional annotation transfer
- Gene family expansion/contraction analysis in specific lineages
- Chromosome-level synteny/collinearity comparison
- Whole-genome duplication (WGD) detection and dating
- Classification of gene duplication modes (tandem, segmental, WGD)

**Decision routing:**

| Question | Tool |
|----------|------|
| Ortholog identification | OrthoFinder |
| Gene family evolution | CAFE (needs ultrametric tree + OrthoFinder output) |
| Synteny / collinearity | MCScanX + JCVI |
| WGD detection | Ks distribution (wgd v2 or PAML) |
| Gene duplication dating | OrthoFinder `--gene-duplication` |

## When to Use

- Identifying orthologs and paralogs across multiple species
- Analyzing gene family expansion/contraction along specific lineages
- Detecting and visualizing genome-wide synteny/collinearity
- Detecting whole-genome duplication (WGD) events and dating duplications via Ks distributions
- Non-model species with predicted proteins only, requiring reference species for meaningful comparison

**Not suitable for:**
- Single-species gene annotation and function prediction (use the `biopython` skill)
- Phylogenetic tree building and species delimitation (use the `phylogenetics` skill)
- Genome assembly quality assessment (use the `busco-assessment` skill)
- Large tabular data processing and integration (use the `polars` skill)

## Installation

### Conda environment (recommended)

```bash
mamba create -n comp-genomics -y \
  -c bioconda -c conda-forge \
  orthofinder diamond blast \
  cafe mcscanx-python \
  python=3.10 pip

mamba activate comp-genomics

# JCVI 需要通过 pip 安装（bioconda 中不可用）
pip install jcvi
```

> All core dependencies are installed via bioconda + conda-forge; only JCVI uses pip.
> Do not mix pip-installed packages into the conda environment to avoid dependency conflicts.

### Key tool verification

```bash
orthofinder --help        # OrthoFinder >= 2.5
diamond version            # DIAMOND >= 2.0
cafe --version             # CAFE >= 5
python -m jcvi --help      # JCVI (MCScanX Python port)
wgd --help                 # wgd v2 (可选，用于 Ks 分析)
```

**Notes:**
- DIAMOND is 500-20,000x faster than NCBI blastp with comparable sensitivity; preferred for large-scale analysis
- CAFE 5 requires an ultrametric tree, convertible from an ML tree with `r8s` or `treePL`
- JCVI bundles the Python implementation of MCScanX; no separate C++ MCScanX install needed
- wgd v2 for Ks distribution analysis, optional install: `pip install wgd`

## Workflow

### Step 1: All-vs-all protein alignment (DIAMOND) — standalone analysis or MCScanX input

Run a standalone protein homology search for the subsequent MCScanX synteny
analysis. Note: OrthoFinder (Step 2) performs the all-vs-all search internally
and does not need an external DIAMOND input.

```python
import subprocess
from pathlib import Path

# 准备：将所有物种的蛋白质 FASTA 放入同一目录
# 例如: species_A.pep, species_B.pep, species_C.pep
fasta_dir = Path("proteomes")
species = ["species_A", "species_B", "species_C", "reference_D"]

# 合并所有蛋白质序列，构建 DIAMOND 数据库
combined_fasta = "all_species.pep"
with open(combined_fasta, "w") as out:
    for sp in species:
        out.write(open(fasta_dir / f"{sp}.pep").read())

# 构建 DIAMOND 数据库
subprocess.run([
    "diamond", "makedb",
    "--in", combined_fasta,
    "--db", "all_species",
    "--threads", "16",
], check=True)

# All-vs-all 比对（-k 1 只取最佳 hit；--sensitive 提高灵敏度）
subprocess.run([
    "diamond", "blastp",
    "--db", "all_species",
    "--query", combined_fasta,
    "--out", "all_vs_all.blastp",
    "--outfmt", "6",
    "--evalue", "1e-5",
    "--max-target-seqs", "500",
    "--sensitive",
    "--threads", "16",
], check=True)
print("All-vs-all DIAMOND blastp done")
```

### Step 2: OrthoFinder ortholog group inference

OrthoFinder automatically performs: protein clustering -> gene tree inference ->
species tree inference -> gene duplication dating.

```python
import subprocess
from pathlib import Path

# OrthoFinder 输入：每个物种一个 FASTA 文件，放在同一目录下
ortho_dir = Path("orthofinder_input")
ortho_dir.mkdir(exist_ok=True)
for sp in species:
    # 每个物种的蛋白质 FASTA 复制到该目录
    (fasta_dir / f"{sp}.pep").link_to(ortho_dir / f"{sp}.pep")

# 运行 OrthoFinder（DIAMOND 是默认搜索引擎，无需额外指定）
subprocess.run([
    "orthofinder",
    "-f", str(ortho_dir),
    "-t", "16",                   # 线程数
    "-a", "8",                    # 并行 MSA/tree 推断数
    "--gene-duplication",         # 输出基因重复事件分类
], check=True)

# 关键输出文件（在 Results_<date>/ 目录下）：
# Orthogroups/Orthogroups.tsv       -> 每个 orthogroup 包含哪些基因
# Species_Tree/SpeciesTree_rooted.txt -> 推断的物种树
# Gene_Trees/                       -> 每个 orthogroup 的基因树
# Duplication_Events/               -> 基因重复事件列表
# Orthogroups/Orthogroups.GeneCount.tsv -> 基因计数矩阵（CAFE 输入）
```

**OrthoFinder output interpretation:**

| Output file | Purpose |
|-------------|---------|
| `Orthogroups.tsv` | Ortholog group member lists, for functional annotation transfer |
| `Orthogroups.GeneCount.tsv` | Per-species gene counts per OG, input for CAFE |
| `SpeciesTree_rooted.txt` | Inferred species tree, usable for CAFE analysis |
| `Duplication_Events.tsv` | Type of each duplication event (WGD / tandem / dispersed) |
| `Statistics_Overall.tsv` | Overall statistics summary (OG count, single-copy count, etc.) |

### Step 3: Gene family expansion/contraction analysis (CAFE)

CAFE needs two inputs: (1) an ultrametric tree; (2) a gene family count matrix.

```python
import subprocess
from pathlib import Path

# ── 3a. 生成超度量树 ──
# CAFE 要求所有叶节点到根的距离相等（ultrametric）
# 方法一：使用 r8s（bioconda: r8s）
# 方法二：使用 treePL（bioconda: treepl）
# 这里展示 r8s 方法

# 首先从 OrthoFinder 获取物种树，然后添加化石校准点
# r8s 输入文件需要手动编写校准约束
r8s_input = """
#NEXUS
BEGIN TREES;
  TREE species = [&U] ((species_A:0.1,species_B:0.1):0.05,(species_C:0.12,reference_D:0.12):0.03);
END;
BEGIN ASSUMPTIONS;
  fixage taxon=reference_D age=100;
END;
"""
with open("r8s_input.txt", "w") as f:
    f.write(r8s_input)

# 创建 r8s 控制脚本
with open("r8s_script.txt", "w") as f:
    f.write("#nexus\nbegin r8s;\n")
    f.write("set show_status=false;\n")
    f.write("read_tree r8s_input.txt;\n")
    f.write("set smooth=1;\n")
    f.write("divtime method=pl algorithm=tn;\n")
    f.write("fixage taxon=reference_D age=100;\n")
    f.write("describe plot=cladogram;\n")
    f.write("end;\n")

subprocess.run([
    "r8s",
    "-i", "r8s_input.txt",
    "-f", "r8s_script.txt",
    "-b", "-q",
], check=True)

# ── 3b. 准备 CAFE 输入 ──
# CAFE 5 输入格式：tab-delimited，第一行为物种名（与树中叶名一致）
# 每行一个基因家族：Desc FamilyID spA_count spB_count spC_count spD_count
cafe_input_path = "cafe_input.txt"
with open("Orthogroups.GeneCount.tsv") as f:
    lines = f.readlines()

header = lines[0].strip().split("\t")
species_cols = [h for h in header if h not in ("Orthogroup", "Total")]

with open(cafe_input_path, "w") as out:
    out.write("Desc\tFamily ID\t" + "\t".join(species_cols) + "\n")
    for i, line in enumerate(lines[1:], start=1):
        parts = line.strip().split("\t")
        og_name = parts[0]
        counts = parts[1:-1]  # 跳过 Total 列
        out.write(f"(null)\t{og_name}\t" + "\t".join(counts) + "\n")

# ── 3c. 运行 CAFE 5 ──
# CAFE 5 使用双横线长选项，lambda 通过 Newick 树文件中的标签指定
subprocess.run([
    "cafe",
    "--i", cafe_input_path,
    "--t", "ultrametric_tree.nwk",
    "--o", "cafe_results",
    "--p", "4",
], check=True)

# 关键输出：
# cafe_results_clade_results.txt -> 每个分支上显著扩张/收缩的家族
# cafe_results_family_results.txt -> 每个家族的演化方向
```

**CAFE result interpretation:**

- Focus on families with `rapid` = `1` — significantly expanded or contracted on specific lineages
- lambda represents the family birth-death rate; larger values mean more dramatic family evolution
- A multi-lambda model (`-k 2`) distinguishes fast- vs slow-evolving family classes

### Step 4: Synteny detection (MCScanX via JCVI)

JCVI bundles the Python implementation of MCScanX for detecting synteny blocks
between genomes.

```python
import subprocess
from pathlib import Path

# ── 4a. 准备输入文件 ──
# MCScanX 需要两类文件（每个物种）：
#   1. CDS FASTA（.cds）
#   2. GFF3/BED 格式的基因位置文件（.bed）

# 使用 JCVI 将 GFF3 转换为 BED
for sp in ["species_A", "species_B"]:
    subprocess.run([
        "python", "-m", "jcvi.formats.gff",
        "--primary_only",           # 仅保留 primary transcript
        f"{sp}.gff3",
        "-o", f"{sp}.bed",
    ], check=True)

# ── 4b. All-vs-all BLAST（MCScanX 需要特定格式） ──
# 使用 last 比对器（JCVI 推荐）
subprocess.run([
    "python", "-m", "jcvi.compara.catalog",
    "ortholog",
    "species_A", "species_B",
    "--cscore", ".99",             # 仅保留最佳 reciprocal hit
], check=True)

# 输出：species_A.species_B.anchors -> 共线性 anchor 列表
#       species_A.species_B.last    -> last 比对结果

# ── 4c. 多物种共线性（MCScan 扫描） ──
subprocess.run([
    "python", "-m", "jcvi.compara.synteny",
    "screen",
    "--minspan", "30",             # 最小 anchor 数
    "--simple",
    "species_A.species_B.anchors",
    "species_A.species_B.anchors.new",
], check=True)

print("Synteny detection complete")
```

### Step 5: Synteny visualization (JCVI)

```python
import subprocess

# ── 5a. Dotplot（点图）──
# 展示两个基因组间的共线性关系
subprocess.run([
    "python", "-m", "jcvi.graphics.dotplot",
    "species_A.species_B.anchors",
    "--figsize", "8x7",
    "--dpi", "300",
    "-o", "synteny_dotplot.pdf",
], check=True)

# ── 5b. Dual synteny plot（双基因组共线性图）──
# 展示两个基因组间的 macro-synteny block
# 需要 layout 文件和 seqids 文件

# layout 文件：定义每条染色图的坐标
layout_content = """#x, y, rotation, ha, va, color, ratio, label
0.5, 0.6, 0, top, center, #bedded, 1, species_A
0.5, 0.4, 0, top, center, #bedded, 1, species_B
# edges
e, 0, 1, species_A.species_B.anchors.simple
"""
with open("layout", "w") as f:
    f.write(layout_content)

# seqids 文件：指定哪些染色体参与绘图
seqids_content = """chr1,chr2,chr3,chr4,chr5
chr1,chr2,chr3,chr4,chr5
"""
with open("seqids", "w") as f:
    f.write(seqids_content)

subprocess.run([
    "python", "-m", "jcvi.graphics.karyotype",
    "seqids",
    "layout",
    "--figsize", "10x6",
    "--dpi", "300",
    "-o", "dual_synteny.pdf",
], check=True)

# ── 5c. 深度图（depth plot）──
# 展示共线性深度（1:1, 1:2, 1:many 关系）
subprocess.run([
    "python", "-m", "jcvi.graphics.synteny",
    "species_A.species_B.anchors",
    "--figsize", "8x4",
    "-o", "synteny_depth.pdf",
], check=True)
```

### Step 6: WGD detection -- Ks distribution analysis

The Ks (synonymous substitution rate) distribution reveals ancient WGD events.
Ks peaks correspond to the timing of duplication events.

```python
import subprocess
from pathlib import Path

# 方法一：使用 wgd v2（推荐，一站式）
# wgd 可自动完成：paralog 提取 -> CDS 比对 -> Ks 计算 -> 分布绘图

# 安装 wgd v2: pip install wgd

# 运行 wgd ksd（对单个物种的 CDS 文件）
subprocess.run([
    "wgd", "ksd",
    "-o", "wgd_results",
    "-n", "16",
    "-v",
    "species_A.cds.fasta",
], check=True)

# 输出：
# wgd_results/species_A.cds.ks.tsv   -> Ks 值表
# wgd_results/species_A.ks.pdf       -> Ks 分布图

# 方法二：使用 JCVI 的 Ks 计算流程
# 适用于已有 anchor 文件的情况
subprocess.run([
    "python", "-m", "jcvi.compara.ks",
    "species_A.species_A.anchors.gz",
    "--figsize", "8x5",
    "-o", "ks_distribution.pdf",
], check=True)
```

**Ks distribution interpretation:**
- Ks < 0.5: recent duplication events (possibly tandem duplication or recent WGD)
- Ks 0.5 - 2.0: medium-aged duplication events
- Ks > 2.0: ancient duplications; synonymous sites may be saturated
- A clear peak usually corresponds to a WGD event; a continuous distribution without peaks suggests no recent WGD
- Mind molecular clock rate differences when comparing species

## Common Pitfalls

1. **Inconsistent protein sequence IDs** -> OrthoFinder and MCScanX require FASTA
   header IDs to exactly match gene IDs in the GFF/BED; unify ID naming in
   advance and strip version suffixes (e.g. `.1`)

2. **DIAMOND alignment too permissive** -> a too-low `--max-target-seqs` loses
   valid hits; OrthoFinder recommends >= 500; a too-strict `--evalue` (e.g.
   1e-20) may filter out distant orthologs

3. **CAFE input tree is not ultrametric** -> must convert the ML tree with r8s
   or treePL; a non-ultrametric tree fails or gives unreliable CAFE results

4. **CAFE family counts contain overly large/small families** -> filter out
   families with > 100 genes (possibly annotation errors) and families with
   < 10 total genes (insufficient statistical signal)

5. **Too few MCScanX synteny anchors** -> possibly wrong gene order in the GFF,
   or the `--cscore` threshold of the last alignment is too strict; try
   lowering `--cscore` to 0.7

6. **JCVI dotplot chromosome name mismatch** -> seqids in the `.bed` files must
   match those in `.anchors`; a common issue: `Chr1` vs `chr1` vs `1`

7. **Multi-peak Ks distribution that cannot be explained** -> mixing paralogs
   from tandem duplication and WGD sources produces multiple peaks; use wgd's
   `--one_v_one` or analyze by duplication type

8. **Non-model species lacking a reference genome** -> with predicted proteins
   only, include 2-3 closely related model species as references (e.g. Daphnia +
   Drosophila + Tribolium for shrimp studies), otherwise orthogroup inference
   and synteny analysis lack anchors

## Verification Checklist

- [ ] All-vs-all DIAMOND blastp complete, output file size reasonable (non-empty and > 1 MB)
- [ ] OrthoFinder finished; orthogroup count in `Orthogroups.tsv` reasonable (usually several thousand)
- [ ] Single-copy orthogroup proportion in `Statistics_Overall.tsv` > 50%
- [ ] Species tree (`SpeciesTree_rooted.txt`) topology consistent with known taxonomy
- [ ] CAFE input is an ultrametric tree (leaf-to-root equidistant)
- [ ] CAFE significantly expanded/contracted families filtered by p-value < 0.05
- [ ] MCScanX `.anchors` contains a sufficient number of synteny anchors (usually > 1000)
- [ ] JCVI dotplot shows clear diagonal synteny signals
- [ ] Ks distribution generated; peak positions consistent with known WGD events in the literature
- [ ] All output files (PDF/TXT/TSV) saved and openable
