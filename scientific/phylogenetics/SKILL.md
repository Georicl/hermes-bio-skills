---
name: phylogenetics
description: >
  Use when building phylogenetic trees for aquatic organisms: molecular barcoding
  (COI/18S/16S), multi-gene phylogenies, cryptic species delimitation, and
  species identification. Covers alignment (MAFFT/MUSCLE), model selection
  (ModelFinder), tree inference (IQ-TREE/RAxML/MrBayes), bootstrap support,
  and Bio.Phylo manipulation for tree I/O and topology operations.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [phylogenetics, molecular-barcoding, tree-building, aquatic-biology, species-delimitation]
    related_skills: [biopython, etetoolkit, scikit-bio, metagenomics, comparative-genomics, sequence-alignment, mitogenome-assembly]
---

# Phylogenetics: Aquatic Organism Tree Building & Species Delimitation

## Overview

Phylogenetic analysis for aquatic organisms, covering the complete workflow from
sequence alignment to tree building.

| Step | Operation | Tool | Output |
|------|-----------|------|--------|
| 1 | Sequence alignment | MAFFT / MUSCLE | aligned FASTA |
| 2 | Model selection | ModelFinder (IQ-TREE) | best-fit model |
| 3 | Tree building | IQ-TREE / RAxML / MrBayes | tree file (Newick/Nexus) |
| 4 | Support assessment | ultrafast bootstrap / posterior prob | annotated tree |
| 5 | Tree manipulation and visualization | Bio.Phylo / ETE3 | publication-grade figure |

**Core scenarios:**
- Molecular barcoding (COI, 18S, 16S) for aquatic species identification
- Cryptic species complex analysis (common in marine invertebrates)
- Multi-gene phylogenetics (concatenation vs coalescent methods)
- Species delimitation
- Phylogenetic placement of eDNA sequences

## When to Use

- Building phylogenetic trees for aquatic organisms (fish, crustaceans, mollusks, algae, marine invertebrates)
- Species identification from molecular barcode sequences (after BOLD/GenBank alignment)
- Phylogenetic analysis of cryptic species complexes
- Multi-gene joint analysis or coalescent tree inference
- Python manipulation of Newick/Nexus tree files (rerooting, collapsing, subtree extraction)

**Not suitable for:**
- Tree visualization and annotation (use the `etetoolkit` skill)
- Alpha/beta diversity analysis and ordination (use the `scikit-bio` skill)
- Batch parsing of sequence formats (use the `biopython` skill)
- Population genetics analysis (Fst, STRUCTURE, etc.)

## Installation

### Conda environment (recommended)

```bash
mamba create -n phylogenetics -y \
  -c bioconda -c conda-forge \
  biopython ete3 \
  mafft muscle iqtree raxml-ng mrbayes modeltest-ng
mamba activate phylogenetics
```

> Install all dependencies via bioconda + conda-forge to avoid conda/pip mixing
> dependency conflicts.

### Alternative: pip-only environment

```bash
pip install biopython ete3
# 外部工具（MAFFT、IQ-TREE、RAxML、MrBayes）需另行安装（apt/homebrew/brew）
```

**Notes:**
- For large datasets (>10,000 sequences), MAFFT recommends `--parttree` mode
- IQ-TREE 2 has ModelFinder integrated; no separate installation needed
- MrBayes needs the MPI build for parallelism: `conda install -c bioconda mrbayes=mpi`

## Workflow

### Step 1: Sequence preparation and alignment

```python
from Bio import SeqIO, AlignIO
from Bio.Align.Applications import MafftCommandline
import subprocess

# 读取原始序列（分子条形码 FASTA）
# 支持 COI/18S/16S 等标记基因
records = list(SeqIO.parse("aquatic_species_COI.fasta", "fasta"))
print(f"共读取 {len(records)} 条序列")

# 过滤：去除过短序列（<200 bp 的条形码片段信息量不足）
filtered = [r for r in records if len(r.seq) >= 200]
SeqIO.write(filtered, "filtered_COI.fasta", "fasta")

# MAFFT 比对（L-INS-i 模式适合 <200 条序列，精度最高）
mafft_cline = MafftCommandline(
    input="filtered_COI.fasta",
    localpair=True,    # L-INS-i: 局部比对 + 迭代
    maxiterate=1000,   # 最大迭代次数
    thread=-1,         # 自动检测 CPU 核数
)
stdout, stderr = mafft_cline()
with open("aligned_COI.fasta", "w") as f:
    f.write(stdout)
```

**Marker selection guide (aquatic organisms):**

| Marker | Applicable group | Typical length | Purpose |
|--------|------------------|----------------|---------|
| COI | Animals (fish, crustaceans, mollusks) | ~650 bp | Species identification, DNA barcoding |
| 18S rRNA | All organisms | ~1800 bp | Higher-level classification, deep evolution |
| 16S rRNA | Bacteria, archaea, mitochondria | ~500 bp | Microbial communities, population structure |
| ITS | Algae, fungi | variable | Within-species / close-species discrimination |
| cytb | Fish | ~1100 bp | Population genetics, species delimitation |
| 12S rRNA | Fish eDNA | ~170 bp | eDNA metabarcoding |

### Step 2: Model selection (ModelFinder)

```python
import subprocess

# IQ-TREE 2 内置 ModelFinder，自动选择最优替代模型
# -m MF：仅运行 ModelFinder，不建树
# -m MFP：ModelFinder + 建树（推荐）
cmd = [
    "iqtree2",
    "-s", "aligned_COI.fasta",      # 比对后的 FASTA
    "-m", "MFP",                     # ModelFinder Plus
    "--prefix", "coi_model_test",    # 输出前缀
    "-T", "AUTO",                    # 自动线程数
    "-B", "1000",                    # ultrafast bootstrap 重复数
]
subprocess.run(cmd, check=True)

# 输出文件：
# coi_model_test.iqtree  -> 包含最优模型信息
# coi_model_test.treefile -> 最优树（Newick 格式）
```

### Step 3: Tree building (IQ-TREE / RAxML / MrBayes)

```python
# --- IQ-TREE 2（最大似然法，推荐首选） ---
import subprocess

cmd_iqtree = [
    "iqtree2",
    "-s", "aligned_COI.fasta",
    "-m", "GTR+F+I+G4",          # 指定模型（或使用 MFP 自动选择）
    "-B", "1000",                 # ultrafast bootstrap
    "--prefix", "coi_iqtree",
    "-T", "AUTO",
]
subprocess.run(cmd_iqtree, check=True)

# --- RAxML-NG（适合大数据集） ---
cmd_raxml = [
    "raxml-ng",
    "--all",                       # ML 搜索 + bootstrap
    "--msa", "aligned_COI.fasta",
    "--model", "GTR+G",
    "--bs-trees", "1000",
    "--prefix", "coi_raxml",
    "--threads", "auto",
]
subprocess.run(cmd_raxml, check=True)
```

**Method selection guide:**

| Method | Tool | Applicable scenario | Data scale |
|--------|------|---------------------|-----------|
| Maximum likelihood (ML) | IQ-TREE 2 | Default first choice, balanced speed/accuracy | 10-10,000 sequences |
| Maximum likelihood (ML) | RAxML-NG | Very large datasets | >10,000 sequences |
| Bayesian inference (BI) | MrBayes | Posterior probability support needed | <1,000 sequences |

### Step 4: Tree manipulation (Bio.Phylo)

```python
from Bio import Phylo

# 读取 IQ-TREE 输出的树文件
tree = Phylo.read("coi_iqtree.treefile", "newick")

# 查看树的基本信息
print(f"终端节点数: {len(tree.get_terminals())}")
print(f"内部节点数: {len(tree.get_nonterminals())}")

# 设置外群并重根
# 例如以外群物种 Outgroup_species 重根
outgroup = tree.find_any(name="Outgroup_species")
tree.set_outgroup(outgroup)

# 提取子树：获取某个分类支的所有终端节点
clade = tree.common_ancestor(["Species_A", "Species_B", "Species_C"])
subtree_taxa = [tip.name for tip in clade.get_terminals()]
print(f"目标支包含 {len(subtree_taxa)} 个终端分类单元")

# 折叠低支持度的节点（bootstrap < 70 视为不可靠）
for node in tree.get_nonterminals():
    if node.confidence and node.confidence < 70:
        node.collapse()

# 保存处理后的树
Phylo.write(tree, "coi_rooted.tree", "newick")
```

### Step 5: Cryptic species complex analysis

Cryptic species are extremely common in aquatic invertebrates. The following is
a multi-gene joint analysis workflow:

```python
from Bio import SeqIO, AlignIO
from Bio.Align import MultipleSeqAlignment
import subprocess

# 多基因串联：将多个标记基因的比对结果合并
markers = ["COI", "18S", "16S", "cytb"]
combined = None

for marker in markers:
    aln = AlignIO.read(f"aligned_{marker}.fasta", "fasta")
    if combined is None:
        combined = aln
    else:
        # 确保序列 ID 一致后，水平拼接
        combined = combined + aln

# 写入串联比对文件
AlignIO.write(combined, "concatenated_alignment.fasta", "fasta")
print(f"串联比对总长度: {combined.get_alignment_length()} bp")

# Partition file：为每个标记指定独立的替代模型
# IQ-TREE 的 partition 文件格式
with open("partitions.nex", "w") as f:
    pos = 1
    for marker in markers:
        aln = AlignIO.read(f"aligned_{marker}.fasta", "fasta")
        length = aln.get_alignment_length()
        f.write(f"DNA, {marker} = {pos}-{pos + length - 1}\n")
        pos += length

# 使用 partition 模型建树
cmd = [
    "iqtree2",
    "-s", "concatenated_alignment.fasta",
    "-p", "partitions.nex",           # partition 文件
    "-m", "MFP+MERGE",                # 自动选择 + 合并相似 partition
    "-B", "1000",
    "--prefix", "multi_gene_tree",
    "-T", "AUTO",
]
subprocess.run(cmd, check=True)
```

## Common Pitfalls

1. **Building trees from poor alignments** → always remove hypervariable/gap regions with Gblocks/trimAl: `trimal -in aligned.fasta -out trimmed.fasta -automated1`
2. **Insufficient bootstrap support** → at least 1000 ultrafast bootstrap replicates; increase to 5000 if values are low
3. **Inappropriate outgroup** → the outgroup should be sister to the ingroup; too-distant outgroups cause long-branch attraction (LBA)
4. **COI pseudogenes (numts)** → nuclear mitochondrial pseudogenes produce wrong topologies; verify via amino acid translation: no premature stop codons
5. **Multi-gene concatenation ignoring gene tree conflict** → if topologies conflict strongly between genes (detect with IQ-TREE `--gcf`), switch to coalescent methods (ASTRAL)
6. **Sequences too short (<200 bp)** → insufficient informative sites, universally low bootstrap; consider merging markers or using longer fragments
7. **MrBayes not converged** → check ASDSF < 0.01 and PSRF near 1.0; increase generations if not converged

## Verification Checklist

- [ ] Sequence alignment complete; `aligned_*.fasta` generated with no all-gap columns
- [ ] ModelFinder run; the best model recorded in the `.iqtree` file
- [ ] Tree file (`.treefile` / `.tre`) generated and valid Newick format
- [ ] Bootstrap values annotated on internal nodes
- [ ] Outgroup rerooting done; tree topology reasonable
- [ ] Partition file format correct in cryptic species analysis
- [ ] Terminal taxon names match sequence IDs in the original FASTA
- [ ] For Bayesian analysis: ASDSF < 0.01 and ESS > 200
