---
name: phylogenetics
description: >
  Use when building phylogenetic trees for aquatic organisms: molecular barcoding
  (COI/18S/16S), multi-gene phylogenies, cryptic species delimitation, and
  species identification. Covers alignment (MAFFT/MUSCLE), model selection
  (ModelFinder), tree inference (IQ-TREE/RAxML/MrBayes), bootstrap support,
  and Bio.Phylo manipulation for tree I/O and topology operations.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [phylogenetics, molecular-barcoding, tree-building, aquatic-biology, species-delimitation]
    related_skills: [biopython, etetoolkit, scikit-bio, metagenomics, comparative-genomics, sequence-alignment, mitogenome-assembly]
---

# Phylogenetics: Aquatic Organism Tree Building & Species Delimitation

## Overview

水生生物系统发育分析技能，涵盖从序列比对到建树的完整流程。

| Step | 操作 | 工具 | 输出 |
|------|------|------|------|
| 1 | 序列比对 | MAFFT / MUSCLE | aligned FASTA |
| 2 | 模型选择 | ModelFinder (IQ-TREE) | best-fit model |
| 3 | 建树 | IQ-TREE / RAxML / MrBayes | tree file (Newick/Nexus) |
| 4 | 支持度评估 | ultrafast bootstrap / posterior prob | annotated tree |
| 5 | 树的操控与可视化 | Bio.Phylo / ETE3 | 出版级图形 |

**核心场景：**
- 分子条形码（COI、18S、16S）用于水生物种鉴定
- 隐蔽种复合体分析（海洋无脊椎动物中普遍存在）
- 多基因系统发育（串联 vs 溯祖方法）
- 物种界定（species delimitation）
- 环境 DNA (eDNA) 序列的系统发育归属

## When to Use

- 需要对水生生物（鱼类、甲壳类、软体动物、藻类、海洋无脊椎动物）构建系统发育树
- 分子条形码序列的物种鉴定（BOLD/GenBank 比对后建树）
- 隐蔽种复合体的系统发育分析
- 多基因联合分析或溯祖树推断
- 需要对 Newick/Nexus 树文件进行 Python 操控（重根、折叠、提取子树）

**不适用于：**
- 树的可视化与注释（使用 `etetoolkit` skill）
- Alpha/Beta 多样性分析与排序（使用 `scikit-bio` skill）
- 序列格式的批量解析（使用 `biopython` skill）
- 群体遗传学分析（Fst、STRUCTURE 等）

## Installation

### Conda 环境（推荐）

```bash
mamba create -n phylogenetics -y \
  -c bioconda -c conda-forge \
  biopython ete3 \
  mafft muscle iqtree raxml-ng mrbayes modeltest-ng
mamba activate phylogenetics
```

> 所有依赖统一通过 bioconda + conda-forge 安装，避免 conda/pip 混用导致依赖冲突。

### 备选：仅 pip 环境

```bash
pip install biopython ete3
# 外部工具（MAFFT、IQ-TREE、RAxML、MrBayes）需另行安装（apt/homebrew/brew）
```

**注意事项：**
- MAFFT 对大数据集（>10,000 序列）推荐使用 `--parttree` 模式
- IQ-TREE 2 已集成 ModelFinder，无需单独安装
- MrBayes 需要 MPI 版本才能并行运算：`conda install -c bioconda mrbayes=mpi`

## Workflow

### Step 1: 序列准备与比对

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

**标记基因选择指南（水生生物）：**

| 标记 | 适用类群 | 典型长度 | 用途 |
|------|---------|---------|------|
| COI | 动物（鱼、甲壳、软体） | ~650 bp | 物种鉴定、DNA barcoding |
| 18S rRNA | 全生物 | ~1800 bp | 高阶分类、深层进化 |
| 16S rRNA | 细菌、古菌、线粒体 | ~500 bp | 微生物群落、种群结构 |
| ITS | 藻类、真菌 | 可变 | 种内/近缘种区分 |
| cytb | 鱼类 | ~1100 bp | 种群遗传、物种界定 |
| 12S rRNA | 鱼类 eDNA | ~170 bp | eDNA 宏条形码 |

### Step 2: 模型选择（ModelFinder）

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

### Step 3: 建树（IQ-TREE / RAxML / MrBayes）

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

**方法选择指南：**

| 方法 | 工具 | 适用场景 | 数据规模 |
|------|------|---------|---------|
| 最大似然 (ML) | IQ-TREE 2 | 默认首选，速度与精度平衡 | 10-10,000 序列 |
| 最大似然 (ML) | RAxML-NG | 超大数据集 | >10,000 序列 |
| 贝叶斯推断 (BI) | MrBayes | 需要后验概率支持 | <1,000 序列 |

### Step 4: 树的操控（Bio.Phylo）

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

### Step 5: 隐蔽种复合体分析

水生无脊椎动物中隐蔽种（cryptic species）极为常见。以下为多基因联合分析流程：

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

1. **比对质量差直接建树** → 必须用 Gblocks/trimAl 去除比对中的高变区gap位点，`trimal -in aligned.fasta -out trimmed.fasta -automated1`
2. **bootstrap 值不足** → ultrafast bootstrap 至少 1000 次；若值偏低，增加至 5000 次
3. **外群选择不当** → 外群应与内群为姐妹群关系，距离太远会导致长枝吸引 (LBA)
4. **COI 假基因（numts）** → 核内线粒体假基因会导致错误拓扑，使用氨基酸翻译验证：无提前终止密码子
5. **多基因串联忽略基因树冲突** → 若基因间拓扑严重冲突（用 IQ-TREE 的 `--gcf` 检测），应改用溯祖方法（ASTRAL）
6. **序列过短（<200 bp）** → 信息位点不足，bootstrap 普遍偏低，考虑合并标记或换用更长片段
7. **MrBayes 未收敛** → 检查 ASDSF 值 < 0.01，PSRF 接近 1.0；未收敛则增加代数

## Verification Checklist

- [ ] 序列比对完成，`aligned_*.fasta` 已生成且无全 gap 列
- [ ] ModelFinder 已运行，最优模型记录在 `.iqtree` 文件中
- [ ] 树文件（`.treefile` / `.tre`）已生成且为有效 Newick 格式
- [ ] Bootstrap 值已标注在树的内部节点上
- [ ] 外群重根已完成，树的拓扑结构合理
- [ ] 隐蔽种分析中 partition 文件格式正确
- [ ] 终端分类单元名称与原始 FASTA 中的序列 ID 一致
- [ ] 若使用贝叶斯法，ASDSF < 0.01 且 ESS > 200
