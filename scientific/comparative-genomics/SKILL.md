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
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [comparative-genomics, orthofinder, cafe, mcscanx, synteny, gene-family, ortholog]
    related_skills: [biopython, busco-assessment, phylogenetics, polars, sequence-alignment]
---

# Comparative Genomics: Orthologs, Gene Families & Synteny

## Overview

比较基因组学技能，覆盖从蛋白质序列到直系同源推断、基因家族演化、共线性分析与全基因组
复制检测的完整流程。

| Step | 操作 | 工具 | 输出 |
|------|------|------|------|
| 1 | All-vs-all 蛋白比对 | DIAMOND blastp | blastp 结果文件 |
| 2 | 直系同源群推断 | OrthoFinder | Orthogroups + gene trees |
| 3 | 基因家族演化 | CAFE | 扩张/收缩基因家族列表 |
| 4 | 共线性检测 | MCScanX (Python) | collinear blocks |
| 5 | 共线性可视化 | JCVI | dotplot / dual synteny plot |
| 6 | WGD 检测 | wgd v2 / PAML | Ks 分布图 |

**核心场景：**
- 多物种直系同源基因鉴定与功能转移注释
- 基因家族在特定谱系中的扩张/收缩分析
- 染色体级别的共线性/synteny 比较
- 全基因组复制（WGD）事件的检测与定年
- 基因重复模式（串联重复、片段重复、WGD 来源）分类

**Decision routing:**

| Question | Tool |
|----------|------|
| Ortholog identification | OrthoFinder |
| Gene family evolution | CAFE (needs ultrametric tree + OrthoFinder output) |
| Synteny / collinearity | MCScanX + JCVI |
| WGD detection | Ks distribution (wgd v2 or PAML) |
| Gene duplication dating | OrthoFinder `--gene-duplication` |

## When to Use

- 需要鉴定多个物种间的直系同源基因（ortholog）和旁系同源基因（paralog）
- 需要分析基因家族在特定演化谱系中的扩张与收缩
- 需要进行基因组间的共线性（synteny/collinearity）检测与可视化
- 需要检测全基因组复制（WGD）事件，通过 Ks 分布推断重复时间
- 非模式物种仅有预测蛋白，需要引入多个参考物种进行有意义的比较

**不适用于：**
- 单物种的基因注释与功能预测（使用 `biopython` skill）
- 系统发育树构建与物种界定（使用 `phylogenetics` skill）
- 基因组组装质量评估（使用 `busco-assessment` skill）
- 大规模表格数据的处理与整合（使用 `polars` skill）

## Installation

### Conda 环境（推荐）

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

> 所有核心依赖统一通过 bioconda + conda-forge 安装；仅 JCVI 使用 pip。
> 避免在 conda 环境中混用 pip 安装其他包，防止依赖冲突。

### 关键工具验证

```bash
orthofinder --help        # OrthoFinder >= 2.5
diamond version            # DIAMOND >= 2.0
cafe --version             # CAFE >= 5
python -m jcvi --help      # JCVI (MCScanX Python port)
wgd --help                 # wgd v2 (可选，用于 Ks 分析)
```

**注意事项：**
- DIAMOND 比 NCBI blastp 快 500-20,000 倍，敏感度相当，大规模分析首选
- CAFE 5 需要超度量树（ultrametric tree），可用 `r8s` 或 `treePL` 从 ML 树转换
- JCVI 同时集成了 MCScanX 的 Python 实现，无需单独安装 C++ 版 MCScanX
- wgd v2 用于 Ks 分布分析，可选安装：`pip install wgd`

## Workflow

### Step 1: All-vs-all 蛋白比对（DIAMOND）— 独立分析或 MCScanX 输入

进行独立的蛋白同源比对，用于后续 MCScanX 共线性分析。
注意：OrthoFinder（Step 2）会在内部自动执行 all-vs-all 搜索，不需要外部 DIAMOND 输入。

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

### Step 2: OrthoFinder 直系同源群推断

OrthoFinder 自动完成：蛋白聚类 -> 基因树推断 -> 物种树推断 -> 基因重复定年。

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

**OrthoFinder 输出解读：**

| 输出文件 | 用途 |
|----------|------|
| `Orthogroups.tsv` | 直系同源群成员列表，用于功能注释转移 |
| `Orthogroups.GeneCount.tsv` | 各物种在每个 OG 中的基因数，CAFE 的输入 |
| `SpeciesTree_rooted.txt` | 推断的物种树，可用于 CAFE 分析 |
| `Duplication_Events.tsv` | 每个重复事件的类型（WGD / 串联 / 散在） |
| `Statistics_Overall.tsv` | 整体统计摘要（OG 数、单拷贝数等） |

### Step 3: 基因家族扩张/收缩分析（CAFE）

CAFE 需要两个输入：(1) 超度量树（ultrametric tree）；(2) 基因家族计数矩阵。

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

**CAFE 结果解读：**

- 关注 `rapid` 列标记为 `1` 的基因家族——这些是在特定谱系上显著扩张或收缩的家族
- lambda 值代表基因家族的出生-死亡速率；值越大说明家族演化越剧烈
- 多 lambda 模型（`-k 2`）可以区分快速 vs 慢速演化的家族类群

### Step 4: 共线性检测（MCScanX via JCVI）

JCVI 集成了 MCScanX 的 Python 实现，用于检测基因组间的共线性 block。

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

### Step 5: 共线性可视化（JCVI）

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

### Step 6: WGD 检测 -- Ks 分布分析

Ks（同义替换率）分布可揭示古代 WGD 事件。Ks 峰值对应重复事件的时间。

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

**Ks 分布解读：**
- Ks < 0.5：近期重复事件（可能为串联重复或近期 WGD）
- Ks 0.5 - 2.0：中等年龄的重复事件
- Ks > 2.0：古老重复事件，同义位点可能已饱和
- 明显峰值通常对应 WGD 事件；连续分布无明显峰值则无近期 WGD
- 不同物种间比较时注意分子钟速率差异

## Common Pitfalls

1. **蛋白序列 ID 不一致** -> OrthoFinder 和 MCScanX 要求 FASTA header 中的 ID
   与 GFF/BED 中的基因 ID 完全匹配；提前统一 ID 命名，去除版本后缀（如 `.1`）

2. **DIAMOND 比对过于宽松** -> `--max-target-seqs` 设太低会丢失有效 hit，OrthoFinder
   推荐 >= 500；`--evalue` 设太严格（如 1e-20）可能过滤掉远缘 ortholog

3. **CAFE 输入树不是超度量树** -> 必须使用 r8s 或 treePL 将 ML 树转为 ultrametric；
   非超度量树会导致 CAFE 运行失败或结果不可靠

4. **CAFE 基因家族计数包含过大/过小家族** -> 过滤掉基因数 > 100 的超大家族（可能为
   注释错误）和总基因数 < 10 的家族（统计信号不足）

5. **MCScanX 共线性 anchor 数过少** -> 可能是 GFF 中基因顺序不正确，或 last 比对
   的 `--cscore` 阈值太严；尝试降低 `--cscore` 到 0.7

6. **JCVI dotplot 染色体名不匹配** -> `.bed` 文件中的 seqid 必须与 `.anchors` 中
   的一致；常见问题：`Chr1` vs `chr1` vs `1`

7. **Ks 分布出现多峰但无法解释** -> 串联重复和 WGD 来源的 paralog 混合导致多峰；
   使用 `wgd` 的 `--one_v_one` 参数或按重复类型分开分析

8. **非模式物种缺少参考基因组** -> 仅有预测蛋白时，应引入 2-3 个近缘模式物种作为
   参考（如虾类研究加入 Daphnia + Drosophila + Tribolium），否则 orthogroup 推断
   和 synteny 分析缺乏锚点

## Verification Checklist

- [ ] All-vs-all DIAMOND blastp 完成，输出文件大小合理（非空且 > 1 MB）
- [ ] OrthoFinder 运行完毕，`Orthogroups.tsv` 中 orthogroup 数量合理（通常数千个）
- [ ] OrthoFinder 的 `Statistics_Overall.tsv` 中单拷贝 orthogroup 比例 > 50%
- [ ] 物种树（`SpeciesTree_rooted.txt`）拓扑与已知分类关系一致
- [ ] CAFE 输入为超度量树（叶节点到根等距）
- [ ] CAFE 输出的显著扩张/收缩家族已按 p-value < 0.05 筛选
- [ ] MCScanX 的 `.anchors` 文件包含足够数量的共线性 anchor（通常 > 1000）
- [ ] JCVI dotplot 图中对角线共线性信号清晰可见
- [ ] Ks 分布图已生成，峰值位置与文献中已知的 WGD 事件对照一致
- [ ] 所有输出文件（PDF/TXT/TSV）已保存且可正常打开
