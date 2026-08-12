---
name: etetoolkit
description: >
  Use when visualizing, annotating, comparing, or rendering phylogenetic trees
  with ETE Toolkit. Covers TreeNode manipulation, TreeStyle/NodeStyle
  customization, face-based annotation (TextFace, AttrFace, SeqMotifFace),
  color-coding by taxonomy or ecological traits, and publication-ready figure
  export (PDF/SVG/PNG). Optimized for large aquatic species phylogenies (100+
  taxa) with habitat, salinity, and depth annotations.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [ete3, tree-visualization, phylogenetics, annotation, aquatic-biology]
    related_skills: [phylogenetics, biopython, matplotlib]
---

# ETE Toolkit: Phylogenetic Tree Visualization & Annotation

## Overview

ETE Toolkit is a Python framework for phylogenetic tree visualization and
annotation, supporting rich graphical annotation and publication-grade output.

| Module | Core class/method | Purpose |
|--------|-------------------|---------|
| Tree manipulation | `TreeNode` | read, write, search, reroot, collapse |
| Global style | `TreeStyle` | tree layout, legend, scale bar |
| Node style | `NodeStyle` | node color, shape, size |
| Annotation panels | `TextFace`, `AttrFace`, `ImgFace` | text, attribute, image annotation |
| Sequence features | `SeqMotifFace`, `SequenceFace` | domain, motif visualization |
| Tree comparison | `Tree.compare()`, `robinson_foulds()` | topology difference quantification |

**Core scenarios:**
- Visualization of large aquatic phylogenetic trees (100+ taxa)
- Coloring by taxonomy (phylum/class/order)
- Ecological trait annotation (habitat, salinity tolerance, depth distribution)
- Publication-grade figure export (PDF / SVG / PNG, 300+ dpi)
- Topology comparison of multiple trees

## When to Use

- Rendering phylogenetic trees as publication-quality figures
- Coloring and annotating tree nodes by taxonomic group or ecological trait
- Adding multi-column annotation panels to trees (heatmaps, bar charts, text labels)
- Comparing topology differences across trees (Robinson-Foulds distance)
- Reading and manipulating tree structures from Newick / Nexus / ETE formats

**Not suitable for:**
- Tree building itself (use the `phylogenetics` skill to call IQ-TREE/RAxML/MrBayes)
- Sequence alignment and molecular barcoding (use `biopython` / `phylogenetics`)
- Alpha/Beta diversity statistical tests (use the `scikit-bio` skill)
- Interactive web visualization (consider ETE webplugin or iTOL)

## Installation

```bash
# 基础安装
pip install ete3

# GUI 渲染依赖（用于 .show() 和 .render() 中的 Qt 后端）
pip install PyQt5

# 无头服务器（无 X11 环境）下渲染，需要 Xvfb
# Ubuntu/Debian:
sudo apt-get install xvfb
# CentOS/RHEL:
sudo yum install xorg-x11-server-Xvfb

# macOS 无额外依赖，PyQt5 通过 pip 自动安装 Qt
```

**Notes:**
- ETE3 `.render()` needs an `xvfb-run` wrapper on GUI-less servers
- PyQt5 can conflict with some conda environments; prefer pip installation
- `.show()` needs a desktop environment; use `.render()` to export files on servers

## Workflow

### Basics: loading and inspecting a tree

```python
from ete3 import Tree

# 从 Newick 文件加载树（IQ-TREE 或 RAxML 输出）
t = Tree("coi_iqtree.treefile", format=1)
# format=1: 内部节点名 + 分支长度
# format=0: 仅分支长度
# format=8: 仅内部节点名

# 基本属性查看
print(f"终端节点数: {len(t.get_leaves())}")
print(f"树高: {t.get_farthest_leaf()[1]:.4f}")

# 按名称搜索节点
node = t.search_nodes(name="Penaeus_monodon")[0]
print(f"节点到根的距离: {node.get_distance(t):.4f}")
```

### Coloring by taxonomy

```python
from ete3 import Tree, NodeStyle, TreeStyle, TextFace, AttrFace

t = Tree("fish_phylogeny.treefile", format=1)

# 分类学着色映射
taxon_colors = {
    "Actinopterygii": "#1f77b4",
    "Chondrichthyes":  "#ff7f0e",
    "Crustacea":       "#2ca02c",
    "Mollusca":        "#d62728",
    "Cnidaria":        "#9467bd",
    "Porifera":        "#8c564b",
    "Chlorophyta":     "#17becf",
    "Rhodophyta":      "#e377c2",
}

# 样本到门/纲的映射（从外部文件读取或手动定义）
sample_taxonomy = {
    "Danio_rerio": "Actinopterygii",
    "Oreochromis_niloticus": "Actinopterygii",
    "Penaeus_monodon": "Crustacea",
    "Litopenaeus_vannamei": "Crustacea",
    "Crassostrea_gigas": "Mollusca",
    "Haliotis_rubra": "Mollusca",
}

# 对每个终端节点着色
for leaf in t.get_leaves():
    taxon = sample_taxonomy.get(leaf.name, "Unknown")
    color = taxon_colors.get(taxon, "#999999")  # 未知类群用灰色

    style = NodeStyle()
    style["fgcolor"] = color
    style["size"] = 8
    style["hz_line_width"] = 2
    style["hz_line_color"] = color
    leaf.set_style(style)
```

### Ecological trait annotation (multi-column panels)

```python
from ete3 import Tree, NodeStyle, TreeStyle, TextFace, AttrFace, faces

t = Tree("aquatic_community.treefile", format=1)

# 生态特征数据（栖息地、盐度耐受、深度范围）
eco_data = {
    "Salmo_salar":      {"habitat": "淡水/海水", "salinity": "广盐性", "depth": "0-200m"},
    "Oncorhynchus_mykiss": {"habitat": "淡水", "salinity": "狭盐性-淡水", "depth": "0-50m"},
    "Penaeus_monodon":  {"habitat": "海水", "salinity": "广盐性", "depth": "0-100m"},
    "Crassostrea_gigas": {"habitat": "潮间带", "salinity": "广盐性", "depth": "0-10m"},
    "Bathynomus_giganteus": {"habitat": "深海", "salinity": "狭盐性-海水", "depth": "1700-2500m"},
}

# 盐度到颜色的映射
salinity_colors = {
    "广盐性": "#2ca02c",
    "狭盐性-淡水": "#1f77b4",
    "狭盐性-海水": "#d62728",
}

# 为每个叶节点添加注释面板
for leaf in t.get_leaves():
    data = eco_data.get(leaf.name, {})

    # 第一列：栖息地文本
    habitat_face = TextFace(
        data.get("habitat", "N/A"),
        fsize=9,
        fgcolor="#333333",
    )
    leaf.add_face(habitat_face, column=0, position="aligned")

    # 第二列：盐度耐受（带颜色编码）
    salinity = data.get("salinity", "N/A")
    sal_face = TextFace(
        salinity,
        fsize=9,
        fgcolor=salinity_colors.get(salinity, "#999999"),
    )
    leaf.add_face(sal_face, column=1, position="aligned")

    # 第三列：深度范围
    depth_face = TextFace(
        data.get("depth", "N/A"),
        fsize=9,
        fgcolor="#555555",
    )
    leaf.add_face(depth_face, column=2, position="aligned")
```

### Global tree style and export

```python
from ete3 import TreeStyle

# 配置树的全局样式
ts = TreeStyle()
ts.show_leaf_name = False        # 不显示默认叶名（已用自定义 Face 替代）
ts.show_branch_length = True     # 显示分支长度
ts.show_branch_support = True    # 显示支持度（bootstrap / posterior prob）
ts.branch_vertical_margin = -5   # 分支间垂直间距

# 圆形布局（适合大型树 100+ taxa）
# ts.mode = "c"  # 取消注释以启用圆形布局

# 比例尺
ts.scale = 200                   # 像素 / 替代单位

# 标题
ts.title = TextFace("COI Phylogeny", fsize=16, fgcolor="#333333")

# 图例：分类群颜色
for taxon, color in taxon_colors.items():
    ts.legend.add_face(
        TextFace(f"  {taxon}", fsize=10, fgcolor=color),
        column=0,
    )
ts.legend_position = 4           # 右下角（1-左上 2-右上 3-左下 4-右下）

# 导出为出版级图形
# PDF（矢量图，适合期刊投稿）
t.render("phylogeny_aquatic.pdf", w=297, units="mm", tree_style=ts, dpi=300)

# SVG（矢量图，适合后期编辑）
t.render("phylogeny_aquatic.svg", w=297, units="mm", tree_style=ts)

# PNG（位图，适合 PPT 和预览）
t.render("phylogeny_aquatic.png", w=3000, units="px", tree_style=ts, dpi=300)
```

### Tree topology comparison

```python
from ete3 import Tree

# 加载两棵不同的树（例如 ML 树 vs BI 树）
tree_ml = Tree("iqtree_result.treefile", format=1)
tree_bi = Tree("mrbayes_result.t", format=1)

# Robinson-Foulds 距离（归一化）
rf_result = tree_ml.compare(tree_bi)
print(f"RF 距离: {rf_result['norm_rf']:.4f}")
print(f"共有分支数: {rf_result['ref_edges_in_source']}")
print(f"仅 ML 有的分支: {rf_result['source_edges_not_in_ref']}")
print(f"仅 BI 有的分支: {rf_result['ref_edges_not_in_source']}")

# 逐节点比较：使用汇总统计（跨版本稳定）
print(f"共有分支: {rf_result['ref_edges_in_source']}")
print(f"仅 ML 树: {rf_result['source_edges_not_in_ref']}")
print(f"仅 BI 树: {rf_result['ref_edges_not_in_source']}")
```

### Headless server rendering

```python
# 在无 GUI 的 HPC/服务器上，使用 xvfb-run 包装
# 命令行方式：
# xvfb-run -a python render_tree.py

# 或在 Python 中直接设置环境变量
import os
os.environ["QT_QPA_PLATFORM"] = "offscreen"

from ete3 import Tree, TreeStyle
t = Tree("my_tree.treefile", format=1)
ts = TreeStyle()
ts.show_leaf_name = True
# 使用 offscreen 模式不需要 X11
t.render("output.png", w=2000, units="px", tree_style=ts, dpi=300)
```

## Common Pitfalls

1. **Wrong format parameter** → IQ-TREE output uses `format=1` (with internal
   node names and branch lengths), Nexus uses `format=0`, plain Newick without
   node names uses `format=0`
2. **render crashes on servers without X11** → set `QT_QPA_PLATFORM=offscreen`
   or use `xvfb-run`
3. **Label overlap on 100+ taxa trees** → increase image width (`w=5000+`),
   decrease `fsize`, or switch to circular layout `ts.mode="c"`
4. **Missing legend after color coding** → add it manually with
   `ts.legend.add_face()`; it is not auto-generated
5. **add_face column is 0-based** → in multi-column annotation panels,
   column=0 is the column closest to the leaves
6. **PyQt5 conflicts with conda environments** → if conda installation fails,
   use `pip install PyQt5` and keep it in the same environment as ete3
7. **render units parameter** → `"px"` means pixels; `"mm"` / `"in"` mean
   physical sizes; mixing them produces abnormal output sizes
8. **Bootstrap values as percentages vs decimals** → IQ-TREE outputs the 0-100
   range, MrBayes outputs 0-1; unify the conversion before rendering

## Verification Checklist

- [ ] Tree file loads with `Tree()` without parse errors
- [ ] Terminal node count matches the original FASTA sequence count
- [ ] Taxonomic coloring covers all leaf nodes (unknown groups have a gray fallback)
- [ ] Ecological annotation panel column count matches the data field count
- [ ] Exported files (PDF/SVG/PNG) open normally without truncation
- [ ] PDF is vector format (no loss when zooming)
- [ ] Resolution >= 300 dpi (journal requirement)
- [ ] RF distance of tree comparison within a reasonable range (0=identical, 1=completely different)
- [ ] Headless server rendering verified with `QT_QPA_PLATFORM=offscreen`
