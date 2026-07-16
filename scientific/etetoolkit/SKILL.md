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
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [ete3, tree-visualization, phylogenetics, annotation, aquatic-biology]
    related_skills: [phylogenetics, biopython, matplotlib]
---

# ETE Toolkit: Phylogenetic Tree Visualization & Annotation

## Overview

ETE Toolkit 是系统发育树可视化和注释的 Python 框架，支持丰富的图形标注与出版级输出。

| 功能模块 | 核心类/方法 | 用途 |
|---------|------------|------|
| 树结构操控 | `TreeNode` | 读、写、搜索、重根、折叠 |
| 全局样式 | `TreeStyle` | 树形布局、图例、比例尺 |
| 节点样式 | `NodeStyle` | 节点颜色、形状、大小 |
| 注释面板 | `TextFace`, `AttrFace`, `ImgFace` | 文本、属性、图像标注 |
| 序列特征 | `SeqMotifFace`, `SequenceFace` | 结构域、motif 可视化 |
| 树比较 | `Tree.compare()`, `robinson_foulds()` | 拓扑差异量化 |

**核心场景：**
- 大型水生生物系统发育树的可视化（100+ 分类单元）
- 按分类学（门/纲/目）着色
- 生态特征注释（栖息地、盐度耐受性、水深分布）
- 出版级图形导出（PDF / SVG / PNG，300+ dpi）
- 多棵树的拓扑比较

## When to Use

- 需要将系统发育树渲染为出版质量的图形
- 对树节点按分类群或生态特征着色注释
- 在树上添加多列注释面板（热图、条形图、文本标签）
- 比较多棵树的拓扑差异（Robinson-Foulds 距离）
- 从 Newick / Nexus / ETE 格式读取并操控树结构

**不适用于：**
- 建树本身（使用 `phylogenetics` skill 调用 IQ-TREE/RAxML/MrBayes）
- 序列比对和分子条形码分析（使用 `biopython` / `phylogenetics`）
- Alpha/Beta 多样性统计检验（使用 `scikit-bio` skill）
- 交互式 Web 可视化（考虑 ETE 的 webplugin 或 iTOL）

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

**注意事项：**
- ETE3 的 `.render()` 在无 GUI 的服务器上需要 `xvfb-run` 包装
- PyQt5 与某些 conda 环境可能冲突，优先用 pip 安装
- `.show()` 方法需要桌面环境，服务器上使用 `.render()` 导出文件

## Workflow

### 基础：加载树并查看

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

### 按分类学着色

```python
from ete3 import Tree, NodeStyle, TreeStyle, TextFace, AttrFace

t = Tree("fish_phylogeny.treefile", format=1)

# 分类学映射表（水生生物常见类群）
taxon_colors = {
    "Actinopterygii": "#1f77b4",   # 辐鳍鱼类 - 蓝色
    "Chondrichthyes":  "#ff7f0e",   # 软骨鱼类 - 橙色
    "Crustacea":       "#2ca02c",   # 甲壳类 - 绿色
    "Mollusca":        "#d62728",   # 软体动物 - 红色
    "Cnidaria":        "#9467bd",   # 刺胞动物 - 紫色
    "Porifera":        "#8c564b",   # 多孔动物 - 棕色
    "Chlorophyta":     "#17becf",   # 绿藻门 - 青色
    "Rhodophyta":      "#e377c2",   # 红藻门 - 粉色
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

### 生态特征注释（多列面板）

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

### 树的全局样式与导出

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
ts.title.add_face(
    TextFace("水生生物 COI 系统发育树", fsize=16, fgcolor="#333333"),
    column=0,
)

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

### 树的拓扑比较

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

# 逐节点比较：列出冲突的节点
for node_name, info in rf_result["source_edges"].items():
    if node_name in rf_result["ref_edges"]:
        print(f"  一致: {node_name}")
    else:
        print(f"  冲突: {node_name}（仅存在于 ML 树）")
```

### 无头服务器渲染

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

1. **format 参数选错** → IQ-TREE 输出用 `format=1`（含内部节点名和分支长度），Nexus 用 `format=0`，纯 Newick 无节点名用 `format=0`
2. **服务器无 X11 导致 render 崩溃** → 设置 `QT_QPA_PLATFORM=offscreen` 或使用 `xvfb-run`
3. **100+ taxa 的树标签重叠** → 增大图片宽度（`w=5000+`）、减小 `fsize`、或切换圆形布局 `ts.mode="c"`
4. **颜色编码后图例缺失** → 手动用 `ts.legend.add_face()` 添加图例，不会自动生成
5. **add_face 的 column 参数从 0 开始** → 多列注释面板中 column=0 是最靠近叶节点的列
6. **PyQt5 与 conda 环境冲突** → 若 conda 安装失败，用 `pip install PyQt5` 并确保与 ete3 在同一环境
7. **render 的 units 参数** → `"px"` 表示像素，`"mm"` / `"in"` 表示物理尺寸，混用会导致输出尺寸异常
8. **bootstrap 值显示为百分数 vs 小数** → IQ-TREE 输出 0-100 范围，MrBayes 输出 0-1 范围，渲染前统一转换

## Verification Checklist

- [ ] 树文件可被 `Tree()` 正常加载，无解析错误
- [ ] 终端节点数与原始 FASTA 序列数一致
- [ ] 分类学着色覆盖所有叶节点（未知类群有灰色兜底）
- [ ] 生态注释面板列数与数据字段数匹配
- [ ] 导出文件（PDF/SVG/PNG）可正常打开且无截断
- [ ] PDF 为矢量格式（放大不失真）
- [ ] 分辨率 ≥ 300 dpi（期刊要求）
- [ ] 树比较的 RF 距离在合理范围（0=完全一致，1=完全不同）
- [ ] 无头服务器渲染已通过 `QT_QPA_PLATFORM=offscreen` 验证
