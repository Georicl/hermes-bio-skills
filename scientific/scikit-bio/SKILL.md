---
name: scikit-bio
description: >
  Use when computing ecological diversity metrics and statistical tests for
  aquatic communities: alpha diversity (Shannon, Simpson, Chao1, Faith's PD),
  beta diversity (Bray-Curtis, UniFrac, Jaccard), ordination (PCoA, NMDS),
  and hypothesis testing (PERMANOVA, ANOSIM, Mantel). Covers aquatic microbiome
  (gut, water, biofilm), eDNA community analysis, and habitat gradient studies.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [scikit-bio, diversity, beta-diversity, ordination, permanova, aquatic-ecology, edna]
    related_skills: [biopython, phylogenetics, polars, seaborn, matplotlib, metagenomics]
---

# scikit-bio: Aquatic Community Diversity & Statistical Analysis

## Overview

scikit-bio 提供生态学多样性分析的完整工具链，适用于生物群落的 Alpha/Beta 多样性计算、排序和统计检验。

| 分析类型 | 方法 | 核心函数 |
|---------|------|---------|
| Alpha 多样性 | Shannon, Simpson, Chao1, Faith's PD | `skbio.diversity.alpha_diversity()` |
| Beta 多样性 | Bray-Curtis, UniFrac, Jaccard | `skbio.diversity.beta_diversity()` |
| 排序 | PCoA, NMDS | `skbio.stats.ordination.pcoa()` / `skbio.stats.ordination.nmds()` |
| 统计检验 | PERMANOVA, ANOSIM, Mantel | `skbio.stats.distance.permanova()` 等 |
| 序列处理 | 比对、DistanceMatrix | `skbio.alignment`, `skbio.DistanceMatrix` |

**核心场景：**
- 水生微生物组分析（肠道、水柱、生物膜）
- eDNA 群落组成分析
- Beta 多样性的栖息地梯度比较（淡水 vs 海水、水深梯度）
- 季节性变化分析
- 环境因子与群落结构的相关性（Mantel test）

## When to Use

- 需要对水生生物群落进行 Alpha/Beta 多样性计算
- 基于 OTU/ASV 丰度表计算群落距离矩阵
- 使用 PCoA / NMDS 进行群落结构的降维可视化
- 用 PERMANOVA / ANOSIM 检验不同栖息地的群落差异显著性
- 用 Mantel test 分析群落距离与地理/环境距离的相关性
- 需要 Faith's Phylogenetic Diversity（需要系统发育树输入）

**不适用于：**
- 系统发育树构建（使用 `phylogenetics` skill）
- 树的可视化与注释（使用 `etetoolkit` skill）
- 序列质控和 OTU 聚类上游流程（使用 QIIME2 / DADA2）
- 大规模基因组变异分析（使用 `biopython` / `pysam`）
- 需要交互式仪表盘展示（使用 `polars` + `seaborn` 组合）

## Installation

```bash
# 核心安装
pip install scikit-bio

# 推荐配套安装（数据处理 + 可视化）
pip install pandas numpy matplotlib seaborn

# 可选：polars 用于大规模 OTU 表的高性能处理
pip install polars

# 可选：scipy 用于额外的统计检验
pip install scipy
```

**注意事项：**
- scikit-bio 要求 NumPy >= 1.17，建议用最新稳定版
- Faith's PD 计算需要 Newick 格式的系统发育树
- 大型 OTU 表（>10,000 features）建议先用 polars 做预过滤

## Workflow

### Step 1: 数据准备

```python
import numpy as np
import pandas as pd
from skbio import TreeNode
from skbio.diversity import alpha_diversity, beta_diversity
from skbio.stats.ordination import pcoa
from skbio.stats.distance import permanova, anosim, mantel, DistanceMatrix

# OTU/ASV 丰度表（行=样本，列=OTU）
# 来源：QIIME2 导出的 feature-table.biom 或 CSV
otu_table = pd.read_csv("aquatic_otu_table.csv", index_col=0)
print(f"样本数: {otu_table.shape[0]}, OTU 数: {otu_table.shape[1]}")

# 样本元数据（栖息地、季节、盐度等）
metadata = pd.read_csv("sample_metadata.csv", index_col=0)
print(f"栖息地类型: {metadata['habitat'].unique()}")

# 系统发育树（用于 UniFrac 和 Faith's PD）
tree = TreeNode.read("rep_seqs_tree.nwk")

# 确保 OTU 表与元数据的样本顺序一致
common_samples = otu_table.index.intersection(metadata.index)
otu_table = otu_table.loc[common_samples]
metadata = metadata.loc[common_samples]
```

### Step 2: Alpha 多样性

```python
from skbio.diversity import alpha_diversity

# 提取丰度矩阵和样本 ID
counts = otu_table.values
sample_ids = otu_table.index.tolist()

# Shannon 指数（衡量群落多样性和均匀度）
shannon = alpha_diversity("shannon", counts, sample_ids)
print("Shannon 指数:")
print(shannon.describe())

# Simpson 指数（对优势种更敏感）
simpson = alpha_diversity("simpson", counts, sample_ids)

# Chao1 估计量（考虑未观测到的稀有物种）
chao1 = alpha_diversity("chao1", counts, sample_ids)

# 汇总到元数据 DataFrame 用于下游统计
metadata["shannon"] = shannon.values
metadata["simpson"] = simpson.values
metadata["chao1"] = chao1.values

# Faith's Phylogenetic Diversity（需要系统发育树）
# 注意：OTU 表列顺序必须与树的 tip 顺序一致
tree_tip_ids = [tip.name for tip in tree.tips()]
counts_reordered = otu_table[tree_tip_ids].values
faith_pd = alpha_diversity(
    "faith_pd",
    counts_reordered,
    sample_ids,
    tree=tree,
)
metadata["faith_pd"] = faith_pd.values

# 按栖息地分组比较 Alpha 多样性
for habitat in metadata["habitat"].unique():
    subset = metadata[metadata["habitat"] == habitat]["shannon"]
    print(f"{habitat}: mean Shannon = {subset.mean():.3f} (n={len(subset)})")
```

### Step 3: Beta 多样性

```python
from skbio.diversity import beta_diversity
from skbio.stats.distance import permanova, anosim

# Bray-Curtis 距离矩阵（最常用的群落组成距离）
bc_dm = beta_diversity(
    "braycurtis",
    counts,
    sample_ids,
)
print(f"Bray-Curtis 距离矩阵: {bc_dm.shape[0]} x {bc_dm.shape[1]}")

# Weighted UniFrac（考虑物种相对丰度和系统发育关系）
wuf_dm = beta_diversity(
    "weighted_unifrac",
    counts,
    sample_ids,
    tree=tree,
    otu_ids=otu_table.columns.tolist(),
)

# Unweighted UniFrac（仅考虑物种有无，对稀有物种更敏感）
uuf_dm = beta_diversity(
    "unweighted_unifrac",
    counts,
    sample_ids,
    tree=tree,
    otu_ids=otu_table.columns.tolist(),
)

# Jaccard 距离（纯存在/缺失数据）
jaccard_dm = beta_diversity(
    "jaccard",
    (counts > 0).astype(int),  # 转为 presence/absence
    sample_ids,
)
```

### Step 4: 统计检验（PERMANOVA / ANOSIM）

```python
from skbio.stats.distance import permanova, anosim

# PERMANOVA：检验不同栖息地的群落组成是否有显著差异
# 类似方差分析，但基于距离矩阵
perm_result = permanova(bc_dm, metadata, column="habitat", permutations=999)
print("PERMANOVA 结果:")
print(f"  伪 F 值: {perm_result['test statistic']:.4f}")
print(f"  p 值: {perm_result['p-value']:.4f}")
print(f"  排列次数: {perm_result['number of permutations']}")

# ANOSIM：基于秩的替代方法（对异常值更稳健）
anosim_result = anosim(bc_dm, metadata, column="habitat", permutations=999)
print(f"\nANOSIM R 值: {anosim_result['test statistic']:.4f}")
print(f"ANOSIM p 值: {anosim_result['p-value']:.4f}")

# 季节变化的 PERMANOVA（检验时间效应）
if "season" in metadata.columns:
    season_perm = permanova(bc_dm, metadata, column="season", permutations=999)
    print(f"\n季节效应: F={season_perm['test statistic']:.4f}, "
          f"p={season_perm['p-value']:.4f}")

# 双因素 PERMANOVA（栖息地 x 季节的交互效应）
metadata["habitat_season"] = (
    metadata["habitat"].astype(str) + "_" + metadata["season"].astype(str)
)
interaction_perm = permanova(
    bc_dm, metadata, column="habitat_season", permutations=999,
)
print(f"\n栖息地x季节交互: p={interaction_perm['p-value']:.4f}")
```

### Step 5: 排序（PCoA / NMDS）

```python
from skbio.stats.ordination import pcoa
import matplotlib.pyplot as plt

# PCoA（主坐标分析，基于距离矩阵的特征分解）
pcoa_result = pcoa(bc_dm)

# 提取前两个主坐标
pc1 = pcoa_result.samples["PC1"]
pc2 = pcoa_result.samples["PC2"]
explained = pcoa_result.proportion_explained

print(f"PC1 解释方差: {explained['PC1']:.2%}")
print(f"PC2 解释方差: {explained['PC2']:.2%}")

# 可视化：按栖息地着色
fig, ax = plt.subplots(figsize=(10, 8))

habitat_colors = {
    "淡水": "#1f77b4",
    "海水": "#d62728",
    "咸淡水": "#ff7f0e",
    "深海": "#9467bd",
}

for habitat, color in habitat_colors.items():
    mask = metadata["habitat"] == habitat
    ax.scatter(
        pc1[mask], pc2[mask],
        c=color, label=habitat,
        s=80, alpha=0.7, edgecolors="white", linewidth=0.5,
    )

ax.set_xlabel(f"PC1 ({explained['PC1']:.1%})")
ax.set_ylabel(f"PC2 ({explained['PC2']:.1%})")
ax.set_title("水生群落 PCoA (Bray-Curtis)")
ax.legend(title="栖息地", framealpha=0.9)
plt.tight_layout()
fig.savefig("pcoa_braycurtis.png", dpi=300, bbox_inches="tight")
plt.close()

# NMDS（非度量多维标度，适合非线性群落数据）
from skbio.stats.ordination import nmds

nmds_result = nmds(bc_dm, number_of_dimensions=2, n_init=100)
print(f"NMDS stress: {nmds_result.stress:.4f}")
# stress < 0.1 优秀，< 0.2 可接受，> 0.2 需谨慎解读
```

### Step 6: Mantel Test（环境-群落相关性）

```python
from skbio.stats.distance import mantel, DistanceMatrix
from scipy.spatial.distance import pdist, squareform

# 构建地理距离矩阵（经纬度 → 欧氏距离）
coords = metadata[["latitude", "longitude"]].values
geo_dist = squareform(pdist(coords, metric="euclidean"))
geo_dm = DistanceMatrix(geo_dist, ids=sample_ids)

# Mantel test：群落距离 vs 地理距离
mantel_r, mantel_p, n_perm = mantel(
    bc_dm, geo_dm,
    method="pearson",        # 或 "spearman"
    permutations=999,
    alternative="greater",   # 单侧检验（距离正相关）
)
print(f"Mantel r: {mantel_r:.4f}")
print(f"Mantel p: {mantel_p:.4f}")

# Partial Mantel（控制第三个距离矩阵的混杂效应）
# 例如：控制地理距离后，检验环境距离与群落距离的关系
env_vars = metadata[["temperature", "salinity", "dissolved_oxygen"]].values
env_dist = squareform(pdist(env_vars, metric="euclidean"))
env_dm = DistanceMatrix(env_dist, ids=sample_ids)

# scikit-bio 不内置 partial Mantel，可用 scipy 手动实现
# 或使用 vegan R 包做 partial Mantel test
```

### 季节性变化的 Beta 多样性可视化

```python
import matplotlib.pyplot as plt
import seaborn as sns

# 按季节分组绘制 Beta 多样性的箱线图
# 展示各季节内部的群落离散度（beta dispersion）

from skbio.stats.distance import DistanceMatrix
import numpy as np

def beta_dispersion(dm, groups):
    """计算每组的 beta 离散度（到组质心的平均距离）"""
    results = {}
    for group in groups.unique():
        mask = groups == group
        group_ids = groups[mask].index.tolist()
        sub_dm = dm.filter(group_ids)
        # 每个样本到组内其他样本的平均距离
        dispersions = []
        for i, sid in enumerate(group_ids):
            dists = [sub_dm[sid, other] for j, other in enumerate(group_ids) if i != j]
            dispersions.append(np.mean(dists))
        results[group] = dispersions
    return results

dispersions = beta_dispersion(bc_dm, metadata["season"])

fig, ax = plt.subplots(figsize=(8, 6))
bp_data = [dispersions[s] for s in sorted(dispersions.keys())]
ax.boxplot(bp_data, labels=sorted(dispersions.keys()), patch_artist=True)
ax.set_ylabel("Beta Dispersion (mean distance to centroid)")
ax.set_title("各季节群落离散度比较")
plt.tight_layout()
fig.savefig("beta_dispersion_season.png", dpi=300, bbox_inches="tight")
plt.close()
```

## Common Pitfalls

1. **未做 rarefaction 直接比较 Alpha 多样性** → 不同测序深度的样本需先做等深度抽样（rarefaction），否则 Shannon/Chao1 不可比
2. **Bray-Curtis vs UniFrac 选择错误** → Bray-Curtis 不考虑系统发育关系；若需要进化信息，用 weighted/unweighted UniFrac
3. **PERMANOVA 的样本量过小** → 每组 < 5 个样本时排列检验统计力不足，p 值不可靠
4. **NMDS stress > 0.2** → 二维排序不能忠实反映高维结构，考虑三维或改用 PCoA
5. **Mantel test 的空间自相关** → 地理邻近的样本群落相似可能仅因空间自相关，需做 partial Mantel 控制空间效应
6. **OTU 表中含大量零值** → 稀疏矩阵导致 Bray-Curtis 偏向，考虑过滤低丰度 OTU（至少出现在 2 个样本中）
7. **距离矩阵与元数据样本顺序不一致** → 必须用 `common_samples` 对齐后再计算
8. **Faith's PD 树与 OTU 表不匹配** → `otu_ids` 参数必须与树的 tip 标签完全一致

## Verification Checklist

- [ ] OTU 表与元数据的样本 ID 完全匹配（交集非空）
- [ ] Alpha 多样性已计算且数值在合理范围（Shannon 通常 0-5）
- [ ] Beta 多样性距离矩阵维度与样本数一致
- [ ] PERMANOVA / ANOSIM 的排列次数 >= 999
- [ ] PCoA 前两轴解释方差已记录
- [ ] NMDS stress 值 < 0.2（若使用 NMDS）
- [ ] Mantel test 的 p 值经过排列检验，非渐近 p
- [ ] 图形输出 dpi >= 300，坐标轴标签完整
- [ ] 季节/栖息地分组变量无缺失值
