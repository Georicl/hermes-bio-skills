---
name: scikit-bio
description: >
  Use when computing ecological diversity metrics and statistical tests for
  aquatic communities: alpha diversity (Shannon, Simpson, Chao1, Faith's PD),
  beta diversity (Bray-Curtis, UniFrac, Jaccard), ordination (PCoA, NMDS),
  and hypothesis testing (PERMANOVA, ANOSIM, Mantel). Covers aquatic microbiome
  (gut, water, biofilm), eDNA community analysis, and habitat gradient studies.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [scikit-bio, diversity, beta-diversity, ordination, permanova, aquatic-ecology, edna]
    related_skills: [biopython, phylogenetics, polars, seaborn, matplotlib, metagenomics]
---

# scikit-bio: Aquatic Community Diversity & Statistical Analysis

## Overview

scikit-bio provides a complete toolchain for ecological diversity analysis:
Alpha/Beta diversity computation, ordination, and statistical testing of
biological communities.

| Analysis type | Methods | Core functions |
|---------------|---------|----------------|
| Alpha diversity | Shannon, Simpson, Chao1, Faith's PD | `skbio.diversity.alpha_diversity()` |
| Beta diversity | Bray-Curtis, UniFrac, Jaccard | `skbio.diversity.beta_diversity()` |
| Ordination | PCoA, NMDS | `skbio.stats.ordination.pcoa()` / `skbio.stats.ordination.nmds()` |
| Statistical tests | PERMANOVA, ANOSIM, Mantel | `skbio.stats.distance.permanova()` etc. |
| Sequence processing | Alignment, DistanceMatrix | `skbio.alignment`, `skbio.DistanceMatrix` |

**Core scenarios:**
- Aquatic microbiome analysis (gut, water column, biofilm)
- eDNA community composition analysis
- Beta diversity comparison along habitat gradients (freshwater vs seawater, depth gradients)
- Seasonal variation analysis
- Correlation between environmental factors and community structure (Mantel test)

## When to Use

- Alpha/Beta diversity computation for aquatic biological communities
- Computing community distance matrices from OTU/ASV abundance tables
- Dimensionality reduction visualization of community structure with PCoA / NMDS
- Testing community difference significance across habitats with PERMANOVA / ANOSIM
- Analyzing the correlation between community distance and geographic/environmental distance with the Mantel test
- Faith's Phylogenetic Diversity (requires a phylogenetic tree input)

**Not suitable for:**
- Phylogenetic tree building (use the `phylogenetics` skill)
- Tree visualization and annotation (use the `etetoolkit` skill)
- Upstream sequence QC and OTU clustering (use QIIME2 / DADA2)
- Large-scale genomic variation analysis (use `biopython` / `pysam`)
- Interactive dashboards (use `polars` + `seaborn`)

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

**Notes:**
- scikit-bio requires NumPy >= 1.17; use the latest stable version
- Faith's PD requires a Newick-format phylogenetic tree
- For large OTU tables (>10,000 features), pre-filter with polars first

## Workflow

### Step 1: Data preparation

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

### Step 2: Alpha diversity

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

### Step 3: Beta diversity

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

### Step 4: Statistical tests (PERMANOVA / ANOSIM)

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

### Step 5: Ordination (PCoA / NMDS)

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

### Step 6: Mantel Test (environment-community correlation)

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

### Beta diversity visualization across seasons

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

1. **Comparing Alpha diversity without rarefaction** → samples with different
   sequencing depths need equal-depth subsampling (rarefaction) first,
   otherwise Shannon/Chao1 are not comparable
2. **Wrong choice between Bray-Curtis and UniFrac** → Bray-Curtis ignores
   phylogenetic relationships; use weighted/unweighted UniFrac when evolutionary
   information is needed
3. **PERMANOVA with too-small sample sizes** → permutation tests lack power with
   < 5 samples per group and p-values become unreliable
4. **NMDS stress > 0.2** → 2D ordination cannot faithfully represent the
   high-dimensional structure; consider 3D or switch to PCoA
5. **Spatial autocorrelation in Mantel tests** → community similarity between
   geographically close samples may only reflect spatial autocorrelation; use
   partial Mantel to control spatial effects
6. **Many zeros in the OTU table** → sparse matrices bias Bray-Curtis; consider
   filtering low-abundance OTUs (present in at least 2 samples)
7. **Sample order mismatch between distance matrix and metadata** → always align
   with `common_samples` before computing
8. **Faith's PD tree/OTU mismatch** → the `otu_ids` parameter must exactly match
   the tree tip labels

## Verification Checklist

- [ ] Sample IDs in OTU table and metadata match exactly (non-empty intersection)
- [ ] Alpha diversity computed with values in a reasonable range (Shannon typically 0-5)
- [ ] Beta diversity distance matrix dimensions match the sample count
- [ ] PERMANOVA / ANOSIM permutations >= 999
- [ ] Variance explained by the first two PCoA axes recorded
- [ ] NMDS stress < 0.2 (if NMDS used)
- [ ] Mantel test p-values permutation-based, not asymptotic
- [ ] Figure output dpi >= 300 with complete axis labels
- [ ] Season/habitat grouping variables have no missing values
