---
name: population-genetics
description: >
  Use when analyzing population genetic structure, diversity, and selection from
  VCF/SNP data of aquatic or non-model organisms. Covers VCF filtering (MAF,
  missingness, LD pruning), population structure (PCA, ADMIXTURE, STRUCTURE),
  genetic diversity (pi, heterozygosity), pairwise Fst, selection detection
  (XP-CLR, iHS, PBS concepts), and SNP-based phylogenetics. Handles
  high-heterozygosity genomes and low-coverage data via genotype likelihoods.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [population-genetics, vcftools, plink, admixture, structure, fst, pca, selection]
    related_skills: [variant-calling, pysam, polars, seaborn, scikit-learn, population-genomics-pipeline]
---

# Population Genetics: Diversity, Structure & Selection

## Overview

Population genetics analysis from VCF/SNP data: population structure, genetic
diversity, population differentiation, and selection signal detection.

| Step | Operation | Tool | Output |
|------|-----------|------|--------|
| 1 | VCF filtering | vcftools / PLINK2 | QC-passed SNP set |
| 2 | Population structure | PLINK2 PCA + ADMIXTURE | Scatter plots + Q matrix |
| 3 | Genetic diversity | vcftools | nucleotide diversity (pi), He |
| 4 | Population differentiation | vcftools --weir-fst-pop | pairwise Fst matrix |
| 5 | Selection detection | XP-CLR / iHS / PBS | Candidate selected regions |
| 6 | Phylogenetic tree | PLINK2 + neighbor-joining | SNP tree |

**Core tools:**
- **vcftools**: VCF filtering, Fst computation, LD pruning, allele frequency statistics
- **PLINK2**: GWAS, PCA, IBD, LD pruning, format conversion
- **ADMIXTURE**: population structure analysis (fast STRUCTURE alternative)
- **STRUCTURE**: Bayesian population assignment (slow but gold standard)
- **ANGSD**: genotype-likelihood-based analysis without genotype calling (for low-coverage data)

**Core scenarios:**
- Population genetic structure of aquatic species (fish, shrimp, shellfish, algae)
- Genetic diversity comparison between wild and farmed populations
- Differentiation assessment among geographic populations
- Adaptive evolution and selection signal detection
- Population genetics of low-coverage resequencing data

> **Plotting note**: the matplotlib code embedded in this skill is for quick
> inspection of intermediate results. For publication-grade figures (PCA scatter
> plots, ADMIXTURE stacked bars, Fst heatmaps, etc.), call the software-layer
> skills [`seaborn`](../seaborn/SKILL.md) / [`matplotlib`](../matplotlib/SKILL.md)
> or the R version [`r-ggplot2/pop-structure`](../r-ggplot2/pop-structure/SKILL.md).

## When to Use

- SNP QC filtering from VCF files (MAF, missingness, LD pruning)
- Population genetic structure analysis (PCA, ADMIXTURE K=2-10)
- Within-population genetic diversity metrics (nucleotide diversity pi, heterozygosity He)
- Between-population differentiation metrics (pairwise Fst)
- Positive selection signal detection (XP-CLR, iHS, PBS)
- Building phylogenetic trees from SNP data
- Genotype-likelihood-based analysis for low-coverage data (<5x)

**Not suitable for:**
- Variant calling itself (use the `variant-calling` skill)
- BAM/CRAM file operations (use the `pysam` skill)
- Differential expression analysis (use `pydeseq2` / `bulk-rnaseq` skills)
- Phylogenetic tree visualization and annotation (use the `etetoolkit` skill)
- Sequence-only alignment and tree building (use the `phylogenetics` skill)

### Decision routing

| Analysis question | Recommended tool |
|-------------------|------------------|
| Population genetic structure | ADMIXTURE + PLINK PCA |
| Per-population genetic diversity | vcftools (pi, He) |
| Between-population differentiation | vcftools --weir-fst-pop |
| Low-coverage data (<5x) | ANGSD |
| GWAS | PLINK2 |
| Selection signal detection | XP-CLR (external tool) |

## Installation

### Conda environment (recommended)

```bash
mamba create -n popgen -y \
  -c bioconda -c conda-forge \
  vcftools plink2 admixture structure \
  angsd bcftools samtools tabix \
  r-base r-ggplot2 r-reshape2 \
  python numpy scipy pandas matplotlib seaborn scikit-learn
mamba activate popgen
```

> Install all dependencies via bioconda + conda-forge to avoid conda/pip mixing
> dependency conflicts.

### Verify installation

```bash
vcftools --version
plink2 --version
admixture --help | head -3
angsd 2>&1 | head -5
```

**Notes:**
- STRUCTURE in conda may be an old version; download the latest from https://web.stanford.edu/group/pritchardlab/structure.html if needed
- ADMIXTURE requires PLINK BED input; convert with PLINK2 first
- ANGSD depends on htslib, handled automatically by conda
- XP-CLR is not in bioconda; obtain it from https://github.com/hardingnj/xpclr

## Workflow

### Step 1: VCF Filtering (MAF, missingness, LD pruning)

```bash
# --- vcftools 过滤 ---

# 1a. 基础过滤：仅保留双等位 SNP，去除 INDEL
vcftools --gzvcf input.vcf.gz \
  --remove-indels \
  --min-alleles 2 --max-alleles 2 \
  --recode --out step1_snps_only

# 1b. 质量过滤：最小深度、基因型质量、缺失率
vcftools --vcf step1_snps_only.recode.vcf \
  --minDP 5 \
  --minGQ 20 \
  --max-missing 0.8 \
  --recode --out step2_quality_filtered

# 1c. MAF 过滤（高杂合度物种可适当放宽阈值）
vcftools --vcf step2_quality_filtered.recode.vcf \
  --maf 0.05 \
  --recode --out step3_maf_filtered

# 1d. LD pruning（PLINK2 更高效）
plink2 --vcf step3_maf_filtered.recode.vcf \
  --indep-pairwise 50 10 0.2 \
  --out ld_prune

# 提取 LD pruning 后的 SNP 子集
plink2 --vcf step3_maf_filtered.recode.vcf \
  --extract ld_prune.prune.in \
  --make-bed --out filtered_ldpruned
```

**MAF threshold recommendations for aquatic organisms:**

| Scenario | MAF threshold | Rationale |
|----------|---------------|-----------|
| High-heterozygosity species (oyster, shrimp) | 0.01-0.05 | 2-5% heterozygosity; too-low MAF discards many true variants |
| Ordinary fish populations | 0.05 | Standard threshold |
| Inbred lines or farmed populations | 0.01 | Low genetic diversity needs a looser threshold |

### Step 2: Population Structure (PCA + ADMIXTURE)

```bash
# --- PLINK2 PCA ---
plink2 --bfile filtered_ldpruned \
  --pca 10 \
  --out pca_results

# 输出文件：
# pca_results.eigenval  -> 特征值
# pca_results.eigenvec -> 每个样本的前 10 个主成分坐标
```

```python
import pandas as pd
import matplotlib.pyplot as plt
import numpy as np

pca = pd.read_csv("pca_results.eigenvec", sep="\t", skiprows=1, header=None,
                  names=["FID", "IID", "PC1", "PC2", "PC3", "PC4",
                         "PC5", "PC6", "PC7", "PC8", "PC9", "PC10"])
pop_info = pd.read_csv("sample_populations.txt", sep="\t", names=["sample_id", "population"])
pca = pca.merge(pop_info, left_on="IID", right_on="sample_id")
var_explained = np.loadtxt("pca_results.eigenval")
var_explained = var_explained / var_explained.sum()

fig, ax = plt.subplots(figsize=(10, 8))
for pop, color in zip(pca["population"].unique(),
                       plt.cm.Set2(np.linspace(0, 1, len(pca["population"].unique())))):
    m = pca["population"] == pop
    ax.scatter(pca.loc[m, "PC1"], pca.loc[m, "PC2"], c=[color],
               label=pop, s=50, edgecolors="black", linewidths=0.5)
ax.set_xlabel(f"PC1 ({var_explained[0]*100:.1f}%)")
ax.set_ylabel(f"PC2 ({var_explained[1]*100:.1f}%)")
ax.legend(title="Population"); ax.set_title("Population Structure - PCA")
plt.tight_layout(); plt.savefig("pca_plot.png", dpi=300); plt.close()
```

```bash
# --- ADMIXTURE 群体结构分析（K=2 到 K=10）---
# ADMIXTURE 要求无亲缘关系、LD-pruned 的 PLINK BED 格式
for K in $(seq 2 10); do
  admixture --cv filtered_ldpruned.bed $K | tee log_K${K}.txt
done

# 提取交叉验证误差，选择最优 K
grep -h CV log_K*.txt | awk '{print $3, $4}' > cv_errors.txt
```

```python
import re
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# --- 解析 CV error 并绘制最优 K 选择图 ---
cv_errors = {}
for k in range(2, 11):
    with open(f"log_K{k}.txt") as f:
        for line in f:
            m = re.search(r"CV error \(K=(\d+)\):\s+([\d.]+)", line)
            if m:
                cv_errors[int(m.group(1))] = float(m.group(2))

ks = sorted(cv_errors.keys())
errors = [cv_errors[k] for k in ks]
best_k = ks[errors.index(min(errors))]

fig, ax = plt.subplots(figsize=(8, 5))
ax.plot(ks, errors, "o-", color="steelblue", markersize=8)
ax.axvline(x=best_k, color="red", linestyle="--", label=f"Best K={best_k}")
ax.set_xlabel("K"); ax.set_ylabel("CV error")
ax.set_title("ADMIXTURE: Optimal K Selection"); ax.legend()
plt.tight_layout(); plt.savefig("admixture_cv_error.png", dpi=300); plt.close()

# --- 绘制 ADMIXTURE 结构条形图 ---
pop_info = pd.read_csv("sample_populations.txt", sep="\t",
                       names=["sample_id", "population"])
q_matrix = pd.read_csv(f"filtered_ldpruned.{best_k}.Q", sep="\s+", header=None)
q_matrix["population"] = pop_info["population"]
q_matrix = q_matrix.sort_values("population")

fig, ax = plt.subplots(figsize=(14, 4))
x = np.arange(len(q_matrix))
bottom = np.zeros(len(q_matrix))
colors = plt.cm.tab10(np.linspace(0, 1, best_k))
for i in range(best_k):
    ax.bar(x, q_matrix[i].values, bottom=bottom, color=colors[i],
           width=1.0, label=f"Ancestry {i+1}")
    bottom += q_matrix[i].values

# 标注群体分界线
pop_order = q_matrix["population"].values
for i in range(1, len(q_matrix)):
    if pop_order[i] != pop_order[i-1]:
        ax.axvline(x=i - 0.5, color="black", linewidth=0.5)

ax.set_xticks([]); ax.set_ylabel("Ancestry proportion")
ax.set_title(f"ADMIXTURE K={best_k}"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(f"admixture_K{best_k}.png", dpi=300); plt.close()
```

### Step 3: Genetic Diversity (Nucleotide Diversity pi, Heterozygosity)

```bash
# --- 按群体计算 nucleotide diversity (pi) ---

# 先为每个群体创建样本列表文件
# pop_A.txt 内容为每行一个样本 ID
for pop in popA popB popC; do
  grep "$pop" sample_populations.txt | cut -f1 > ${pop}_samples.txt

  # 计算该群体的 pi（使用窗口化分析）
  vcftools --vcf step3_maf_filtered.recode.vcf \
    --keep ${pop}_samples.txt \
    --window-pi 100000 \
    --out pi_${pop}

  # 全基因组平均 pi
  vcftools --vcf step3_maf_filtered.recode.vcf \
    --keep ${pop}_samples.txt \
    --site-pi \
    --out sitepi_${pop}
done
```

```python
import pandas as pd
import matplotlib.pyplot as plt

pops = ["popA", "popB", "popC"]
pi_data = {}
for pop in pops:
    df = pd.read_csv(f"pi_{pop}.windowed.pi", sep="\t")
    pi_data[pop] = df[df["N_VARIANTS"] >= 10]["PI"].dropna()

fig, ax = plt.subplots(figsize=(8, 5))
bp = ax.boxplot([pi_data[p] for p in pops], labels=pops, patch_artist=True, showmeans=True)
for patch, color in zip(bp["boxes"], ["#4C72B0", "#DD8452", "#55A868"]):
    patch.set_facecolor(color); patch.set_alpha(0.7)
ax.set_ylabel("Nucleotide diversity (pi)")
ax.set_title("Genetic Diversity Comparison"); plt.tight_layout()
plt.savefig("pi_comparison.png", dpi=300); plt.close()

for pop in pops:
    v = pi_data[pop]
    print(f"{pop}: mean pi = {v.mean():.6f}, median = {v.median():.6f}, n = {len(v)}")
```

```bash
# --- 杂合度计算 ---
# 基于 PLINK2 计算每个样本的观察杂合度
plink2 --bfile filtered_ldpruned \
  --het \
  --out heterozygosity

# 输出 heterozygosity.het：F = (O(HOM) - E(HOM)) / (N - E(HOM))
# F < 0 表示杂合度过高（近交系数为负），F > 0 表示纯合度过高
```

### Step 4: Population Differentiation (Pairwise Fst)

```bash
# --- vcftools 计算 pairwise Fst (Weir & Cockerham 1984) ---
for pair in "popA popB" "popA popC" "popB popC"; do
  p1=$(echo $pair | cut -d' ' -f1)
  p2=$(echo $pair | cut -d' ' -f2)
  vcftools --vcf step3_maf_filtered.recode.vcf \
    --weir-fst-pop ${p1}_samples.txt \
    --weir-fst-pop ${p2}_samples.txt \
    --out fst_${p1}_${p2}
done

# 读取全局 Fst：grep "Weir and Cockerham" fst_*.log
```

```python
import numpy as np
import matplotlib.pyplot as plt

# 构建 pairwise Fst 矩阵并绘制热图
pops = ["popA", "popB", "popC"]
n = len(pops)
fst_matrix = np.zeros((n, n))

for p1, p2 in [("popA", "popB"), ("popA", "popC"), ("popB", "popC")]:
    with open(f"fst_{p1}_{p2}.log") as f:
        for line in f:
            if "Weir and Cockerham" in line:
                v = float(line.strip().split()[-1])
                i, j = pops.index(p1), pops.index(p2)
                fst_matrix[i][j] = fst_matrix[j][i] = v

fig, ax = plt.subplots(figsize=(6, 5))
im = ax.imshow(fst_matrix, cmap="YlOrRd", vmin=0)
ax.set_xticks(range(n)); ax.set_yticks(range(n))
ax.set_xticklabels(pops); ax.set_yticklabels(pops)
for i in range(n):
    for j in range(n):
        ax.text(j, i, f"{fst_matrix[i, j]:.4f}", ha="center", va="center", fontsize=10)
plt.colorbar(im, ax=ax, label="Fst")
ax.set_title("Pairwise Fst Matrix")
plt.tight_layout(); plt.savefig("fst_heatmap.png", dpi=300); plt.close()
```

```bash
# --- 窗口化 Fst（检测基因组局部分化峰） ---
vcftools --vcf step3_maf_filtered.recode.vcf \
  --weir-fst-pop popA_samples.txt \
  --weir-fst-pop popB_samples.txt \
  --fst-window-size 100000 \
  --fst-window-step 50000 \
  --out fst_windowed_popA_popB
```

```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

fst = pd.read_csv("fst_windowed_popA_popB.windowed.weir.fst", sep="\t").dropna(subset=["WEIGHTED_FST"])

fig, ax = plt.subplots(figsize=(14, 5))
offset = 0
for chrom, color in zip(fst["CHROM"].unique(), plt.cm.tab20(np.linspace(0, 1, len(fst["CHROM"].unique())))):
    d = fst[fst["CHROM"] == chrom].sort_values("BIN_START")
    ax.scatter(d["BIN_START"].values + offset, d["WEIGHTED_FST"].values, c=[color], s=5, alpha=0.7)
    offset += d["BIN_END"].max()

threshold = fst["WEIGHTED_FST"].quantile(0.99)
ax.axhline(y=threshold, color="red", linestyle="--", label=f"Top 1% = {threshold:.4f}")
ax.set_xlabel("Genomic position"); ax.set_ylabel("Weighted Fst")
ax.set_title("Windowed Fst: popA vs popB"); ax.legend()
plt.tight_layout(); plt.savefig("fst_manhattan.png", dpi=300); plt.close()
```

### Step 5: Selection Signal Detection (XP-CLR, iHS, PBS concepts)

```bash
# XP-CLR 双群体复合似然比检测
# https://github.com/hardingnj/xpclr
# 两种调用方式：
# 方式一：VCF 输入（推荐，适合非模式生物）
xpclr popA.vcf.gz popB.vcf.gz \
  --out xpclr_chr1 \
  --chrom 1 \
  --gdistkey genetic_distance \
  --ld 0.7

# 方式二：基因型文件 + 遗传距离图
xpclr popA.geno.gz popB.geno.gz \
  --out xpclr_chr1 \
  --chrom 1 \
  --map genetic_map_chr1.txt
```

```python
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

# iHS 分析推荐使用 selscan (https://github.com/szpiech/selscan)
# 此处演示 selscan 输出结果的解析与可视化
ihs = pd.read_csv("ihs_output.ihh.out", sep="\s+",
                  names=["rsid", "chr", "pos", "ihs", "freq"])

# 筛选候选受选区域（500kb 窗口内 |iHS| > 2）
ihs["window"] = ihs["pos"] // 500000
window_max = ihs.groupby(["chr", "window"])["ihs"].apply(lambda x: x.abs().max()).reset_index()
candidates = window_max[window_max["ihs"] > 2.0].sort_values("ihs", ascending=False)
print(f"候选受选窗口数: {len(candidates)}\n{candidates.head(20)}")

fig, ax = plt.subplots(figsize=(14, 5))
ax.scatter(ihs["pos"], ihs["ihs"], s=2, alpha=0.5, color="steelblue")
ax.axhline(y=2.0, color="red", linestyle="--", label="|iHS| = 2.0")
ax.axhline(y=-2.0, color="red", linestyle="--")
ax.set_xlabel("Genomic position"); ax.set_ylabel("iHS")
ax.set_title("Integrated Haplotype Score (iHS)"); ax.legend()
plt.tight_layout(); plt.savefig("ihs_plot.png", dpi=300); plt.close()
```

```python
# --- PBS（群体分支统计量）---
# PBS_A = (T_AB + T_AC - T_BC) / 2，其中 T_XY = -log(1 - Fst_XY)
import numpy as np

def calculate_pbs(fst_ab, fst_ac, fst_bc):
    """计算三群体 PBS 值。高 PBS 表示该群体经历了特异性分化。"""
    t_ab = -np.log(1 - fst_ab)
    t_ac = -np.log(1 - fst_ac)
    t_bc = -np.log(1 - fst_bc)
    return ((t_ab + t_ac - t_bc) / 2,
            (t_ab + t_bc - t_ac) / 2,
            (t_ac + t_bc - t_ab) / 2)

# 示例
pbs_a, pbs_b, pbs_c = calculate_pbs(0.08, 0.12, 0.05)
print(f"PBS: A={pbs_a:.4f}, B={pbs_b:.4f}, C={pbs_c:.4f}")
```

### Step 6: SNP-Based Phylogenetic Tree

```bash
# --- PLINK2 计算遗传距离矩阵 ---
plink2 --bfile filtered_ldpruned \
  --distance square \
  --out snp_distance

# 输出 snp_distance.mdist（距离矩阵）和 snp_distance.mdist.id（样本 ID）
```

```python
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import linkage, dendrogram
import matplotlib.pyplot as plt

# 读取 PLINK2 距离矩阵
sample_ids = pd.read_csv("snp_distance.mdist.id", sep="\t",
                         header=None, names=["FID", "IID"])
dist_matrix = np.loadtxt("snp_distance.mdist")

# 压缩距离向量 -> UPGMA 聚类
condensed = dist_matrix[np.triu_indices(dist_matrix.shape[0], k=1)]
Z = linkage(condensed, method="average")

fig, ax = plt.subplots(figsize=(14, 8))
dendrogram(Z, labels=sample_ids["IID"].values, ax=ax,
           leaf_rotation=90, leaf_font_size=7)
ax.set_title("SNP-based Phylogenetic Tree (UPGMA)")
ax.set_ylabel("Genetic distance")
plt.tight_layout(); plt.savefig("snp_tree.png", dpi=300); plt.close()

# Newick 输出（需安装 scikit-bio）:
# from skbio.stats.distance import DistanceMatrix
# from skbio.tree import TreeNode
# dm = DistanceMatrix(dist_matrix, ids=sample_ids["IID"].values)
# tree = TreeNode.from_distance_matrix(dm, method="nj")
# tree.write("snp_tree.nwk", format="newick")
```

### Step 7: Low-Coverage Data (ANGSD Genotype-Likelihood Analysis)

```bash
# --- ANGSD：基于基因型似然值的群体遗传分析 ---
# 适用于覆盖度 <5x 的重测序数据，无需调用基因型

# 准备 BAM 文件列表
ls popA_*.bam > popA_bams.txt
ls popB_*.bam > popB_bams.txt

# 1. 计算等位基因频率（基于基因型似然值）
angsd -bam popA_bams.txt \
  -out popA_angsd \
  -GL 1 \
  -doSaf 1 \
  -doMaf 1 \
  -doMajorMinor 1 \
  -P 8 \
  -minMapQ 20 \
  -minQ 20 \
  -SNP_pval 1e-6

# 2. 计算 SFS（位点频率谱）
realSFS popA_angsd.saf.idx -P 4 > popA.sfs

# 3. 计算 nucleotide diversity (theta)
angsd -bam popA_bams.txt \
  -out popA_theta \
  -GL 1 \
  -doThetas 1 \
  -pest popA.sfs \
  -P 8

# 4. 窗口化 theta 统计
thetaStat do_stat popA_theta.thetas.idx -win 100000 -step 50000

# 5. 群体间 Fst（基于 SFS）
# 步骤 a: 计算 2D SFS
realSFS popA_angsd.saf.idx popB_angsd.saf.idx -P 4 > popA_popB.2dsfs
# 步骤 b: 创建 Fst 索引
realSFS fst index popA_angsd.saf.idx popB_angsd.saf.idx \
  -sfs popA_popB.2dsfs -fstout fst_popA_popB
# 步骤 c: 计算 Fst 统计量
realSFS fst stats fst_popA_popB.fst.idx
```

## Common Pitfalls

1. **Insufficient LD pruning biases ADMIXTURE** → ADMIXTURE assumes SNP
   independence; without LD pruning, closely related populations over-split.
   PLINK2 `--indep-pairwise 50 10 0.2` is the standard parameter.
2. **Overly strict MAF for high-heterozygosity species** → oysters and shrimp can
   reach 2-5% heterozygosity; MAF=0.05 may discard 30%+ of true variants. Use
   MAF=0.01 and compensate with larger sample sizes.
3. **Missingness filtering too loose** → `--max-missing 0.8` allows 20% sample
   missingness; for population comparisons prefer 0.9 (only 10% missing),
   otherwise Fst estimates are strongly biased.
4. **ADMIXTURE K selection relying on CV error only** → the lowest CV error
   sometimes over-clusters; combine with PCA results and biological
   interpretation. If the CV difference between K=2 and K=3 is <0.01, prefer the
   biologically more interpretable K.
5. **Too few SNPs in windowed Fst windows** → Fst estimates are very unstable
   with <10 SNPs per window; always filter windows with `N_VARIANTS >= 10`.
6. **STRUCTURE runtime too long** → STRUCTURE may take days beyond 10,000 SNPs.
   Prefer ADMIXTURE (50-100x faster); run STRUCTURE only on small datasets to
   validate ADMIXTURE results.
7. **ANGSD -GL parameter choice** → `-GL 1` uses the SAMtools likelihood model,
   `-GL 2` the GATK model. For low-coverage data prefer `-GL 2` together with
   `-doGlf 3` (Beagle output) for downstream analysis.
8. **High Fst does not always mean strong differentiation** → unbalanced sample
   sizes (e.g. population A n=5, B n=50) inflate Fst. Keep per-population sample
   sizes as balanced as possible (n >= 10).

## Verification Checklist

- [ ] SNP count reasonable after VCF filtering (no sudden drop >90% vs unfiltered)
- [ ] LD-pruned SNP set used for PCA and ADMIXTURE
- [ ] PCA clustering consistent with known geographic/biological information
- [ ] ADMIXTURE CV error curve plotted, optimal K annotated
- [ ] Per-population nucleotide diversity (pi) within a reasonable range (aquatic animals typically 0.001-0.05)
- [ ] Pairwise Fst matrix computed and heatmap plotted
- [ ] Windowed Fst filtered for low-SNP windows (N_VARIANTS >= 10)
- [ ] Selection signal candidate regions annotated with the top 1% threshold
- [ ] Low-coverage data analyzed with ANGSD instead of direct genotype calling
- [ ] All population sample sizes recorded and as balanced as possible (n >= 10)
