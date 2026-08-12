---
name: population-genomics-pipeline
description: >
  Use when running population genomics analysis from multi-sample BAM/CRAM or VCF
  data. This is a ROUTER/ORCHESTRATOR skill that chains variant-calling,
  population-genetics, and visualization skills into a reproducible pipeline:
  variant calling → VCF filtering → population structure (PCA + ADMIXTURE) →
  genetic diversity (pi, He) → differentiation (Fst) → selection signals
  (XP-CLR). Supports both high-coverage (GATK/bcftools) and low-coverage
  (ANGSD) paths. For single-sample variant calling use variant-calling directly.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [population-genomics, pipeline, orchestrator, fst, admixture, pca, selection]
    related_skills: [variant-calling, population-genetics, pysam, polars, seaborn, matplotlib, reads-alignment]
---

# Population Genomics Pipeline

## Overview

本技能是 **路由/编排层**——它不重新实现变异检测或群体统计算法，而是将
`variant-calling`、`population-genetics`、`seaborn`、`matplotlib` 等子技能
串联为完整的群体基因组学分析流水线。

核心编排：

```
variant calling → VCF filtering → structure (PCA + ADMIXTURE) → diversity (pi, He) → Fst → selection (XP-CLR) → figures
```

两条上游路径：
- **Path A**：从多样本 BAM/CRAM 开始（完整流程）
- **Path B**：从已有 VCF 开始（跳过变异检测）

Path A 内部根据覆盖度自动降级：
- 覆盖度 ≥ 5x → GATK/bcftools 标准路径
- 覆盖度 < 5x → ANGSD 基因型似然路径

## When to Use

- 多样本 BAM/CRAM + 参考基因组，需要群体水平分析
- 已有多样本 VCF，需要群体结构/多样性/分化/选择信号
- 需要端到端可重复的群体基因组学流程
- 需要比较不同群体间的遗传差异

**不适用于：**
- 单样本变异检测（直接使用 `variant-calling`）
- 纯 GWAS 关联分析（直接使用 PLINK2）
- 单细胞数据（不适用）
- 仅做系统发育树（使用 `phylogenetics`）
- 仅做多样性计算无需完整流程（直接使用 `population-genetics`）

## Pipeline Architecture

### Flowchart

```mermaid
flowchart TD
    bam["Multi-sample BAM + ref.fasta"] -->|"Path A"| vc["variant-calling skill"]
    vcf["Existing VCF"] -->|"Path B"| filter
    vc --> filter["VCF filtering<br/>(MAF / missingness / LD)"]
    filter --> struct["Population structure<br/>(PCA + ADMIXTURE)"]
    filter --> diversity["Genetic diversity<br/>(pi, He, Ho)"]
    filter --> fst["Differentiation<br/>(pairwise Fst)"]
    filter --> selection["Selection signals<br/>(XP-CLR / iHS)"]
    struct --> fig["seaborn / matplotlib"]
    diversity --> fig
    fst --> fig
    selection --> fig
    vc -.->|"coverage < 5x"| angsd["ANGSD genotype likelihoods"]
    angsd -.-> diversity
    angsd -.-> fst
```

### Step Overview

| Step | Sub-skill / Tool | Input | Output |
|------|-----------------|-------|--------|
| 1. Variant Calling | `variant-calling` | BAM × N + ref.fasta | `vcf/merged.vcf.gz` |
| 2. VCF Filtering | `population-genetics` | merged.vcf.gz | `vcf/filtered.vcf.gz` |
| 3. Structure | `population-genetics` | filtered.vcf.gz + pop.map | `structure/pca.eigenvec`, `structure/K*.Q` |
| 4. Diversity | `population-genetics` | filtered.vcf.gz + pop.map | `diversity/pi_per_pop.tsv` |
| 5. Fst | `population-genetics` | filtered.vcf.gz + pop.map | `fst/pairwise_fst.tsv` |
| 6. Selection | `population-genetics` | filtered.vcf.gz + 2 pops | `selection/xpclr_candidates.tsv` |
| 7. Figures | `seaborn` + `matplotlib` | all tables | `figures/*.pdf` |

### Output Directory

```
{output_dir}/
├── vcf/
│   ├── merged.vcf.gz              ← Step 1 产出
│   └── filtered.vcf.gz            ← Step 2 产出
├── structure/
│   ├── pca.eigenvec               ← Step 3: PLINK2 PCA
│   ├── admixture.K{2-10}.Q       ← Step 3: ADMIXTURE
│   └── cv_error.tsv              ← Step 3: K 选择
├── diversity/
│   ├── pi_per_pop.tsv            ← Step 4: 群体 π
│   └── heterozygosity.tsv        ← Step 4: He/Ho
├── fst/
│   └── pairwise_fst.tsv          ← Step 5: Fst 矩阵
├── selection/
│   ├── xpclr_results.txt          ← Step 6: XP-CLR 原始结果
│   └── xpclr_candidates.tsv      ← Step 6: top 1% 候选区域
└── figures/
    ├── pca_plot.pdf
    ├── admixture_bar.pdf
    ├── fst_heatmap.pdf
    └── manhattan_xpclr.pdf
```

## Installation

```bash
mamba create -n popgen-pipeline -y \
  -c bioconda -c conda-forge \
  gatk4 bcftools freebayes \
  vcftools plink2 admixture angsd \
  pysam polars seaborn matplotlib
mamba activate popgen-pipeline
```

> 所有依赖统一通过 bioconda + conda-forge 安装，避免 conda/pip 混用导致依赖冲突。

## Workflow

### Path A: From BAM（完整流程）

#### Step 1. 变异检测

调用 `variant-calling` 技能，产出多样本合并 VCF。

> **BAM 来源**：Path A 的输入 BAM 可由软件层技能 `reads-alignment`（BWA-MEM2）
> 对 clean FASTQ 比对产出；已有 BAM 时可直接从本步开始。

```bash
# 覆盖度评估（决定走 GATK 还是 ANGSD）
samtools depth -a sample1.bam | awk '{sum+=$3; n++} END {print sum/n}'

# 覆盖度 >= 5x：GATK HaplotypeCaller GVCF 模式
# 对每个样本：
gatk HaplotypeCaller \
  -R ref.fasta \
  -I sample1.dedup.bam \
  -O vcf/sample1.g.vcf.gz \
  -ERC GVCF

# 合并 GVCF → 联合基因分型
gatk CombineGVCFs \
  -R ref.fasta \
  -V vcf/sample1.g.vcf.gz \
  -V vcf/sample2.g.vcf.gz \
  -O vcf/combined.g.vcf.gz

gatk GenotypeGVCFs \
  -R ref.fasta \
  -V vcf/combined.g.vcf.gz \
  -O vcf/merged.vcf.gz

# 覆盖度 < 5x：ANGSD 基因型似然路径（降级）
# 不直接调用基因型，而是计算基因型似然
angsd -bam bam_list.txt -GL 2 -doGlf 2 -doMaf 1 -SNP_pval 1e-6 \
  -minMapQ 20 -minQ 20 -ref ref.fasta -out vcf/angsd_out

# 注意：ANGSD 产出基因型似然文件（.glf.gz / .mafs），非 VCF 格式
# 下游多样性/Fst 需要用 ANGSD 配套工具（realSFS / ngsFst）而非 vcftools
```

#### Step 2. VCF 过滤

调用 `population-genetics` 技能的过滤部分。

```bash
# 2a. 质量过滤
vcftools --gzvcf vcf/merged.vcf.gz \
  --minQ 30 --minDP 5 --max-missing 0.8 \
  --recode --out vcf/step2_quality

# 2b. MAF 过滤
# 群体 >= 3：MAF 0.05
# 群体 = 2：MAF 0.05（同时准备 XP-CLR 输入）
# 群体 = 1：跳过 MAF 过滤，仅做多样性
vcftools --vcf vcf/step2_quality.recode.vcf \
  --maf 0.05 \
  --recode --out vcf/step3_maf

# 2c. LD pruning（ADMIXTURE 必需）
plink2 --vcf vcf/step3_maf.recode.vcf \
  --indep-pairwise 50 5 0.2 \
  --out vcf/ld_pruned

plink2 --vcf vcf/step3_maf.recode.vcf \
  --extract vcf/ld_pruned.prune.in \
  --make-bed --out vcf/filtered

# 2d. 转为 VCF 供下游使用
plink2 --bfile vcf/filtered --recode vcf.gz --out vcf/filtered
bcftools index vcf/filtered.vcf.gz
```

#### Step 3. 群体结构

```bash
# 3a. PCA（PLINK2）
plink2 --bfile vcf/filtered \
  --pca 10 \
  --out structure/pca

# 产出：structure/pca.eigenvec, structure/pca.eigenval

# 3b. ADMIXTURE K=2-10
# 需要群体映射文件 pop.map（样本名 → 群体名）
for K in $(seq 2 10); do
  admixture --cv vcf/filtered.bed $K \
    -j8 | tee structure/admixture_K${K}.log
  mv vcf/filtered.${K}.Q structure/admixture.K${K}.Q
  mv vcf/filtered.${K}.P structure/admixture.K${K}.P
done

# 提取 CV error 选择最优 K
grep -h "CV" structure/admixture_K*.log | \
  awk '{gsub(/[()=K]/, "", $3); print $3, $5}' > structure/cv_error.tsv
```

群体数路由：
- 群体 ≥ 3：PCA + ADMIXTURE K=2-10
- 群体 = 2：PCA + XP-CLR（跳过 ADMIXTURE）
- 群体 = 1：仅做多样性，跳过本步骤

#### Step 4. 遗传多样性

```bash
# 按群体计算核苷酸多样性 π
# pop.map 格式：每行 "样本名\t群体名"
for pop in $(cut -f2 pop.map | sort -u); do
  # 提取该群体的样本列表（精准匹配群体名）
  awk -F'\t' -v p="$pop" '$2 == p {print $1}' pop.map > ${pop}_samples.txt

  vcftools --gzvcf vcf/filtered.vcf.gz \
    --keep ${pop}_samples.txt \
    --site-pi \
    --out diversity/${pop}

  vcftools --gzvcf vcf/filtered.vcf.gz \
    --keep ${pop}_samples.txt \
    --window-pi 100000 \
    --out diversity/${pop}_window
done

# 汇总（使用 bridge script）
python scripts/aggregate_diversity.py \
  --input-dir diversity/ \
  --output diversity/pi_per_pop.tsv
```

#### Step 5. 群体分化

```bash
# 逐对群体计算 Weir & Cockerham Fst
pops=($(cut -f2 pop.map | sort -u))
for ((i=0; i<${#pops[@]}; i++)); do
  for ((j=i+1; j<${#pops[@]}; j++)); do
    pop1=${pops[$i]}
    pop2=${pops[$j]}
    vcftools --gzvcf vcf/filtered.vcf.gz \
      --weir-fst-pop ${pop1}_samples.txt \
      --weir-fst-pop ${pop2}_samples.txt \
      --out fst/${pop1}_vs_${pop2}
  done
done

# 汇总为矩阵（使用 polars）
python -c "
import polars as pl
from pathlib import Path
import itertools

pops = sorted(set(l.split('\t')[1] for l in open('pop.map')))
rows = []
for p1, p2 in itertools.combinations(pops, 2):
    f = Path(f'fst/{p1}_vs_{p2}.weir.fst')
    if f.exists():
        df = pl.read_csv(f, separator='\t')
        mean_fst = df['WEIR_AND_COCKERHAM_FST'].mean()
        rows.append({'pop1': p1, 'pop2': p2, 'fst': mean_fst})

fst_df = pl.DataFrame(rows)
fst_df.write_csv('fst/pairwise_fst.tsv', separator='\t')
print(fst_df)
"
```

#### Step 6. 选择信号

```bash
# XP-CLR（需要两个群体）
# 仅当群体数 = 2 时执行
# 注意：XP-CLR 需要 PLINK 格式输入，使用 Step 2 已生成的 vcf/filtered.bed
# 按群体拆分 FAM 文件
awk -F'\t' -v p="$(head -1 pop.map | cut -f2)" '$2 == p {print $1}' pop.map > pop1_samples.txt
awk -F'\t' -v p="$(tail -1 pop.map | cut -f2)" '$2 == p {print $1}' pop.map > pop2_samples.txt

xpclr \
  --xp1 <(awk 'NR==FNR{a[$1];next} {if($2 in a) print}' pop1_samples.txt vcf/filtered.fam | cut -d' ' -f1-2 | tr ' ' '\n') \
  --xp2 <(awk 'NR==FNR{a[$1];next} {if($2 in a) print}' pop2_samples.txt vcf/filtered.fam | cut -d' ' -f1-2 | tr ' ' '\n') \
  -w 0.005 100 10000 \
  -o selection/xpclr_results.txt

# 提取 top 1% 候选区域
python -c "
import polars as pl
df = pl.read_csv('selection/xpclr_results.txt', separator=' ')
threshold = df['xpclr'].quantile(0.99)
candidates = df.filter(pl.col('xpclr') >= threshold)
candidates.write_csv('selection/xpclr_candidates.tsv', separator='\t')
print(f'Top 1% candidates: {len(candidates)} regions (threshold={threshold:.2f})')
"
```

#### Step 7. 可视化

```python
# 7a. PCA 散点图（seaborn）
import polars as pl
import seaborn as sns
import matplotlib.pyplot as plt

pca = pl.read_csv("structure/pca.eigenvec", separator="\t")
pop_map = pl.read_csv("pop.map", separator="\t", new_columns=["sample", "population"])
pca = pca.join(pop_map, left_on="#IID", right_on="sample")

# 从 eigenvalues 计算方差解释率
eigenvals = pl.read_csv("structure/pca.eigenval", has_header=False)
total_var = eigenvals.sum().row(0)[0]
pc1_pct = eigenvals.row(0)[0] / total_var
pc2_pct = eigenvals.row(1)[0] / total_var

fig, ax = plt.subplots(figsize=(8, 6))
sns.scatterplot(data=pca.to_pandas(), x="PC1", y="PC2",
                hue="population", palette="colorblind", s=60, ax=ax)
ax.set_xlabel(f"PC1 ({pc1_pct:.1%} variance explained)")
ax.set_ylabel(f"PC2 ({pc2_pct:.1%} variance explained)")
sns.despine()
fig.savefig("figures/pca_plot.pdf", bbox_inches="tight")

# 7b. ADMIXTURE 条形图（matplotlib，使用 bridge script）
# python scripts/parse_admixture.py --q-file structure/admixture.K3.Q \
#   --fam-file vcf/filtered.fam --pop-map pop.map --output structure/admixture_long.tsv

admixture_long = pl.read_csv("structure/admixture_long.tsv", separator="\t")
fig, ax = plt.subplots(figsize=(12, 4))
# 按群体排序后绘制堆叠条形图
# （具体绘图代码见 seaborn/matplotlib 技能）
fig.savefig("figures/admixture_bar.pdf", bbox_inches="tight")

# 7c. Fst 热图（seaborn）
fst = pl.read_csv("fst/pairwise_fst.tsv", separator="\t")
fst_pivot = fst.pivot(values="fst", index="pop1", columns="pop2")
fig, ax = plt.subplots(figsize=(6, 5))
sns.heatmap(fst_pivot.to_pandas(), annot=True, fmt=".3f",
            cmap="YlOrRd", vmin=0, ax=ax)
fig.savefig("figures/fst_heatmap.pdf", bbox_inches="tight")

# 7d. XP-CLR Manhattan 图（matplotlib）
xpclr = pl.read_csv("selection/xpclr_results.txt", separator=" ")
fig, ax = plt.subplots(figsize=(14, 5))
# 按染色体绘制 -log10(p) 或 xpclr score
# （具体代码见 matplotlib 技能）
fig.savefig("figures/manhattan_xpclr.pdf", bbox_inches="tight")
```

### Path B: From VCF（快速路径）

已有多样本 VCF 时，跳过 Step 1，直接从 Step 2 开始。

```bash
# 输入验证
bcftools stats input.vcf.gz | grep "number of samples"
bcftools index input.vcf.gz

# 确认样本数 >= 2 个群体
# 然后执行 Step 2-7（与 Path A 相同）
```

### Bridge Scripts

```
scripts/
├── vcf_to_plink.py          # VCF → PLINK bed/bim/fam
├── parse_admixture.py       # .Q 文件 → 长表（绘图用）
└── aggregate_diversity.py   # 多窗口 π → 汇总 DataFrame
```

#### scripts/vcf_to_plink.py

```python
#!/usr/bin/env python3
"""VCF → PLINK 格式转换 + 群体映射文件生成。"""
import argparse
import subprocess
import polars as pl


def vcf_to_plink(vcf_path: str, pop_map: str, output_prefix: str) -> None:
    """将 VCF 转为 PLINK bed/bim/fam，并验证群体映射。"""
    # VCF → PLINK
    subprocess.run([
        "plink2", "--vcf", vcf_path,
        "--make-bed", "--out", output_prefix,
        "--allow-extra-chr",
    ], check=True)

    # 验证 pop.map 中的样本是否都在 VCF 中
    fam = pl.read_csv(f"{output_prefix}.fam", separator=" ",
                      new_columns=["chr", "sample", "pat", "mat", "sex", "pheno"])
    pop = pl.read_csv(pop_map, separator="\t", new_columns=["sample", "population"])

    missing = pop.filter(~pl.col("sample").is_in(fam["sample"]))
    if len(missing) > 0:
        print(f"WARNING: {len(missing)} samples in pop.map not found in VCF:")
        print(missing)

    print(f"PLINK files: {output_prefix}.bed/bim/fam")
    print(f"Samples: {len(fam)}, Populations: {pop['population'].n_unique()}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--pop-map", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    vcf_to_plink(args.vcf, args.pop_map, args.out)
```

#### scripts/parse_admixture.py

```python
#!/usr/bin/env python3
"""ADMIXTURE .Q 文件 → 长表（用于绘图）。"""
import argparse
import polars as pl


def parse_q_file(q_path: str, fam_path: str, pop_map: str, output: str) -> None:
    """将 ADMIXTURE .Q 矩阵转为长表格式。"""
    # 读取 .Q 文件（空格分隔，无表头）
    q = pl.read_csv(q_path, separator=" ", has_header=False)

    # 从对应 FAM 文件读取样本顺序（ADMIXTURE 使用 FAM 的样本顺序）
    fam = pl.read_csv(fam_path, separator=" ", has_header=False,
                      new_columns=["fid", "iid", "pat", "mat", "sex", "pheno"])
    samples = fam["iid"].to_list()

    # 读取群体映射
    pop = pl.read_csv(pop_map, separator="\t", new_columns=["sample", "population"])

    # 添加样本名（.Q 矩阵行顺序与 FAM 一致）
    q = q.with_row_index("row_idx")
    sample_ids = pl.Series("sample", samples[:len(q)])
    q = q.with_columns(sample_ids.alias("sample"))

    # melt 为长表
    ancestry_cols = [c for c in q.columns if c.startswith("column_")]
    long = q.melt(
        id_vars=["sample", "row_idx"],
        value_vars=ancestry_cols,
        variable_name="cluster",
        value_name="ancestry",
    )

    # 添加群体信息
    long = long.join(pop, on="sample", how="left")
    long = long.drop("row_idx")
    long.write_csv(output, separator="\t")
    print(f"ADMIXTURE long table: {len(long)} rows → {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--q-file", required=True)
    parser.add_argument("--fam-file", required=True, help="对应 PLINK .fam 文件（样本顺序）")
    parser.add_argument("--pop-map", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    parse_q_file(args.q_file, args.fam_file, args.pop_map, args.output)
```

#### scripts/aggregate_diversity.py

```python
#!/usr/bin/env python3
"""汇总多群体 π 计算结果。"""
import argparse
from pathlib import Path
import polars as pl


def aggregate(input_dir: str, output: str) -> None:
    """汇总所有群体的 site-pi 结果。"""
    input_path = Path(input_dir)
    rows = []

    for pi_file in sorted(input_path.glob("*.sites.pi")):
        pop_name = pi_file.stem.replace(".sites", "")
        df = pl.read_csv(pi_file, separator="\t")
        mean_pi = df["PI"].mean()
        rows.append({
            "population": pop_name,
            "mean_pi": mean_pi,
            "n_sites": len(df),
            "n_snps": df.filter(pl.col("N_VARIANTS") > 0).shape[0],
        })

    result = pl.DataFrame(rows).sort("mean_pi", descending=True)
    result.write_csv(output, separator="\t")
    print(result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--input-dir", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    aggregate(args.input_dir, args.output)
```

## Common Pitfalls

1. **MAF 过滤后 SNP < 5K** → 将 MAF 从 0.05 放宽到 0.01；若仍不足，检查样本量和测序深度。
2. **ADMIXTURE 未做 LD pruning** → 必须先 `plink2 --indep-pairwise 50 5 0.2`，否则连锁位点导致祖先成分估计偏差。
3. **K 选择只看 K=2** → 跑 K=2-10，取 CV error 最小值对应的 K。CV error 平台期时选最小 K。
4. **π 异常偏高 (>0.05)** → 检查群体定义是否混入了不同物种或高度分化的亚群。
5. **Fst 矩阵不对称** → 检查 pop.map 是否有样本重复或群体标签错误。
6. **低覆盖度 (<5x) 用 GATK** → 切换 ANGSD 路径，基于基因型似然而非硬调用基因型。
7. **XP-CLR 无信号** → 检查群体分化是否足够（pairwise Fst > 0.05）；分化不足时 XP-CLR 无统计力。
8. **未校正多重检验** → Fst/XP-CLR 用 top 1% 经验阈值而非固定 p 值 cutoff。
9. **样本量 < 5/群体** → 警告用户统计力不足；仅做多样性分析，跳过 ADMIXTURE 和 XP-CLR。
10. **VCF 未索引** → `bcftools index` 后再继续，否则 vcftools 随机访问失败。

## Verification Checklist

### Pipeline 启动前

- [ ] BAM 文件有索引（.bai），`samtools quickcheck` 通过
- [ ] 参考基因组有索引（.fai + .dict）
- [ ] 群体映射文件（pop.map）格式正确（样本名\t群体名）
- [ ] 每群体至少 3 个样本（< 3 时警告）

### 变异检测后（Path A）

- [ ] SNP 数 > 10K
- [ ] 样本缺失率 < 20%
- [ ] 杂合/纯合比例在合理范围

### 过滤后

- [ ] 保留 SNP > 5K
- [ ] LD pruning 已完成（`ld_pruned.prune.in` 存在）
- [ ] PLINK bed/bim/fam 文件齐全

### 结构分析后

- [ ] PCA 前 2 轴解释方差 > 10%
- [ ] ADMIXTURE CV error 在 K=2-10 有明确最小值
- [ ] 群体 ≥ 3 时 ADMIXTURE 已运行

### 多样性/分化后

- [ ] π 在 0.001-0.05 范围
- [ ] Fst 矩阵对称（Fst_AB ≈ Fst_BA）
- [ ] 群体 = 2 时 XP-CLR 已运行

### 最终

- [ ] 所有图表 PDF 已生成（pca, admixture, fst, manhattan）
- [ ] 关键参数记录在日志中（MAF 阈值、K 值、Fst 窗口大小）
- [ ] 输出目录结构完整
