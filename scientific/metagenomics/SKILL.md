---
name: metagenomics
description: >
  Use when analyzing amplicon sequencing (16S/18S/ITS/12S) or shotgun metagenomics
  data for aquatic and environmental microbial communities: ASV inference with
  DADA2, taxonomic profiling with Kraken2/MetaPhlAn, diversity analysis via QIIME2,
  eDNA metabarcoding, and functional profiling with HUMAnN3. Covers sample QC,
  denoising, chimera removal, taxonomy assignment, and community composition analysis.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [metagenomics, qiime2, dada2, kraken2, metaphlan, 16s, amplicon, taxonomy, edna]
    related_skills: [scikit-bio, biopython, phylogenetics, polars, seaborn]
---

# Metagenomics: Amplicon & Shotgun Community Analysis

## Overview

宏基因组学分析技能，覆盖扩增子测序（16S/18S/ITS/12S）和鸟枪法宏基因组两条主流工作流程。

| 工作流 | 数据类型 | 核心工具 | 输出 |
|--------|---------|---------|------|
| A. 扩增子 | 16S/18S/ITS amplicon | QIIME2 + DADA2 | ASV 表 + 分类注释 + 多样性 |
| B. 鸟枪法 | shotgun metagenomics | Kraken2 + Bracken | 物种丰度谱 |
| B-alt | shotgun metagenomics | MetaPhlAn | 种水平标记基因谱 |
| C. 功能分析 | shotgun metagenomics | HUMAnN3 | 通路/基因家族丰度 |

**核心场景：**
- 水生微生物组分析（水柱、沉积物、生物膜、肠道）
- eDNA 宏条形码监测（鱼类 12S、无脊椎动物 COI）
- 环境梯度的群落组成比较（淡水 vs 海水、水深梯度）
- 低生物量样本的污染控制与去污染
- 物种水平的宏基因组 profiling（MetaPhlAn marker genes）

## When to Use

- 需要对 16S/18S/ITS 扩增子数据进行 ASV 推断和分类学注释
- 使用 QIIME2 框架进行群落多样性分析（Alpha/Beta diversity）
- 对鸟枪法宏基因组 reads 进行物种分类（Kraken2 k-mer 方法）
- 需要种水平的宏基因组丰度估计（MetaPhlAn 标记基因方法）
- eDNA 环境样本的宏条形码分析（水体、沉积物、生物膜）
- 功能通路分析（HUMAnN3，从 shotgun 数据推断代谢功能）

**不适用于：**
- 群落多样性的统计检验与排序可视化（使用 `scikit-bio` skill）
- 系统发育树构建与物种界定（使用 `phylogenetics` skill）
- 单基因组组装与注释（使用 metagenome-assembled genome 专用工具如 MetaBAT2）
- 转录组差异表达分析（使用 `pydeseq2` / `bulk-rnaseq` skill）
- 群体遗传学分析（Fst、STRUCTURE 等，使用 `biopython` skill）

## Installation

### QIIME2 环境（独立 conda 环境，与其他分析隔离）

```bash
# QIIME2 2024.x 版本（根据官方最新发行版调整版本号）
# 必须使用 conda/mamba，不支持 pip 安装
mamba create -n qiime2 -y \
  -c https://packages.qiime2.org/qiime2/2024.10/amplicon/released \
  -c https://packages.qiime2.org/qiime2/2024.10/amplicon/passed \
  -c conda-forge -c bioconda \
  qiime2-amplicon

mamba activate qiime2

# 验证安装
qiime info
```

### Kraken2 + MetaPhlAn 环境

```bash
mamba create -n metagenomics -y \
  -c bioconda -c conda-forge \
  kraken2 bracken metaphlan humann3 \
  fastp multiqc

mamba activate metagenomics

# 验证安装
kraken2 --version
metaphlan --version
humann --version
```

### Python 辅助分析包

```bash
# 追加到 metagenomics 环境中
mamba install -n metagenomics -y -c conda-forge \
  pandas polars matplotlib seaborn scikit-bio biom-format
```

**注意事项：**
- QIIME2 必须用独立 conda 环境，不要与其他工具混装
- Kraken2 分类数据库需单独下载（标准库 ~50 GB，精简库 ~8 GB）
- MetaPhlAn 首次运行会自动下载标记基因数据库（~2 GB）

### 参考数据库下载

```bash
# Kraken2 标准库（~50 GB，含细菌/古菌/病毒/人类；精简版用 --download-library 子集）
kraken2-build --standard --threads 8 --db $HOME/kraken2_db

# 或精简库（~8 GB，仅细菌+古菌+病毒）
kraken2-build --download-library bacteria --download-library archaea --download-library viral \
  --db $HOME/kraken2_db_mini
kraken2-build --build --threads 8 --db $HOME/kraken2_db_mini

# Bracken 数据库（与 Kraken2 库配套，用于丰度校正）
bracken-build -d $HOME/kraken2_db -t 8 -k 35 -l 150

# MetaPhlAn 标记基因库（首次运行自动下载，也可手动预下载）
metaphlan --install --index mpa_vOct22_CHOCOPhlAnSGB_202403
```

> 数据库路径在使用时通过 `--db` 参数指定；同一台服务器只需下载一次，多项目复用。
- eDNA 分析建议构建本地物种参考数据库以提高分类精度

## Workflow

### 决策路由

| 场景 | 推荐工作流 | 关键工具 |
|------|-----------|---------|
| 16S/18S 扩增子，物种组成分析 | Workflow A | QIIME2 + DADA2 |
| 鸟枪法宏基因组，快速分类 | Workflow B | Kraken2 + Bracken |
| 鸟枪法，种水平丰度估计 | Workflow B-alt | MetaPhlAn |
| eDNA 宏条形码（环境样本） | Workflow A + 自定义 DB | QIIME2 + DADA2 + custom reference |
| 功能通路分析（从 shotgun 数据） | Workflow C | HUMAnN3 |
| 12S rRNA 鱼类 eDNA | Workflow A + 12S DB | QIIME2 + DADA2 + fish reference |

---

### Workflow A: 扩增子测序分析（QIIME2 + DADA2）

#### Step A1: 数据导入与质控

```bash
# 激活 QIIME2 环境
conda activate qiime2

# 准备 manifest 文件（paired-end 数据）
# 格式：sample-id,absolute-filepath,direction
# sample-1,/path/to/sample1_R1.fastq.gz,forward
# sample-1,/path/to/sample1_R2.fastq.gz,reverse

# 导入为 QIIME2 artifact
qiime tools import \
  --type 'SampleData[PairedEndSequencesWithQuality]' \
  --input-path manifest.tsv \
  --output-path demux-paired.qza \
  --input-format PairedEndFastqManifestPhred33V2

# 查看质量概况
qiime demux summarize \
  --i-data demux-paired.qza \
  --o-visualization demux-summary.qzv

# 在 https://view.qiime2.org 查看 demux-summary.qzv
# 根据质量分布确定 DADA2 截断长度
```

#### Step A2: DADA2 去噪与 ASV 推断

```bash
# DADA2 denoise-paired（ paired-end 数据）
# --p-trunc-len-f/r: 根据质量概况设定截断长度
# --p-trim-left-f/r: 去除引物残留（通常 17-20 bp 对应引物长度）
qiime dada2 denoise-paired \
  --i-demultiplexed-seqs demux-paired.qza \
  --p-trunc-len-f 250 \
  --p-trunc-len-r 200 \
  --p-trim-left-f 19 \
  --p-trim-left-r 20 \
  --p-n-threads 8 \
  --o-table feature-table.qza \
  --o-representative-sequences rep-seqs.qza \
  --o-denoising-stats denoise-stats.qza

# 查看去噪统计
qiime metadata tabulate \
  --m-input-file denoise-stats.qza \
  --o-visualization denoise-stats.qzv

# 查看 ASV 丰度表概况
qiime feature-table summarize \
  --i-table feature-table.qza \
  --o-visualization feature-table-summary.qzv
```

**DADA2 关键参数说明：**

| 参数 | 含义 | 建议值 |
|------|------|--------|
| `--p-trunc-len-f` | 正向 reads 截断长度 | 质量下降到 Q20 的位置 |
| `--p-trunc-len-r` | 反向 reads 截断长度 | 质量下降到 Q20 的位置 |
| `--p-trim-left-f/r` | 去除引物序列 | 引物长度（如 19/20） |
| `--p-max-ee-f/r` | 最大期望错误数 | 默认 2.0，低质量数据可调为 3.0 |
| `--p-n-threads` | 并行线程数 | CPU 核数 |

#### Step A3: 分类学注释

```bash
# 下载预训练的 SILVA 分类器（16S 数据）
# 或 Greengenes2（QIIME2 2024.x 推荐）
qiime feature-classifier classify-sklearn \
  --i-classifier gg-2024.10-515-806-nb-classifier.qza \
  --i-reads rep-seqs.qza \
  --o-classification taxonomy.qza

# 18S 数据使用 PR2 数据库
# 12S 鱼类 eDNA 使用自定义参考数据库（见下方自定义 DB 章节）

# 查看分类结果
qiime metadata tabulate \
  --m-input-file taxonomy.qza \
  --o-visualization taxonomy.qzv

# 过滤：去除线粒体和叶绿体序列
qiime taxa filter-table \
  --i-table feature-table.qza \
  --i-taxonomy taxonomy.qza \
  --p-exclude-ids "mitochondria,chloroplast" \
  --o-filtered-table feature-table-filtered.qza
```

#### Step A4: 多样性分析

```bash
# 核心多样性指标（一站式计算）
# --p-sampling-depth: rarefaction 深度（根据 feature-table-summary 确定）
qiime diversity core-metrics-phylogenetic \
  --i-table feature-table-filtered.qza \
  --i-phylogeny rooted-tree.qza \
  --p-sampling-depth 5000 \
  --m-metadata-file sample-metadata.tsv \
  --output-dir core-metrics-results

# 输出：shannon_vector, bray_curtis/unifrac 距离矩阵, pcoa, Emperor 3D 可视化

# Alpha 多样性组间比较（Kruskal-Wallis）
qiime diversity alpha-group-significance \
  --i-alpha-diversity core-metrics-results/shannon_vector.qza \
  --m-metadata-file sample-metadata.tsv \
  --o-visualization core-metrics-results/shannon-group-significance.qzv

# Beta 多样性 PERMANOVA
qiime diversity beta-group-significance \
  --i-distance-matrix core-metrics-results/bray_curtis_distance_matrix.qza \
  --m-metadata-file sample-metadata.tsv \
  --m-metadata-column habitat \
  --p-pairwise \
  --o-visualization core-metrics-results/bray-curtis-habitat-significance.qzv
```

#### Step A5: 差异丰度分析（ANCOM-BC）

```bash
# ANCOM-BC：处理组成数据的差异丰度检验
# 需要先添加 pseudocount
qiime composition add-pseudocount \
  --i-table feature-table-filtered.qza \
  --o-composition-table comp-table.qza

# 在属水平做 ANCOM 检验
qiime composition ancom \
  --i-table comp-table.qza \
  --m-metadata-file sample-metadata.tsv \
  --m-metadata-column habitat \
  --o-visualization ancom-habitat.qzv
```

---

### Workflow B: 鸟枪法宏基因组（Kraken2 + Bracken）

#### Step B1: reads 质控

```bash
# fastp：快速质控（去接头、质量过滤、去重复）
fastp \
  -i sample_R1.fastq.gz \
  -I sample_R2.fastq.gz \
  -o sample_R1_clean.fastq.gz \
  -O sample_R2_clean.fastq.gz \
  --detect_adapter_for_pe \
  --qualified_quality_phred 20 \
  --length_required 50 \
  --thread 8 \
  --html fastp_report.html \
  --json fastp_report.json

# 多样本汇总报告
multiqc . -o multiqc_output/
```

#### Step B2: Kraken2 分类

```bash
# 构建 Kraken2 数据库（首次使用）
# kraken2-build --download-library bacteria,archaea,viral,human --db kraken2_db
# kraken2-build --download-taxonomy --db kraken2_db && kraken2-build --build --db kraken2_db --threads 16

# 分类（paired-end）
kraken2 \
  --db kraken2_db \
  --paired \
  sample_R1_clean.fastq.gz sample_R2_clean.fastq.gz \
  --output sample_kraken2.out \
  --report sample_kraken2_report.txt \
  --threads 8 \
  --confidence 0.1 \
  --use-names

# 批量处理：用 for 循环遍历所有样本，替换文件名变量即可
```

#### Step B3: Bracken 丰度估计

```bash
# Bracken：从 Kraken2 结果重新估计物种丰度
# -l: reads 长度（用于丰度校正）
# -r: 分类层级（S=种, G=属, F=科, O=目, C=纲, P=门, D=域）
bracken \
  -d kraken2_db \
  -i sample_kraken2_report.txt \
  -o sample_bracken_species.txt \
  -l 150 \
  -r S \
  -t 10  # 最少 reads 数阈值

# 汇总多样本的 Bracken 结果（Python）
```

```python
import polars as pl
from pathlib import Path

# 解析多样本 Bracken 物种丰度报告并合并
bracken_files = list(Path("results").glob("*_bracken_species.txt"))
col_names = ["name", "taxonomy_id", "taxonomy_lvl", "kraken_assigned_reads",
             "added_reads", "new_est_reads", "fraction_total_reads"]

all_dfs = []
for bf in bracken_files:
    df = pl.read_csv(bf, separator="\t", has_header=True, new_columns=col_names)
    df = df.with_columns(
        pl.lit(bf.stem.replace("_bracken_species", "")).alias("sample"),
        (pl.col("fraction_total_reads") * 100).alias("relative_abundance_pct"),
    ).filter(pl.col("relative_abundance_pct") > 0.1)
    all_dfs.append(df)

# 透视为物种 x 样本的丰度矩阵
abundance_table = pl.concat(all_dfs)
pivot_table = abundance_table.pivot(
    values="relative_abundance_pct", index="name", columns="sample",
).fill_null(0.0)
pivot_table.write_csv("species_abundance_matrix.csv")

# Top 20 物种
top20 = (abundance_table.group_by("name")
         .agg(pl.col("relative_abundance_pct").mean().alias("mean_abundance"))
         .sort("mean_abundance", descending=True).head(20))
print(f"共 {pivot_table.shape[0]} 物种, {pivot_table.shape[1]-1} 样本")
print(top20)
```

---

### Workflow B-alt: MetaPhlAn 种水平 Profiling

```bash
# MetaPhlAn：基于标记基因的种水平分析（比 Kraken2 更精确的种水平分辨率）

# 单样本分析
metaphlan \
  sample_R1_clean.fastq.gz,sample_R2_clean.fastq.gz \
  --input_type fastq \
  --bowtie2out sample_bowtie2.bz2 \
  -o sample_metaphlan_profile.txt \
  --nproc 8 \
  --unknown-estimation

# 合并多样本结果
ls *_metaphlan_profile.txt | xargs merge_metaphlan_tables.py -o merged_abundance

# 多样本结果已自动合并为统一的物种丰度表
```

```python
import polars as pl

# 读取 MetaPhlAn 合并丰度表，提取种水平结果
mp_df = pl.read_csv("merged_abundance.tsv", separator="\t", skip_rows=1, has_header=True)
# MetaPhlAn clade_name 格式为 pipe-delimited lineage
# 种级分类单元在最后，用 contains("|s__") 过滤
species_rows = mp_df.filter(pl.col("clade_name").str.contains("|s__"))
print(f"检测到 {species_rows.shape[0]} 个物种")

# 筛选至少在 1 个样本中相对丰度 > 1% 的物种
sample_cols = [c for c in species_rows.columns if c != "clade_name"]
species_filtered = species_rows.filter(
    pl.any_horizontal([pl.col(c) > 1.0 for c in sample_cols])
)
species_filtered.write_csv("metaphlan_species_filtered.csv")
print(f"过滤后保留 {species_filtered.shape[0]} 个高丰度物种")
```

---

### Workflow C: 功能分析（HUMAnN3 概览）

```bash
# HUMAnN3：从 shotgun 数据推断功能通路和基因家族丰度（依赖 MetaPhlAn）
humann \
  --input sample_R1_clean.fastq.gz \
  --output humann_output/ \
  --threads 8

# 输出：genefamilies.tsv (UniRef90), pathabundance.tsv (MetaCyc), pathcoverage.tsv

# 合并多样本 + 归一化
humann_join_tables --input humann_output/ --output all_pathabundance.tsv --file_name pathabundance
humann_rename_table --input all_pathabundance.tsv --output pathabundance_kegg.tsv --names metacyc-rxn
```

---

### 自定义参考数据库（eDNA 分析）

```python
import subprocess

# 构建 QIIME2 兼容的本地物种参考数据库（eDNA 分析）
# 参考 FASTA 头部格式：>seq_id k__...;p__...;c__...;o__...;f__...;g__...;s__...

ref_seqs = "local_fish_12S_references.fasta"
ref_taxonomy = "local_fish_12S_taxonomy.tsv"

# 导入参考序列和分类信息
subprocess.run(["qiime", "tools", "import", "--type", "FeatureData[Sequence]",
                "--input-path", ref_seqs, "--output-path", "ref-seqs.qza"], check=True)
subprocess.run(["qiime", "tools", "import", "--type", "FeatureData[Taxonomy]",
                "--input-format", "HeaderlessTSVTaxonomyFormat",
                "--input-path", ref_taxonomy, "--output-path", "ref-taxonomy.qza"], check=True)

# 训练 Naive Bayes 分类器
subprocess.run(["qiime", "feature-classifier", "fit-classifier-naive-bayes",
                "--i-reference-reads", "ref-seqs.qza",
                "--i-reference-taxonomy", "ref-taxonomy.qza",
                "--o-classifier", "local-fish-12S-classifier.qza"], check=True)
print("自定义 12S 鱼类分类器构建完成")
```

---

### eDNA 样本的特殊处理

```python
import polars as pl


def decontaminate_edna(
    feature_table_path: str,
    metadata_path: str,
    prevalence_threshold: float = 0.5,
    frequency_threshold: float = 0.01,
) -> pl.DataFrame:
    """基于阴性对照的去污染（prevalence + frequency 双标准）。
    在阴性对照中高频出现且真实样本中低丰度的 ASV 视为污染物。"""
    table = pl.read_csv(feature_table_path)
    # 第一列通常是 Feature ID，作为行标识
    first_col = table.columns[0]
    metadata = pl.read_csv(metadata_path)

    controls = metadata.filter(pl.col("sample_type") == "negative_control")["sample_id"].to_list()
    real = metadata.filter(pl.col("sample_type") == "environmental")["sample_id"].to_list()

    # 对照中的 prevalence（出现频率）
    ctrl_table = table.select(controls)
    prevalence = pl.sum_horizontal(ctrl_table > 0) / len(controls)

    # 真实样本中的平均相对丰度
    real_table = table.select(real)
    relative = real_table / pl.sum_horizontal(real_table)
    mean_freq = pl.sum_horizontal(relative) / relative.shape[1]

    # 标记并去除污染物
    is_contam = (prevalence > prevalence_threshold) & (mean_freq < frequency_threshold)
    clean_cols = [c for c, contam in zip(table.columns, is_contam.to_list()) if not contam]
    clean_table = table.select(clean_cols)

    print(f"去除 {len(table.columns) - len(clean_cols)} 个污染 ASV，保留 {len(clean_cols)} 个")
    return clean_table


clean_table = decontaminate_edna("feature_table.csv", "sample_metadata.csv")
clean_table.write_csv("feature_table_decontaminated.csv")
```

---

### 物种丰度可视化

```python
import matplotlib.pyplot as plt
import polars as pl


def plot_top_species_stacked(
    abundance_df: pl.DataFrame, top_n: int = 15, output_path: str = "species_composition.png",
) -> None:
    """绘制 Top N 物种的堆叠柱状图。"""
    sample_cols = [c for c in abundance_df.columns if c != "name"]
    top_names = (abundance_df.with_columns(pl.mean_horizontal(sample_cols).alias("m"))
                 .sort("m", descending=True).head(top_n)["name"].to_list())
    pdf = abundance_df.filter(pl.col("name").is_in(top_names)).to_pandas().set_index("name")

    fig, ax = plt.subplots(figsize=(14, 8))
    pdf.plot.bar(stacked=True, ax=ax, colormap="Set3", width=0.85)
    ax.set_ylabel("Relative Abundance (%)")
    ax.set_title(f"Top {top_n} Species Composition")
    ax.legend(title="Species", bbox_to_anchor=(1.05, 1), loc="upper left", fontsize=8)
    plt.xticks(rotation=45, ha="right")
    plt.tight_layout()
    fig.savefig(output_path, dpi=300, bbox_inches="tight")
    plt.close()


# Bracken / MetaPhlAn 结果均可用此函数
abundance = pl.read_csv("species_abundance_matrix.csv")
plot_top_species_stacked(abundance, top_n=20, output_path="species_composition.png")
```

## Common Pitfalls

1. **DADA2 截断长度设置不当** --> 截断过短会丢失有效序列，过长则保留低质量碱基导致 ASV 数量虚高。必须根据 `demux-summary.qzv` 的质量分布图确定 Q20 下降点
2. **引物未去除直接运行 DADA2** --> 引物序列会干扰去噪和嵌合体检测。使用 `--p-trim-left-f/r` 参数或先运行 `cutadapt`
3. **Kraken2 数据库与样本来源不匹配** --> 标准数据库缺少水生环境特有物种，eDNA 分析需补充本地参考序列或使用专用数据库（如 MIDORI2 for 12S）
4. **未设置阴性对照** --> eDNA 和低生物量样本极易受试剂和环境污染。field blank 和 extraction blank 是必须的，用于后续去污染过滤
5. **Bracken 丰度估计时 reads 长度参数错误** --> `-l` 参数应与实际 reads 长度匹配，错误设置会导致丰度估计偏差
6. **MetaPhlAn 对非模式生物覆盖不足** --> MetaPhlAn 的标记基因数据库偏向已知模式物种，水生环境中的未培养微生物可能被遗漏。与 Kraken2 互补使用
7. **rarefaction 深度选择不当** --> 深度过低丢失信息，过高排除大量样本。应在 `feature-table-summary` 中查看各样本测序量，选择覆盖大部分样本的合理深度
8. **组成数据的统计检验** --> ASV 丰度表是组成数据（compositional），直接使用 t-test/ANOVA 会产生假阳性。必须使用 ANCOM-BC 或 ALDEx2 等专为组成数据设计的方法
9. **Kraken2 confidence 参数默认值偏高** --> 默认 `--confidence 0.2` 对短 reads 可能过严，水生 eDNA 短片段建议调为 `0.05-0.1`
10. **多工具结果不一致** --> Kraken2（k-mer 方法）和 MetaPhlAn（标记基因方法）在种水平可能有分歧，建议交叉验证并报告两者的一致性

## Verification Checklist

- [ ] DADA2 去噪统计已查看（`denoise-stats.qzv`），filtered/merged 比例合理（通常 > 50% merged）
- [ ] ASV 表非空，样本总数与实验设计一致
- [ ] 分类注释覆盖 > 80% 的 ASV（未分类比例过高说明参考数据库不匹配）
- [ ] 线粒体和叶绿体序列已从 ASV 表中过滤
- [ ] rarefaction 深度已合理选择并记录
- [ ] 阴性对照样本已用于去污染过滤（eDNA/低生物量样本）
- [ ] Kraken2 分类结果中 unclassified 比例已记录（通常 < 30% 为合理）
- [ ] Bracken 物种丰度表已生成，总和接近 Kraken2 的 classified reads
- [ ] MetaPhlAn 输出的 UNCLASSIFIED 行比例 < 20%
- [ ] 差异丰度分析使用了组成数据方法（ANCOM-BC / ALDEx2），非普通统计检验
- [ ] 多样性分析的 PCoA 图中样本分组与实验假设一致
- [ ] 所有中间文件和参数已记录，流程可复现
