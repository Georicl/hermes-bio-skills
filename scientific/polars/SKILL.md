---
name: polars
description: >
  Use when processing large-scale genomics and multi-omics data tables in aquatic
  biology research. Polars is a Rust-based DataFrame library (10-100x faster than
  pandas) with lazy evaluation, parallel execution, and out-of-core support. This
  skill covers patterns for reading large counts matrices, joining multi-source
  annotations, multi-omics integration (transcriptomics + proteomics + metabolomics),
  and pivot/melt reshaping. Replaces pandas in all bioinformatics data wrangling tasks.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [polars, dataframe, genomics, multi-omics, aquatic-biology, performance]
    related_skills: [pydeseq2, bulk-rnaseq, pathway-enrichment, scikit-learn, seaborn, matplotlib, variant-calling, population-genetics, comparative-genomics, metagenomics, busco-assessment, population-genomics-pipeline]
---

# Polars 高性能数据表处理

## Overview

Polars 是基于 Rust 的高性能 DataFrame 库，专为大规模数据表设计。在水生
生物多组学研究中，数据规模常常超出 pandas 的舒适区：上万基因 × 数十样本
的 counts matrix、百万行 VCF 注释、多组学交叉整合。Polars 通过 lazy
evaluation（惰性求值）、parallel execution（并行执行）和 out-of-core
（外存计算）能力，提供比 pandas 快 10-100 倍的数据处理体验。

核心优势（对比 pandas）：
- **Lazy evaluation**：构建查询计划后一次性优化执行，减少中间内存分配
- **并行计算**：自动利用多核 CPU，无需 multiprocessing 包装
- **Out-of-core**：`scan_csv()` / `scan_parquet()` 流式读取超出内存的文件
- **表达力强**：链式操作 + 类型安全，避免 pandas 的 chained assignment 陷阱
- **零拷贝互操作**：与 PyArrow、NumPy 零拷贝共享内存

## When to Use

- 处理大型基因表达矩阵（>100MB counts matrix）
- 多源数据关联：gene annotation + expression + variant 多表 join
- 多组学整合：转录组 + 蛋白质组 + 代谢组交叉分析
- VCF 注释表解析（百万行级）
- 需要 pivot/melt 重塑数据形状
- 需要流式处理超出内存的基因组文件

**不适用于：**
- 纯数值矩阵运算（使用 NumPy / SciPy）
- 统计建模（使用 statsmodels / PyDESeq2）
- 绘图（使用 seaborn / matplotlib，Polars 只负责数据准备）
- 单行脚本或交互式探索（pandas 在 Jupyter 中仍有交互优势）

## Installation

```bash
pip install polars

# 可选：Parquet 支持（推荐，比 CSV 快 5-10x）
pip install polars[pyarrow]

# 可选：数据库连接
pip install polars[connectorx]
```

## Workflow

### 基础操作速查

```python
import polars as pl

# ========== 读取数据 ==========
# CSV（小文件，一次性加载）
df = pl.read_csv("counts_matrix.csv")

# CSV（大文件，惰性流式读取）
df_lazy = pl.scan_csv("large_counts.csv")  # 返回 LazyFrame

# Parquet（推荐格式，列式存储，压缩+快读）
df = pl.read_parquet("counts_matrix.parquet")
df_lazy = pl.scan_parquet("large_counts.parquet")

# TSV（生物信息学常用）
df = pl.read_csv("annotation.tsv", separator="\t")

# ========== 基础查询链 ==========
result = (
    df
    .filter(pl.col("padj") < 0.05)           # 筛选
    .with_columns(                             # 新增/修改列
        pl.col("log2FoldChange").abs().alias("abs_log2FC"),
    )
    .sort("padj")                              # 排序
    .select(["gene_id", "log2FoldChange", "padj"])  # 选列
    .head(100)                                 # 前 100 行
)
```

### Pattern 1: 大型 Counts Matrix 读取与处理

水生生物转录组研究中，counts matrix 可能包含 50,000+ genes × 50+ samples。

```python
# 读取大型 counts matrix（惰性模式，不立即加载到内存）
counts_lazy = pl.scan_csv(
    "counts_matrix.csv",
    schema={
        "gene_id": pl.Utf8,
        # 其他列自动推断为数值型
    },
)

# 基本统计（惰性计算，一次性优化执行计划）
stats = (
    counts_lazy
    .select(
        pl.col("gene_id").count().alias("total_genes"),
        # 计算所有样本列的均值（排除 gene_id）
        *[pl.col(c).mean().alias(f"{c}_mean")
          for c in counts_lazy.columns if c != "gene_id"]
    )
    .collect()  # 触发实际计算
)

# 过滤低表达基因（惰性模式）
sample_cols = [c for c in counts_lazy.columns if c != "gene_id"]
min_samples = 3
min_count = 10

# 构建过滤条件：至少 min_samples 个样本的 count >= min_count
filter_expr = pl.lit(0)
for col in sample_cols:
    filter_expr = filter_expr + (pl.col(col) >= min_count).cast(pl.Int32)

filtered_lazy = counts_lazy.filter(filter_expr >= min_samples)

# 收集结果（此时才真正读取和计算）
filtered_df = filtered_lazy.collect()
print(f"原始基因数: {counts_lazy.select(pl.len()).collect().item()}")
print(f"过滤后基因数: {filtered_df.shape[0]}")
```

### Pattern 2: 多源数据 Join

基因组研究中经常需要将多个来源的数据关联在一起。

```python
# 场景：关联 gene annotation + expression + variant 数据

# 1. 基因注释表（来自 eggNOG-mapper 或 Ensembl）
annotation = pl.read_csv("gene_annotation.tsv", separator="\t").select(
    pl.col("gene_id"),
    pl.col("gene_name"),
    pl.col("chromosome"),
    pl.col("start"),
    pl.col("end"),
    pl.col("description"),
)

# 2. 差异表达结果（来自 pydeseq2）
de_results = pl.read_csv("dea_results.csv").select(
    pl.col("gene_id"),
    pl.col("log2FoldChange"),
    pl.col("padj"),
    pl.col("baseMean"),
)

# 3. 变异检测结果（来自 VCF 注释）
variants = pl.read_csv("variant_annotations.tsv", separator="\t").select(
    pl.col("gene_id").alias("var_gene_id"),
    pl.col("variant_id"),
    pl.col("impact"),       # HIGH / MODERATE / LOW / MODIFIER
    pl.col("consequence"),
)

# 多表 Join：annotation ← de_results ← variants
integrated = (
    annotation
    .join(de_results, on="gene_id", how="left")    # 左连接保留所有注释基因
    .join(
        variants,
        left_on="gene_id",
        right_on="var_gene_id",
        how="left",
    )
    .with_columns(
        # 标记是否有变异 + 是否差异表达
        pl.col("variant_id").is_not_null().alias("has_variant"),
        pl.col("padj").is_not_null().alias("is_expressed"),
        (pl.col("padj").is_not_null() & (pl.col("padj") < 0.05)).alias("is_de"),
    )
)

# 筛选：差异表达且有 HIGH impact 变异的基因
priority_genes = integrated.filter(
    pl.col("is_de") & (pl.col("impact") == "HIGH")
).sort("padj")

print(f"差异表达 + 高影响变异基因: {priority_genes.shape[0]}")
priority_genes.write_csv("priority_genes.csv")
```

### Pattern 3: 多组学整合 (Multi-Omics Integration)

水生生物研究常结合转录组、蛋白质组和代谢组数据。

```python
# ========== 多组学数据整合 ==========

# 转录组：基因表达 (DE 结果)
transcriptomics = pl.read_csv("rna_de_results.csv").select(
    pl.col("gene_id"),
    pl.col("log2FoldChange").alias("rna_log2FC"),
    pl.col("padj").alias("rna_padj"),
)

# 蛋白质组：蛋白定量 (来自 MaxQuant/DIA-NN 等)
proteomics = pl.read_csv("protein_quant.csv").select(
    pl.col("gene_id"),
    pl.col("log2FoldChange").alias("prot_log2FC"),
    pl.col("qvalue").alias("prot_qvalue"),
)

# 代谢组：代谢物丰度（通过 KEGG ID 关联到基因/酶）
metabolomics = pl.read_csv("metabolite_results.csv").select(
    pl.col("kegg_id"),        # 代谢物 KEGG ID
    pl.col("metabolite_name"),
    pl.col("fold_change").alias("metab_FC"),
    pl.col("pvalue").alias("metab_pvalue"),
)

# 酶-代谢物映射（KEGG 反应表）
enzyme_metabolite = pl.read_csv("kegg_enzyme_metabolite.tsv", separator="\t").select(
    pl.col("gene_id"),
    pl.col("kegg_id"),
)

# 三层整合：转录组 ← 蛋白质组 ← (代谢组 via 酶映射)
multi_omics = (
    transcriptomics
    # 转录组 × 蛋白质组（基于 gene_id）
    .join(proteomics, on="gene_id", how="full", coalesce=True)
    # 关联酶-代谢物映射
    .join(enzyme_metabolite, on="gene_id", how="left")
    # 关联代谢组结果
    .join(metabolomics, on="kegg_id", how="left")
)

# 多层一致性分析
consistency = (
    multi_omics
    .filter(
        pl.col("rna_log2FC").is_not_null() &
        pl.col("prot_log2FC").is_not_null()
    )
    .with_columns(
        # 转录-蛋白相关性指标
        (pl.col("rna_log2FC") * pl.col("prot_log2FC")).alias("direction_consistent"),
        # 多层显著性综合评分
        (
            (pl.col("rna_padj") < 0.05).cast(pl.Int32) +
            (pl.col("prot_qvalue") < 0.05).cast(pl.Int32) +
            (pl.col("metab_pvalue").is_not_null() & (pl.col("metab_pvalue") < 0.05)).cast(pl.Int32)
        ).alias("multi_significance_score"),
    )
)

# 筛选多层一致的显著变化
multi_sig = consistency.filter(
    (pl.col("multi_significance_score") >= 2) &
    (pl.col("direction_consistent") > 0)  # 方向一致
).sort("multi_significance_score", descending=True)

multi_sig.write_csv("multi_omics_consistent.csv")
print(f"多层一致显著基因/通路: {multi_sig.shape[0]}")
```

### Pattern 4: Pivot / Melt 数据重塑

```python
# ========== Melt: 宽表 → 长表 ==========
# 适用场景：counts matrix (genes × samples) → 长表 (gene_id, sample, count)

counts_wide = pl.read_csv("counts_matrix.csv")
sample_cols = [c for c in counts_wide.columns if c != "gene_id"]

counts_long = counts_wide.melt(
    id_vars="gene_id",
    value_vars=sample_cols,
    variable_name="sample_id",
    value_name="count",
)

# 长表便于分组统计
mean_per_gene = (
    counts_long
    .group_by("gene_id")
    .agg(
        pl.col("count").mean().alias("mean_count"),
        pl.col("count").std().alias("std_count"),
        pl.col("count").sum().alias("total_count"),
    )
    .sort("mean_count", descending=True)
)

# ========== Pivot: 长表 → 宽表 ==========
# 适用场景：样本元数据 (sample, factor, value) → 宽表

metadata_long = pl.read_csv("sample_metadata_long.csv")
# 假设列: sample_id, metadata_key, metadata_value

metadata_wide = metadata_long.pivot(
    values="metadata_value",
    index="sample_id",
    columns="metadata_key",
)

# ========== 实用组合：表达矩阵 + 元数据合并后 pivot ==========
# 先 melt 表达矩阵，join 元数据，再 pivot 回去添加元数据列

expr_annotated = (
    counts_long
    .join(metadata_wide, on="sample_id", how="left")
    # 按处理组计算平均表达
    .group_by(["gene_id", "treatment"])
    .agg(pl.col("count").mean().alias("mean_count"))
    # pivot 回宽表：每列是一个处理组的平均表达
    .pivot(
        values="mean_count",
        index="gene_id",
        columns="treatment",
    )
)

expr_annotated.write_csv("mean_expression_by_treatment.csv")
```

### Pattern 5: Out-of-Core 大文件处理

```python
# ========== Out-of-Core: 处理超出内存的 VCF 注释文件 ==========

# scan_csv 不会立即读取整个文件，而是构建惰性查询计划
vcf_lazy = pl.scan_csv(
    "variants_annotated.tsv",
    separator="\t",
    comment_prefix="#",   # 跳过 VCF 头部注释
)

# 仅提取 HIGH impact 变异（流式过滤，不需要加载整个文件）
high_impact = (
    vcf_lazy
    .filter(pl.col("IMPACT") == "HIGH")
    .select([
        "CHROM", "POS", "REF", "ALT",
        "Gene_Name", "Consequence", "IMPACT",
    ])
    # 分块收集（每次处理 chunk_size 行）
    .collect(streaming=True)
)

high_impact.write_csv("high_impact_variants.csv")

# ========== Parquet 转换（强烈推荐） ==========
# 将常用 CSV/TSV 转为 Parquet，后续读取快 5-10x

def csv_to_parquet(input_csv: str, output_parquet: str, separator: str = ",") -> None:
    """将 CSV/TSV 转为 Parquet（流式，不占用大量内存）"""
    (
        pl.scan_csv(input_csv, separator=separator)
        .sink_parquet(output_parquet)  # 流式写入，不会 OOM
    )
    print(f"已转换: {input_csv} → {output_parquet}")

# 批量转换
csv_to_parquet("counts_matrix.csv", "counts_matrix.parquet")
csv_to_parquet("gene_annotation.tsv", "gene_annotation.parquet", separator="\t")
```

### Pattern 6: BUSCO 结果汇总与 Salmon 批量导入

```python
# ========== BUSCO 结果汇总 ==========
# 汇总多个样本/组装的 BUSCO 评估结果

from pathlib import Path

def aggregate_busco_results(busco_dirs: list[str]) -> pl.DataFrame:
    """汇总多个 BUSCO 运行的 short_summary 文件"""
    rows = []
    for d in busco_dirs:
        summary_files = list(Path(d).glob("short_summary*.txt"))
        for sf in summary_files:
            lines = sf.read_text().splitlines()
            metrics = {}
            for line in lines:
                if "Complete BUSCOs" in line and "Complete and single-copy" not in line:
                    metrics["complete"] = int(line.strip().split()[0])
                elif "Complete and single-copy" in line:
                    metrics["single_copy"] = int(line.strip().split()[0])
                elif "Complete and duplicated" in line:
                    metrics["duplicated"] = int(line.strip().split()[0])
                elif "Fragmented" in line:
                    metrics["fragmented"] = int(line.strip().split()[0])
                elif "Missing" in line:
                    metrics["missing"] = int(line.strip().split()[0])
                elif "Total BUSCO groups" in line:
                    metrics["total"] = int(line.strip().split()[0])
            metrics["sample"] = Path(d).name
            rows.append(metrics)
    return pl.DataFrame(rows)

# ========== Salmon quant 批量导入 ==========
# 与 bulk-rnaseq 技能的 build_counts_matrix.py 类似，但纯 Polars 实现

def salmon_to_counts_matrix(salmon_dir: str) -> pl.DataFrame:
    """从 Salmon quant 目录批量导入构建 counts matrix"""
    salmon_path = Path(salmon_dir)
    sample_dfs = []

    for quant_file in sorted(salmon_path.glob("*/quant.sf")):
        sample_name = quant_file.parent.name
        df = pl.read_csv(quant_file, separator="\t")
        sample_df = df.select(
            pl.col("Name").alias("gene_id"),
            pl.col("NumReads").cast(pl.Float64).round(0).cast(pl.Int64).alias(sample_name),
        )
        sample_dfs.append(sample_df)

    # 逐步 outer join
    merged = sample_dfs[0]
    for df in sample_dfs[1:]:
        merged = merged.join(df, on="gene_id", how="outer_coalesce")

    # 缺失值填 0
    count_cols = [c for c in merged.columns if c != "gene_id"]
    merged = merged.with_columns([pl.col(c).fill_null(0) for c in count_cols])

    return merged
```

### Pattern 7: 与 seaborn / matplotlib 协作

Polars 负责数据准备，seaborn/matplotlib 负责绘图。Polars DataFrame 可直接
传给 seaborn 绘图函数。

```python
import polars as pl
import seaborn as sns
import matplotlib.pyplot as plt

# Polars 准备数据
de_df = pl.read_csv("dea_results.csv").with_columns(
    pl.when(pl.col("padj") < 0.05)
    .then(
        pl.when(pl.col("log2FoldChange") > 1).then(pl.lit("Up"))
        .otherwise(
            pl.when(pl.col("log2FoldChange") < -1).then(pl.lit("Down"))
            .otherwise(pl.lit("NS"))
        )
    )
    .otherwise(pl.lit("NS"))
    .alias("regulation"),
)

# 火山图数据转为 pandas（seaborn 接受 pandas DataFrame）
plot_df = de_df.to_pandas()

# seaborn 火山图
fig, ax = plt.subplots(figsize=(8, 6))
import numpy as np
plot_df["neg_log10_padj"] = -np.log10(plot_df["padj"].clip(lower=1e-300))

for label, color in [("Up", "firebrick"), ("Down", "steelblue"), ("NS", "grey")]:
    mask = plot_df["regulation"] == label
    ax.scatter(
        plot_df.loc[mask, "log2FoldChange"],
        plot_df.loc[mask, "neg_log10_padj"],
        c=color, s=2, alpha=0.6, label=f"{label} ({mask.sum()})",
    )

ax.axhline(-np.log10(0.05), ls="--", c="black", lw=0.5)
ax.axvline(1, ls="--", c="black", lw=0.5)
ax.axvline(-1, ls="--", c="black", lw=0.5)
ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(adjusted p-value)")
ax.legend(loc="upper right")
plt.tight_layout()
plt.savefig("volcano_plot.png", dpi=300)
plt.close()
```

## Common Pitfalls

1. **忘记 `.collect()`** → `scan_csv()` 返回 LazyFrame，不会自动执行。必须调用 `.collect()` 或 `.collect(streaming=True)` 才能获得结果。
2. **列名大小写敏感** → Polars 列名严格区分大小写，`Gene_ID` 和 `gene_id` 是不同的列。Join 前务必确认列名完全匹配。
3. **outer join 后未 fill_null** → `how="outer_coalesce"` 合并后，缺失值为 null。数值列需要 `.fill_null(0)` 填充，否则下游计算报错。
4. **pandas 思维写 Polars 代码** → 避免 `df.iter_rows()` 逐行遍历（极慢），应使用向量化表达式（`pl.when().then().otherwise()`）和 `group_by().agg()`。
5. **大文件用 read_csv 而非 scan_csv** → 超过 500MB 的 CSV 应使用 `scan_csv()` + `.collect(streaming=True)`，否则内存占用翻倍。
6. **Parquet schema 推断错误** → 首次读取 TSV 注释文件时，用 `schema` 参数显式指定列类型，避免 Polars 误推断（如把 gene_id 推断为数值型）。
7. **多表 join 链中列名冲突** → 多个表都有 `gene_id` 列时，join 后的列名可能重叠。使用 `.select()` 只保留需要的列，或 join 前 `.rename()` 冲突列。
8. **与 sklearn 互操作时类型错误** → scikit-learn 需要 NumPy array，不能直接接收 Polars DataFrame。使用 `df.to_numpy()` 或 `df.select(pl.all().exclude("gene_id")).to_numpy()` 转换。

## Verification Checklist

### 数据加载

- [ ] CSV/TSV 列类型推断正确（gene_id 为 Utf8，counts 为 Int64）
- [ ] 大文件使用 `scan_csv` 而非 `read_csv`
- [ ] TSV 文件设置了 `separator="\t"`
- [ ] 注释文件跳过了头部注释行（`comment_prefix`）

### 数据处理

- [ ] Join 前列名完全匹配（大小写、前后空格）
- [ ] outer join 后缺失值已填充
- [ ] 去重操作保留了正确记录（检查 `keep` 参数）
- [ ] 过滤条件逻辑正确（特别注意 `&` 和 `|` 的优先级）

### 多组学整合

- [ ] 各层数据 gene_id 格式统一（Ensembl ID / gene symbol / 自定义 ID）
- [ ] 映射率记录在案（各层 join 后的匹配比例）
- [ ] 方向一致性分析结果符合生物学预期

### 性能

- [ ] 大文件（>500MB）使用 streaming 模式
- [ ] 频繁访问的 CSV 已转为 Parquet
- [ ] 无逐行遍历（iter_rows）的反模式
- [ ] 复杂查询链使用 LazyFrame 而非 eager DataFrame

### 与下游工具互操作

- [ ] 传给 seaborn/matplotlib 前已 `.to_pandas()`
- [ ] 传给 scikit-learn 前已 `.to_numpy()`
- [ ] 传给 pydeseq2 前 gene_id 设为 index
- [ ] 输出 CSV 包含所有必要列、格式正确
