---
name: pydeseq2
description: >
  Use when performing differential expression analysis on RNA-seq count data with PyDESeq2.
  Covers size factor normalization, dispersion estimation, Wald test, BH FDR correction,
  and complex experimental designs (batch, tissue, interaction terms). Requires INTEGER
  raw counts only. Handles non-standard gene IDs and small sample sizes common in aquatic studies.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [pydeseq2, deseq2, differential-expression, rna-seq, statistics, aquatic-genomics]
    related_skills: [bulk-rnaseq, pathway-enrichment, pysam, polars]
---

# PyDESeq2: RNA-seq 差异表达分析

## Overview

PyDESeq2 是 R 包 DESeq2 的纯 Python 实现，提供了完整的差异表达分析流程：size factor
标准化、离散度估计（dispersion estimation）、负二项广义线性模型拟合、Wald 检验、
以及 Benjamini-Hochberg FDR 校正。它支持多因素实验设计，包括批次效应（batch）、
组织类型（tissue）和交互作用（interaction）等复杂模型。

在水产非模式生物的转录组研究中，PyDESeq2 解决了几个关键痛点：
1. **非标准基因 ID**：de novo 组装的转录本通常使用 Trinity 风格的 ID
   （如 `TRINITY_DN12345_c0_g1`），PyDESeq2 不依赖特定的 ID 格式。
2. **小样本量**：水产研究中常见 n=2-3 的重复数（受限于样本获取难度和经费），
   PyDESeq2 的经验贝叶斯离散度收缩估计在小样本下仍有合理的统计功效。
3. **纯 Python 流程**：无需 R 环境，可与 pandas/numpy 无缝衔接，适合构建端到端的
   Python 分析流水线。

## When to Use

- 对 RNA-seq 的 **raw count 矩阵**进行差异表达分析
- 需要标准化测序深度差异（size factor normalization）
- 需要处理包含批次效应、多因素或交互作用的复杂实验设计
- 非模式水产物种的转录组差异分析（非标准基因 ID、小样本量）
- 需要纯 Python 环境完成分析，避免 R/Python 切换

**不适用于：**
- **使用 TPM / FPKM / RPKM 标准化后的数据**（PyDESeq2 严格要求整数原始 counts）
- 单细胞 RNA-seq 差异分析（使用 scanpy / scVI）
- 基因集富集分析本身（使用 pathway-enrichment）
- 表达定量 / read counting（使用 pysam / featureCounts / htseq-count）

## Installation

```bash
# 推荐通过 pip 安装
pip install pydeseq2

# 或通过 conda 安装
conda install -c bioconda -c conda-forge pydeseq2

# 验证安装
python -c "from pydeseq2.dds import DeseqDataSet; print('PyDESeq2 安装成功')"

# 可选依赖（用于可视化和并行计算）
pip install matplotlib seaborn  # 绘图
pip install polars              # 高效数据处理（大规模结果表）
```

## Workflow

### Step 1. 数据准备与输入验证

PyDESeq2 **严格要求整数 counts**，这是最常见的错误来源。

```python
import pandas as pd
import numpy as np

# ── 读取 count 矩阵 ──
# 行：基因 ID（支持任意字符串，如 Trinity ID、自定义 contig 名）
# 列：样本名
counts_df = pd.read_csv("expression_raw_matrix.csv", index_col=0)

# ── 关键验证：必须是整数 ──
# 如果数据是浮点数（如 TPM/FPKM），STOP！不能用于 PyDESeq2
if counts_df.values.dtype.kind == 'f':
    # 检查是否为接近整数的浮点数（某些工具输出 float 格式的整数）
    if np.allclose(counts_df.values, np.round(counts_df.values)):
        counts_df = counts_df.round().astype(int)
        print("已将浮点数转换为整数")
    else:
        raise ValueError(
            "count 矩阵包含非整数值！"
            "PyDESeq2 严格要求整数 raw counts。"
            "如果输入是 TPM/FPKM/RPKM，请返回上游步骤获取原始 counts。"
        )

# ── 读取样本元数据 ──
metadata = pd.read_csv("sample_info.csv", index_col="sample_name")

# 确保样本顺序一致
metadata = metadata.loc[counts_df.columns]

print(f"基因数: {counts_df.shape[0]}")
print(f"样本数: {counts_df.shape[1]}")
print(f"分组: {metadata['condition'].value_counts().to_dict()}")
print(f"基因 ID 示例: {list(counts_df.index[:3])}")
```

### Step 2. 简单两组比较（最基本场景）

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 构建 DeseqDataSet
# design_factors: 元数据中用于分组的列名
dds = DeseqDataSet(
    counts=counts_df.T,       # 注意：PyDESeq2 要求 样本 x 基因
    metadata=metadata,
    design_factors="condition",
    refit_cooks=True,         # Cook's distance 异常值重新拟合
)

# 运行完整的 DESeq2 流程
# 包含：size factor 估计 -> 离散度估计 -> GLM 拟合 -> Wald 检验
dds.deseq2()

# 提取统计结果
# contrast 格式：[因子名, 比较组（numerator）, 参考组（denominator）]
stat_res = DeseqStats(
    dds,
    contrast=["condition", "treated", "control"],
)

# 运行 Wald 检验并计算 p 值
stat_res.summary()

# 获取结果 DataFrame
results_df = stat_res.results_df
print(results_df.head())
# 列包括：baseMean, log2FoldChange, lfcSE, stat, pvalue, padj

# 统计显著差异基因
sig = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"].abs() > 1)]
up = (sig["log2FoldChange"] > 0).sum()
down = (sig["log2FoldChange"] < 0).sum()
print(f"显著差异基因: {len(sig)} (上调: {up}, 下调: {down})")
```

### Step 3. 复杂实验设计（批次效应 + 交互作用）

水产研究常涉及多组织、多时间点或跨批次的实验设计。

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# ── 场景：控制批次效应 ──
# 样本来自两个不同的测序批次（batch），需要消除批次对结果的影响
dds_batch = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors=["batch", "condition"],  # 先批次后条件
    refit_cooks=True,
)
dds_batch.deseq2()

# 提取条件效应（已校正批次）
stat_batch = DeseqStats(
    dds_batch,
    contrast=["condition", "treated", "control"],
)
stat_batch.summary()
results_batch = stat_batch.results_df

# ── 场景：交互作用模型 ──
# 研究"温度"和"盐度"对基因表达的交互影响
# 设计公式等价于 R 中的 ~ temperature + salinity + temperature:salinity
dds_interact = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors=["temperature", "salinity", "temperature:salinity"],
    refit_cooks=True,
)
dds_interact.deseq2()

# 提取交互项效应
stat_interact = DeseqStats(
    dds_interact,
    contrast=["temperature:salinity", "high_high", "low_low"],
)
stat_interact.summary()
results_interact = stat_interact.results_df
```

### Step 4. 小样本量场景的特殊处理

水产研究中 n=2-3 的重复数非常常见，需要特别注意。

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 小样本时的注意事项：
# 1. refit_cooks=True 在小样本下可能失败（样本不足以重新拟合）
# 2. 离散度估计的收缩效应在小样本下更为重要

# 推荐配置（小样本 n=2-3）
dds_small = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors="condition",
    refit_cooks=False,        # 小样本时关闭 Cook's 重新拟合
    min_mu=0.5,               # 最小均值阈值（减少低表达基因噪音）
    min_disp=1e-8,            # 最小离散度
)

dds_small.deseq2()

# 使用 Wald 检验（小样本下比 LRT 更稳定）
stat_small = DeseqStats(
    dds_small,
    contrast=["condition", "treated", "control"],
    cooks_filter=True,        # 仍然标记 Cook's distance 异常值
)
stat_small.summary()
results_small = stat_small.results_df

# 小样本建议：使用更宽松的阈值作为初筛
sig_relaxed = results_small[
    (results_small["padj"] < 0.1)
    & (results_small["log2FoldChange"].abs() > 1)
]
print(f"宽松阈值下显著基因: {len(sig_relaxed)}")
print(f"（小样本建议 padj < 0.1 作为初筛，后续实验验证）")
```

### Step 5. 结果后处理与输出

```python
import pandas as pd
import os

# 保存完整结果
results_df.to_csv("dea_results.csv")

# 筛选显著差异基因
sig_df = results_df[
    (results_df["padj"] < 0.05)
    & (results_df["log2FoldChange"].abs() > 1)
].copy()

# 按 log2FoldChange 绝对值排序（最重要的基因排前面）
sig_df = sig_df.sort_values("log2FoldChange", key=abs, ascending=False)

# 添加上/下调标记
sig_df["direction"] = sig_df["log2FoldChange"].apply(
    lambda x: "up" if x > 0 else "down"
)

# 保存
sig_df.to_csv("dea_significant.csv")

# 如果使用 polars 处理大规模结果（> 50,000 基因）
import polars as pl
results_pl = pl.read_csv("dea_results.csv")
sig_pl = results_pl.filter(
    (pl.col("padj") < 0.05)
    & (pl.col("log2FoldChange").abs() > 1)
)
sig_pl.write_csv("dea_significant_polars.csv")

# 输出非模式物种基因 ID 的结果
# 注意：基因 ID 保持原样（如 TRINITY_DN12345_c0_g1），不做转换
print(f"结果中基因 ID 示例: {list(results_df.index[:5])}")
print(f"padj 为 NaN 的基因数: {results_df['padj'].isna().sum()}")
# NaN 通常因为低表达被独立过滤，属于正常现象
```

### Step 6. 质量评估可视化

```python
import matplotlib.pyplot as plt
import numpy as np

fig, axes = plt.subplots(2, 2, figsize=(14, 10))

# ── 1. 火山图（Volcano Plot） ──
ax = axes[0, 0]
# 基础散点（灰色：不显著）
not_sig = results_df[
    (results_df["padj"] >= 0.05) | (results_df["log2FoldChange"].abs() <= 1)
]
ax.scatter(not_sig["log2FoldChange"], -np.log10(not_sig["padj"]),
           c="grey", s=5, alpha=0.3)
# 上调（红色）
up = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"] > 1)]
ax.scatter(up["log2FoldChange"], -np.log10(up["padj"]), c="red", s=8, alpha=0.5)
# 下调（蓝色）
down = results_df[(results_df["padj"] < 0.05) & (results_df["log2FoldChange"] < -1)]
ax.scatter(down["log2FoldChange"], -np.log10(down["padj"]), c="blue", s=8, alpha=0.5)
ax.axhline(-np.log10(0.05), color="black", linestyle="--", alpha=0.3)
ax.axvline(1, color="black", linestyle="--", alpha=0.3)
ax.axvline(-1, color="black", linestyle="--", alpha=0.3)
ax.set_xlabel("log2 Fold Change")
ax.set_ylabel("-log10(adjusted p-value)")
ax.set_title("Volcano Plot")

# ── 2. MA Plot ──
ax = axes[0, 1]
ax.scatter(np.log10(results_df["baseMean"] + 1), results_df["log2FoldChange"],
           c="grey", s=5, alpha=0.3)
ax.axhline(0, color="red", linestyle="--")
ax.set_xlabel("log10(baseMean + 1)")
ax.set_ylabel("log2 Fold Change")
ax.set_title("MA Plot")

# ── 3. p 值分布直方图 ──
ax = axes[1, 0]
valid_p = results_df["pvalue"].dropna()
ax.hist(valid_p, bins=50, color="steelblue", edgecolor="white", alpha=0.8)
ax.set_xlabel("p-value")
ax.set_ylabel("Frequency")
ax.set_title("P-value Distribution")
# 均匀的 p 值分布提示可能需要更多重复或更大测序深度

# ── 4. Size Factors 分布 ──
ax = axes[1, 1]
# 从 dds 对象中提取 size factors
size_factors = dds.obsm["size_factors"]
sample_names = counts_df.columns.tolist()
ax.bar(range(len(sample_names)), size_factors, color="steelblue")
ax.set_xticks(range(len(sample_names)))
ax.set_xticklabels(sample_names, rotation=45, ha="right")
ax.set_ylabel("Size Factor")
ax.set_title("Size Factors (library size normalization)")
ax.axhline(1.0, color="red", linestyle="--", alpha=0.5)

plt.tight_layout()
plt.savefig("dea_qc_plots.png", dpi=150, bbox_inches="tight")
plt.close()
print("质控图表已保存至 dea_qc_plots.png")
```

### Step 7. 多线程加速

```python
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

# 对于大规模数据集（> 20,000 基因），使用多线程加速
dds_mt = DeseqDataSet(
    counts=counts_df.T,
    metadata=metadata,
    design_factors="condition",
    n_cpus=8,            # 使用 8 个 CPU 核心
    refit_cooks=True,
)
dds_mt.deseq2()

stat_mt = DeseqStats(
    dds_mt,
    contrast=["condition", "treated", "control"],
    n_cpus=8,            # DeseqStats 也支持多线程
)
stat_mt.summary()
```

## Common Pitfalls

1. **输入数据不是整数** → PyDESeq2 严格要求 raw counts（整数）。TPM/FPKM/RPKM
   是连续值，**不能**作为输入。如果上游工具输出了 float 格式的整数，使用
   `counts_df.round().astype(int)` 转换；真正的 TPM/FPKM 必须返回上游获取 counts。

2. **小样本离散度估计不稳定** → n=2 时离散度估计高度依赖收缩先验，结果可能不
   可靠。建议：(a) 至少 3 个生物学重复；(b) 使用 `refit_cooks=False`；(c) padj
   阈值放宽至 0.1 作为初筛。

3. **contrast 参数中组名顺序** → `contrast=["condition", "A", "B"]` 计算的是
   A vs B（A 是分子，B 是分母/参考组）。log2FC > 0 表示 A 相对 B 上调。确保方向
   正确，否则上下调判断会反转。

4. **metadata 与 counts 样本顺序不匹配** → PyDESeq2 不会自动对齐样本顺序。
   务必确保 `metadata` 的行索引与 `counts.T` 的行索引（即样本名）完全一致。
   使用 `metadata = metadata.loc[counts_df.columns]` 显式对齐。

5. **padj 列出现大量 NaN** → 这是正常的独立过滤（independent filtering）行为：
   低表达基因的统计检验力太低，DESeq2 自动将其 padj 设为 NaN。不代表分析出错。

6. **非标准基因 ID 导致后续注释困难** → PyDESeq2 不限制基因 ID 格式，但
   差异分析后需要将 Trinity ID 等非标准 ID 映射到标准数据库（通过 BLAST 注释）。
   保持 gene ID 原样输出，在下游富集分析前再做 ID 转换。

7. **Cook's distance 异常值处理** → `refit_cooks=True` 会重新拟合被标记为异常值的
   基因。在小样本下可能导致警告或拟合失败，此时设置 `refit_cooks=False`。

8. **交互作用项 contrast 写法** → 交互项的 contrast 需要精确匹配 PyDESeq2 内部
   生成的列名。运行 `dds.deseq2()` 后检查 `dds.obsm` 中的设计矩阵列名确认。

## Verification Checklist

- [ ] count 矩阵所有值为**正整数**（非 TPM/FPKM，非负数）
- [ ] metadata 行索引与 counts 列名**完全一致**（顺序和内容）
- [ ] design_factors 列存在于 metadata 中，且每组至少 2 个样本
- [ ] contrast 参数中的组名与实际分组名**完全匹配**
- [ ] 结果 DataFrame 包含标准列：baseMean, log2FoldChange, lfcSE, stat, pvalue, padj
- [ ] p 值分布直方图无异常偏态（0 附近有峰，其余相对均匀）
- [ ] size factors 在合理范围（0.5-2.0 为佳，极端值提示样本质量差异大）
- [ ] 显著差异基因数量合理（过少可能是样本量不足，过多可能是批次效应未校正）
- [ ] log2FoldChange 方向与预期一致（上调/下调判断正确）
