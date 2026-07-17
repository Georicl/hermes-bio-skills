---
name: busco-assessment
description: >
  Use when assessing the completeness of genome assemblies, transcriptome assemblies,
  or predicted gene sets using BUSCO v5. Covers lineage dataset selection, running
  BUSCO in genome/transcriptome/proteins mode, interpreting Complete/Single/Duplicated/
  Fragmented/Missing metrics, batch comparison across assemblies, and result aggregation
  with polars.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [busco, assembly-quality, completeness, benchmarking, genome, transcriptome]
    related_skills: [comparative-genomics, biopython, polars, sequence-alignment, transcriptome-assembly]
---

# BUSCO: Assembly & Annotation Completeness Assessment

## Overview

BUSCO (Benchmarking Universal Single-Copy Orthologs) 是评估基因组组装、转录组组装
和预测基因集完整性的标准工具。其核心原理是：在每个演化支（lineage）中，存在一组
高度保守的单拷贝直系同源基因（single-copy orthologs），这些基因在该支的绝大多数物种
中恰好出现一次。BUSCO 通过搜索目标序列中这些保守基因的存在情况，给出定量评估。

评估结果包含五类指标：

| 指标 | 含义 | 期望 |
|------|------|------|
| Complete (C) | 完整匹配到保守基因 | 越高越好 |
| Single-copy (S) | 以单拷贝形式存在 | 越高越好 |
| Duplicated (D) | 以多拷贝形式存在 | 基因组中偏低为好 |
| Fragmented (F) | 仅匹配到部分片段 | 越低越好 |
| Missing (M) | 完全未找到 | 越低越好 |

**质量判断参考（经验值）：**
- C > 90%：组装质量优秀
- C 70%-90%：组装质量可接受
- C < 70%：组装质量较差，需优化

## When to Use

- 新完成基因组组装后，评估 contig/scaffold 层面的完整性
- 转录组 de novo 组装后（Trinity、rnaSPAdes），评估转录本完整性
- 基因预测（BRAK、Augustus）后，评估预测基因集的完整性
- 比较不同组装策略（不同 k-mer、不同软件）的组装质量
- 评估不同测序深度或纠错策略对组装完整性的影响
- 批量比较多个样本/物种的 BUSCO 评估结果

**不适用于：**
- 组装准确性评估（碱基错误率需使用 Merqury 或 QUAST）
- 组装连续性评估（N50/L50 等指标需使用 `assembly-stats` 或 QUAST）
- 污染检测（需使用 BlobTools 或 Kraken2）
- 功能注释（需使用 eggNOG-mapper 或 InterProScan）

## Installation

```bash
# 推荐：mamba 创建独立环境（统一 bioconda + conda-forge 频道）
mamba create -n busco -y \
  -c bioconda -c conda-forge \
  busco=5

mamba activate busco

# 验证安装
busco --version
```

> BUSCO v5 基于 Metaeuk（真核蛋白质搜索）和 Augustus（基因预测），依赖较大。
> 建议分配独立 conda 环境，避免与其他工具冲突。

### 离线模式：预下载 Lineage 数据集

```bash
# 查看所有可用 lineage 数据集
busco --list-datasets

# 下载指定 lineage（离线运行必需）
busco --download actinopterygii_odb10
busco --download vertebrata_odb10

# 离线运行时指定本地路径
# --offline --download_path ./busco_downloads/
```

## Workflow

### Step 1: 选择正确的 Lineage 数据集

Lineage 数据集的选择直接影响评估准确性。应选择与目标物种**最近**的分类层级。

| 分类群 | Lineage 数据集 | 物种数 | 适用场景 |
|--------|---------------|--------|---------|
| 硬骨鱼类 | `actinopterygii_odb10` | ~50 | 鱼类基因组/转录组 |
| 全部脊椎动物 | `vertebrata_odb10` | ~80 | 脊椎动物通用 |
| 节肢动物（含甲壳类） | `arthropoda_odb10` | ~200 | 虾蟹、昆虫等 |
| 软体动物 | `mollusca_odb10` | ~60 | 贝类、头足类 |
| 绿藻 | `chlorophyta_odb10` | ~30 | 绿藻门 |
| 全部真核生物 | `eukaryota_odb10` | ~300 | 通用兜底方案 |
| 后生动物 | `metazoa_odb10` | ~100 | 动物通用 |
| 真菌 | `fungi_odb10` | ~300 | 真菌门 |

**非模式生物提示：** 如果最近的 lineage 数据集包含物种数较少（如 `chlorophyta_odb10`
仅 ~30 种），建议同时运行 `eukaryota_odb10` 作为更宽泛的参照，两者结果取交集判断。

```bash
# 查看某个 lineage 包含的具体物种列表
busco --list-datasets 2>/dev/null | grep -A 500 "actinopterygii_odb10"
```

### Step 2: 运行 BUSCO

#### 基因组模式（Genome mode）

评估基因组组装的完整性。

```bash
# 基因组模式：输入为 FASTA 格式的组装文件
busco \
  -i genome_assembly.fasta \
  -m genome \
  -l actinopterygii_odb10 \
  -o busco_genome_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

#### 转录组模式（Transcriptome mode）

评估转录组 de novo 组装（Trinity 等）的完整性。

```bash
# 转录组模式
busco \
  -i trinity_assembly.fasta \
  -m transcriptome \
  -l actinopterygii_odb10 \
  -o busco_transcriptome_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

#### 蛋白质模式（Proteins mode）

评估基因预测产生的蛋白质集完整性。

```bash
# 蛋白质模式：输入为预测的蛋白质 FASTA
busco \
  -i predicted_proteins.fasta \
  -m proteins \
  -l actinopterygii_odb10 \
  -o busco_proteins_result \
  -c 8 \
  --offline \
  --download_path ./busco_downloads/
```

**模式选择指南：**

| 输入数据 | 模式 | 关键差异 |
|---------|------|---------|
| 基因组组装 (FASTA) | `genome` | 会调用 Augustus 做基因预测 |
| 转录组组装 (FASTA) | `transcriptome` | 使用 Metaeuk 直接搜索 |
| 蛋白质集 (FASTA) | `proteins` | 仅做蛋白质序列比对 |

### Step 3: 解读 BUSCO 结果

BUSCO 运行完成后，结果摘要在 `short_summary.*.txt` 文件中。

```python
from pathlib import Path

def read_busco_summary(summary_file: str) -> dict:
    """解析 BUSCO short_summary 文件，返回各指标。"""
    lines = Path(summary_file).read_text().splitlines()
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
    # 计算百分比
    total = metrics.get("total", 1)
    for key in ["complete", "single_copy", "duplicated", "fragmented", "missing"]:
        if key in metrics:
            metrics[f"{key}_pct"] = round(metrics[key] / total * 100, 1)
    return metrics

# 示例：读取并打印结果
result = read_busco_summary("busco_genome_result/short_summary.busco_genome_result.txt")
print(f"Complete: {result['complete_pct']}% (S:{result['single_copy_pct']}% D:{result['duplicated_pct']}%)")
print(f"Fragmented: {result['fragmented_pct']}%")
print(f"Missing: {result['missing_pct']}%")
```

**Duplicated 比例的含义：**
- 基因组模式：高 D 比例通常意味着组装中杂合区域未合并（haplotig 冗余），应先用
  purge_dups 或 purge_haplotigs 去冗余后重新评估
- 转录组模式：高 D 比例可能是同一基因的多个剪接异构体，属于正常现象
- 蛋白质模式：高 D 比例可能来自基因家族扩增或错误预测

### Step 4: 批量比较多个组装

使用 polars 汇总多个 BUSCO 运行结果，生成比较表。

```python
import polars as pl
from pathlib import Path

def aggregate_busco_results(busco_dirs: list[str]) -> pl.DataFrame:
    """汇总多个 BUSCO 目录的 short_summary 文件为比较表。"""
    rows = []
    for d in busco_dirs:
        summary_files = list(Path(d).glob("short_summary*.txt"))
        if not summary_files:
            continue
        for sf in summary_files:
            lines = sf.read_text().splitlines()
            metrics = {"sample": Path(d).name}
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
            rows.append(metrics)
    df = pl.DataFrame(rows)
    # 计算百分比列
    if "total" in df.columns:
        df = df.with_columns([
            (pl.col("complete") / pl.col("total") * 100).round(1).alias("complete_pct"),
            (pl.col("single_copy") / pl.col("total") * 100).round(1).alias("single_pct"),
            (pl.col("duplicated") / pl.col("total") * 100).round(1).alias("dup_pct"),
            (pl.col("fragmented") / pl.col("total") * 100).round(1).alias("frag_pct"),
            (pl.col("missing") / pl.col("total") * 100).round(1).alias("miss_pct"),
        ])
    return df

# 使用示例：比较不同组装软件的结果
busco_dirs = [
    "busco_spades_result",
    "busco_trinity_result",
    "busco_rnaspades_result",
]
comparison = aggregate_busco_results(busco_dirs)
comparison.write_csv("busco_comparison.csv")
print(comparison.select([
    "sample", "complete_pct", "single_pct",
    "dup_pct", "frag_pct", "miss_pct",
]))
```

### Step 5: 多 Lineage 联合评估

对非模式生物同时运行多个 lineage，交叉验证组装完整性。

```python
import subprocess
from pathlib import Path

lineages = ["actinopterygii_odb10", "vertebrata_odb10", "eukaryota_odb10"]
input_fasta = "genome_assembly.fasta"
threads = 8

results = {}
for lineage in lineages:
    out_dir = f"busco_{lineage}"
    cmd = [
        "busco",
        "-i", input_fasta,
        "-m", "genome",
        "-l", lineage,
        "-o", out_dir,
        "-c", str(threads),
        "--offline",
        "--download_path", "./busco_downloads/",
    ]
    print(f"Running BUSCO with lineage: {lineage} ...")
    subprocess.run(cmd, check=True)

    # 解析结果
    summary_files = list(Path(out_dir).glob("short_summary*.txt"))
    if summary_files:
        lines = summary_files[0].read_text().splitlines()
        for line in lines:
            if "Complete BUSCOs" in line and "single-copy" not in line:
                results[lineage] = int(line.strip().split()[0])
                break

# 比较不同 lineage 的评估结果
for lineage, complete in results.items():
    print(f"  {lineage}: {complete} complete BUSCOs")
```

## Common Pitfalls

1. **Lineage 选择不当导致评估失真** → 必须选择与目标物种最近的分类支。使用过远的
   lineage（如用 `eukaryota_odb10` 评估鱼类基因组）会高估完整性，因为保守基因集合
   与物种实际基因含量不匹配。优先使用最近 lineage，`eukaryota_odb10` 仅作补充参照。

2. **基因组高 Duplicated 比例未去冗余** → 高 D 比例（>10-15%）通常意味着 haplotig
   冗余。应先使用 `purge_dups` 或 `purge_haplotigs` 去除冗余 contig，再去冗余后的
   组装重新运行 BUSCO，报告去冗余后的结果。

3. **BUSCO 运行内存不足** → Augustus 基因预测阶段对大基因组（>2 Gb）需要大量内存。
   大型鱼类或甲壳类基因组建议分配 64+ GB 内存，或使用 `--limit` 参数限制 Augustus
   分析的序列数量。

4. **离线模式下 lineage 路径错误** → `--offline` 必须搭配 `--download_path` 指向
   包含 lineage 数据的目录。目录结构应为 `download_path/lineage_name/`，内含
   `ancestral`、`hmms` 等子目录。

5. **转录组模式 vs 基因组模式混用** → 两者使用不同搜索策略（Metaeuk vs Augustus），
   结果不可直接横向比较。比较不同组装时，必须使用相同模式。

6. **多倍体物种的 Duplicated 解读** → 多倍体物种（如鲤鱼、鲑鱼）的 Duplicated 比例
   天然偏高是正常生物学现象，不应简单视为组装冗余。需结合物种倍性水平综合判断。

7. **Augustus 物种模型不匹配** → 基因组模式中 Augustus 默认使用 lineage 自带模型。
   若目标物种有已训练的特异模型，应通过 `--augustus_species` 参数指定，提高基因
   预测准确性。

8. **未记录 BUSCO 版本和 lineage 版本** → 不同 BUSCO 版本和 lineage 版本的 ortholog
   集合不同，结果不可直接比较。论文中必须报告 BUSCO 版本（如 v5.7.1）和 lineage
   版本（如 `actinopterygii_odb10`）。

## Verification Checklist

- [ ] BUSCO 版本已记录（`busco --version`）
- [ ] Lineage 数据集与目标物种的分类层级匹配
- [ ] 运行模式（genome/transcriptome/proteins）与输入数据类型一致
- [ ] `short_summary.*.txt` 文件已生成且包含五项指标
- [ ] Complete 百分比符合该类群的预期范围
- [ ] 基因组模式下 Duplicated 比例合理（非多倍体 < 10-15%）
- [ ] 若有多倍体，Duplicated 比例与已知倍性水平一致
- [ ] 批量比较时所有运行使用相同 BUSCO 版本和相同 lineage
- [ ] 论文或报告中已注明 BUSCO 版本号与 lineage 版本
