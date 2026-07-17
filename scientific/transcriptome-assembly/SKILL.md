---
name: transcriptome-assembly
description: >
  Use when performing de novo transcriptome assembly from RNA-seq reads without
  a reference genome. Covers Trinity (reference method), rnaSPAdes (alternative),
  post-assembly processing (CD-HIT-EST redundancy removal, TransDecoder ORF prediction),
  quality assessment (BUSCO transcriptome mode, N50, Ex90N50), and preparing
  the assembly for downstream quantification with Salmon. Essential first step
  for non-model organism transcriptomics.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [transcriptome-assembly, trinity, rnaspades, de-novo, cd-hit, transdecoder, busco]
    related_skills: [bulk-rnaseq, busco-assessment, functional-annotation, sequence-alignment, biopython]
---

# Transcriptome Assembly: De Novo Reconstruction from RNA-seq

## Overview

本技能覆盖无参考基因组条件下的 **de novo 转录组组装**全流程：从质控后的 clean reads
出发，经组装（Trinity / rnaSPAdes）、去冗余（CD-HIT-EST）、编码区预测（TransDecoder）、
质量评估（BUSCO transcriptome mode + N50/Ex90N50），最终产出可供 Salmon 定量的转录组
参考序列。这是非模式生物 RNA-seq 分析的关键第一步——组装质量直接决定下游定量与差异
表达的可靠性。

核心工具链：

```
Clean FASTQ → Trinity / rnaSPAdes → CD-HIT-EST → TransDecoder → BUSCO → Salmon index
```

## When to Use

- 目标物种无参考基因组，需要从 RNA-seq reads 进行 de novo 转录组组装
- 非模式生物（鱼类、甲壳类、软体动物、植物、真菌等）转录组研究
- 需要比较不同组装软件（Trinity vs rnaSPAdes）的组装质量
- 组装后需去冗余、预测编码区、评估完整性
- 为下游 Salmon 定量和 pydeseq2 差异表达准备参考转录组

**不适用于：**
- 有参考基因组的模式生物（直接使用 STAR/HISAT2 比对，参见 `bulk-rnaseq` 技能）
- 基因组组装（使用 SPAdes/Flye/hifiasm 等基因组组装工具）
- 仅做转录组定量而非组装（直接使用 Salmon + 已有参考转录组）
- 小 RNA / miRNA 分析（需要专门的小 RNA 流程）
- 宏转录组（metatranscriptomics）分析

### 决策路由

| 场景 | 推荐工具 | 理由 |
|------|---------|------|
| 标准 de novo 转录组组装 | Trinity | 社区标准，引用最多，生态最完善 |
| 快速组装、内存受限 | rnaSPAdes | 更快、内存更少，有时连续性更好 |
| 冗余序列去除 | CD-HIT-EST | 按序列相似度聚类，减少冗余转录本 |
| 编码区（ORF）预测 | TransDecoder | 从组装转录本中识别编码蛋白区域 |
| 基于组装的定量 | Salmon | 无比对定量，速度快，直接对接组装结果 |
| 组装质量评估 | BUSCO transcriptome mode | 保守基因完整性评估标准方法 |

## Installation

### Conda 环境（统一安装全部工具链）

```bash
# 统一使用 bioconda + conda-forge，避免依赖冲突
mamba create -n transcriptome-assembly -y \
  -c bioconda -c conda-forge \
  trinity \
  spades \
  cd-hit \
  transdecoder \
  salmon \
  busco \
  samtools \
  biopython \
  polars

mamba activate transcriptome-assembly

# 验证核心工具
Trinity --version
rnaSPAdes.py --version
cd-hit-est -h | head -1
TransDecoder.LongOrfs --version 2>/dev/null || echo "TransDecoder ready"
salmon --version
busco --version
```

> **为什么统一 mamba？** Trinity 依赖 Jellyfish、Salmon 等 C++ 库，与 conda-forge
> 的 zlib/bzip2 存在版本耦合。统一频道安装可避免运行时的动态链接错误。

## Workflow

### Step 1: Read Preparation（输入准备）

组装输入为质控后的 clean FASTQ（来自 `bulk-rnaseq` 技能的 QC + trim 步骤）。
要求：

- 双端 reads（paired-end），已去除 adapter 和低质量序列
- 建议使用全部样本的 reads 合并组装（最大化转录本覆盖度）
- 如果总 reads 量 > 50M pairs，启用 `--normalize_reads`

```bash
# 合并多样本 reads 用于组装（提升覆盖度和组装质量）
# 将所有 clean R1/R2 合并为组装用的统一输入
cat sample1_R1.clean.fastq.gz sample2_R1.clean.fastq.gz > all_R1.fastq.gz
cat sample1_R2.clean.fastq.gz sample2_R2.clean.fastq.gz > all_R2.fastq.gz
```

### Step 2: Trinity Assembly（参考方法）

Trinity 是 de novo 转录组组装的事实标准，包含三个模块：
Inchworm（k-mer contig 构建）、Chrysalis（de Bruijn graph 构建与分割）、
Butterfly（路径解析与转录本输出）。

```bash
# Trinity 组装（耗时较长，建议后台运行）
nohup Trinity \
  --seqType fq \
  --max_memory 64G \
  --CPU 16 \
  --left all_R1.fastq.gz \
  --right all_R2.fastq.gz \
  --normalize_reads \
  --min_contig_length 200 \
  --output trinity_out/ \
  > trinity.log 2>&1 &

echo $! > trinity.pid
```

**关键参数说明：**

| 参数 | 说明 | 建议值 |
|------|------|--------|
| `--max_memory` | 最大内存限制 | 总 reads 量 (Gbp) x 1-2 GB，常用 64G-128G |
| `--CPU` | 线程数 | 16-32 |
| `--normalize_reads` | 读取标准化 | 大数据集（>50M pairs）强烈推荐 |
| `--min_contig_length` | 最短转录本长度 | 200（默认），可提高到 300 减少碎片 |
| `--jaccard_clip` | 高杂合度物种修剪 | 高杂合物种（如部分鱼类）建议添加 |
| `--SS_lib_type` | 链特异性类型 | 如建库为链特异性，需指定（RF/FR/F/R） |

**内存估算经验公式：** `所需内存 (GB) ≈ reads 数量 (百万) × 1`。
例如 100M pairs 约需 100GB 内存。启用 `--normalize_reads` 可显著降低内存需求。

### Step 2-alt: rnaSPAdes Assembly（备选方法）

rnaSPAdes 基于 SPAdes 框架，使用多 k-mer 策略组装。速度更快、内存需求更低，
在某些数据集中连续性（N50）优于 Trinity。

```bash
# rnaSPAdes 组装（比 Trinity 更快，内存需求更低）
nohup rnaSPAdes.py \
  -1 all_R1.fastq.gz \
  -2 all_R2.fastq.gz \
  -o rnaspades_out/ \
  -t 16 \
  --memory 64 \
  > rnaspades.log 2>&1 &

echo $! > rnaspades.pid

# rnaSPAdes 输出主文件
# rnaspades_out/transcripts.fasta  → 组装的转录本
```

**Trinity vs rnaSPAdes 选择建议：**
- 追求最大 BUSCO 完整性和最完善的下游生态 → Trinity
- 内存受限（<64GB）或需要快速迭代 → rnaSPAdes
- 最佳实践：两者都跑，BUSCO 比较后选更优者

### Step 3: CD-HIT-EST Redundancy Removal（去冗余）

de novo 组装通常产出大量冗余转录本（同一基因的不同片段、等位基因变体、
剪接异构体碎片）。CD-HIT-EST 按序列相似度聚类，取每个 cluster 的代表序列。

```bash
# CD-HIT-EST 聚类去冗余（95% 序列相似度）
cd-hit-est \
  -i trinity_out/Trinity.fasta \
  -o trinity_out/Trinity.cd95.fasta \
  -c 0.95 \
  -n 10 \
  -T 16 \
  -M 32000 \
  -G 1 \
  -aS 0.0 \
  -aL 0.0

# 统计聚类前后转录本数量变化
echo "Before: $(grep -c '>' trinity_out/Trinity.fasta)"
echo "After:  $(grep -c '>' trinity_out/Trinity.cd95.fasta)"
```

**CD-HIT-EST 参数说明：**

| 参数 | 说明 | 常用值 |
|------|------|--------|
| `-c` | 序列相似度阈值 | 0.95（推荐）或 0.98（更严格） |
| `-n` | k-mer 长度（与 -c 联动） | -c 0.95 时 -n 10 |
| `-T` | 线程数 | 16 |
| `-M` | 内存限制 (MB) | 32000（32GB） |
| `-G` | 全局比对模式 | 1（全局），0（局部） |

> **阈值选择：** 95% 适合大多数场景，可保留不同异构体同时去除近乎重复的序列。
> 98% 更严格，去除更多序列但也可能丢失真正的近缘异构体。

### Step 4: TransDecoder ORF Prediction（编码区预测）

TransDecoder 从组装转录本中识别可能的编码区域（Open Reading Frame），
产出蛋白质序列和 CDS 核酸序列，供后续功能注释（eggNOG、InterProScan）使用。

```bash
# Step 4a: 识别长 ORF
TransDecoder.LongOrfs \
  -t trinity_out/Trinity.cd95.fasta \
  --output_dir transdecoder_out/

# Step 4b:（可选）用 HMMER 搜索 Pfam 提高预测准确性
hmmscan \
  --cpu 8 \
  --domtblout transdecoder_out/pfam.domtblout \
  /db/pfam/Pfam-A.hmm \
  transdecoder_out/longest_orfs.pep

# Step 4c: 预测编码区（结合 ORF + Pfam 证据）
TransDecoder.Predict \
  -t trinity_out/Trinity.cd95.fasta \
  --output_dir transdecoder_out/ \
  --single_best_orf

# 输出文件：
# *.cds            → 编码区核酸序列
# *.pep            → 蛋白质序列（供功能注释）
# *.gff3           → GFF3 格式注释
# *.bed            → BED 格式注释
```

### Step 5: BUSCO Transcriptome Quality Assessment（质量评估）

使用 BUSCO transcriptome 模式评估组装完整性。详细的 lineage 选择和指标解读
参见 `busco-assessment` 技能。

```bash
# BUSCO transcriptome 模式评估
busco \
  -i trinity_out/Trinity.cd95.fasta \
  -m transcriptome \
  -l actinopterygii_odb10 \
  -o busco_transcriptome/ \
  -c 16 \
  --offline \
  --download_path ./busco_downloads/
```

常用 lineage 数据集（水生生物）：

| 物种类型 | BUSCO lineage |
|---------|--------------|
| 硬骨鱼类 | `actinopterygii_odb10` |
| 甲壳类 | `arthropoda_odb10` |
| 软体动物 | `mollusca_odb10` |
| 藻类 | `chlorophyta_odb10` / `eukaryota_odb10` |
| 通用兜底 | `eukaryota_odb10` / `metazoa_odb10` |

### Step 6: Assembly Statistics（组装统计）

```python
"""assembly_stats.py - 转录组组装统计：N50, Ex90N50, 总长度, 平均长度等"""

from pathlib import Path
import polars as pl


def parse_fasta_lengths(fasta_path: str) -> list[int]:
    """从 FASTA 文件提取每条序列的长度。"""
    lengths = []
    current_len = 0
    for line in Path(fasta_path).read_text().splitlines():
        if line.startswith(">"):
            if current_len > 0:
                lengths.append(current_len)
            current_len = 0
        else:
            current_len += len(line.strip())
    if current_len > 0:
        lengths.append(current_len)
    return sorted(lengths, reverse=True)


def calc_n50(lengths: list[int]) -> int:
    """计算 N50：排序后累计长度达到总长 50% 时的序列长度。"""
    total = sum(lengths)
    cumsum = 0
    for length in lengths:
        cumsum += length
        if cumsum >= total / 2:
            return length
    return 0


def calc_ex90n50(lengths: list[int]) -> int:
    """计算 Ex90N50：从高表达到低表达累计 90% 时的 N50。
    简化版：取长度前 90% 的序列计算 N50（精确版需表达量数据）。
    """
    cutoff_idx = max(1, int(len(lengths) * 0.9))
    return calc_n50(lengths[:cutoff_idx])


def assembly_summary(fasta_path: str) -> dict:
    """生成组装统计摘要。"""
    lengths = parse_fasta_lengths(fasta_path)
    total = sum(lengths)
    return {
        "total_transcripts": len(lengths),
        "total_length_bp": total,
        "mean_length": round(total / len(lengths)) if lengths else 0,
        "max_length": lengths[0] if lengths else 0,
        "min_length": lengths[-1] if lengths else 0,
        "n50": calc_n50(lengths),
        "ex90n50": calc_ex90n50(lengths),
        "gc_pct": round(
            sum(line.count("G") + line.count("C")
                for line in Path(fasta_path).read_text().splitlines()
                if not line.startswith(">"))
            / total * 100, 1
        ) if total > 0 else 0,
    }


if __name__ == "__main__":
    import sys
    fasta = sys.argv[1] if len(sys.argv) > 1 else "trinity_out/Trinity.cd95.fasta"
    stats = assembly_summary(fasta)
    print(f"Assembly statistics: {fasta}")
    print(f"  Total transcripts: {stats['total_transcripts']:,}")
    print(f"  Total length:      {stats['total_length_bp']:,} bp")
    print(f"  Mean length:       {stats['mean_length']:,} bp")
    print(f"  Max length:        {stats['max_length']:,} bp")
    print(f"  N50:               {stats['n50']:,} bp")
    print(f"  Ex90N50:           {stats['ex90n50']:,} bp")
    print(f"  GC content:        {stats['gc_pct']}%")
```

```bash
python assembly_stats.py trinity_out/Trinity.cd95.fasta
```

### Step 7: Salmon Index + Quant Preparation（定量准备）

组装完成并去冗余后，构建 Salmon 索引供下游定量。Salmon 索引构建和定量的
详细参数参见 `bulk-rnaseq` 技能。

```bash
# 构建 Salmon 索引
salmon index \
  -t trinity_out/Trinity.cd95.fasta \
  -i salmon_index/ \
  -k 31 \
  --type quasi

# 单样本定量（自动检测链特异性）
salmon quant \
  -i salmon_index/ \
  -l A \
  -1 clean_fastq/sample_R1.clean.fastq.gz \
  -2 clean_fastq/sample_R2.clean.fastq.gz \
  -o salmon_quant/sample/ \
  -p 8 \
  --validateMappings

# 多样本定量后可用 build_counts_matrix.py 构建 counts matrix
# 直接对接 pydeseq2 差异表达分析（参见 bulk-rnaseq 技能）
```

### 非模式生物特殊考虑

非模式生物 de novo 转录组组装的特殊注意事项：

| 场景 | 建议 |
|------|------|
| 无参考基因组 | de novo 是唯一选择，Trinity 优先 |
| 高杂合度物种 | Trinity 加 `--jaccard_clip` 减少 bubble，降低碎片化 |
| 大基因组物种 | 启用 `--normalize_reads` 降低内存需求 |
| 组装转录本数 50K-200K | 正常范围，大量为异构体/片段 |
| CD-HIT 聚类后 | 预期减少 30-60% 冗余转录本 |
| 多倍体物种 | Duplicated BUSCO 比例天然偏高，需结合倍性解读 |
| 混合组织取样 | 提升转录本覆盖度，但增加组装复杂度 |

### 组装质量指标

| 指标 | 良好范围 | 解读 |
|------|---------|------|
| BUSCO Complete | >=80% | 保守基因完整恢复 |
| N50 | >1000 bp | contig 连续性 |
| Ex90N50 | >800 bp | 表达量加权连续性 |
| Total transcripts | 50K-200K | 合理组装大小 |
| CD-HIT clustered | 30-60% reduction | 预期冗余降低幅度 |
| Mean length | >600 bp | 平均转录本长度 |

## Common Pitfalls

1. **内存不足导致 Trinity 中断** → Trinity 对内存需求高，100M pairs 约需 100GB 内存。
   务必先估算 reads 量并分配足够内存，或使用 `--normalize_reads` 降低需求。

2. **未合并多样本 reads** → 单样本 reads 覆盖度不足导致组装碎片化。应将所有样本的
   clean reads 合并后再组装，最大化转录本覆盖度。

3. **高杂合度物种未加 --jaccard_clip** → 杂合位点产生大量 bubble，导致 de Bruijn graph
   过于复杂、组装碎片化。鱼类、甲壳类等杂合度高的物种建议始终添加此参数。

4. **CD-HIT 阈值过低导致过度聚类** → `-c 0.90` 可能将近缘基因的不同异构体合并。
   推荐 `-c 0.95` 作为起点，如需保留更多异构体可用 `-c 0.98`。

5. **TransDecoder 未使用 Pfam 辅助证据** → 仅依赖 ORF 长度预测可能漏掉短编码区。
   结合 HMMER + Pfam 搜索可显著提高预测准确性，尤其是短 ORF。

6. **BUSCO lineage 选择不当** → 使用过远的 lineage（如用 `eukaryota` 评估鱼类转录组）
   会高估完整性。应选择与目标物种最近的分类层级，`eukaryota` 仅作补充参照。

7. **Salmon 索引 k-mer 过大** → `-k 31` 适用于大多数转录组，但如果 reads 长度 <75bp，
   需降低 k-mer（如 `-k 21`），否则映射率会下降。

8. **组装后未去冗余直接定量** → 大量冗余转录本导致 Salmon 定量时 reads 多映射问题
   严重，影响定量准确性。务必先 CD-HIT 去冗余再构建 Salmon 索引。

## Verification Checklist

### 组装前

- [ ] Clean FASTQ 已通过质控（FastQC 无 adapter contamination）
- [ ] 多样本 reads 已合并以提升覆盖度
- [ ] 内存和磁盘空间充足（Trinity 中间文件可达 reads 量 2-3 倍）
- [ ] 已根据数据量决定是否启用 `--normalize_reads`

### Trinity / rnaSPAdes 组装后

- [ ] 组装输出文件存在且大小 > 0（`Trinity.fasta` 或 `transcripts.fasta`）
- [ ] 转录本数量在合理范围（50K-200K）
- [ ] N50 > 1000 bp
- [ ] 平均长度 > 600 bp

### CD-HIT-EST 去冗余后

- [ ] 冗余降低幅度在 30-60% 范围
- [ ] 代表性序列文件完整（`Trinity.cd95.fasta`）
- [ ] 去冗余后转录本数量仍在合理范围

### TransDecoder 预测后

- [ ] `.pep` 蛋白质序列文件存在且非空
- [ ] `.cds` 编码区核酸序列文件存在
- [ ] `.gff3` 注释文件可用于下游分析

### BUSCO 评估后

- [ ] BUSCO Complete 百分比 >= 80%
- [ ] 使用了与目标物种匹配的 lineage 数据集
- [ ] Duplicated 比例已结合物种倍性水平解读

### Salmon 索引构建后

- [ ] Salmon 索引目录存在且包含完整文件
- [ ] 单样本测试定量的映射率 >= 70%
- [ ] 定量结果可直接导入 `build_counts_matrix.py`（对接 `bulk-rnaseq` 流程）
