---
name: sequence-alignment
description: >
  Use when performing multiple sequence alignment (MSA) of DNA, RNA, or protein
  sequences and trimming poorly aligned regions. Covers MAFFT strategy selection
  (L-INS-i, G-INS-i, E-INS-i, FFT-NS-2, --parttree), MUSCLE v5, Clustal Omega,
  alignment trimming (trimAl, Gblocks, BMGE), quality assessment with BioPython,
  and large-dataset handling (>10,000 sequences). Standalone skill that feeds
  into phylogenetics but also used for homology analysis and conserved motif detection.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [sequence-alignment, mafft, muscle, trimal, gblocks, msa, phylogenomics]
    related_skills: [phylogenetics, biopython, comparative-genomics, busco-assessment, transcriptome-assembly]
---

# Sequence Alignment: MSA Construction & Trimming

## Overview

多序列比对（Multiple Sequence Alignment, MSA）是系统发育、保守基序检测、蛋白结构域分析等几乎所有下游分析的基石。比对质量直接决定下游结果的可靠性——错误的比对产生错误的树、错误的正选择信号、错误的保守区域。

本技能覆盖三个核心环节：

| 环节 | 工具 | 作用 |
|------|------|------|
| 比对构建 | MAFFT / MUSCLE / Clustal Omega | 多序列比对 |
| 比对修剪 | trimAl / Gblocks / BMGE | 去除不可靠区域 |
| 质量评估 | BioPython AlignIO | 检查 gap 比例、列完整性 |

**核心原则**：比对策略必须根据数据规模和序列特征选择，没有"万能参数"。

## When to Use

- 需要对 DNA/RNA/蛋白质序列进行多序列比对
- 比对结果将用于系统发育建树（喂给 `phylogenetics` 技能）
- 需要去除比对中的高变区或 gap 密集区（trimAl / Gblocks）
- 大规模数据集（>10,000 序列）需要高效比对策略
- 需要评估比对质量（gap 比例、全 gap 列检测）
- 蛋白质组学中的同源蛋白比对
- 多基因串联比对前的单基因比对

**不适用于：**
- 双序列比对（使用 BioPython `Align.PairwiseAligner` 或 `biopython` 技能）
- 序列比对后直接建树（使用 `phylogenetics` 技能，它内含简要比对步骤）
- 全基因组比对（使用 MUMmer / minimap2，超出本技能范围）
- 读段比对到参考基因组（使用 STAR / HISAT2 / BWA，参见 `bulk-rnaseq` / `variant-calling`）

## Installation

### Conda 环境（推荐）

```bash
mamba create -n sequence-alignment -y \
  -c bioconda -c conda-forge \
  mafft muscle clustalo \
  trimal gblocks bmge \
  biopython
mamba activate sequence-alignment
```

### 备选：仅 pip 环境

```bash
pip install biopython
# MAFFT / MUSCLE / trimAl / Gblocks 需另行安装（apt/homebrew/brew）
```

## Workflow

### 决策路由

| 场景 | 推荐工具 + 模式 | 关键参数 |
|------|----------------|---------|
| <200 条序列，追求最高精度 | MAFFT `--localpair --maxiterate 1000` (L-INS-i) | 精度高但慢 |
| <200 条序列，全局比对 | MAFFT `--globalpair --maxiterate 1000` (G-INS-i) | 序列长度相近时使用 |
| 序列含多结构域/内含子 | MAFFT `--ep 0 --genafpair --maxiterate 1000` (E-INS-i) | 处理多保守区 |
| 200-10,000 条序列 | MAFFT `--auto` (自动选择 FFT-NS-2) | 速度与精度平衡 |
| >10,000 条序列 | MAFFT `--parttree` + `--retree 2` | 超大规模 |
| 蛋白质序列，快速比对 | MUSCLE v5 `-super5` | 适合 <5,000 条 |
| 去除高变区 + gap 密集区 | trimAl `-automated1` | 自动选择最佳阈值 |
| 保守修剪（系统发育用） | trimAl `-gt 0.8 -cons 60` | 保留高置信区 |
| 极保守修剪 | Gblocks (蛋白) / Gblocks (核酸) | 参数严格 |
| 去除 gap 列 | trimAl `-nogaps` | 去除含 gap 的列 |

### Step 1. MAFFT 多序列比对

```python
from Bio.Align.Applications import MafftCommandline
from Bio import AlignIO

# ── 小数据集（<200 条序列）：L-INS-i 模式 ──
# 精度最高，适合分子条形码、单基因比对
mafft_cline = MafftCommandline(
    input="input_sequences.fasta",
    localpair=True,
    maxiterate=1000,
    thread=-1,
)
stdout, stderr = mafft_cline()
with open("aligned_linsi.fasta", "w") as f:
    f.write(stdout)

# ── 中等数据集（200-10,000 条）：auto 模式 ──
# 自动在 FFT-NS-i 和 FFT-NS-2 之间选择
mafft_cline = MafftCommandline(
    input="input_sequences.fasta",
    auto=True,
    thread=-1,
)
stdout, stderr = mafft_cline()
with open("aligned_auto.fasta", "w") as f:
    f.write(stdout)

# ── 大数据集（>10,000 条序列）：parttree 模式 ──
# 使用渐进树近似，牺牲少量精度换取大幅加速
mafft_cline = MafftCommandline(
    input="input_sequences.fasta",
    parttree=True,
    retree=2,
    thread=-1,
)
stdout, stderr = mafft_cline()
with open("aligned_parttree.fasta", "w") as f:
    f.write(stdout)
```

**命令行直接调用**（不需要 BioPython 封装时）：

```bash
# L-INS-i（<200 条）
mafft --localpair --maxiterate 1000 --thread -1 input.fasta > aligned.fasta

# auto（200-10,000 条）
mafft --auto --thread -1 input.fasta > aligned.fasta

# parttree（>10,000 条）
mafft --parttree --retree 2 --thread -1 input.fasta > aligned.fasta

# E-INS-i（含多结构域的序列）
mafft --ep 0 --genafpair --maxiterate 1000 --thread -1 input.fasta > aligned.fasta

# 向已有比对追加新序列（不改变原有序列排列）
mafft --add new_sequences.fasta --reorder existing_alignment.fasta > combined.fasta
```

### Step 2. MUSCLE v5 比对

```bash
# MUSCLE v5 super5 模式（适合 <5,000 条蛋白质序列）
muscle -super5 input.fasta -output aligned_muscle.fasta

# MUSCLE v5 经典模式（适合 <500 条序列）
muscle -align input.fasta -output aligned_muscle.fasta

# 核苷酸比对
muscle -align input.fasta -output aligned_muscle.fasta -nt
```

### Step 3. 比对修剪（trimAl）

```bash
# automated1：自动选择最佳修剪参数（推荐默认选项）
trimal -in aligned.fasta -out trimmed.fasta -automated1

# 保守修剪：适合系统发育分析
# -gt 0.8：保留至少 80% 序列有残基的列
# -cons 60：保留一致性 >= 60% 的列
trimal -in aligned.fasta -out trimmed.fasta -gt 0.8 -cons 60

# 严格修剪：只保留高置信区
trimal -in aligned.fasta -out trimmed.fasta -strict

# gappyout：去除 gap 密集的列
trimal -in aligned.fasta -out trimmed.fasta -gappyout

# 仅去除含 gap 的列
trimal -in aligned.fasta -out trimmed.fasta -nogaps

# 输出修剪统计信息
trimal -in aligned.fasta -out trimmed.fasta -automated1 -htmlout trim_report.html

# 输出 Phylip 格式（IQ-TREE / RAxML 直接输入）
trimal -in aligned.fasta -out trimmed.phy -automated1 -phylip
```

### Step 4. Gblocks 修剪

```bash
# 蛋白质比对修剪（参数相对宽松）
Gblocks aligned.fasta -t=p -b4=5 -b5=h

# 核酸比对修剪（允许一半位点为 gap）
Gblocks aligned.fasta -t=d -b4=5 -b5=h

# 参数说明：
# -t=p/d/c  类型：protein/dna/codons
# -b4=5     最小 flank 长度（默认 8，放宽到 5 保留更多区域）
# -b5=h/n   允许 gap 的位点比例：half/none
```

### Step 5. 比对质量评估

```python
from Bio import AlignIO
import numpy as np

def assess_alignment_quality(alignment_file: str, fmt: str = "fasta") -> dict:
    """评估比对质量：gap 比例、全 gap 列数、序列长度一致性。"""
    aln = AlignIO.read(alignment_file, fmt)
    n_seqs = len(aln)
    aln_len = aln.get_alignment_length()

    # 逐列统计 gap 比例
    gap_ratios = []
    full_gap_cols = 0
    for col_idx in range(aln_len):
        col = aln[:, col_idx]
        gaps = sum(1 for c in col if c == "-")
        ratio = gaps / n_seqs
        gap_ratios.append(ratio)
        if ratio == 1.0:
            full_gap_cols += 1

    gap_ratios = np.array(gap_ratios)
    high_gap_cols = (gap_ratios > 0.5).sum()

    # 序列长度统计（去 gap 后）
    seq_lengths = [len(str(rec.seq).replace("-", "")) for rec in aln]

    return {
        "n_sequences": n_seqs,
        "alignment_length": aln_len,
        "mean_gap_ratio": gap_ratios.mean(),
        "median_gap_ratio": np.median(gap_ratios),
        "full_gap_columns": full_gap_cols,
        "high_gap_columns_gt50pct": int(high_gap_cols),
        "min_seq_length": min(seq_lengths),
        "max_seq_length": max(seq_lengths),
        "mean_seq_length": np.mean(seq_lengths),
    }


stats = assess_alignment_quality("aligned.fasta")
print(f"序列数: {stats['n_sequences']}")
print(f"比对长度: {stats['alignment_length']}")
print(f"平均 gap 比例: {stats['mean_gap_ratio']:.2%}")
print(f"全 gap 列数: {stats['full_gap_columns']}")
print(f"高 gap 列数 (>50%): {stats['high_gap_columns_gt50pct']}")
print(f"序列长度范围: {stats['min_seq_length']}-{stats['max_seq_length']}")
```

### Step 6. 多基因串联比对

```python
from Bio import AlignIO
from Bio.Align import MultipleSeqAlignment

def concatenate_alignments(
    alignment_files: list[str],
    fmt: str = "fasta",
) -> MultipleSeqAlignment:
    """将多个标记基因的比对结果水平串联。"""
    alignments = [AlignIO.read(f, fmt) for f in alignment_files]

    # 检查所有比对的序列 ID 是否一致
    all_ids = [set(rec.id for rec in aln) for aln in alignments]
    common_ids = set.intersection(*all_ids)
    print(f"共有 {len(common_ids)} 条序列出现在所有比对中")

    combined = alignments[0]
    for aln in alignments[1:]:
        combined = combined + aln

    return combined


# 用法
markers = ["aligned_COI.fasta", "aligned_18S.fasta", "aligned_16S.fasta"]
combined = concatenate_alignments(markers)
AlignIO.write(combined, "concatenated.fasta", "fasta")
print(f"串联比对总长度: {combined.get_alignment_length()} bp")

# 生成 IQ-TREE partition 文件
pos = 1
with open("partitions.nex", "w") as f:
    for marker_file in markers:
        aln = AlignIO.read(marker_file, "fasta")
        length = aln.get_alignment_length()
        name = marker_file.replace("aligned_", "").replace(".fasta", "")
        f.write(f"DNA, {name} = {pos}-{pos + length - 1}\n")
        pos += length
```

### 蛋白质 vs 核酸比对策略

| 维度 | 蛋白质比对 | 核酸比对 |
|------|-----------|---------|
| 适用场景 | 远缘物种、编码区 | 近缘物种、非编码区 |
| 替换矩阵 | BLOSUM62 / PAM250 | 转换/颠换模型 |
| 信息量 | 20 种氨基酸，信号强 | 4 种碱基，易饱和 |
| 推荐工具 | MAFFT L-INS-i | MAFFT G-INS-i |
| 修剪策略 | trimAl `-gt 0.8 -cons 60` | trimAl `-automated1` |
| 下游用途 | 蛋白家族、正选择 | 条形码、种群分析 |

**反翻译比对**（核酸序列通过蛋白质引导比对）：

```bash
# 方法：先翻译为蛋白 → 蛋白比对 → 用蛋白比对引导核酸比对
# 使用 MACSE（保留密码子结构）
java -jar macse_v2.jar \
  -prog alignSequences \
  -seq input_cds.fasta \
  -out_NT aligned_NT.fasta \
  -out_AA aligned_AA.fasta
```

## Common Pitfalls

1. **大数据集用 L-INS-i 导致超时** → L-INS-i 仅适合 <200 条序列。>200 条用 `--auto`，>10,000 条用 `--parttree`。
2. **trimAl `-strict` 删除过多区域** → 系统发育分析推荐 `-gt 0.8 -cons 60` 而非 `-strict`，后者可能将比对缩减到几乎没有信息。
3. **核酸 vs 蛋白质比对混用** → 编码区序列应优先用蛋白质比对（20 氨基酸 > 4 碱基，信号更强），核酸比对容易在密码子第三位产生虚假比对。
4. **多基因串联时序列 ID 不一致** → 串联前必须确认所有单基因比对包含相同的序列 ID 集合，缺失序列会导致串联后出现全 gap 区域。
5. **Gblocks 默认参数过于严格** → 默认 `-b5=n`（不允许 gap），会导致大量区域被删除。使用 `-b5=h`（允许一半位点为 gap）。
6. **MAFFT `--add` 模式不改变原有排列** → `--add` 仅将新序列插入已有比对框架，不会重新排列原有序列。如果需要全局重新比对，不要用 `--add`。
7. **未检查全 gap 列** → 全 gap 列不提供任何系统发育信息，还会增加模型参数。用 `trimAl -nogaps` 或质量评估脚本检测并删除。
8. **比对后未修剪直接建树** → 高变区（gap >50% 的列）会产生虚假系统发育信号。始终在建树前进行比对修剪。

## Verification Checklist

- [ ] MAFFT 策略与数据规模匹配（<200: L-INS-i, 200-10K: auto, >10K: parttree）
- [ ] 比对文件可被 `AlignIO.read()` 正常加载
- [ ] 无比对长度异常（如比对长度远大于输入序列长度，提示过度引入 gap）
- [ ] 全 gap 列数为 0（或已用 trimAl 去除）
- [ ] 平均 gap 比例 < 30%（过高提示序列差异太大，不适合比对）
- [ ] trimAl / Gblocks 修剪后序列长度合理（未被过度删除）
- [ ] 多基因串联的 partition 文件列范围无重叠、无间隙
- [ ] 蛋白质比对使用了正确的替换矩阵（BLOSUM62 为默认）
- [ ] 修剪后的比对可直接输入 IQ-TREE / RAxML（Phylip 格式或 FASTA 格式）
