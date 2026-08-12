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
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [sequence-alignment, mafft, muscle, trimal, gblocks, msa, phylogenomics]
    related_skills: [phylogenetics, biopython, comparative-genomics, busco-assessment, transcriptome-assembly]
---

# Sequence Alignment: MSA Construction & Trimming

## Overview

Multiple sequence alignment (MSA) is the foundation of almost all downstream
analyses: phylogenetics, conserved motif detection, and protein domain analysis.
Alignment quality directly determines downstream reliability — a wrong alignment
produces wrong trees, wrong positive-selection signals, and wrong conserved
regions.

This skill covers three core stages:

| Stage | Tools | Purpose |
|-------|-------|---------|
| Alignment construction | MAFFT / MUSCLE / Clustal Omega | Multiple sequence alignment |
| Alignment trimming | trimAl / Gblocks / BMGE | Remove unreliable regions |
| Quality assessment | BioPython AlignIO | Check gap ratio and column completeness |

**Core principle**: the alignment strategy must be selected by data scale and
sequence characteristics — there is no "universal parameter set".

## When to Use

- Aligning DNA/RNA/protein sequences for phylogenetic tree building (feeds the
  `phylogenetics` skill)
- Removing hypervariable or gap-dense regions from alignments (trimAl / Gblocks)
- Efficient strategies for very large datasets (>10,000 sequences)
- Assessing alignment quality (gap ratio, all-gap column detection)
- Homologous protein alignment in proteomics
- Single-gene alignments before multi-gene concatenation

**Not suitable for:**
- Pairwise alignment (use BioPython `Align.PairwiseAligner` or the `biopython` skill)
- Building trees right after alignment (use the `phylogenetics` skill, which
  embeds a brief alignment step)
- Whole-genome alignment (use MUMmer / minimap2, out of scope)
- Read-to-reference alignment (use STAR / HISAT2 / BWA, see `bulk-rnaseq` / `variant-calling`)

## Installation

### Conda environment (recommended)

```bash
mamba create -n sequence-alignment -y \
  -c bioconda -c conda-forge \
  mafft muscle clustalo \
  trimal gblocks bmge \
  biopython
mamba activate sequence-alignment
```

### Alternative: pip-only environment

```bash
pip install biopython
# MAFFT / MUSCLE / trimAl / Gblocks must be installed separately (apt/homebrew/brew)
```

## Workflow

### Decision routing

| Scenario | Recommended tool + mode | Key parameter |
|----------|------------------------|---------------|
| <200 sequences, maximum accuracy | MAFFT `--localpair --maxiterate 1000` (L-INS-i) | High accuracy but slow |
| <200 sequences, global alignment | MAFFT `--globalpair --maxiterate 1000` (G-INS-i) | For similar-length sequences |
| Sequences with multiple domains/introns | MAFFT `--ep 0 --genafpair --maxiterate 1000` (E-INS-i) | Handles multiple conserved blocks |
| 200-10,000 sequences | MAFFT `--auto` (auto-selects FFT-NS-2) | Speed/accuracy balance |
| >10,000 sequences | MAFFT `--parttree` + `--retree 2` | Very large scale |
| Protein sequences, fast alignment | MUSCLE v5 `-super5` | Best for <5,000 |
| Remove hypervariable + gap-dense regions | trimAl `-automated1` | Auto-selects optimal threshold |
| Conservative trimming (phylogenetics) | trimAl `-gt 0.8 -cons 60` | Keep high-confidence columns |
| Very conservative trimming | Gblocks (protein) / Gblocks (DNA) | Strict parameters |
| Remove gap columns | trimAl `-nogaps` | Remove columns containing gaps |

### Step 1. MAFFT multiple sequence alignment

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

**Direct command-line invocation** (when the BioPython wrapper is not needed):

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

### Step 2. MUSCLE v5 alignment

```bash
# MUSCLE v5 super5 模式（适合 <5,000 条蛋白质序列）
muscle -super5 input.fasta -output aligned_muscle.fasta

# MUSCLE v5 经典模式（适合 <500 条序列）
muscle -align input.fasta -output aligned_muscle.fasta

# 核苷酸比对
muscle -align input.fasta -output aligned_muscle.fasta -nt
```

### Step 3. Alignment trimming (trimAl)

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

### Step 4. Gblocks trimming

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

### Step 5. Alignment quality assessment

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

### Step 6. Multi-gene concatenated alignment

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

### Protein vs nucleotide alignment strategy

| Dimension | Protein alignment | Nucleotide alignment |
|-----------|-------------------|----------------------|
| Applicable scenario | Distant species, coding regions | Close species, non-coding regions |
| Substitution matrix | BLOSUM62 / PAM250 | Transition/transversion models |
| Information content | 20 amino acids, strong signal | 4 bases, saturates easily |
| Recommended tool | MAFFT L-INS-i | MAFFT G-INS-i |
| Trimming strategy | trimAl `-gt 0.8 -cons 60` | trimAl `-automated1` |
| Downstream use | Protein families, positive selection | Barcoding, population analysis |

**Back-translated alignment** (nucleotide sequences guided by protein alignment):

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

1. **L-INS-i timeout on large datasets** → L-INS-i is only for <200 sequences.
   Use `--auto` above 200 and `--parttree` above 10,000.
2. **trimAl `-strict` removes too much** → for phylogenetics prefer
   `-gt 0.8 -cons 60`; `-strict` can shrink the alignment to almost no
   information.
3. **Mixing nucleotide and protein alignment** → for coding regions prefer
   protein alignment (20 amino acids > 4 bases, stronger signal); nucleotide
   alignment easily produces spurious matches at third codon positions.
4. **Inconsistent sequence IDs in multi-gene concatenation** → confirm all
   single-gene alignments contain the same ID set before concatenation; missing
   sequences produce all-gap regions.
5. **Gblocks defaults too strict** → the default `-b5=n` (no gaps allowed)
   removes large regions. Use `-b5=h` (allow half the positions to be gaps).
6. **MAFFT `--add` preserves the existing arrangement** → `--add` only inserts
   new sequences into the existing alignment framework without re-aligning the
   original sequences. Do not use `--add` when a global re-alignment is needed.
7. **All-gap columns not checked** → all-gap columns carry no phylogenetic
   information and inflate model parameters. Detect and remove them with
   `trimAl -nogaps` or the quality assessment script.
8. **Building trees without trimming** → hypervariable regions (columns with
   >50% gaps) produce spurious phylogenetic signals. Always trim before tree
   building.

## Verification Checklist

- [ ] MAFFT strategy matches data scale (<200: L-INS-i, 200-10K: auto, >10K: parttree)
- [ ] Alignment loads correctly with `AlignIO.read()`
- [ ] No abnormal alignment length (much longer than input sequences suggests excessive gaps)
- [ ] All-gap column count is 0 (or removed with trimAl)
- [ ] Mean gap ratio < 30% (higher suggests sequences too divergent to align)
- [ ] Sequence lengths reasonable after trimAl / Gblocks trimming (not over-deleted)
- [ ] Partition file column ranges have no overlaps or gaps after concatenation
- [ ] Protein alignment uses the correct substitution matrix (BLOSUM62 default)
- [ ] Trimmed alignment can feed IQ-TREE / RAxML directly (Phylip or FASTA format)
