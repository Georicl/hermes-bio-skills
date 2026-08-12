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
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [transcriptome-assembly, trinity, rnaspades, de-novo, cd-hit, transdecoder, busco]
    related_skills: [bulk-rnaseq, busco-assessment, functional-annotation, sequence-alignment, biopython]
---

# Transcriptome Assembly: De Novo Reconstruction from RNA-seq

## Overview

This skill covers the complete **de novo transcriptome assembly** workflow in the
absence of a reference genome: starting from QC-cleaned reads, through assembly
(Trinity / rnaSPAdes), redundancy removal (CD-HIT-EST), coding-region prediction
(TransDecoder), and quality assessment (BUSCO transcriptome mode + N50/Ex90N50),
to a final transcriptome reference ready for Salmon quantification. This is the
critical first step for non-model organism RNA-seq analysis — assembly quality
directly determines the reliability of downstream quantification and differential
expression.

Core toolchain:

```
Clean FASTQ → Trinity / rnaSPAdes → CD-HIT-EST → TransDecoder → BUSCO → Salmon index
```

## When to Use

- The target species has no reference genome and needs de novo transcriptome
  assembly from RNA-seq reads
- Non-model organism (fish, crustaceans, mollusks, plants, fungi, etc.)
  transcriptomics
- Comparing assembly quality across assemblers (Trinity vs rnaSPAdes)
- Post-assembly redundancy removal, coding-region prediction, and completeness
  assessment
- Preparing the reference transcriptome for downstream Salmon quantification and
  pydeseq2 differential expression

**Not suitable for:**
- Model organisms with reference genomes (use STAR/HISAT2 alignment, see the
  `bulk-rnaseq` skill)
- Genome assembly (use SPAdes/Flye/hifiasm genome assemblers)
- Quantification only without assembly (use Salmon directly with an existing
  reference transcriptome)
- Small RNA / miRNA analysis (requires dedicated small-RNA pipelines)
- Metatranscriptomics analysis

### Decision routing

| Scenario | Recommended tool | Rationale |
|----------|------------------|-----------|
| Standard de novo transcriptome assembly | Trinity | Community standard, most cited, most complete ecosystem |
| Fast assembly, memory-constrained | rnaSPAdes | Faster, lower memory, sometimes better contiguity |
| Redundant sequence removal | CD-HIT-EST | Clustering by sequence similarity to reduce redundant transcripts |
| Coding region (ORF) prediction | TransDecoder | Identifies protein-coding regions in assembled transcripts |
| Assembly-based quantification | Salmon | Alignment-free quantification, fast, direct input from assembly |
| Assembly quality assessment | BUSCO transcriptome mode | Standard method for conserved-gene completeness |

## Installation

### Conda environment (unified toolchain)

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

> **Why unified mamba?** Trinity depends on C++ libraries such as Jellyfish and
> Salmon, which are version-coupled with conda-forge zlib/bzip2. Installing from
> unified channels avoids runtime dynamic-linking errors.

## Workflow

### Step 1: Read Preparation

The assembly input is QC-cleaned FASTQ (from the QC + trim steps of the
`bulk-rnaseq` skill). Requirements:

- Paired-end reads with adapters and low-quality sequences removed
- Recommended to merge reads from all samples for assembly (maximizes
  transcript coverage)
- Enable `--normalize_reads` when total reads exceed 50M pairs

```bash
# 合并多样本 reads 用于组装（提升覆盖度和组装质量）
# 将所有 clean R1/R2 合并为组装用的统一输入
cat sample1_R1.clean.fastq.gz sample2_R1.clean.fastq.gz > all_R1.fastq.gz
cat sample1_R2.clean.fastq.gz sample2_R2.clean.fastq.gz > all_R2.fastq.gz
```

### Step 2: Trinity Assembly (reference method)

Trinity is the de facto standard for de novo transcriptome assembly, with three
modules: Inchworm (k-mer contig construction), Chrysalis (de Bruijn graph
construction and partitioning), and Butterfly (path resolution and transcript
output).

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

**Key parameters:**

| Parameter | Description | Recommended value |
|-----------|-------------|--------------------|
| `--max_memory` | Memory limit | total reads (Gbp) × 1-2 GB, commonly 64G-128G |
| `--CPU` | Threads | 16-32 |
| `--normalize_reads` | Read normalization | strongly recommended for large datasets (>50M pairs) |
| `--min_contig_length` | Minimum transcript length | 200 (default); raise to 300 to reduce fragmentation |
| `--jaccard_clip` | High-heterozygosity clipping | recommended for high-heterozygosity species (e.g. some fish) |
| `--SS_lib_type` | Strand specificity | specify (RF/FR/F/R) for strand-specific libraries |

**Memory estimation rule of thumb:** `required memory (GB) ≈ reads (millions) × 1`.
For example, 100M pairs need roughly 100 GB. `--normalize_reads` significantly
reduces the memory requirement.

### Step 2-alt: rnaSPAdes Assembly (alternative)

rnaSPAdes builds on the SPAdes framework with a multi-k-mer strategy. It is
faster with lower memory requirements and sometimes achieves better contiguity
(N50) on certain datasets.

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

**Trinity vs rnaSPAdes selection:**
- Maximum BUSCO completeness and the richest downstream ecosystem → Trinity
- Memory-constrained (<64GB) or fast iteration → rnaSPAdes
- Best practice: run both and pick the better one after BUSCO comparison

### Step 3: CD-HIT-EST Redundancy Removal

De novo assembly usually produces many redundant transcripts (fragments of the
same gene, allelic variants, splice isoform fragments). CD-HIT-EST clusters by
sequence similarity and keeps one representative per cluster.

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

**CD-HIT-EST parameters:**

| Parameter | Description | Common value |
|-----------|-------------|--------------|
| `-c` | Sequence similarity threshold | 0.95 (recommended) or 0.98 (stricter) |
| `-n` | k-mer length (coupled with -c) | -n 10 when -c 0.95 |
| `-T` | Threads | 16 |
| `-M` | Memory limit (MB) | 32000 (32 GB) |
| `-G` | Global alignment mode | 1 (global), 0 (local) |

> **Threshold choice:** 95% suits most scenarios, keeping distinct isoforms while
> removing near-duplicates. 98% is stricter, removing more sequences but
> potentially losing genuine close isoforms.

### Step 4: TransDecoder ORF Prediction

TransDecoder identifies likely coding regions (Open Reading Frames) in assembled
transcripts, producing protein sequences and CDS nucleotide sequences for
downstream functional annotation (eggNOG, InterProScan).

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

### Step 5: BUSCO Transcriptome Quality Assessment

Assess assembly completeness with BUSCO transcriptome mode. See the
`busco-assessment` skill for detailed lineage selection and metric interpretation.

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

Common lineage datasets (aquatic organisms):

| Species type | BUSCO lineage |
|--------------|---------------|
| Teleost fish | `actinopterygii_odb10` |
| Crustaceans | `arthropoda_odb10` |
| Mollusks | `mollusca_odb10` |
| Algae | `chlorophyta_odb10` / `eukaryota_odb10` |
| Universal fallback | `eukaryota_odb10` / `metazoa_odb10` |

### Step 6: Assembly Statistics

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

### Step 7: Salmon Index + Quant Preparation

After assembly and redundancy removal, build the Salmon index for downstream
quantification. See the `bulk-rnaseq` skill for detailed Salmon index and
quantification parameters.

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

### Non-model organism considerations

Special notes for de novo transcriptome assembly of non-model organisms:

| Scenario | Recommendation |
|----------|----------------|
| No reference genome | de novo is the only option; Trinity first |
| High-heterozygosity species | add `--jaccard_clip` to Trinity to reduce bubbles and fragmentation |
| Large-genome species | enable `--normalize_reads` to lower memory |
| 50K-200K assembled transcripts | normal range; most are isoforms/fragments |
| After CD-HIT clustering | expect 30-60% redundant transcript reduction |
| Polyploid species | Duplicated BUSCO proportion is naturally higher; interpret with ploidy |
| Mixed-tissue sampling | raises transcript coverage but increases assembly complexity |

### Assembly quality metrics

| Metric | Good range | Interpretation |
|--------|------------|----------------|
| BUSCO Complete | >=80% | conserved-gene completeness |
| N50 | >1000 bp | contig continuity |
| Ex90N50 | >800 bp | expression-weighted continuity |
| Total transcripts | 50K-200K | reasonable assembly size |
| CD-HIT clustered | 30-60% reduction | expected redundancy reduction |
| Mean length | >600 bp | average transcript length |

## Common Pitfalls

1. **Trinity interrupted by insufficient memory** → Trinity is memory-hungry:
   100M pairs need roughly 100 GB. Estimate reads first and allocate enough
   memory, or use `--normalize_reads` to reduce the requirement.

2. **Multi-sample reads not merged** → single-sample reads give insufficient
   coverage and fragment the assembly. Merge clean reads from all samples before
   assembly to maximize transcript coverage.

3. **High-heterozygosity species without --jaccard_clip** → heterozygous sites
   produce many bubbles, over-complicating the de Bruijn graph and fragmenting
   the assembly. Always add this parameter for high-heterozygosity species such
   as fish and crustaceans.

4. **CD-HIT threshold too low causes over-clustering** → `-c 0.90` may merge
   distinct isoforms of closely related genes. Start with `-c 0.95`; use
   `-c 0.98` to keep more isoforms.

5. **TransDecoder without Pfam evidence** → relying on ORF length alone can miss
   short coding regions. Combining HMMER + Pfam searches markedly improves
   prediction accuracy, especially for short ORFs.

6. **Inappropriate BUSCO lineage** → using a distant lineage (e.g. `eukaryota`
   for a fish transcriptome) inflates completeness. Choose the taxonomic level
   closest to the target species; use `eukaryota` only as a supplementary
   reference.

7. **Salmon index k-mer too large** → `-k 31` suits most transcriptomes, but for
   reads <75 bp lower it (e.g. `-k 21`), otherwise the mapping rate drops.

8. **Quantifying without redundancy removal** → many redundant transcripts cause
   severe multi-mapping in Salmon quantification and hurt accuracy. Always run
   CD-HIT before building the Salmon index.

## Verification Checklist

### Before assembly

- [ ] Clean FASTQ passed QC (no adapter contamination in FastQC)
- [ ] Multi-sample reads merged to improve coverage
- [ ] Sufficient memory and disk (Trinity intermediates can reach 2-3x read volume)
- [ ] `--normalize_reads` decision made by data volume

### After Trinity / rnaSPAdes assembly

- [ ] Assembly output exists and is non-empty (`Trinity.fasta` or `transcripts.fasta`)
- [ ] Transcript count in a reasonable range (50K-200K)
- [ ] N50 > 1000 bp
- [ ] Mean length > 600 bp

### After CD-HIT-EST redundancy removal

- [ ] Redundancy reduction within 30-60%
- [ ] Representative sequence file complete (`Trinity.cd95.fasta`)
- [ ] Transcript count still reasonable after de-duplication

### After TransDecoder prediction

- [ ] `.pep` protein sequence file exists and is non-empty
- [ ] `.cds` coding sequence file exists
- [ ] `.gff3` annotation file usable for downstream analysis

### After BUSCO assessment

- [ ] BUSCO Complete percentage >= 80%
- [ ] Lineage dataset matches the target species
- [ ] Duplicated proportion interpreted with species ploidy

### After Salmon index building

- [ ] Salmon index directory exists with complete files
- [ ] Single-sample test quantification mapping rate >= 70%
- [ ] Quantification results can feed `build_counts_matrix.py` directly (connecting to the `bulk-rnaseq` workflow)
