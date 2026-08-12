---
name: dna-seq-cq
description: Use when performing sex-specific region analysis using CQ (Chromosome Quotient) method as an independent orchestration module in DNA-seq workflows. Requires female and male sorted BAM files. Outputs filtered CQ results and interactive visualization reports.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, cq-analysis, sex-specific, chromosome-quotient, gender]
    related_skills: [variant-calling, pysam]
---

# CQ Analysis: Sex-Specific Region Detection (Independent Orchestration Module)

## Overview

An **independent orchestration module** in DNA-seq analysis workflows that
computes sex-specific genomic regions with the **CQ (Chromosome Quotient)**
method. It runs independently of the population genomics workflow; input is a
female/male pair of coordinate-sorted BAM files.

Based on aligned data from female and male samples, windowed coverage analysis
with CPM normalization identifies sex-specific genomic regions (e.g.
Y-chromosome-specific regions, X-chromosome inactivation regions).

**Core principle:**
- Divide the genome into sliding windows
- Compute CPM (Counts Per Million) normalized coverage per window
- Compute the CQ value = Female_CPM / Male_CPM
- Filter low-coverage noise and identify significantly divergent regions

**Outputs:**
- Filtered CQ result TSV file
- Chromosome length information
- Static distribution plot (PNG/PDF)
- Interactive HTML report (zoom and hover details)

## When to Use

- Identifying sex-specific regions (e.g. Y/W chromosome regions) of a species
- A female/male pair of sorted BAM files is available
- Studying sex chromosome evolution or dosage compensation mechanisms
- Validating completeness of sex determination regions

**Not suitable for:**
- Single samples or missing female/male paired data
- RNA-seq data (use expression-level analysis methods)
- Already having clear sex-specific region annotations, only verification needed

## Installation

cq-tools is not distributed via conda; install from GitHub source:

```bash
# source installation (build steps per the repository README)
git clone https://github.com/Georicl/CQ_tools.git
cd CQ_tools
# build per the repository README (make / pip install etc.) and add to PATH

# verify installation
cq-tools --help
```

> Dependencies: samtools is required (BAM reading and coverage statistics);
> plotting requires matplotlib.

## Input

> This module does not depend on a data bus: all inputs are provided as explicit
> parameters. Upstream BAM files are produced by the alignment/preprocessing
> step (see the input conventions of `scientific/variant-calling`).

### Required inputs

| Parameter | Description |
|-----------|-------------|
| `female_bam` | Female sample sorted BAM file path |
| `male_bam` | Male sample sorted BAM file path |
| `genome` | Reference genome FASTA file path |
| `output_dir` | Output root directory |

### Optional parameters

| Parameter | Description | Default |
|-----------|-------------|---------|
| `cq_value` | CQ filtering threshold (Female_CPM / Male_CPM); windows below this value are kept | 0.2 |
| `threshold` | Male CPM filtering threshold; windows with M_CPM ≤ this value are filtered to exclude low-coverage noise | 0 |
| `parallel` | Parallel mode: 1=serial, 2=parallel (multi-process coverage computation) | 2 |
| `windows_size` | Window size (bp) | 1000 |
| `step_size` | Sliding step (bp) | 500 |
| `threads` | CPU threads (max 2) | 2 |
| `gff3` | GFF3 gene annotation file path (optional, for extracting genes within CQ-specific regions) | none |

## Output

```
output_dir/
├── cq/
│   ├── CQ.log                         ← execution log
│   ├── chromosome_windows.tsv         ← generated genomic windows (BED format)
│   ├── chromosome_length.tsv          ← chromosome length information
│   ├── F_M_CQ.filter.tsv              ← filtered CQ results
│   ├── CQ_distribution.png            ← static distribution plot
│   ├── CQ_distribution.html           ← interactive HTML report
│   └── CQ_specific_genes.tsv          ← genes within CQ-specific regions (generated when GFF3 provided)
└── ...
```

### F_M_CQ.filter.tsv file format

```tsv
chrom	start	end	F_CPM	M_CPM	CQ
chr1	0	1000	45.2	48.1	0.94
chr1	500	1500	42.8	46.5	0.92
chrY	0	1000	0.5	85.3	0.006
...
```

**Field descriptions:**
- `chrom`: chromosome name
- `start`, `end`: window start/end positions
- `F_CPM`: female sample CPM value
- `M_CPM`: male sample CPM value
- `CQ`: CQ ratio (F_CPM / M_CPM)

## One-Shot Recipe

### Complete CQ analysis workflow

#### Step 1: CQ analysis (compute + filter)

```bash
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq \
  --cq-value {cq_value} \
  --threshold {threshold} \
  --parallel {parallel} \
  --windows-size {windows_size} \
  --step-size {step_size}
```

**Example command:**

```bash
cq-tools cq \
  --fasta /data/genome/hg38.fa \
  --f-bam /data/align/female_sorted.bam \
  --m-bam /data/align/male_sorted.bam \
  --output-dir ./results/cq \
  --cq-value 0.3 \
  --threshold 0 \
  --parallel 2 \
  --windows-size 1000 \
  --step-size 500
```

#### Step 2: Visualization (generate figures)

```bash
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.png \
  --html
```

**Generate a high-resolution PDF version:**

```bash
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.pdf \
  --pdf
```

#### Step 3: GFF3 gene annotation interpretation (optional)

If a GFF3 annotation file is provided, extract genes located within CQ-specific
regions:

```bash
python extract_cq_genes.py \
    --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
    --gff3 {gff3_file} \
    --output {output_dir}/cq/CQ_specific_genes.tsv
```

**Example command:**

```bash
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/CQ_specific_genes.tsv
```

## Execution Protocol

When the genome is large (e.g. mammals) or `--parallel 2` is used, cq-tools may
run longer than 5 minutes; use the following workflow:

### Phase 1: Background launch

```bash
nohup cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq \
  --cq-value {cq_value} \
  --threshold {threshold} \
  --parallel {parallel} \
  --windows-size {windows_size} \
  --step-size {step_size} \
  > {output_dir}/cq/CQ_run.log 2>&1 &

echo $! > {output_dir}/cq/cq.pid
```

### Phase 2: Polling

Check process status every 3-5 minutes:

```bash
PID=$(cat {output_dir}/cq/cq.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/cq/CQ_run.log
else
  echo "Process completed"
fi
```

### Phase 3: Artifact verification

Run **immediately** after the process finishes (cannot be skipped):

```bash
# 1. CQ result file exists and is non-empty
ls -lh {output_dir}/cq/F_M_CQ.filter.tsv

# 2. Row count check (> 100 rows preferred)
wc -l {output_dir}/cq/F_M_CQ.filter.tsv

# 3. Chromosome length file exists
ls -lh {output_dir}/cq/chromosome_length.tsv

# 4. Continue with visualization (cq-tools plot)
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.png \
  --html
```

After verification passes, report to the user with the structured output (see
Phase 4).

### Phase 4: Report to the user

On success:

```
✅ CQ analysis complete
- Tool: cq-tools
- Window parameters: size={windows_size}, step={step_size}
- CQ result: F_M_CQ.filter.tsv ({n_rows} rows)
- Figures: CQ_distribution.png, CQ_distribution.html
- Gene annotation: {CQ_specific_genes.tsv or "no GFF3 provided"}
```

On failure:

```
❌ CQ analysis failed
- Error: [last 5 lines from CQ_run.log]
- Suggestion: [fix based on Common Pitfalls, e.g. check BAM index, memory]
```

---

## CPM Computation Principle

To make coverage comparable between samples with different sequencing depths,
the script normalizes each window's read count by **CPM (Counts Per Million)**.

**Formula:**

$$CPM = \frac{\text{Reads in Window}}{\text{Total Mapped Reads in Sample}} \times 1,000,000$$

- **Total Mapped Reads**: counted with `samtools view -c -F 4` over the BAM file
- **Scaling Factor**: multiplied by $10^6$, i.e. reads per million mapped reads

## CQ Status Rules

| Condition | cq_status |
|-----------|-----------|
| F_M_CQ.filter.tsv exists with > 100 rows | `PASS` |
| F_M_CQ.filter.tsv exists with ≤ 100 rows (very few specific regions) | `WARN` |
| F_M_CQ.filter.tsv missing or empty | `FAIL` |
| PNG and HTML figures both generated | `PASS` (additional check) |

## Common Pitfalls

1. **BAM not sorted or not indexed** → CQ tools require coordinate-sorted BAM;
   ensure `samtools sort` and `samtools index` have been run
2. **Female/male label confusion** → confirm `--f-bam` is female and `--m-bam`
   is male, otherwise CQ values are inverted
3. **Unreasonable window/step settings** →
   - small genomes (e.g. insects): `--windows-size 500 --step-size 250`
   - large genomes (e.g. mammals): `--windows-size 1000 --step-size 500`
4. **CQ threshold too strict** → `--cq-value 0.3` suits most cases; adjust to
   0.5 if the sex chromosome differentiation is not obvious
5. **Low-coverage noise** → raise `--threshold` (e.g. 5 or 10) to filter
   low-quality windows
6. **Out of memory in parallel mode** → for large genomes ensure sufficient
   memory with `--parallel 2`, otherwise switch to `--parallel 1`
7. **Reference genome version mismatch** → BAM and FASTA must use the same
   reference genome version
8. **HTML report does not open** → check whether the browser allows local
   JavaScript, or serve locally with `python -m http.server`

## Verification Checklist

- [ ] `cq/` directory contains all artifacts: `F_M_CQ.filter.tsv`, `chromosome_length.tsv`, `CQ_distribution.png`, `CQ_distribution.html`
- [ ] `F_M_CQ.filter.tsv` exists with valid data rows (> 100 rows preferred)
- [ ] `chromosome_length.tsv` exists with all chromosome information
- [ ] `CQ_distribution.png` and `CQ_distribution.html` both generated
- [ ] HTML report opens in a browser and is interactive (zoom, hover details)
- [ ] CQ value distribution is reasonable: autosomes near 1.0, sex-specific regions strongly deviating
- [ ] Log file `CQ.log` has no errors

## Advanced Usage

### Custom window parameters

For specific research needs, adjust window size and step:

```bash
# 高分辨率分析（小窗口）
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq_hires \
  --windows-size 500 \
  --step-size 100

# 快速概览（大窗口）
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq_lowres \
  --windows-size 5000 \
  --step-size 2500
```

### Batch analysis of multiple species

```bash
for species in species1 species2 species3; do
  cq-tools cq \
    --fasta /data/genome/${species}.fa \
    --f-bam /data/align/${species}_female_sorted.bam \
    --m-bam /data/align/${species}_male_sorted.bam \
    --output-dir ./results/${species}/cq \
    --parallel 2
done
```

### Extract CQ results for a specific chromosome

```python
import pandas as pd

# 读取 CQ 结果
cq_df = pd.read_csv('F_M_CQ.filter.tsv', sep='\t')

# 提取 Y 染色体特异区域（CQ < 0.1）
y_specific = cq_df[(cq_df['chrom'] == 'chrY') & (cq_df['CQ'] < 0.1)]

# 保存结果
y_specific.to_csv('Y_chromosome_specific_regions.tsv', sep='\t', index=False)
print(f"Found {len(y_specific)} Y-specific windows")
```

### GFF3 gene annotation interpretation script

The following Python script extracts genes located within CQ-specific regions
from a GFF3 file:

```python
#!/usr/bin/env python3
"""
从 GFF3 文件中提取位于 CQ 特异区域内的基因
用法: python extract_cq_genes.py --cq-result <cq_tsv> --gff3 <gff3_file> --output <output_tsv>
"""

import argparse
import pandas as pd
import sys
from pathlib import Path


def parse_gff3(gff3_path):
    """解析 GFF3 文件，提取 gene 特征"""
    genes = []
    with open(gff3_path, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            
            chrom, source, feature_type, start, end, score, strand, phase, attributes = fields
            
            # 只提取 gene 类型的特征
            if feature_type.lower() != 'gene':
                continue
            
            # 解析属性字段，提取 Gene ID 和 Name
            attr_dict = {}
            for attr in attributes.split(';'):
                if '=' in attr:
                    key, value = attr.split('=', 1)
                    attr_dict[key] = value
            
            gene_id = attr_dict.get('ID', attr_dict.get('gene_id', 'unknown'))
            gene_name = attr_dict.get('Name', attr_dict.get('gene_name', gene_id))
            
            genes.append({
                'chrom': chrom,
                'start': int(start),
                'end': int(end),
                'strand': strand,
                'gene_id': gene_id,
                'gene_name': gene_name,
                'source': source
            })
    
    return pd.DataFrame(genes)


def find_overlaps(cq_df, genes_df):
    """查找 CQ 区域与基因的交集"""
    overlaps = []
    
    for _, cq_row in cq_df.iterrows():
        cq_chrom = cq_row['chrom']
        cq_start = cq_row['start']
        cq_end = cq_row['end']
        cq_value = cq_row['CQ']
        f_cpm = cq_row['F_CPM']
        m_cpm = cq_row['M_CPM']
        
        # 查找与该 CQ 窗口重叠的基因
        gene_matches = genes_df[
            (genes_df['chrom'] == cq_chrom) &
            (genes_df['start'] <= cq_end) &
            (genes_df['end'] >= cq_start)
        ]
        
        for _, gene_row in gene_matches.iterrows():
            # 计算重叠区域
            overlap_start = max(cq_start, gene_row['start'])
            overlap_end = min(cq_end, gene_row['end'])
            overlap_length = overlap_end - overlap_start + 1
            gene_length = gene_row['end'] - gene_row['start'] + 1
            overlap_ratio = overlap_length / gene_length if gene_length > 0 else 0
            
            overlaps.append({
                'cq_chrom': cq_chrom,
                'cq_start': cq_start,
                'cq_end': cq_end,
                'cq_value': cq_value,
                'f_cpm': f_cpm,
                'm_cpm': m_cpm,
                'gene_chrom': gene_row['chrom'],
                'gene_start': gene_row['start'],
                'gene_end': gene_row['end'],
                'gene_strand': gene_row['strand'],
                'gene_id': gene_row['gene_id'],
                'gene_name': gene_row['gene_name'],
                'overlap_start': overlap_start,
                'overlap_end': overlap_end,
                'overlap_length': overlap_length,
                'gene_length': gene_length,
                'overlap_ratio': round(overlap_ratio, 4),
                'source': gene_row['source']
            })
    
    return pd.DataFrame(overlaps)


def main():
    parser = argparse.ArgumentParser(description='Extract genes within CQ-specific regions from GFF3')
    parser.add_argument('--cq-result', required=True, help='Path to F_M_CQ.filter.tsv')
    parser.add_argument('--gff3', required=True, help='Path to GFF3 annotation file')
    parser.add_argument('--output', required=True, help='Output TSV file path')
    parser.add_argument('--min-overlap-ratio', type=float, default=0.0, 
                        help='Minimum overlap ratio to keep a gene (0-1, default: 0.0)')
    
    args = parser.parse_args()
    
    # 检查输入文件
    cq_path = Path(args.cq_result)
    gff3_path = Path(args.gff3)
    
    if not cq_path.exists():
        print(f"Error: CQ result file not found: {cq_path}", file=sys.stderr)
        sys.exit(1)
    
    if not gff3_path.exists():
        print(f"Error: GFF3 file not found: {gff3_path}", file=sys.stderr)
        sys.exit(1)
    
    # 读取 CQ 结果
    print(f"Loading CQ results from {cq_path}...")
    cq_df = pd.read_csv(cq_path, sep='\t')
    print(f"Loaded {len(cq_df)} CQ windows")
    
    # 解析 GFF3
    print(f"Parsing GFF3 file from {gff3_path}...")
    genes_df = parse_gff3(gff3_path)
    print(f"Found {len(genes_df)} genes in GFF3")
    
    # 查找交集
    print("Finding overlaps between CQ regions and genes...")
    overlaps_df = find_overlaps(cq_df, genes_df)
    print(f"Found {len(overlaps_df)} gene-CQ overlaps")
    
    # 过滤最小重叠比例
    if args.min_overlap_ratio > 0:
        overlaps_df = overlaps_df[overlaps_df['overlap_ratio'] >= args.min_overlap_ratio]
        print(f"After filtering (min overlap ratio={args.min_overlap_ratio}): {len(overlaps_df)} genes")
    
    # 去重（同一基因可能与多个 CQ 窗口重叠）
    unique_genes = overlaps_df.drop_duplicates(subset=['gene_id'])
    print(f"Unique genes in CQ-specific regions: {len(unique_genes)}")
    
    # 保存结果
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    overlaps_df.to_csv(output_path, sep='\t', index=False)
    print(f"Results saved to {output_path}")
    
    # 统计摘要
    if len(overlaps_df) > 0:
        print("\n=== Summary ===")
        print(f"Total overlaps: {len(overlaps_df)}")
        print(f"Unique genes: {len(unique_genes)}")
        print(f"Chromosomes involved: {overlaps_df['cq_chrom'].nunique()}")
        print(f"Average overlap ratio: {overlaps_df['overlap_ratio'].mean():.4f}")
        
        # 按 CQ 值分组统计
        low_cq = overlaps_df[overlaps_df['cq_value'] < 0.1]
        mid_cq = overlaps_df[(overlaps_df['cq_value'] >= 0.1) & (overlaps_df['cq_value'] < 0.5)]
        high_cq = overlaps_df[overlaps_df['cq_value'] >= 0.5]
        
        print(f"\nGenes by CQ range:")
        print(f"  CQ < 0.1 (male-specific): {len(low_cq)} overlaps, {low_cq['gene_id'].nunique()} unique genes")
        print(f"  0.1 ≤ CQ < 0.5: {len(mid_cq)} overlaps, {mid_cq['gene_id'].nunique()} unique genes")
        print(f"  CQ ≥ 0.5: {len(high_cq)} overlaps, {high_cq['gene_id'].nunique()} unique genes")


if __name__ == '__main__':
    main()
```

**Output file format (CQ_specific_genes.tsv):**

```tsv
cq_chrom	cq_start	cq_end	cq_value	f_cpm	m_cpm	gene_chrom	gene_start	gene_end	gene_strand	gene_id	gene_name	overlap_start	overlap_end	overlap_length	gene_length	overlap_ratio	source
chrY	0	1000	0.006	0.5	85.3	chrY	100	900	+	gene_001	Y_gene_1	100	900	801	801	1.0	ensembl
chrY	500	1500	0.008	0.6	75.2	chrY	1200	2000	-	gene_002	Y_gene_2	1200	1500	301	801	0.376	ensembl
...
```

**Field descriptions:**
- `cq_*`: coordinates and values of the CQ window
- `gene_*`: gene coordinates, ID, name, and strand
- `overlap_*`: overlap region details
- `overlap_ratio`: fraction of the gene length covered by the overlap (0-1)

**Advanced usage:**

```bash
# keep only genes fully contained in CQ regions (overlap ratio ≥ 0.9)
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/CQ_specific_genes_high_confidence.tsv \
    --min-overlap-ratio 0.9

# extract genes in male-specific regions (CQ < 0.1)
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/Male_specific_genes.tsv

# subsequent filtering of male-specific genes
awk '$4 < 0.1' ./results/cq/Male_specific_genes.tsv > ./results/cq/Male_specific_only.tsv
```
