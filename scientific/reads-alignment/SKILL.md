---
name: reads-alignment
description: >
  Use when aligning DNA-seq FASTQ reads to a reference genome using BWA-MEM2.
  Outputs coordinate-sorted BAM with index and alignment-rate QC. Covers index
  building, single-sample and batch modes, and long-running execution protocol.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, alignment, bwa-mem2, fastq, bam, reads-alignment]
    related_skills: [variant-calling, population-genomics-pipeline, pysam, variant-annotation]
---

# Reads Alignment: DNA-seq FASTQ → sorted BAM (BWA-MEM2)

## Overview

Align DNA sequencing FASTQ data to a reference genome. Core tool: **BWA-MEM2**
(the SIMD-accelerated implementation of BWA-MEM, faster and more memory-efficient
than the original).

- Input: FASTQ (R1/R2 or SE)
- Output: coordinate-sorted BAM + `.bai` index + alignment-rate statistics (flagstat)
- Genome index built on demand and cached under `output_dir/index/`

The BAM produced by this skill feeds directly into `variant-calling` (variant
detection) and `population-genomics-pipeline` (Path A of the population genomics
workflow).

## When to Use

- DNA sequencing (WGS / WES / targeted) FASTQ needs alignment to a reference genome
- Preparing coordinate-sorted BAM for downstream variant calling / population
  genetics analysis

**Not suitable for:**
- RNA-seq alignment (use the STAR/Salmon path of `bulk-rnaseq`)
- Multiple sequence alignment (MSA) (use `sequence-alignment`)
- Already having sorted BAM — skip alignment and go directly to `variant-calling`

## Installation

```bash
mamba create -n reads-alignment -y \
  -c bioconda -c conda-forge \
  bwa-mem2 samtools
mamba activate reads-alignment

# 验证
bwa-mem2 version
samtools --version | head -1
```

## Input

### Mode 1: single sample

| Parameter | Description |
|-----------|-------------|
| `input_r1` | R1 FASTQ.gz path |
| `input_r2` | R2 FASTQ.gz path (PE only; omit for SE) |
| `sample_name` | Sample name (letters/digits/underscore only) |
| `genome` | Reference genome FASTA path |
| `output_dir` | Output root directory |
| `threads` | Maximum thread count |

### Mode 2: batch

| Parameter | Description |
|-----------|-------------|
| `input_dir` | Root directory containing per-sample subdirectories |
| `output_dir` | Output root directory |
| `genome` | Reference genome FASTA path |
| `threads` | Maximum thread count |

File pairing rules: `_R1/_R2`, `_1/_2`, `.1/.2` suffixes are paired automatically.

## Output

```
output_dir/
├── index/{genome_name}/           ← BWA-MEM2 index (built on demand)
└── align/
    ├── {sample}_sorted.bam
    ├── {sample}_sorted.bam.bai    ← index
    ├── {sample}_align.log         ← BWA-MEM2 output log
    └── {sample}_flagstat.tsv      ← samtools flagstat alignment rate
```

## One-Shot Recipe

### Index building (once per genome, cached)

```bash
bwa-mem2 index {genome} -p {output_dir}/index/{genome_name}/genome
```

### Single-sample PE alignment

```bash
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} {input_r2} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam

samtools index {output_dir}/align/{sample_name}_sorted.bam
samtools flagstat {output_dir}/align/{sample_name}_sorted.bam \
  > {output_dir}/align/{sample_name}_flagstat.tsv
```

### Single-sample SE alignment

```bash
bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam

samtools index {output_dir}/align/{sample_name}_sorted.bam
samtools flagstat {output_dir}/align/{sample_name}_sorted.bam \
  > {output_dir}/align/{sample_name}_flagstat.tsv
```

### Alignment rate extraction (flagstat: mapped / total)

```bash
grep "mapped" {output_dir}/align/{sample_name}_flagstat.tsv
# e.g. 99000 + 1000 mapped (99.0% : N/A) → alignment rate 99.0%
```

## Alignment Rate Rules

| Condition | Status |
|-----------|--------|
| alignment rate ≥ 90% | `PASS` |
| 70% ≤ alignment rate < 90% | `WARN` |
| alignment rate < 70% | `FAIL` |

## Execution Protocol

Use the four-phase workflow when the expected runtime exceeds 5 minutes
(WGS typically > 30 minutes).

### Phase 1: Background launch

```bash
nohup bwa-mem2 mem -t {threads} \
  -R "@RG\tID:{sample_name}\tSM:{sample_name}" \
  {output_dir}/index/{genome_name}/genome \
  {input_r1} {input_r2} | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam \
  2> {output_dir}/align/{sample_name}_align.log &

echo $! > {output_dir}/align/{sample_name}.pid
```

In batch mode, launch background processes one sample at a time (WGS is
memory-hungry; parallel multi-sample runs are not recommended).

### Phase 2: Polling

Check process status every 5 minutes:

```bash
PID=$(cat {output_dir}/align/{sample_name}.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/align/{sample_name}_align.log
else
  echo "Process completed"
fi
```

### Phase 3: Artifact verification

Run **immediately** after the process finishes (cannot be skipped):

```bash
# 1. BAM exists and is non-empty
ls -lh {output_dir}/align/{sample_name}_sorted.bam

# 2. BAM integrity
samtools quickcheck {output_dir}/align/{sample_name}_sorted.bam

# 3. Coordinate-sorted + RG tag confirmation
samtools view -H {output_dir}/align/{sample_name}_sorted.bam | grep -E "SO:coordinate|SM:{sample_name}"

# 4. Alignment rate (flagstat)
grep "mapped" {output_dir}/align/{sample_name}_flagstat.tsv
```

### Phase 4: Report to the user

On success:

```
✅ {sample_name} alignment complete
- Tool: BWA-MEM2
- Alignment rate: {rate}%
- Status: PASS / WARN / FAIL
- BAM file: {path} ({size})
Next: run variant-calling to detect variants.
```

On failure:

```
❌ {sample_name} alignment failed
- Error: [last 5 lines from align.log]
- Suggestion: [fix based on Common Pitfalls]
```

---

## Common Pitfalls

1. **Input paths with spaces or non-ASCII characters** → convert to absolute paths
   with `realpath`
2. **Index path error** → `bwa-mem2 index` uses `-p` to set the index prefix; use
   the same prefix for alignment
3. **Sample name with special characters** → use letters, digits, and underscore
   only (affects RG tags and downstream consistency)
4. **PE data but only one file provided** → check whether R1/R2 names match the
   pairing rules
5. **Reference genome version mismatch** → BAM and downstream VCF/annotation must
   use the same reference genome version
6. **Insufficient memory** → bwa-mem2 peak memory varies with read complexity
   (WGS roughly 8-10 GB per thread group); lower `-t` or build per-chromosome
   indexes

## Verification Checklist

- [ ] `{sample}_sorted.bam` exists and is non-empty; `samtools quickcheck` passes
- [ ] BAM header contains `SO:coordinate` and the correct RG tag (`SM:{sample_name}`)
- [ ] `.bai` index file exists
- [ ] flagstat alignment rate extracted and classified as PASS / WARN / FAIL
- [ ] Output BAM can be used directly as `variant-calling` input
