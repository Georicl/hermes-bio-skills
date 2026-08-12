---
name: variant-calling
description: >
  Use when performing SNP/INDEL variant calling from aligned sequencing data (BAM/CRAM).
  Covers GATK4 HaplotypeCaller, bcftools mpileup, FreeBayes, and DeepVariant workflows,
  VCF hard filtering, multi-sample merging, and non-model organism considerations for
  high-heterozygosity aquatic species with de novo assembled references.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [variant-calling, gatk, bcftools, freebayes, deepvariant, snp, indel, vcf]
    related_skills: [pysam, population-genetics, polars, population-genomics-pipeline, reads-alignment, variant-annotation]
---

# Variant Calling: SNP/INDEL Detection

## Overview

Variant calling is the core workflow for identifying SNPs and INDELs from aligned
BAM/CRAM files. This skill covers four mainstream variant calling tools and their
use cases, plus adaptation strategies for the special needs of non-model aquatic
species (high heterozygosity, de novo assembled reference genomes, no known
variant databases).

**Core tool comparison:**

| Tool | Principle | Advantage | Typical scenario |
|------|-----------|-----------|------------------|
| GATK4 HaplotypeCaller | Local assembly + PairHMM | Best for diploids | Standard diploids, high-quality reference |
| bcftools mpileup + call | Bayesian genotype likelihoods | Lightweight, fast, few dependencies | Quick exploration, large sample batches |
| FreeBayes | Haplotype-based Bayesian inference | Supports arbitrary ploidy | Pooled sequencing, polyploids |
| DeepVariant | Deep learning (CNN) | Highest accuracy | Accuracy-critical, smaller sample counts |

**Challenges of non-model aquatic species:**
- High heterozygosity producing many heterozygous sites
- de novo assembled references with non-standard contig names (e.g. `NODE_1_length_54321`)
- No known variant database (dbSNP) — VQSR unavailable, hard filtering only
- Variable reference quality, many contigs, fragmented scaffolds

## When to Use

- Detecting SNPs and INDELs from BAM/CRAM files
- Quality filtering of VCF files (hard filtering)
- Merging variant results across samples (joint calling / merge)
- Preparing high-quality variant datasets for population genetics analysis
- Selecting an appropriate variant caller (by ploidy, sample size, accuracy needs)

**Not suitable for:**
- Read alignment (use BWA-MEM2 / HISAT2 / STAR)
- Raw FastQ QC (use fastp / FastQC)
- Variant annotation and functional prediction (use SnpEff / VEP / ANNOVAR)
- Population genetics downstream analysis (use the population-genetics skill)
- Python reading and statistics of VCF files (use the pysam skill)

## Installation

```bash
# unified environment
mamba create -n variant-calling \
  -c bioconda -c conda-forge \
  gatk4 bcftools freebayes samtools \
  deepvariant picard python=3.10

# activate
mamba activate variant-calling

# verify each tool
gatk --version
bcftools --version
freebayes --version
samtools --version

```

## Workflow

### Step 1. Input validation (BAM + reference genome)

```bash
# index the reference genome
samtools faidx reference.fasta

# if the reference contains non-standard contig names,
# clean special characters with seqkit replace
seqkit replace -p "[^A-Za-z0-9_.-]" -r "_" reference.fasta > reference_clean.fasta
samtools faidx reference_clean.fasta

# validate BAM integrity
samtools quickcheck sample.bam

# ensure the BAM is sorted and indexed
samtools sort -o sample.sorted.bam sample.bam
samtools index sample.sorted.bam

# check that BAM header reference sequences match the FASTA
samtools view -H sample.sorted.bam | grep "@SQ"
```

```python
import pysam

# Python validation: BAM vs reference genome consistency
bam = pysam.AlignmentFile("sample.sorted.bam", "rb")
ref = pysam.FastaFile("reference.fasta")

bam_contigs = set(bam.references)
ref_contigs = set(ref.references)

# check contig name matches
mismatch = bam_contigs - ref_contigs
if mismatch:
    print(f"WARNING: {len(mismatch)} contigs in BAM are absent from the reference")
    for c in list(mismatch)[:5]:
        print(f"  {c}")
else:
    print("BAM and reference contigs consistent")

print(f"Alignment rate: {bam.mapped / (bam.mapped + bam.unmapped):.2%}")
bam.close()
ref.close()
```

### Step 2. Preprocessing (GATK-specific workflow)

```bash
# mark PCR duplicates (required for GATK workflow)
gatk MarkDuplicates \
  -I sample.sorted.bam \
  -O sample.dedup.bam \
  -M sample.dup_metrics.txt

samtools index sample.dedup.bam

# base quality score recalibration (BQSR)
# without a known variant database, run a relaxed first-round calling to
# generate an initial SNP set, then use it as known-sites for BQSR

# first relaxed calling round (initial SNP set)
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.dedup.bam \
  -O initial_variants.vcf.gz \
  --native-pair-hmm-threads 8

# filter high-quality SNPs as known-sites
gatk SelectVariants \
  -V initial_variants.vcf.gz \
  --select-type-to-include SNP \
  -O known_sites.vcf.gz

gatk VariantFiltration \
  -V known_sites.vcf.gz \
  --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0" \
  --filter-name "BQSR_FILTER" \
  -O known_sites.filtered.vcf.gz

# build the BQSR model
gatk BaseRecalibrator \
  -R reference.fasta \
  -I sample.dedup.bam \
  --known-sites known_sites.filtered.vcf.gz \
  -O recal_data.table

# apply recalibration
gatk ApplyBQSR \
  -R reference.fasta \
  -I sample.dedup.bam \
  --bqsr-recal-file recal_data.table \
  -O sample.recal.bam

samtools index sample.recal.bam
```

### Step 3. Variant calling (choose tool by scenario)

#### 3a. GATK HaplotypeCaller (recommended for standard diploids)

```bash
# GVCF mode (recommended, enables multi-sample joint genotyping later)
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.recal.bam \
  -O sample.g.vcf.gz \
  -ERC GVCF \
  --native-pair-hmm-threads 8

# default parameters suffice for species with normal heterozygosity
# high-heterozygosity species (e.g. oysters) need adjustment:
gatk HaplotypeCaller \
  -R reference.fasta \
  -I sample.recal.bam \
  -O sample_het.g.vcf.gz \
  -ERC GVCF \
  --heterozygosity 0.04 \
  --native-pair-hmm-threads 8
```

#### 3b. bcftools mpileup + call (quick exploration)

```bash
# lightweight workflow, suitable for fast screening of large sample batches
bcftools mpileup \
  -f reference.fasta \
  -q 20 -Q 20 \
  --annotate FORMAT/AD,FORMAT/ADF,FORMAT/ADR,INFO/AD \
  sample.sorted.bam \
  | bcftools call \
    -mv \
    --ploidy 2 \
    -Oz -o sample.bcftools.vcf.gz

# index
bcftools index sample.bcftools.vcf.gz

# multi-sample parallel (GNU parallel)
# parallel -j 8 'bcftools mpileup -f ref.fasta -q 20 -Q 20 {} | bcftools call -mv -Oz -o {.}.vcf.gz' ::: *.bam
```

#### 3c. FreeBayes (pooled / polyploid)

```bash
# pooled sequencing (pool-seq), e.g. 30 individuals pooled
freebayes \
  -f reference.fasta \
  --pooled-discrete \
  --ploidy 60 \
  sample_pool.bam \
  > sample_pool.freebayes.vcf

# polyploid species (e.g. tetraploid)
freebayes \
  -f reference.fasta \
  --ploidy 4 \
  sample.bam \
  > sample.freebayes.vcf

# ordinary diploids
freebayes \
  -f reference.fasta \
  --min-alternate-count 3 \
  --min-mapping-quality 20 \
  --min-base-quality 20 \
  sample.bam \
  > sample.freebayes.vcf

# compress and index
bgzip sample.freebayes.vcf
bcftools index sample.freebayes.vcf.gz
```

#### 3d. DeepVariant (deep learning, highest accuracy)

```bash
# Docker is the recommended way to run
# choose the model matching the species (WGS / WES / PacBio)
docker run \
  -v "${PWD}":"/data" \
  gcr.io/deepvariant-docker/deepvariant \
  /opt/deepvariant/bin/run_deepvariant.wgs \
  --model_type=WGS \
  --ref="/data/reference.fasta" \
  --reads="/data/sample.sorted.bam" \
  --output_vcf="/data/sample.deepvariant.vcf.gz" \
  --num_shards=8

# Singularity (common on HPC clusters)
singularity exec deepvariant.sif \
  /opt/deepvariant/bin/run_deepvariant.wgs \
  --model_type=WGS \
  --ref=reference.fasta \
  --reads=sample.sorted.bam \
  --output_vcf=sample.deepvariant.vcf.gz \
  --num_shards=8
```

### Step 4. VCF Hard Filtering

```bash
# GATK SNP hard filtering
gatk VariantFiltration \
  -V sample.g.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 60.0" --filter-name "FS60" \
  --filter-expression "MQ < 40.0" --filter-name "MQ40" \
  --filter-expression "MQRankSum < -12.5" --filter-name "MQRS" \
  --filter-expression "ReadPosRankSum < -8.0" --filter-name "RPRS" \
  -O sample.filtered.vcf.gz

# GATK INDEL hard filtering
gatk VariantFiltration \
  -V sample.g.vcf.gz \
  --filter-expression "QD < 2.0" --filter-name "QD2" \
  --filter-expression "FS > 200.0" --filter-name "FS200" \
  --filter-expression "ReadPosRankSum < -20.0" --filter-name "RPRS" \
  -O sample.indel.filtered.vcf.gz
```

```python
import pysam

# Python fine filtering (custom strategy for high-heterozygosity species)
vcf_in = pysam.VariantFile("sample.filtered.vcf.gz", "r")
vcf_out = pysam.VariantFile("sample.final.vcf.gz", "w", header=vcf_in.header)

passed, filtered_out = 0, 0
for record in vcf_in:
    # skip sites flagged as low quality by GATK
    filt = record.filter
    if filt and "PASS" not in filt:
        filtered_out += 1
        continue

    # depth filtering (per sample)
    sample = list(vcf_in.samples)[0]
    dp = record.samples[sample].get("DP", 0)
    if dp < 8 or dp > 200:
        filtered_out += 1
        continue

    # genotype quality filtering
    gq = record.samples[sample].get("GQ", 0)
    if gq < 20:
        filtered_out += 1
        continue

    vcf_out.write(record)
    passed += 1

print(f"Passed: {passed:,}")
print(f"Filtered out: {filtered_out:,}")
print(f"Pass rate: {passed / (passed + filtered_out):.2%}")

vcf_in.close()
vcf_out.close()
```

**Relaxed thresholds for high-heterozygosity species:**

| Filter metric | Standard threshold | Relaxed (high heterozygosity) | Rationale |
|---------------|--------------------|-------------------------------|-----------|
| QD | >= 2.0 | >= 1.0 | Heterozygous sites naturally have lower QD |
| FS | <= 60.0 | <= 80.0 | High heterozygosity increases strand-bias noise |
| MQ | >= 40.0 | >= 30.0 | Reads in highly similar regions have lower MQ |
| MQRankSum | >= -12.5 | >= -15.0 | Allow larger rank-sum deviation |
| ReadPosRankSum | >= -8.0 | >= -10.0 | Read position offset near INDELs |

### Step 5. Multi-sample merging

```bash
# Method 1: bcftools merge (for bcftools / FreeBayes outputs)
bcftools merge \
  sample1.vcf.gz sample2.vcf.gz sample3.vcf.gz \
  -Oz -o merged.vcf.gz

bcftools index merged.vcf.gz

# Method 2: GATK CombineGVCFs + GenotypeGVCFs (recommended for GATK GVCF)
gatk CombineGVCFs \
  -R reference.fasta \
  -V sample1.g.vcf.gz \
  -V sample2.g.vcf.gz \
  -V sample3.g.vcf.gz \
  -O cohort.combined.g.vcf.gz

gatk GenotypeGVCFs \
  -R reference.fasta \
  -V cohort.combined.g.vcf.gz \
  -O cohort.raw.vcf.gz

# Method 3: multi-sample joint calling (FreeBayes, BAM list as input)
# create the BAM list file
# echo -e "sample1.bam\nsample2.bam\nsample3.bam" > bam_list.txt
freebayes \
  -f reference.fasta \
  --bam-list bam_list.txt \
  > cohort.freebayes.vcf
```

```python
import pysam

# post-merge statistics: per-sample missingness
vcf = pysam.VariantFile("merged.vcf.gz", "r")
samples = list(vcf.samples)
missing_counts = {s: 0 for s in samples}
total_sites = 0

for record in vcf:
    total_sites += 1
    for s in samples:
        gt = record.samples[s]["GT"]
        if gt == (None,) or gt == (None, None):
            missing_counts[s] += 1

print(f"Total sites: {total_sites:,}")
for s in samples:
    miss_rate = missing_counts[s] / total_sites
    print(f"  {s}: missing rate {miss_rate:.2%} ({missing_counts[s]:,})")

vcf.close()
```

### Decision routing table

| Scenario | Recommended tool | Key parameter |
|----------|------------------|---------------|
| Standard diploid, high-quality reference | GATK HaplotypeCaller | GVCF mode + BQSR |
| Quick exploration, large batches | bcftools mpileup + call | `-q 20 -Q 20` |
| Pooled sequencing / polyploid | FreeBayes | `--pooled-discrete --ploidy N` |
| Maximum accuracy | DeepVariant | WGS model + GPU |
| High-heterozygosity species (oyster, shrimp) | GATK + relaxed filtering | `--heterozygosity 0.04` |
| HPC cluster, no Docker | GATK or bcftools | Singularity containers |
| de novo reference genome | bcftools (no BQSR needed) | skip BQSR, call directly |

## Common Pitfalls

1. **BQSR needs a known variant database** → without dbSNP for non-model
   species, run a relaxed first-round calling to generate an initial SNP set and
   use it for BQSR. If the reference genome quality is poor, skipping BQSR and
   calling directly with bcftools may be more reliable.

2. **GATK requires standard chromosome naming** → de novo contig names (e.g.
   `NODE_1_length_54321`) are usable, but some GATK versions have bugs with
   contigs containing `_` or special characters. Switch to bcftools if problems
   arise.

3. **High heterozygosity causes HaplotypeCaller misses** → the default
   `--heterozygosity 1e-3` is far below the actual heterozygosity of oysters
   (4-5%) and shrimp (~2%). Always adjust `--heterozygosity`, otherwise many
   heterozygous sites are wrongly filtered as homozygous reference.

4. **FreeBayes is extremely slow on large datasets** → FreeBayes time complexity
   grows quickly with sample count. Beyond 20 samples, consider
   `--use-best-n-alleles` to limit allele count, or switch to GATK / bcftools.

5. **DeepVariant model mismatch with sequencing platform** → the WGS model
   cannot be used for PacBio data and vice versa. Confirm `--model_type` matches
   the data type (WGS / WES / PacBio) before running.

6. **bcftools merge requires indexed inputs** → index every VCF with
   `bcftools index` before merging, otherwise it fails with a "no index" error.

7. **High missingness after multi-sample merging** → different callers have
   different sensitivity for the same site; un-called samples are marked missing
   (`.`). Set a reasonable maximum missingness threshold for downstream analysis
   (typically 10-30%).

8. **INDEL false-positive rate far higher than SNP** → INDEL detection is
   inherently noisy; relax the FS threshold appropriately (<=200) and require
   higher depth support (DP >= 10).

9. **PCR duplicates not marked** → skipping MarkDuplicates lets PCR amplification
   bias be treated as true variants. All GATK / DeepVariant workflows must mark
   duplicates first. bcftools can adjust via the `-d` parameter.

## Verification Checklist

- [ ] Reference genome indexed with samtools faidx
- [ ] BAM coordinate-sorted with a .bai index
- [ ] BAM header contigs consistent with the reference FASTA
- [ ] PCR duplicates marked (MarkDuplicates), duplication rate reasonable (<20%)
- [ ] Variant count within expectation (SNP count / genome size ≈ expected heterozygosity)
- [ ] VCF hard-filtering pass rate reasonable (typically 60-90%)
- [ ] `--heterozygosity` and filter thresholds adjusted for high-heterozygosity species
- [ ] Per-sample missingness after merging computed and below the threshold
- [ ] Final VCF indexed (bcftools index or tabix)
- [ ] Filtered VCF cross-validated with pysam or bcftools stats
