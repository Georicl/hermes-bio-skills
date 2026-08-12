---
name: variant-annotation
description: >
  Use when annotating VCF variants with functional effects using SnpEff (primary)
  or VEP (optional). Covers database download for model organisms and custom
  database build from GFF/GTF for non-model organisms, effect annotation,
  and affected-gene extraction for downstream enrichment analysis.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [variant-annotation, snpeff, vep, vcf, functional-effect, non-model-organism]
    related_skills: [variant-calling, reads-alignment, pathway-enrichment, pysam, functional-annotation]
---

# Variant Annotation: VCF Functional Effect (SnpEff)

## Overview

Annotate the VCF produced by variant calling with functional effects, classifying
each variant's effect (synonymous/missense/frameshift/splice site/upstream/
downstream/intergenic, etc.). Core tool: **SnpEff** (lightweight, supports custom
database construction for non-model species); **VEP** is the optional alternative
(for model species needing the Ensembl ecosystem).

- Input: VCF (filtered output from `variant-calling`)
- Output: annotated VCF with the ANN field + effect-class statistics + affected
  gene list

The affected gene list feeds directly into `pathway-enrichment` /
`functional-annotation`, completing the "variant → gene → function" chain.

## When to Use

- Functional effect annotation is needed after variant calling
- Extracting affected gene lists for downstream enrichment analysis
- A GFF/GTF annotation file exists for a non-model species (custom SnpEff
  database build)

**Not suitable for:**
- Variant calling itself (use `variant-calling`)
- Population genetics analysis (use `population-genetics`)
- Functional annotation at the gene/transcript level (use `functional-annotation`)

## Installation

```bash
mamba create -n variant-annotation -y \
  -c bioconda -c conda-forge \
  snpeff snpsift bcftools tabix
mamba activate variant-annotation

# verify
snpEff -version

# VEP (optional, only when model-species support is needed)
# mamba install -c bioconda ensembl-vep
```

## Database Preparation

### Mode A — model species (download a ready-made database)

```bash
# list available databases (with genome versions)
snpEff databases | grep -iE "GRCh38|GRCm39" | head -5

# download and install (e.g. human GRCh38.105)
snpEff download GRCh38.105 -v
```

### Mode B — non-model species (build from GFF/GTF, recommended)

```bash
# 1. Add the species definition to snpEff.config (append to the end of the file):
#    # use a lowercase species name to avoid conflicts with ready-made databases
#    sp.{species_name}.genome : {species_name}

# 2. Build the database (GFF3 with -gff3; GTF with -gtf22)
snpEff build -gff3 -v {species_name}
```

> **Build requirements**: FASTA and GFF/GTF sequence IDs must match **exactly**.
> Before building, cross-check `grep "^>" {genome}.fa` against the first column
> of the GFF; if inconsistent, unify naming with `seqkit replace`.

## Input

| Parameter | Description |
|-----------|-------------|
| `input_vcf` | VCF to annotate (preferably the filtered output of variant-calling) |
| `database` | SnpEff database name (Mode A: e.g. `GRCh38.105`; Mode B: custom `{species_name}`) |
| `genome` | Reference genome FASTA (needed for Mode B database build) |
| `annotation_gff` | GFF/GTF annotation file (needed for Mode B database build) |
| `output_dir` | Output directory |
| `threads` | Thread count (SnpEff uses `-t`) |

## Output

```
output_dir/
├── {sample}.ann.vcf.gz          ← annotated VCF (INFO/ANN field)
├── {sample}.ann.vcf.gz.tbi      ← index
├── snpEff_summary.html          ← effect-class statistics (variant type/impact/functional class)
├── snpEff_genes.txt             ← per-gene impact statistics
└── affected_genes.tsv           ← affected gene list (for downstream enrichment)
```

### ANN field format (`|`-separated, 16 sub-fields)

```
Allele | Annotation | Annotation_Impact | Gene_Name | Gene_ID | Feature_Type |
Feature_ID | Transcript_BioType | Rank | HGVS.c | HGVS.p | cDNA_pos |
cds_pos | aa_pos | Distance | ERRORS
```

> Commonly used sub-fields: **Gene_Name (4th)**, **Gene_ID (5th)**, Annotation (2nd).

## One-Shot Recipe

### 1. Run annotation

```bash
snpEff ann -v -t {threads} {database} {input_vcf} \
  > {output_dir}/{sample}.ann.vcf

# compress + index
bgzip {output_dir}/{sample}.ann.vcf
tabix -p vcf {output_dir}/{sample}.ann.vcf.gz
```

### 2. Extract the affected gene list (for pathway-enrichment)

```bash
# ANN 4th field = Gene_Name; filter out neutral variants (intergenic/intron/
# upstream/downstream), keeping genes with functional impact
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%ANN\n' {output_dir}/{sample}.ann.vcf.gz \
  | awk -F'\t' '{split($5,a,"|");
                 if (a[2] != "intergenic_region" && a[2] != "intron_variant" \
                     && a[2] != "upstream_gene_variant" && a[2] != "downstream_gene_variant")
                   print a[4]}' \
  | sort -u > {output_dir}/affected_genes.tsv

wc -l {output_dir}/affected_genes.tsv
```

> The extracted gene list needs ID mapping before entering `pathway-enrichment`
> (standard IDs for model species; see the gene ID mapping section of
> pathway-enrichment for non-model species).

### 3. Effect statistics summary (optional)

```bash
# SnpEff already generates snpEff_summary.html; for a text summary:
bcftools query -f '%ANN\n' {output_dir}/{sample}.ann.vcf.gz \
  | awk -F'|' '{print $2}' | sort | uniq -c | sort -rn | head -20
```

## Common Pitfalls

1. **Database version mismatch with the reference genome** → variant coordinates
   shift and all annotations become invalid. Confirm that the SnpEff database
   version matches the FASTA used for alignment/variant calling (e.g.
   GRCh38.105 ↔ hg38)
2. **Mode B build failure (sequence name mismatch)** → FASTA headers and GFF
   sequence names must match exactly; cross-check each entry before building and
   unify with `seqkit replace` when inconsistent
3. **ANN field parsing errors** → ANN is a `|`-separated 16-field string;
   Gene_Name is the 4th and Gene_ID the 5th field; mind awk escaping when using
   `split($5,a,"|")`
4. **Annotating unfiltered VCF** → use the hard-filtered output of variant-calling
   first, otherwise noisy sites drown out functional variants
5. **Insufficient memory** → SnpEff is a Java application; for large genomes add
   JVM heap: `java -Xmx8g -jar snpEff.jar` or set `SNPEFF_JAVA_OPTS`
6. **Large annotation volume in high-heterozygosity species** → annotating
   millions of sites is slow; use `-t {threads}` for parallelism. For non-model
   species, annotate only the filtered variant set

## Verification Checklist

- [ ] Annotated VCF has a parseable INFO/ANN field (`bcftools query -f '%ANN'` non-empty)
- [ ] `snpEff_summary.html` generated, variant-type distribution reasonable (missense/synonymous ratio as expected)
- [ ] Spot-check known sites (e.g. known pathogenic/key-gene variants) annotated correctly
- [ ] `affected_genes.tsv` extracted and non-empty
- [ ] Database name and version recorded (for reproducibility)
- [ ] Annotated VCF bgzip-compressed and tabix-indexed
