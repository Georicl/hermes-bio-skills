# Hermes Bio Skills

A bioinformatics skills collection for [Hermes Agent](https://github.com/). Each skill is an independent `SKILL.md` file (Markdown + YAML Frontmatter); once loaded by the Agent via `skill_view(name)`, it guides the execution of specific bioinformatics analysis tasks — the complete chain from raw FASTQ to publication-grade figures.

The skill collection is optimized for **aquatic biology and non-model organism** research scenarios (high-heterozygosity genomes, de novo assembled references, cross-species proxy annotation, etc.), while also covering general genomics, transcriptomics, and population genetics workflows.

## Features

- **Three-layer architecture**: skills are organized as Software / Orchestration / Pipeline layers — the Software layer encapsulates a single tool or library, the Orchestration layer composes Software-layer skills into analysis stages, and the Pipeline layer chains Orchestration skills into end-to-end business workflows
- **Full workflow coverage**: RNA-seq / DNA-seq / population genomics / metagenomics / comparative genomics — all covered
- **Plug-and-play pipeline orchestration**: Router-type skills (e.g. `bulk-rnaseq`, `population-genomics-pipeline`) automatically chain sub-skills with resume-from-checkpoint support
- **Long-running Execution Protocol**: long-running tools (>5 min) embed the four-phase "background launch → polling → artifact verification → structured report" workflow, avoiding silent agent waiting
- **Dual-language publication-grade plotting**: R ggplot2 (`r-ggplot2`) and Python matplotlib/seaborn are interchangeable alternatives, with pre-built sub-skills for volcano plots, heatmaps, population structure plots, etc.
- **Non-model organism friendly**: self-built OrgDb/GMT, eggNOG-mapper proxy mapping, genotype-likelihood low-coverage analysis, and other patterns are available throughout
- **Skills run independently**: no shared data bus dependency; each skill passes inputs/outputs via explicit parameters

## Skill Catalog

**37 skills** in total. `scientific/` is the sole core analysis directory (three-layer architecture); `feishu/` is an independent tool integration.

### Software Layer — encapsulates a single tool or library

| Skill | Description |
|-------|-------------|
| [`matplotlib`](scientific/matplotlib/SKILL.md) | Deep-customization plotting: Manhattan plots, genome browser tracks, GridSpec multi-panels |
| [`seaborn`](scientific/seaborn/SKILL.md) | Statistical visualization: volcano plots, clustered heatmaps, violin plots, etc. |
| [`biopython`](scientific/biopython/SKILL.md) | BioPython sequence processing, Entrez queries, BLAST homology search |
| [`pysam`](scientific/pysam/SKILL.md) | pysam operations on BAM/CRAM/VCF (coverage, pileup, region extraction) |
| [`polars`](scientific/polars/SKILL.md) | Polars large-scale omics tabular processing (pandas replacement) |
| [`scikit-learn`](scientific/scikit-learn/SKILL.md) | ML for omics: classification, clustering, dimensionality reduction, feature selection |
| [`scikit-bio`](scientific/scikit-bio/SKILL.md) | Alpha/Beta diversity, PCoA/NMDS, PERMANOVA and other ecological statistics |
| [`etetoolkit`](scientific/etetoolkit/SKILL.md) | ETE Toolkit phylogenetic tree visualization and annotation (100+ taxa publication-grade rendering) |
| [`pydeseq2`](scientific/pydeseq2/SKILL.md) | PyDESeq2 differential expression (complex designs, batch effects) |
| [`busco-assessment`](scientific/busco-assessment/SKILL.md) | BUSCO v5 genome/transcriptome/protein-set completeness assessment |
| [`sequence-alignment`](scientific/sequence-alignment/SKILL.md) | Multiple sequence alignment (MAFFT/MUSCLE/Clustal Omega) and trimming (trimAl/Gblocks) |
| [`r-ggplot2`](scientific/r-ggplot2/SKILL.md) | R visualization router, with a [ggplot2 command reference](scientific/r-ggplot2/references/ggplot2-commands.md) |
| [`r-ggplot2/heatmap`](scientific/r-ggplot2/heatmap/SKILL.md) | Gene expression heatmaps (expression level / expression pattern scenarios, ComplexHeatmap) |
| [`r-ggplot2/volcano`](scientific/r-ggplot2/volcano/SKILL.md) | Differential expression volcano plots |
| [`r-ggplot2/bar`](scientific/r-ggplot2/bar/SKILL.md) | Grouped bar charts (error bars + significance annotations) |
| [`r-ggplot2/violin`](scientific/r-ggplot2/violin/SKILL.md) | Violin plots (jitter points + significance annotations) |
| [`r-ggplot2/pop-structure`](scientific/r-ggplot2/pop-structure/SKILL.md) | ADMIXTURE population structure stacked bars (multi-population × multi-K in one pass) |
| [`r-enrich-orgdb`](scientific/r-enrich/r-enrich-orgdb/SKILL.md) | Build/load species OrgDb (Bioconductor packages or AnnotationForge custom builds) |
| [`r-enrich-go`](scientific/r-enrich/r-enrich-go/SKILL.md) | GO enrichment (BP/CC/MF), dotplot / barplot / cnetplot / emapplot |
| [`r-enrich-kegg`](scientific/r-enrich/r-enrich-kegg/SKILL.md) | KEGG enrichment: model species (enrichKEGG) and non-model species (enricher + local TERM2GENE) dual modes |
| [`reads-alignment`](scientific/reads-alignment/SKILL.md) | BWA-MEM2 alignment: DNA FASTQ → coordinate-sorted BAM (with index and alignment-rate QC) |
| [`variant-annotation`](scientific/variant-annotation/SKILL.md) | SnpEff variant functional annotation (model/non-model species databases, affected gene extraction) |

### Orchestration Layer — composes Software-layer skills into analysis stages

| Skill | Description |
|-------|-------------|
| [`variant-calling`](scientific/variant-calling/SKILL.md) | GATK4 / bcftools / FreeBayes / DeepVariant variant detection and VCF filtering |
| [`population-genetics`](scientific/population-genetics/SKILL.md) | Population structure (PCA/ADMIXTURE), diversity (π/He), Fst, selection signals (XP-CLR/iHS/PBS) |
| [`pathway-enrichment`](scientific/pathway-enrichment/SKILL.md) | ORA / GSEA / ssGSEA (gseapy, g:Profiler), local enrichment as the default path, non-model ID mapping |
| [`phylogenetics`](scientific/phylogenetics/SKILL.md) | MAFFT alignment + ModelFinder + IQ-TREE/RAxML/MrBayes tree building |
| [`functional-annotation`](scientific/functional-annotation/SKILL.md) | InterProScan / eggNOG-mapper / Trinotate functional annotation |
| [`comparative-genomics`](scientific/comparative-genomics/SKILL.md) | OrthoFinder + CAFE + MCScanX/JCVI synteny + Ks whole-genome duplication analysis |
| [`transcriptome-assembly`](scientific/transcriptome-assembly/SKILL.md) | Trinity / rnaSPAdes de novo transcriptome assembly + CD-HIT-EST + TransDecoder + BUSCO |
| [`dna-seq-cq`](scientific/dna-seq-cq/SKILL.md) | CQ (Chromosome Quotient) sex-specific region analysis, independent orchestration module |
| [`mitogenome-assembly`](scientific/mitogenome-assembly/SKILL.md) | GetOrganelle mitochondrial genome assembly (circularization validation + coverage QC + MITOS2 annotation) |

### Pipeline Layer — end-to-end business workflows

| Skill | Description |
|-------|-------------|
| [`bulk-rnaseq`](scientific/bulk-rnaseq/SKILL.md) | End-to-end: FASTQ → QC → align/quant (STAR/Salmon) → counts → FPKM + TMM → DE (pydeseq2) → enrichment → figures |
| [`population-genomics-pipeline`](scientific/population-genomics-pipeline/SKILL.md) | End-to-end: variant calling → filtering → structure → diversity → differentiation → selection signals |
| [`metagenomics`](scientific/metagenomics/SKILL.md) | DADA2 / Kraken2 / QIIME2 / HUMAnN3, amplicon & shotgun metagenomics, eDNA analysis |

### feishu — Feishu OpenAPI Integration (independent tool integration)

| Skill | Description |
|-------|-------------|
| [`feishu-bitable-api`](feishu/feishu-bitable-api/SKILL.md) | Multi-dimensional table CRUD (30+ field types, view/dashboard/form management) |
| [`feishu-docx-api`](feishu/feishu-docx-api/SKILL.md) | Cloud document creation & editing (headings/tables/images/equations/collaborator management) |
| [`feishu-sheets-api`](feishu/feishu-sheets-api/SKILL.md) | Spreadsheet CRUD, styles, filters, conditional formatting, data validation |

## Directory Structure

```
hermes-bio-skills/
├── scientific/                 # sole core analysis skill library (three-layer architecture)
│   ├── Software/               # single-tool/library encapsulation (matplotlib, seaborn, pydeseq2,
│   │                           #  r-ggplot2/, r-enrich/, biopython, pysam, etc.)
│   ├── Orchestration/          # composes software skills into stages (variant-calling,
│   │                           #  population-genetics, pathway-enrichment, dna-seq-cq, etc.)
│   └── Pipeline/               # end-to-end flows (bulk-rnaseq, population-genomics-pipeline, metagenomics)
└── feishu/                     # Feishu OpenAPI integration (independent)
```

## Core Mechanisms

### 1. Three-layer architecture and calling rules

- **Software layer**: encapsulates a single tool or library; does not orchestrate complete workflows
- **Orchestration layer**: composes multiple Software-layer skills to complete a specific analysis stage or sub-task
- **Pipeline layer**: end-to-end business workflows that call Orchestration- and Software-layer skills internally

**Calling rules**: Orchestration/Pipeline skills must implement capabilities by calling Software-layer sub-skills, never by re-implementing the same capability independently.

### 2. Execution Protocol (long-running task protocol)

Tools with expected runtime > 5 minutes (alignment, variant calling, expression quantification, etc.) embed a four-phase workflow:

1. **Background launch**: `is_background: true` or nohup + PID file
2. **Polling**: check process liveness and logs every 2-5 minutes
3. **Artifact verification**: output integrity checks (samtools/bcftools quickcheck) + key QC metric extraction
4. **Structured report**: success/failure template output (tool, metrics, status, artifact paths, next steps)

In pipeline orchestration mode, intermediate steps verify silently and continue automatically, reporting only at the final state.

### 3. Router / Orchestrator skills

`bulk-rnaseq`, `population-genomics-pipeline` (Pipeline layer), `variant-calling`, `population-genetics`, `pathway-enrichment` (Orchestration layer), and `r-ggplot2` (Software-layer router) make routing decisions and delegate execution to sub-skills.

## Skill Format Conventions

Every `SKILL.md` uses YAML Frontmatter + a standard section structure:

```yaml
---
name: skill-name                    # lowercase+hyphens, ≤64 chars
description: >
  Use when <trigger condition>. <behavior description>.   # ≤1024 chars, starts with "Use when"
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [tag1, tag2]
    related_skills: [other-skill]
---
```

Body sections: `Overview` → `When to Use` → `Input` → `Output` → `One-Shot Recipe` → `Common Pitfalls` → `Verification Checklist` → (long-running tasks append `Execution Protocol`).

This README is the sole source of format conventions for the skill library: Frontmatter fields, section sequence, Execution Protocol, and three-layer calling rules all follow this document.

## Language Conventions

- **Prose language**: English. All prose (headings, paragraphs, tables, notes, pitfalls, checklists) must be written in English.
- **description**: must start with "Use when" and be written in English.
- **author format**: `Yang Xiang, Zhongduo Wang` (unified across all skills).
- **Do NOT translate**: code blocks and commands, file paths, `{param}` placeholders, tool/package names, API endpoints and field names, data formats (CSV/TSV/VCF/BAM), and the `name`/`tags`/`related_skills` identifiers in Frontmatter.

## Installation and Usage

Clone this repository into the Hermes Agent skills directory, or reference it in-repo:

```bash
git clone https://github.com/Georicl/hermes-bio-skills.git
```

Load skills on demand in Hermes Agent sessions:

```
skill_view(name="scientific/bulk-rnaseq")
skill_view(name="scientific/r-ggplot2/volcano")
skill_view(name="scientific/r-enrich/r-enrich-go")
```

> Bioinformatics tools used by the skills (STAR, BWA-MEM2, GATK, fastp, Trinity, IQ-TREE, etc.) must be pre-installed in the runtime environment; see each SKILL.md's One-Shot Recipe for versions and installation commands.

## Contributing

1. Read this README's "Skill Format Conventions" and "Core Mechanisms" for Frontmatter, section, and Execution Protocol rules
2. Confirm the new skill's place in the Software / Orchestration / Pipeline layers; Orchestration/Pipeline skills must not re-implement Software-layer capabilities
3. Follow the style of 2-3 existing peer skills in the same layer
4. Long-running tools must include the complete four-phase Execution Protocol
5. Before submitting: Frontmatter fields complete, description starts with "Use when", file ≤ 100,000 characters

## License

Skills are released under the MIT license (per the `license` field in each skill's Frontmatter).
