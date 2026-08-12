# i18n Progress Ledger (feature/i18n-en-review)

**Branch:** feature/i18n-en-review
**Start commit:** 6c315fd
**Base branch:** Scientific (origin/Scientific = 1d03bbb, in sync at branch time)
**Scope:** 37 SKILL.md (scientific/ 34 + feishu/ 3) + README.md
**Goal:** Translate all prose to English, unify `author` to `Yang Xiang, Zhongduo Wang`, then run 3-dimension methodology review.

## Batch → Commit Mapping

| Batch | Files | Commit |
|-------|-------|--------|
| Phase 2 author/Tier 0/1 | 37 files (author) + r-ggplot2 root + heatmap | (pending) |
| Batch A visualization/enrichment | r-ggplot2 root, heatmap, r-enrich ×3, matplotlib, seaborn | (pending) |
| Batch B sequence/pipelines | sequence-alignment, reads-alignment, transcriptome-assembly, mitogenome-assembly, busco-assessment, functional-annotation, variant-annotation, variant-calling, dna-seq-cq | (pending) |
| Batch C omics statistics | bulk-rnaseq, pydeseq2, pathway-enrichment, population-genetics, population-genomics-pipeline, comparative-genomics, phylogenetics, metagenomics | (pending) |
| Batch D python libraries | biopython, pysam, polars, scikit-learn, scikit-bio, etetoolkit | (pending) |
| Batch E feishu | feishu-bitable-api, feishu-docx-api, feishu-sheets-api | (pending) |
| Phase 4 README | README.md | (pending) |
| Phase 6 review fixes | fix commits separate from i18n | (pending) |

## Fence Baselines (``` count per file, must stay even & unchanged)

Recorded at start (Phase 0.4). Regenerate if needed:

```bash
for f in $(find . -name "SKILL.md" -not -path "./.git/*" | sort); do
  echo "$f $(grep -c '^```' "$f")"
done
```

## Per-Batch Verification Gates

```bash
# 1. CJK outside fences must be zero
awk '/^```/{b=!b; next} !b && /[一-鿿]/ {print FILENAME":"NR}' <file>

# 2. Fence count matches ledger baseline and is even
grep -c '^```' <file>

# 3. No fence-line changes in diff
git diff --cached -U0 | grep -E '^[-+]\s*```'

# 4. Frontmatter diff limited to author line
git diff --cached <file> | sed -n '/^---/,/^---/p'
```

## Rollback Paths

- Single batch: `git revert <batch-commit>`
- Full reset: `git checkout Scientific && git branch -D feature/i18n-en-review`
