# i18n Glossary & Style Guide

Style baseline: `scientific/r-ggplot2/bar/SKILL.md`, `violin/SKILL.md`, `volcano/SKILL.md` (already all-English).

## Fixed Translations (do not deviate)

| 中文 | English |
|------|---------|
| 质控 | QC |
| 比对 | alignment |
| 比对率 | alignment rate |
| 定量 | quantification |
| 差异表达 | differential expression (DE) |
| 富集 | enrichment |
| 变异检测 | variant calling |
| 变异注释 | variant annotation |
| 覆盖度 | coverage |
| 测序深度 | sequencing depth |
| 组装 | assembly |
| 功能注释 | functional annotation |
| 非模式生物 | non-model organism |
| 水生生物 | aquatic organisms |
| 高杂合 | high heterozygosity |
| 发表级 | publication-grade |
| 环化 | circularization |
| 基因型似然 | genotype likelihood |
| 软件层/编排层/流程层 | Software / Orchestration / Pipeline layer |
| 硬过滤 | hard filtering |
| 背景基因集 | background gene set |
| 断点续跑 | resume from checkpoint |
| 轮询 | polling |
| 产物 | output artifacts |
| 路由/编排器 | router/orchestrator |
| 共线性 | synteny |
| 阈值 | threshold |
| 低覆盖度 | low coverage |
| 结构注释 | structural annotation |

## Boundary Rules (Change / Keep)

**KEEP byte-for-byte (never touch):**
- Everything inside ``` code fences (including Chinese comments inside code)
- Inline code spans (commands, paths, `{param}` placeholders, package names)
- API endpoints, field names, data formats (CSV/TSV/VCF/BAM)
- Frontmatter `name`, `tags`, `related_skills`, `description` (already compliant)
- File paths and links

**CHANGE only:**
- Prose lines outside fences (translate zh → en)
- `author:` line → `Yang Xiang, Zhongduo Wang`

## Style Conventions

- Imperative sentences, present tense
- Pitfalls: numbered list, bold key phrase, em dash explanation (follow r-ggplot2/bar style)
- Tables: translate headers and cell text; keep code values untouched
- One-off Chinese headings: translate text only, do not restructure sections
- Normalize `## Pitfalls` → `## Common Pitfalls` (separate commit)
