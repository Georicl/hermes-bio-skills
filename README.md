# Hermes Bio Skills

面向 [Hermes Agent](https://github.com/) 的生物信息学技能库（Skills Collection）。每个技能是一个独立的 `SKILL.md` 文件（Markdown + YAML Frontmatter），被 Agent 通过 `skill_view(name)` 加载后，即可指导其执行特定的生信分析任务——从原始 FASTQ 到发表级图表的完整链路。

技能库面向**水生生物学与非模式生物**研究场景优化（高杂合基因组、de novo 组装参考、跨物种代理注释等），同时覆盖通用基因组学、转录组学与群体遗传学工作流。

## 特性

- **全流程覆盖**：QC → 比对 → 定量 → 差异分析 → 富集 → 可视化，DNA-seq / RNA-seq / 群体基因组 / 宏基因组 / 比较基因组学一应俱全
- **即插即用的 Pipeline 编排**：Router 型技能（如 `rna-seq-pipeline`、`population-genomics-pipeline`）自动串联子技能，支持断点续跑
- **`sample_info.csv` 数据总线**：各步骤通过共享 CSV 传递样本状态与产物路径，天然支持多样本批量处理与状态追踪
- **长任务执行协议（Execution Protocol）**：长时运行工具（>5 min）内置"后台启动 → 轮询 → 产物验证 → 结构化汇报"四阶段规范，避免 Agent 静默等待
- **发表级绘图**：R ggplot2 与 Python matplotlib/seaborn 双栈，预置火山图、热图、群体结构图等专用子技能
- **非模式生物友好**：自建 OrgDb、eggNOG-mapper 代理映射、基因型似然（genotype likelihood）低覆盖分析等模式随处可用

## 技能目录

共 **42 个技能**，分为 6 大类。

### dna-seq — DNA 测序分析

| 技能 | 说明 |
|------|------|
| [`dna-seq`](dna-seq/SKILL.md) | 路由技能：FASTQ → BAM → VCF 两步工作流入口 |
| [`dna-seq-align`](dna-seq/dna-seq-align/SKILL.md) | FastP 质控 + BWA-MEM2 比对，输出 sorted BAM |
| [`dna-seq-vc`](dna-seq/dna-seq-vc/SKILL.md) | MarkDuplicates + BQSR + GATK HaplotypeCaller / DeepVariant，输出 VCF/GVCF |
| [`dna-seq-cq`](dna-seq/dna-seq-cq/SKILL.md) | CQ（Chromosome Quotient）性别特异区分析，含交互式可视化报告 |

### rna-seq — RNA 测序分析

| 技能 | 说明 |
|------|------|
| [`rna-seq-qc`](rna-seq/rna-seq-qc/SKILL.md) | fastp 质控过滤，输出 clean FASTQ |
| [`rna-seq-align`](rna-seq/rna-seq-align/SKILL.md) | HISAT2（默认）/ STAR 比对，输出 sorted BAM |
| [`rna-seq-normalize`](rna-seq/rna-seq-normalize/SKILL.md) | featureCounts 定量 + edgeR TMM 标准化 |
| [`rna-seq-dea`](rna-seq/rna-seq-dea/SKILL.md) | PyDESeq2 差异表达分析，支持动态分组与多线程 |
| [`rna-seq-pipeline`](rna-seq/rna-seq-pipeline/SKILL.md) | 编排技能：align → normalize → dea 三步串联，断点续跑友好 |

### r-enrich — R 富集分析（clusterProfiler）

| 技能 | 说明 |
|------|------|
| [`r-enrich-orgdb`](r-enrich/r-enrich-orgdb/SKILL.md) | 构建/加载物种 OrgDb（Bioconductor 现成包或 AnnotationForge 自建），前置依赖 |
| [`r-enrich-go`](r-enrich/r-enrich-go/SKILL.md) | GO 富集（BP/CC/MF），dotplot / barplot / cnetplot / emapplot |
| [`r-enrich-kegg`](r-enrich/r-enrich-kegg/SKILL.md) | KEGG 富集，支持模式生物（enrichKEGG）与非模式生物（enricher + 本地 TERM2GENE）双模式 |

### r-ggplot2 — R 可视化

| 技能 | 说明 |
|------|------|
| [`r-ggplot2`](r-ggplot2/SKILL.md) | 路由技能：任意图表类型的动态生成入口，附 [ggplot2 命令参考](r-ggplot2/references/ggplot2-commands.md) |
| [`heatmap`](r-ggplot2/heatmap/SKILL.md) | 基因表达热图（Z-score、聚类、注释条） |
| [`volcano`](r-ggplot2/volcano/SKILL.md) | 差异表达火山图 |
| [`bar`](r-ggplot2/bar/SKILL.md) | 分组柱状图（误差线 + 显著性标注） |
| [`violin`](r-ggplot2/violin/SKILL.md) | 小提琴图（抖动点 + 显著性标注） |
| [`pop-structure`](r-ggplot2/pop-structure/SKILL.md) | ADMIXTURE 群体结构堆叠条形图（多群体 × 多 K 一次成图） |

### scientific — 通用科研技能（基因组学 / 生态学 / 机器学习）

| 技能 | 说明 |
|------|------|
| [`bulk-rnaseq`](scientific/bulk-rnaseq/SKILL.md) | 编排技能：bulk RNA-seq 从 FASTQ 到差异表达与通路富集全链路 |
| [`population-genomics-pipeline`](scientific/population-genomics-pipeline/SKILL.md) | 编排技能：变异检测 → 过滤 → 群体结构 → 多样性 → 分化 → 选择信号 |
| [`variant-calling`](scientific/variant-calling/SKILL.md) | GATK4 / bcftools / FreeBayes / DeepVariant 变异检测与 VCF 过滤 |
| [`population-genetics`](scientific/population-genetics/SKILL.md) | 群体结构（PCA/ADMIXTURE）、多样性（π/He）、Fst、选择信号（XP-CLR/iHS/PBS） |
| [`transcriptome-assembly`](scientific/transcriptome-assembly/SKILL.md) | Trinity / rnaSPAdes 无参转录组组装 + CD-HIT-EST + TransDecoder + BUSCO |
| [`functional-annotation`](scientific/functional-annotation/SKILL.md) | InterProScan / eggNOG-mapper / Trinotate 功能注释 |
| [`pathway-enrichment`](scientific/pathway-enrichment/SKILL.md) | ORA / GSEA / ssGSEA（gseapy、g:Profiler），非模式生物基因 ID 映射方案 |
| [`phylogenetics`](scientific/phylogenetics/SKILL.md) | MAFFT 比对 + ModelFinder + IQ-TREE/RAxML/MrBayes 建树 |
| [`sequence-alignment`](scientific/sequence-alignment/SKILL.md) | 多序列比对（MAFFT/MUSCLE/Clustal Omega）与修剪（trimAl/Gblocks） |
| [`etetoolkit`](scientific/etetoolkit/SKILL.md) | ETE Toolkit 进化树可视化与注释（100+ taxa 发表级渲染） |
| [`comparative-genomics`](scientific/comparative-genomics/SKILL.md) | OrthoFinder + CAFE + MCScanX/JCVI 共线性 + Ks 全基因组复制分析 |
| [`busco-assessment`](scientific/busco-assessment/SKILL.md) | BUSCO v5 基因组/转录组/蛋白集完整性评估 |
| [`metagenomics`](scientific/metagenomics/SKILL.md) | DADA2 / Kraken2 / QIIME2 / HUMAnN3，扩增子与宏基因组、eDNA 分析 |
| [`pydeseq2`](scientific/pydeseq2/SKILL.md) | PyDESeq2 差异表达（复杂实验设计、批次效应） |
| [`biopython`](scientific/biopython/SKILL.md) | BioPython 序列处理、Entrez 查询、BLAST 同源搜索 |
| [`pysam`](scientific/pysam/SKILL.md) | pysam 操作 BAM/CRAM/VCF（覆盖度、pileup、区域提取） |
| [`polars`](scientific/polars/SKILL.md) | Polars 大规模组学数据表处理（替代 pandas） |
| [`scikit-bio`](scientific/scikit-bio/SKILL.md) | α/β 多样性、PCoA/NMDS、PERMANOVA 等生态统计 |
| [`scikit-learn`](scientific/scikit-learn/SKILL.md) | 组学数据机器学习：分类、聚类、降维、特征选择 |
| [`matplotlib`](scientific/matplotlib/SKILL.md) | Manhattan 图、基因组浏览器轨道、GridSpec 多面板等深度定制绘图 |
| [`seaborn`](scientific/seaborn/SKILL.md) | 统计可视化：火山图、聚类热图、小提琴图等 |

### feishu — 飞书 OpenAPI 集成

| 技能 | 说明 |
|------|------|
| [`feishu-bitable-api`](feishu/feishu-bitable-api/SKILL.md) | 多维表格 CRUD（30+ 字段类型、视图/仪表盘/表单管理） |
| [`feishu-docx-api`](feishu/feishu-docx-api/SKILL.md) | 云文档创建与编辑（标题/表格/图片/公式/协作者管理） |
| [`feishu-sheets-api`](feishu/feishu-sheets-api/SKILL.md) | 电子表格 CRUD、样式、筛选、条件格式、数据验证 |

## 目录结构

```
hermes-bio-skills/
├── SKILL_structure.md          # 技能编写规范与模板（新增技能必读）
├── dna-seq/                    # DNA-seq 分析技能族
│   ├── SKILL.md                # 路由技能
│   └── <sub-skill>/SKILL.md
├── rna-seq/                    # RNA-seq 分析技能族（含族内编写规范）
├── r-enrich/                   # R clusterProfiler 富集分析
├── r-ggplot2/                  # R ggplot2 可视化（含 references/ 命令速查）
├── scientific/                 # 通用科研技能（每个技能独立目录）
├── feishu/                     # 飞书 OpenAPI 技能
└── docs/                       # 预留文档目录
```

## 核心机制

### 1. `sample_info.csv` 数据总线

多样本流程中，各技能通过位于 `output_dir/` 的 `sample_info.csv` 传递状态：

- 每个技能完成后追加自己的产物路径列（如 `bam_data`、`vcf_data`）与状态列（如 `align_status`、`vc_status`）
- 下游技能读取该文件获取输入路径，实现断点续跑与批量调度

### 2. Execution Protocol（长时运行执行协议）

预计运行时间 > 5 分钟的工具（比对、变异检测、表达定量等）在 One-Shot Recipe 中内置四阶段流程：

1. **后台启动**：`is_background: true` 或 nohup + PID 文件
2. **轮询检测**：每 2–5 分钟检查进程存活与日志
3. **产物验证**：输出文件完整性检查（samtools/bcftools quickcheck）+ 关键 QC 指标提取
4. **结构化汇报**：成功/失败模板化输出（工具、指标、状态、产物路径、下一步建议）

Pipeline 编排模式下中间步骤静默验证、自动续跑，仅在终态汇报。

### 3. Router / Orchestrator 技能

`dna-seq`、`rna-seq-pipeline`、`bulk-rnaseq`、`population-genomics-pipeline`、`r-ggplot2` 等路由技能负责决策与串联，具体执行委托给子技能。

## 技能格式约定

每个 `SKILL.md` 采用 YAML Frontmatter + 标准章节结构：

```yaml
---
name: skill-name                    # 小写+连字符，≤64 字符
description: >
  Use when <触发条件>. <行为描述>.    # ≤1024 字符，以 "Use when" 开头
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [tag1, tag2]
    related_skills: [other-skill]
---
```

正文章节：`Overview` → `When to Use` → `Input` → `Output` → `One-Shot Recipe` → `Common Pitfalls` → `Verification Checklist` →（长任务附 `Execution Protocol`）。

完整规范与模板见 [`SKILL_structure.md`](SKILL_structure.md)；RNA-seq 族专用规范见 [`rna-seq/SKILL_structure.md`](rna-seq/SKILL_structure.md)。

## 安装与使用

将本仓库克隆到 Hermes Agent 的技能目录，或以 in-repo 方式引用：

```bash
git clone https://github.com/Georicl/hermes-bio-skills.git
```

在 Hermes Agent 会话中按需加载技能：

```
skill_view(name="rna-seq-pipeline")
skill_view(name="r-ggplot2/volcano")
```

> 各技能依赖的生信工具（BWA-MEM2、GATK、HISAT2、fastp、Trinity、IQ-TREE 等）需在运行环境中预先安装；具体版本与安装命令见各 SKILL.md 的 One-Shot Recipe。

## 贡献

1. 阅读 [`SKILL_structure.md`](SKILL_structure.md) 了解 Frontmatter 与章节规范
2. 参考同 category 下 2–3 个已有技能（peer skill）保持风格一致
3. 长时运行工具必须补充完整的四阶段 Execution Protocol
4. 提交前确认：frontmatter 字段完整、description 以 "Use when" 开头、文件 ≤ 100,000 字符

## License

技能以 MIT 许可发布（以各技能 frontmatter 中的 `license` 字段为准）。
