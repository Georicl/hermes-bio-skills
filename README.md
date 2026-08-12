# Hermes Bio Skills

面向 [Hermes Agent](https://github.com/) 的生物信息学技能库（Skills Collection）。每个技能是一个独立的 `SKILL.md` 文件（Markdown + YAML Frontmatter），被 Agent 通过 `skill_view(name)` 加载后，即可指导其执行特定的生信分析任务——从原始 FASTQ 到发表级图表的完整链路。

技能库面向**水生生物学与非模式生物**研究场景优化（高杂合基因组、de novo 组装参考、跨物种代理注释等），同时覆盖通用基因组学、转录组学与群体遗传学工作流。

## 特性

- **三层架构**：技能按「软件层 / 编排层 / 流程层」排布——软件层封装单一工具/库能力，编排层组合软件层完成分析环节，流程层串联编排层实现端到端业务分析
- **全流程覆盖**：RNA-seq / DNA-seq / 群体基因组 / 宏基因组 / 比较基因组学一应俱全
- **即插即用的 Pipeline 编排**：Router 型技能（如 `bulk-rnaseq`、`population-genomics-pipeline`）自动串联子技能，支持断点续跑
- **长任务执行协议（Execution Protocol）**：长时运行工具（>5 min）内置"后台启动 → 轮询 → 产物验证 → 结构化汇报"四阶段规范，避免 Agent 静默等待
- **双语言发表级绘图**：R ggplot2（`r-ggplot2`）与 Python matplotlib/seaborn 互为替代方案，预置火山图、热图、群体结构图等专用子技能
- **非模式生物友好**：自建 OrgDb/GMT、eggNOG-mapper 代理映射、基因型似然（genotype likelihood）低覆盖分析等模式随处可用
- **技能独立运行**：无共享数据总线依赖，各技能通过显式参数传递输入输出

## 技能目录

共 **37 个技能**。`scientific/` 为唯一核心分析目录（三层架构），`feishu/` 为独立工具集成。

### 软件层（Software）— 封装单一工具/库能力

| 技能 | 说明 |
|------|------|
| [`matplotlib`](scientific/matplotlib/SKILL.md) | Manhattan 图、基因组浏览器轨道、GridSpec 多面板等深度定制绘图 |
| [`seaborn`](scientific/seaborn/SKILL.md) | 统计可视化：火山图、聚类热图、小提琴图等 |
| [`biopython`](scientific/biopython/SKILL.md) | BioPython 序列处理、Entrez 查询、BLAST 同源搜索 |
| [`pysam`](scientific/pysam/SKILL.md) | pysam 操作 BAM/CRAM/VCF（覆盖度、pileup、区域提取） |
| [`polars`](scientific/polars/SKILL.md) | Polars 大规模组学数据表处理（替代 pandas） |
| [`scikit-learn`](scientific/scikit-learn/SKILL.md) | 组学数据机器学习：分类、聚类、降维、特征选择 |
| [`scikit-bio`](scientific/scikit-bio/SKILL.md) | α/β 多样性、PCoA/NMDS、PERMANOVA 等生态统计 |
| [`etetoolkit`](scientific/etetoolkit/SKILL.md) | ETE Toolkit 进化树可视化与注释（100+ taxa 发表级渲染） |
| [`pydeseq2`](scientific/pydeseq2/SKILL.md) | PyDESeq2 差异表达（复杂实验设计、批次效应） |
| [`busco-assessment`](scientific/busco-assessment/SKILL.md) | BUSCO v5 基因组/转录组/蛋白集完整性评估 |
| [`sequence-alignment`](scientific/sequence-alignment/SKILL.md) | 多序列比对（MAFFT/MUSCLE/Clustal Omega）与修剪（trimAl/Gblocks） |
| [`r-ggplot2`](scientific/r-ggplot2/SKILL.md) | R 可视化路由，附 [ggplot2 命令参考](scientific/r-ggplot2/references/ggplot2-commands.md) |
| [`r-ggplot2/heatmap`](scientific/r-ggplot2/heatmap/SKILL.md) | 基因表达热图（表达量/表达模式两场景，ComplexHeatmap） |
| [`r-ggplot2/volcano`](scientific/r-ggplot2/volcano/SKILL.md) | 差异表达火山图 |
| [`r-ggplot2/bar`](scientific/r-ggplot2/bar/SKILL.md) | 分组柱状图（误差线 + 显著性标注） |
| [`r-ggplot2/violin`](scientific/r-ggplot2/violin/SKILL.md) | 小提琴图（抖动点 + 显著性标注） |
| [`r-ggplot2/pop-structure`](scientific/r-ggplot2/pop-structure/SKILL.md) | ADMIXTURE 群体结构堆叠条形图（多群体 × 多 K 一次成图） |
| [`r-enrich-orgdb`](scientific/r-enrich/r-enrich-orgdb/SKILL.md) | 构建/加载物种 OrgDb（Bioconductor 现成包或 AnnotationForge 自建） |
| [`r-enrich-go`](scientific/r-enrich/r-enrich-go/SKILL.md) | GO 富集（BP/CC/MF），dotplot / barplot / cnetplot / emapplot |
| [`r-enrich-kegg`](scientific/r-enrich/r-enrich-kegg/SKILL.md) | KEGG 富集，支持模式生物（enrichKEGG）与非模式生物（enricher + 本地 TERM2GENE）双模式 |
| [`reads-alignment`](scientific/reads-alignment/SKILL.md) | BWA-MEM2 比对：DNA FASTQ → 坐标排序 BAM（含索引与比对率 QC） |
| [`variant-annotation`](scientific/variant-annotation/SKILL.md) | SnpEff 变异功能注释（模式/非模式物种数据库，受影响基因提取） |

### 编排层（Orchestration）— 组合软件层技能，完成分析环节

| 技能 | 说明 |
|------|------|
| [`variant-calling`](scientific/variant-calling/SKILL.md) | GATK4 / bcftools / FreeBayes / DeepVariant 变异检测与 VCF 过滤 |
| [`population-genetics`](scientific/population-genetics/SKILL.md) | 群体结构（PCA/ADMIXTURE）、多样性（π/He）、Fst、选择信号（XP-CLR/iHS/PBS） |
| [`pathway-enrichment`](scientific/pathway-enrichment/SKILL.md) | ORA / GSEA / ssGSEA（gseapy、g:Profiler），本地富集为默认路径，非模式生物 ID 映射 |
| [`phylogenetics`](scientific/phylogenetics/SKILL.md) | MAFFT 比对 + ModelFinder + IQ-TREE/RAxML/MrBayes 建树 |
| [`functional-annotation`](scientific/functional-annotation/SKILL.md) | InterProScan / eggNOG-mapper / Trinotate 功能注释 |
| [`comparative-genomics`](scientific/comparative-genomics/SKILL.md) | OrthoFinder + CAFE + MCScanX/JCVI 共线性 + Ks 全基因组复制分析 |
| [`transcriptome-assembly`](scientific/transcriptome-assembly/SKILL.md) | Trinity / rnaSPAdes 无参转录组组装 + CD-HIT-EST + TransDecoder + BUSCO |
| [`dna-seq-cq`](scientific/dna-seq-cq/SKILL.md) | CQ（Chromosome Quotient）性别特异区分析，独立编排模块 |
| [`mitogenome-assembly`](scientific/mitogenome-assembly/SKILL.md) | GetOrganelle 线粒体基因组组装（环化验证 + 覆盖度 QC + MITOS2 注释） |

### 流程层（Pipeline）— 端到端业务分析流程

| 技能 | 说明 |
|------|------|
| [`bulk-rnaseq`](scientific/bulk-rnaseq/SKILL.md) | 端到端：FASTQ → QC → 比对/定量（STAR/Salmon）→ counts → FPKM + TMM → DE（pydeseq2）→ 富集 → 绘图 |
| [`population-genomics-pipeline`](scientific/population-genomics-pipeline/SKILL.md) | 端到端：变异检测 → 过滤 → 群体结构 → 多样性 → 分化 → 选择信号 |
| [`metagenomics`](scientific/metagenomics/SKILL.md) | DADA2 / Kraken2 / QIIME2 / HUMAnN3，扩增子与宏基因组、eDNA 分析 |

### feishu — 飞书 OpenAPI 集成（独立工具集成）

| 技能 | 说明 |
|------|------|
| [`feishu-bitable-api`](feishu/feishu-bitable-api/SKILL.md) | 多维表格 CRUD（30+ 字段类型、视图/仪表盘/表单管理） |
| [`feishu-docx-api`](feishu/feishu-docx-api/SKILL.md) | 云文档创建与编辑（标题/表格/图片/公式/协作者管理） |
| [`feishu-sheets-api`](feishu/feishu-sheets-api/SKILL.md) | 电子表格 CRUD、样式、筛选、条件格式、数据验证 |

## 目录结构

```
hermes-bio-skills/
├── scientific/                 # 唯一核心分析技能库（三层架构）
│   ├── 软件层/                 # 封装单一工具/库（matplotlib、seaborn、pydeseq2、
│   │                           #  r-ggplot2/、r-enrich/、biopython、pysam 等）
│   ├── 编排层/                 # 组合软件层完成分析环节（variant-calling、
│   │                           #  population-genetics、pathway-enrichment、dna-seq-cq 等）
│   └── 流程层/                 # 端到端流程（bulk-rnaseq、population-genomics-pipeline、metagenomics）
└── feishu/                     # 飞书 OpenAPI 集成（独立）
```

## 核心机制

### 1. 三层架构与调用规则

- **软件层**：封装单一工具/库能力，自身不编排完整分析流程
- **编排层**：组合多个软件层技能，完成某一具体分析环节或子任务
- **流程层**：端到端业务分析流程，内部调用编排层与软件层技能

**调用规则**：编排层/流程层技能必须通过调用软件层子技能实现功能，不各自独立重复实现同一能力。

### 2. Execution Protocol（长时运行执行协议）

预计运行时间 > 5 分钟的工具（比对、变异检测、表达定量等）在 One-Shot Recipe 中内置四阶段流程：

1. **后台启动**：`is_background: true` 或 nohup + PID 文件
2. **轮询检测**：每 2–5 分钟检查进程存活与日志
3. **产物验证**：输出文件完整性检查（samtools/bcftools quickcheck）+ 关键 QC 指标提取
4. **结构化汇报**：成功/失败模板化输出（工具、指标、状态、产物路径、下一步建议）

Pipeline 编排模式下中间步骤静默验证、自动续跑，仅在终态汇报。

### 3. Router / Orchestrator 技能

`bulk-rnaseq`、`population-genomics-pipeline`（流程层）、`variant-calling`、`population-genetics`、`pathway-enrichment`（编排层）、`r-ggplot2`（软件层路由）等技能负责决策与串联，具体执行委托给子技能。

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

本 README 即技能库的唯一格式约定来源：Frontmatter 字段、章节序列、Execution Protocol 与三层架构调用规则均以本文为准。

## 安装与使用

将本仓库克隆到 Hermes Agent 的技能目录，或以 in-repo 方式引用：

```bash
git clone https://github.com/Georicl/hermes-bio-skills.git
```

在 Hermes Agent 会话中按需加载技能：

```
skill_view(name="scientific/bulk-rnaseq")
skill_view(name="scientific/r-ggplot2/volcano")
skill_view(name="scientific/r-enrich/r-enrich-go")
```

> 各技能依赖的生信工具（STAR、BWA-MEM2、GATK、fastp、Trinity、IQ-TREE 等）需在运行环境中预先安装；具体版本与安装命令见各 SKILL.md 的 One-Shot Recipe。

## 贡献

1. 阅读 README.md 的「技能格式约定」与「核心机制」了解 Frontmatter、章节与 Execution Protocol 规范
2. 确认新技能在「软件层 / 编排层 / 流程层」中的归属，编排层/流程层不得重复实现软件层能力
3. 参考同层级下 2–3 个已有技能（peer skill）保持风格一致
4. 长时运行工具必须补充完整的四阶段 Execution Protocol
5. 提交前确认：frontmatter 字段完整、description 以 "Use when" 开头、文件 ≤ 100,000 字符

## License

技能以 MIT 许可发布（以各技能 frontmatter 中的 `license` 字段为准）。
