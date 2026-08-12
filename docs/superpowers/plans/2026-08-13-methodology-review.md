# 技能方法学三维度审查实施计划

> **For agentic workers:** 本计划用于对 hermes-bio-skills 仓库 37 个 SKILL.md 执行
> 「软件选择 / 流程一致性 / 参数阈值」三维度方法学审查。步骤使用 `- [ ]` 语法跟踪。

**Goal:** 对 scientific/（34 个）与 feishu/（3 个）全部技能逐项核验其工具选型、
流程次序与参数阈值是否符合生物信息学领域公认规范，产出分级问题清单与修复动作清单。

**Architecture:** 审查以领域通行标准为唯一判据（如 STAR/Salmon 比对、DESeq2 整数
counts 差异表达、GATK 最佳实践硬过滤、BUSCO ≥80%、padj<0.05 & |log2FC|>1、
GSEA FDR<0.25、背景=表达基因等），不依赖任何仓库内文档。判定三级：
Critical（违背统计/生物学常识）/ Warning（跨技能不一致或领域惯例偏差）/
Suggestion（可迁移性与文档完整性优化）。

**Tech Stack:** grep/bash 证据核验 + 逐技能内容判定。

---

## Task 1: 基线自检（新鲜证据收集）

- [ ] 技能清单计数：`find . -name "SKILL.md" -not -path "./.git/*" | wc -l` 应为 37
- [ ] 失效引用扫描：grep 旧技能名（rna-seq-*/dna-seq-align/dna-seq-vc）应为零残留
- [ ] 关键参数证据抽查：
  - `grep -n "QD < 2.0\|FS > 60.0\|MQ < 40.0" scientific/variant-calling/SKILL.md`
  - `grep -n "padj.*0.05" scientific/pydeseq2/SKILL.md`
  - `grep -n "FPKM = counts" scientific/bulk-rnaseq/SKILL.md`
  - `grep -n "log2(x+1) 转换" scientific/pathway-enrichment/SKILL.md`

## Task 2: 软件层 22 技能审查

审查文件与判定要点（软件选择→流程→参数三维）：

- `scientific/matplotlib/SKILL.md`：出版级绘图标准库；pdf.fonttype=42/300DPI
- `scientific/seaborn/SKILL.md`：统计可视化标准；热图 A/B 两场景预处理；火山图阈值
- `scientific/biopython/SKILL.md`：BioPython 生态标准
- `scientific/pysam/SKILL.md`：htslib 封装标准
- `scientific/polars/SKILL.md`：高性能 DataFrame 标准
- `scientific/scikit-learn/SKILL.md`：**检查示例注释"log2(TPM+1)"与仓库 FPKM→TMM 定量标准的一致性**
- `scientific/scikit-bio/SKILL.md`：生态多样性标准
- `scientific/etetoolkit/SKILL.md`：树可视化标准
- `scientific/pydeseq2/SKILL.md`：DESeq2 Python 实现；整数 counts 强制；padj<0.05/|log2FC|>1
- `scientific/busco-assessment/SKILL.md`：BUSCO 金标准；C>90 分级
- `scientific/sequence-alignment/SKILL.md`：MAFFT/MUSCLE/trimAl 标准
- `scientific/r-ggplot2/SKILL.md` + 5 子技能：ggplot2/ComplexHeatmap 标准；两场景热图
- `scientific/r-enrich/r-enrich-orgdb|go|kegg/SKILL.md`：clusterProfiler 标准；enrichGO/enrichKEGG/enricher；BH 校正
- `scientific/reads-alignment/SKILL.md`：BWA-MEM2 社区标准；比对率 ≥90% 阈值
- `scientific/variant-annotation/SKILL.md`：SnpEff 标准；非模式自建库流程

## Task 3: 编排层 9 技能审查

- `scientific/variant-calling/SKILL.md`：GATK4/DeepVariant/bcftools/FreeBayes 四工具标准；
  MarkDuplicates→BQSR→HC 次序；QD<2/FS>60/MQ<40 硬过滤；heterozygosity 0.04
- `scientific/population-genetics/SKILL.md`：vcftools/PLINK2/ADMIXTURE/ANGSD 标准；
  W&C Fst；LD pruning 前置；MAF 分级
- `scientific/pathway-enrichment/SKILL.md`：gseapy/g:Profiler 标准；背景=表达基因；
  GSEA FDR<0.25；ssGSEA log 输入（已修复项验证）
- `scientific/phylogenetics/SKILL.md`：IQ-TREE/RAxML/MrBayes + ModelFinder
- `scientific/functional-annotation/SKILL.md`：eggNOG-mapper/InterProScan/Trinotate
- `scientific/comparative-genomics/SKILL.md`：OrthoFinder/CAFE/MCScanX
- `scientific/transcriptome-assembly/SKILL.md`：Trinity 金标准/rnaSPAdes 备选
- `scientific/dna-seq-cq/SKILL.md`：**检查 cq-tools 安装来源与 CQ 默认阈值引用**
- `scientific/mitogenome-assembly/SKILL.md`：GetOrganelle 标准；animal_mt 模板；
  蛋白种子；37 基因注释标准；环化+覆盖度验证

## Task 4: 流程层 3 技能 + feishu 3 技能审查

- `scientific/bulk-rnaseq/SKILL.md`：STAR/Salmon 标准；QC→比对→counts→FPKM→TMM→DEA
  次序；DEA 用整数 counts；低表达过滤
- `scientific/population-genomics-pipeline/SKILL.md`：GATK/ANGSD 覆盖度降级；流程 7 步衔接
- `scientific/metagenomics/SKILL.md`：DADA2/QIIME2/Kraken2/MetaPhlAn/HUMAnN3 标准；
  **检查 HUMAnN3 ChocoPhlAn/UniRef 数据库下载命令缺失**
- `feishu/feishu-bitable-api|docx-api|sheets-api/SKILL.md`：工具集成类，方法学不适用；
  仅核验安全约束（凭据不硬编码）与 API 用法正确性

## Task 5: 输出结构化报告

- [ ] 逐技能「符合规范 / 存在问题」判定表（37 行）
- [ ] 问题清单按 Critical/Warning/Suggestion 分级 + 文件定位 + 修改建议
- [ ] 按优先级排序的修复动作清单
