---
name: rna-seq-pipeline
description: >
  Use when running the RNA-seq core pipeline (steps 1-3):
  Alignment → Normalization → Differential Expression Analysis.
  Expects clean FASTQ from rna-seq-qc. Orchestrates three sub-skills via sample_info.csv.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [rna-seq, pipeline, end-to-end, orchestration]
    related_skills: [rna-seq-qc, rna-seq-align, rna-seq-normalize, rna-seq-dea]
---

# RNA-seq Pipeline: Core Analysis (Align → Normalize → DEA)

## Overview

RNA-seq 核心分析流程分为三个独立步骤，通过 **`sample_info.csv`** 数据总线串联：

| Step | Skill | Input | Output | Key Tool |
|------|-------|-------|--------|----------|
| 1 | `rna-seq-align` | clean FASTQ (from QC) | sorted BAM | HISAT2 / STAR |
| 2 | `rna-seq-normalize` | sorted BAM | counts matrix | featureCounts + edgeR TMM |
| 3 | `rna-seq-dea` | raw counts | DE results | PyDESeq2 |

**前置条件：** `sample_info.csv` 已包含 QC 步骤产物（`qc_status`, `clean_r1`, `clean_r2`），由 `rna-seq-qc` skill 初始化。

**数据总线机制：** `sample_info.csv` 贯穿三步，每步追加新列（永覆盖已有列），下游步骤从 CSV 读取上游产出路径。

## When to Use

- 已完成 `rna-seq-qc`，需要继续执行比对 → 标准化 → 差异分析
- 需要从中间某个步骤继续（pipeline 支持断点续跑）

**不适用于：**
- 原始 FASTQ 质控（使用 `rna-seq-qc`）
- 下游分析（GO 富集、机器学习、发表级可视化等）

## Pipeline Architecture

### 目录结构

```
{output_dir}/
├── sample_info.csv            ← 数据总线（QC 初始化，三步追加）
├── index/                     ← 基因组索引（按需构建）
│   └── {genome}/{aligner}/
├── align/                     ← Step 1 产物
│   ├── {sample}_sorted.bam
│   └── {sample}_align.log
├── normalize/                 ← Step 2 产物
│   ├── expression_raw_matrix.csv
│   ├── expression_tmm_matrix.csv
│   ├── raw_counts.txt
│   └── normalization.log
└── dea/                       ← Step 3 产物
    └── {contrast}_vs_{reference}/
        ├── dea_results.csv
        ├── dea_significant.csv
        ├── volcano_plot.png
        ├── ma_plot.png
        └── dea.log
```

### sample_info.csv 列演进

| 步骤 | 新增列 | 说明 |
|------|--------|------|
| (来自 QC) | `qc_status`, `clean_r1`, `clean_r2` | QC 产物（前置条件） |
| Align | `bam_data`, `align_rate`, `align_status` | BAM 路径 + 比对率 |
| Normalize | `raw_matrix`, `tmm_matrix`, `norm_status` | 表达矩阵路径 |
| DEA | `dea_status`, `dea_results` | 分析结果路径 |

### 执行模式

Pipeline 涉及长时间运行工具（HISAT2/STAR、featureCounts、PyDESeq2）。

**默认使用后台进程模式执行：**

```
/hermes > skill_view('rna-seq-pipeline')
/hermes > 请以后台任务方式运行核心流程，线程数 8，输出目录 /data/project
```

## Input

### 参数配置

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `input_dir` | 原始 FASTQ 所在目录（每个样本一个子目录） | - |
| `sample_list` | 样本名列表文件（一行一个，可选） | 自动扫描子目录 |
| `output_dir` | 输出根目录 | - |
| `genome` | 参考基因组文件路径（.fa / .fasta） | - |
| `annotation` | GTF 注释文件路径（可选，推荐构建 splice-aware 索引） | 无 |
| `aligner` | 比对工具：`hisat2`（默认）或 `star` | `hisat2` |
| `paired` | 是否双端测序 | `True` |
| `strandness` | 链特异性：0=无，1=正义，2=反义 | `0` |
| `design_factor` | 分组列名（DEA 用） | `condition` |
| `reference_level` | 对照组名称 | `control` |
| `contrast_level` | 实验组名称 | `treated` |
| `threads` | 最大线程数 | `8` |
| `padj_cutoff` | 显著性 P 值阈值（DEA） | `0.05` |
| `log2fc_cutoff` | Log2 FC 阈值（DEA） | `1.0` |

### 前置条件：sample_info.csv 应有的列

pipeline 假设 `sample_info.csv` 已包含 QC 产物：

```csv
sample_name,input_r1,input_r2,qc_status,clean_r1,clean_r2
sample1,/data/raw/sample1_R1.fq.gz,/data/raw/sample1_R2.fq.gz,PASS,/data/qc/sample1/clean_R1.fq.gz,/data/qc/sample1/clean_R2.fq.gz
```

- `clean_r1` / `clean_r2` — pipeline Step 1 (Align) 的输入
- `qc_status` — 用于确认样本是否通过 QC

### 输入目录结构约定

```
input_dir/                          # 仅用于识别样本目录结构，不再直接用于 pipeline
├── sample1/
│   ├── sample1_R1.fastq.gz
│   └── sample1_R2.fastq.gz
├── sample2/
│   ├── sample2_1.fastq.gz
│   └── sample2_2.fastq.gz
└── ...
```

样本子目录命名规则：`{sample_name}_*`，自动识别 R1/R2、_1/_2、.1/.2 等配对后缀。

## Output

### 成功执行后的产物

| 产物 | 说明 |
|------|------|
| `sample_info.csv` | 全流程数据总线（含所有列） |
| `align/{sample}_sorted.bam` | 排序后 BAM |
| `normalize/expression_raw_matrix.csv` | 原始计数矩阵（供 DEA） |
| `normalize/expression_tmm_matrix.csv` | TMM 标准化矩阵（供 PCA/聚类） |
| `dea/{contrast}_vs_{reference}/dea_results.csv` | 完整 DE 结果 |
| `dea/{contrast}_vs_{reference}/dea_significant.csv` | 显著 DE 基因 |
| `dea/{contrast}_vs_{reference}/volcano_plot.png` | 火山图 |
| `dea/{contrast}_vs_{reference}/ma_plot.png` | MA 图 |

### sample_info.csv 最终状态示例

```csv
sample_name,input_r1,input_r2,qc_status,clean_r1,clean_r2,bam_data,align_rate,align_status,raw_matrix,tmm_matrix,norm_status,dea_status,dea_results
sample1,/data/raw/sample1_R1.fq.gz,/data/raw/sample1_R2.fq.gz,PASS,/data/qc/sample1/clean_R1.fq.gz,/data/qc/sample1/clean_R2.fq.gz,/data/align/sample1_sorted.bam,0.96,PASS,normalize/expression_raw_matrix.csv,normalize/expression_tmm_matrix.csv,done,PASS,dea/treated_vs_control/dea_results.csv
sample2,/data/raw/sample2_R1.fq.gz,/data/raw/sample2_R2.fq.gz,PASS,/data/qc/sample2/clean_R1.fq.gz,/data/qc/sample2/clean_R2.fq.gz,/data/align/sample2_sorted.bam,0.94,PASS,normalize/expression_raw_matrix.csv,normalize/expression_tmm_matrix.csv,done,PASS,dea/treated_vs_control/dea_results.csv
```

## One-Shot Recipe: Running the Core Pipeline

### 方式一：三步完整流程一次性执行

```bash
# Step 1: Align（使用 clean_r1/r2 从 QC 输出）
/hermes > skill_view('rna-seq-align')
/hermes > 请对 clean data 运行 HISAT2 比对，threads=16，genome=/ref/hg38.fa，annotation=/ref/annotation.gtf，output_dir=/data/project

# Step 2: Normalize
/hermes > skill_view('rna-seq-normalize')
/hermes > 请对 align 输出的 BAM 运行 featureCounts + edgeR TMM 标准化，threads=16，gtf=/ref/annotation.gtf，output_dir=/data/project

# Step 3: DEA
/hermes > skill_view('rna-seq-dea')
/hermes > 请对 raw counts 矩阵运行 DESeq2 差异分析，design_factor=condition，reference_level=control，contrast_level=treated，padj_cutoff=0.05，log2fc_cutoff=1.0，threads=16，output_dir=/data/project
```

### 方式二：断点续跑

pipeline 在某步骤中断后，从该步骤继续：

```bash
# 从 Normalize 继续（假设 Align 已完成）
/hermes > skill_view('rna-seq-normalize')
/hermes > 请继续标准化流程，从 /data/project 读取 sample_info.csv

# 从 DEA 继续（假设前两步完成）
/hermes > skill_view('rna-seq-dea')
/hermes > 请继续差异分析，contrast_level=treated，reference_level=control
```

## Sub-Skill Quick Reference

| Skill | 触发关键词 | 核心功能 |
|-------|-----------|----------|
| `rna-seq-align` | "比对"、"alignment"、"HISAT2"、"STAR" | clean FASTQ → sorted BAM |
| `rna-seq-normalize` | "标准化"、"normalize"、"featureCounts"、"TMM" | BAM → counts matrix |
| `rna-seq-dea` | "差异分析"、"DEA"、"DESeq2"、"对比" | counts → DE results |

## Execution Protocol

Pipeline 涉及多步长时运行工具（HISAT2/STAR 30min-6h、featureCounts 5-30min、PyDESeq2 5-30min），**必须**使用后台执行 + 逐步验证模式。

### 执行模式：Pipeline 编排

本技能为 **Pipeline 编排模式**（参见 SKILL_structure.md §4.7）：

- **自动串行**：Align → Normalize → DEA 依次自动执行，**不等待用户确认**
- **中间静默**：每步完成后执行产物验证，验证通过则**自动启动下一步**，不向用户汇报中间结果
- **终态汇报**：仅在以下情况向用户输出：
  1. **全部完成**：输出全流程汇总（所有步骤关键指标）
  2. **步骤失败**：立即汇报失败信息 + 断点续跑建议
  3. **步骤 WARN**：记录警告但继续，在最终汇总中标注

> **对比**：当用户单独调用 `rna-seq-align` / `rna-seq-normalize` / `rna-seq-dea` 时，
> 各子技能使用**单步调用模式**——完成后汇报 + 建议下一步。

### Phase 1: Step 1 — Align 后台启动

```bash
# 启动比对（多样本时逐个或并行，取决于内存）
nohup hisat2 \
  -p {threads} \
  -x {index_dir}/genome \
  -1 {clean_r1} -2 {clean_r2} \
  --new-summary \
  --rg-id={sample_name} --rg=SM:{sample_name} \
  2> {output_dir}/align/{sample_name}_align.log | \
samtools sort -@ {threads} -o {output_dir}/align/{sample_name}_sorted.bam &

echo $! > {output_dir}/align/{sample_name}.pid
```

轮询检测 → 产物验证（samtools quickcheck + 比对率） → 验证通过则自动进入 Step 2，失败则立即汇报

### Phase 2: Step 2 — Normalize 后台启动

确认所有样本 Align 完成后，启动 featureCounts：

```bash
nohup featureCounts \
  -a {gtf} \
  -o {output_dir}/normalize/raw_counts.txt \
  --countReadPairs -t exon -R -O -g gene_id \
  -s {strandness} \
  {bam_files...} \
  > {output_dir}/normalize/normalization.log 2>&1 &

echo $! > {output_dir}/normalize/normalize.pid
```

轮询检测 → 产物验证（矩阵文件存在 + 维度检查） → 验证通过则自动进入 Step 3，失败则立即汇报

### Phase 3: Step 3 — DEA 后台启动

确认 Normalize 完成后，启动 PyDESeq2：

```bash
nohup python run_deseq2.py \
  --counts {raw_matrix_path} \
  --metadata {sample_info_csv} \
  --design {design_factor} \
  --contrast {contrast_level} {reference_level} \
  --output {output_dir}/dea/ \
  > {output_dir}/dea/dea_run.log 2>&1 &

echo $! > {output_dir}/dea/dea.pid
```

轮询检测 → 产物验证（dea_results.csv 存在 + 显著基因数 > 0） → 验证通过则进入 Phase 4 全流程汇报

### Phase 4: 全流程完成汇报

所有步骤完成后，**必须**输出全流程汇总：

```
✅ RNA-seq 核心流程全部完成

Step 1 - Align:
  - {sample1}: 96.3% (PASS) | {sample2}: 91.2% (PASS) | ...

Step 2 - Normalize:
  - 矩阵维度: {genes} genes × {samples} samples
  - TMM 标准化完成

Step 3 - DEA ({contrast} vs {reference}):
  - 总基因数: {n}
  - 显著差异基因: {n_sig} (padj < {padj_cutoff}, |log2FC| > {log2fc_cutoff})
  - 上调: {n_up} | 下调: {n_down}

输出目录: {output_dir}
sample_info.csv 已更新全部列
```

任一步骤失败时：
```
❌ RNA-seq 流程在 Step {N} 失败
- 失败步骤: {step_name}
- 失败样本: {sample_names}
- 错误信息: [从日志提取]
- 建议: [根据 Common Pitfalls 给出修复建议]
- 已完成步骤的产物仍可用，可从失败步骤断点续跑
```

---

## Quality Gates

| 步骤 | 质量指标 | 阈值 |
|------|----------|------|
| Align (HISAT2) | 整体比对率 | ≥ 90% (PASS) / 80-90% (WARN) / < 80% (FAIL) |
| Align (STAR) | 唯一比对率 | ≥ 80% (PASS) / 60-80% (WARN) / < 60% (FAIL) |
| Normalize | 矩阵生成成功 | 无全零行过多 |
| DEA | padj < 阈值 + log2FC 阈值 | 显著差异基因数 > 0 |

**FAIL 时的处理：** 建议排除该样本或重新送测，不阻断其他样本继续分析。

## Common Pitfalls

1. **sample_info.csv 缺少 QC 列** — 确认 `rna-seq-qc` 已完成且 CSV 包含 `clean_r1/r2`
2. **样本名含特殊字符** → 只用字母、数字、下划线；空格/中文会导致路径解析失败
3. **GTF 版本号不匹配** → gene_id 带 `.v` 后缀（如 ENSG00001.5），需在 normalize 时 strip
4. **链特异性参数不一致** → align 和 normalize 的 `--strandness` 必须匹配，否则 30-50% 计数错误
5. **断点续跑时 CSV 列不完整** → 检查缺失列对应的步骤是否完成
6. **STAR 索引磁盘不足** → 确保 > 50GB 空间，STAR 索引可达 30GB+
7. **多线程内存溢出** → PyDESeq2 threads 过高可能导致 OOM，建议 4-8 线程

## Verification Checklist

完整 pipeline 执行后，逐一检查以下项目：

### Step 1: Align

- [ ] `sample_info.csv` 存在且每行含 `clean_r1`、`clean_r2`（来自 QC）
- [ ] 所有样本 `align_status` 为 PASS 或 WARN（无 FAIL）
- [ ] `bam_data` 指向的文件存在且为坐标排序 BAM
- [ ] `samtools quickcheck {bam_data}` 无报错
- [ ] BAM header 包含 `SO:coordinate`

### Step 2: Normalize

- [ ] `expression_raw_matrix.csv` 和 `expression_tmm_matrix.csv` 均存在
- [ ] 两个矩阵维度一致（genes × samples），gene_id 无版本号
- [ ] 无全零行过多（`zero_genes = (raw.sum(axis=1) == 0).sum()`，应极少）
- [ ] TMM 值范围合理（通常 0.1–1000 之间，log2 scale）
- [ ] `sample_info.csv` 已追加 `raw_matrix`、`tmm_matrix`、`norm_status`

### Step 3: DEA

- [ ] `dea_results.csv` 和 `dea_significant.csv` 存在
- [ ] `volcano_plot.png` 和 `ma_plot.png` 比例正常
- [ ] Fold Change 方向正确（实验组 vs 对照组）
- [ ] 显著差异基因数 > 0（否则检查 design_factor 配置）
- [ ] `sample_info.csv` 已追加 `dea_status`、`dea_results`

### 最终完整性

- [ ] `sample_info.csv` 包含全部列：`qc_status`, `clean_r1`, `clean_r2`, `bam_data`, `align_rate`, `align_status`, `raw_matrix`, `tmm_matrix`, `norm_status`, `dea_status`, `dea_results`
- [ ] 所有输出文件路径均为绝对路径或相对于 `output_dir` 的正确路径
- [ ] 每个样本子目录的产物齐全（align.log、normalization.log、dea.log）