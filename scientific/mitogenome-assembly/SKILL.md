---
name: mitogenome-assembly
description: >
  Use when assembling complete circular mitochondrial genomes from whole-genome
  sequencing reads using GetOrganelle. Covers seed preparation from closely
  related species, animal_mt template assembly, circularization validation,
  coverage QC via minimap2, and optional MITOS2 annotation. Also supports
  plant plastid/mitochondrial templates for non-model aquatic organisms.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [mitogenome, mitochondria, getorganelle, organelle-assembly, circular-genome, mitos2, animal-mt]
    related_skills: [phylogenetics, biopython, seaborn, matplotlib]
---

# Mitogenome Assembly: Complete Circular mtDNA (GetOrganelle)

## Overview

从全基因组测序（WGS）reads 中组装**完整环状线粒体基因组**。核心工具 **GetOrganelle**。

线粒体组装的难点不在组装本身，而在**提取**：线粒体拷贝数高（每细胞数百~数千），
在 WGS 中覆盖度远高于核基因组，但 reads 与核 reads 混在一起。GetOrganelle 的
解决思路：

```
种子序列（近缘蛋白）→ k-mer 提取细胞器 reads → SPAdes 多 k-mer 组装
→ BLAST 过滤 → 迭代延伸 → 首尾重叠检测（环化）
```

- 输入：WGS clean PE reads + 种子序列（近缘物种线粒体蛋白）
- 输出：环化 mitogenome FASTA（`*.circ.fasta`）+ 质控报告 + 注释（可选）

组装产物可直接进入 `phylogenetics` 建树（分子条形码 / 物种鉴定 / 系统发育）。

## When to Use

- 有 WGS（全基因组重测序）数据，需要组装目标物种的完整线粒体基因组
- 水生非模式物种（鱼、贝、虾蟹、软体动物等）的 mitogenome 组装
- 需要为下游系统发育/分子条形码准备完整环状序列
- 植物叶绿体/线粒体组装（使用对应模板，见「扩展：叶绿体组装」）

**不适用于：**
- 细胞核基因组组装（使用 de novo 基因组组装工具，不在本技能范围）
- 仅长读段无 Illumina 数据（GetOrganelle 依赖 Illumina reads 为主）
- 已有完整 mitogenome，仅需注释（直接使用 MITOS2，跳过组装）
- 宏条形码/环境 DNA 物种鉴定（使用 `metagenomics`）

## Installation

```bash
mamba create -n organelle -y \
  -c bioconda -c conda-forge \
  getorganelle minimap2 samtools
mamba activate organelle

# 验证
get_organelle_from_reads.py -h | head -5

# Bandage（可选，可视化组装图，人工检查环状结构时使用）
# mamba install -n organelle -y -c bioconda bandage
```

## Input

### 必需输入

| 参数 | 说明 |
|------|------|
| `input_r1` | WGS clean R1 FASTQ.gz（fastp 质控后） |
| `input_r2` | WGS clean R2 FASTQ.gz |
| `seed` | 种子序列 FASTA（近缘物种线粒体蛋白，见下） |
| `output_dir` | 输出目录 |

### 可选参数（含推荐默认值）

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `template` | `animal_mt` | 组装模板：`animal_mt`（动物线粒体）/ `embplant_mt`（植物线粒体）/ `embplant_pt`（叶绿体）/ `fungi_mt` |
| `rounds` | `15` | 延伸轮数（`-R`）；低覆盖或困难样本加至 20-30 |
| `kmers` | `21,45,65,85,105` | k-mer 列表（`-k`）；reads ≤100 bp 时改为 `21,45,65,85` |
| `threads` | `8` | CPU 线程数（`-t`） |
| `genome_size` | 无 | 近缘物种 mitogenome 大小估计（动物通常 15-20 kb），辅助完整性判断 |

### 种子序列设计（成败关键）

| 种子类型 | 推荐度 | 说明 |
|---------|--------|------|
| **近缘物种 13 个 PCG 蛋白序列**（COX1-3/CYTB/ND1-6/ND4L/ATP6/ATP8） | ⭐ 首选 | 蛋白比核酸跨物种更保守，read 提取准确（GetOrganelle 官方推荐） |
| 近缘物种完整 mitogenome（核酸） | 可用 | 同属/同科效果最佳 |
| 单一 COI 片段 | 不推荐 | 过于保守，易拉入核基因组线粒体假基因（NUMTs） |

## Output

```
{output_dir}/
├── GetOrganelle_*_assembly_graph.gfa   ← 组装图（Bandage 可打开）
├── GetOrganelle_*.graph1.path.fasta    ← 主路径 contig（线性）
├── GetOrganelle_*.circ.fasta           ← ★ 环化基因组（完整性标志）
├── GetOrganelle_*_seed_used.fasta      ← 实际使用的种子
├── config.txt                          ← 完整参数记录（可复现）
├── coverage/{sample}_depth.tsv         ← 逐位点覆盖深度（本技能生成）
└── annotation/                         ← MITOS2 注释产物（可选步骤）
```

## One-Shot Recipe

### Step 1: 种子准备（NCBI 下载近缘物种线粒体蛋白）

```python
from Bio import Entrez, SeqIO

Entrez.email = "user@example.com"  # 替换为有效邮箱

# 示例：下载近缘物种（同属/同科）的线粒体蛋白序列
# 用物种名检索 Nucleotide/Protein 库中的 mitogenome 注释蛋白
handle = Entrez.efetch(
    db="protein", id="{protein_accessions}",  # 如 COX1/CYTB/ND1-6 等 13 个 PCG 的 accession
    rettype="fasta", retmode="text"
)
records = list(SeqIO.parse(handle, "fasta"))
SeqIO.write(records, "seed.fasta", "fasta")
print(f"种子序列: {len(records)} 条蛋白")
```

> 种子获取的替代方式：直接下载近缘物种完整 mitogenome（GenBank），
> 提取其 CDS 蛋白序列（biopython 技能有 GFF+FASTA 提取 CDS 的示例）。

### Step 2: 运行 GetOrganelle（核心命令）

```bash
get_organelle_from_reads.py \
  -1 {input_r1} \
  -2 {input_r2} \
  -o {output_dir} \
  -s {seed} \
  -F {template} \
  -R {rounds} \
  -k {kmers} \
  -t {threads}
```

**参数说明**：

| 参数 | 设计理由 |
|------|---------|
| `-F animal_mt` | 动物线粒体模板，内置推荐的 k-mer、延伸策略与细胞器特异性过滤参数 |
| `-R 15` | 15 轮延伸覆盖常规数据；每轮用新提取的 reads 延长 contig 两端 |
| `-k 21,45,65,85,105` | 多 k-mer 覆盖组装层次；k 上限必须小于 reads 长度 |
| `-s` 蛋白种子 | 蛋白种子按翻译比对提取 reads，跨物种保守性强 |

### Step 3: 闭环验证（完整性判定）

```bash
# 1. circ 文件存在 = 首尾重叠被检测并闭合（组装完整）
ls -lh {output_dir}/GetOrganelle_*.circ.fasta

# 2. 若只有线性路径（graph1.path.fasta），提取首尾各 50 bp 供人工比对闭环：
#    （首尾存在 ≥5 bp 重叠即可手动环化）
awk 'BEGIN{RS=">"} NR>1 {gsub(/[^ACGTNacgtn]/,""); if(length($0)>0){print "length: " length($0); print "head: " substr($0,1,50); print "tail: " substr($0,length($0)-49,50)}}' {output_dir}/GetOrganelle_*.graph1.path.fasta
#    b) 或使用 Bandage 打开 assembly_graph.gfa 人工检查环状结构

# 3. 记录组装长度（与近缘物种对比，动物通常 15-20 kb）
grep -v "^>" {output_dir}/GetOrganelle_*.circ.fasta | tr -d '\n' | wc -c
```

### Step 4: 覆盖度验证（minimap2 + 逐位点深度）

```bash
# 全部 reads 比对回组装结果
minimap2 -ax sr -t {threads} \
  {output_dir}/GetOrganelle_*.circ.fasta \
  {input_r1} {input_r2} | \
samtools sort -o {output_dir}/coverage/mapped.bam
samtools index {output_dir}/coverage/mapped.bam

# 逐位点深度
samtools depth -a {output_dir}/coverage/mapped.bam > {output_dir}/coverage/{sample}_depth.tsv

# 平均深度（应 ≥100x 且均匀）
awk '{sum+=$3; n++} END {print "平均深度:", sum/n, "位点数:", n}' {output_dir}/coverage/{sample}_depth.tsv

# 末端深度检查（前/后 200 bp 深度不应骤降——骤降提示未环化或嵌合）
head -200 {output_dir}/coverage/{sample}_depth.tsv | awk '{sum+=$3; n++} END {print "5'端平均:", sum/n}'
tail -200 {output_dir}/coverage/{sample}_depth.tsv | awk '{sum+=$3; n++} END {print "3'端平均:", sum/n}'
```

### Step 5: 注释（MITOS2，可选）

动物线粒体标准基因集：**13 PCG + 2 rRNA + 22 tRNA = 37 基因**。

```bash
# MITOS2 在线服务（推荐）：https://mitos2.bioinf.uni-leipzig.de/
# 上传 circ.fasta，选择 "Metazoa" 遗传密码，在线提交获取 GFF/GenBank 注释
# 本地替代（旧版 MITOS 或）：
# 1. PCG 注释：与近缘物种 PCG 做 tblastn 比对定位 CDS
# 2. tRNA 注释：tRNAscan-SE 交叉验证
tRNAscan-SE {output_dir}/GetOrganelle_*.circ.fasta -o {output_dir}/annotation/tRNA.txt
```

> 注释完成后核对：37 基因齐全、无提前终止密码子、AT 含量与近缘物种接近
> （动物通常 55-70%，显著偏离提示污染或组装错误）。

### Step 6: 可视化与下游

```python
# 覆盖度分布图（检查均匀性，出版级样式见 seaborn 技能）
import polars as pl
import seaborn as sns
import matplotlib.pyplot as plt

depth = pl.read_csv("coverage/{sample}_depth.tsv", separator="\t",
                    has_header=False, new_columns=["contig", "pos", "depth"])
fig, ax = plt.subplots(figsize=(10, 4))
sns.lineplot(data=depth.to_pandas(), x="pos", y="depth", ax=ax, linewidth=0.8)
ax.axhline(depth["depth"].mean(), ls="--", color="red", lw=0.8, label="mean")
ax.set_xlabel("Position (bp)")
ax.set_ylabel("Coverage depth")
ax.legend(frameon=False)
sns.despine()
fig.savefig("coverage_plot.pdf", bbox_inches="tight")
```

> 环状基因图可用 CGView；多物种 mitogenome 比对后衔接 `phylogenetics`
> 技能进行建树（物种鉴定 / 系统发育 / 隐蔽种分析）。

## 扩展：叶绿体组装（embplant_pt）

GetOrganelle 原生支持叶绿体（质体）组装，仅需更换模板与种子：

```bash
get_organelle_from_reads.py \
  -1 {input_r1} -2 {input_r2} \
  -o {output_dir_pt} \
  -s {plastid_seed.fasta} \     # 近缘物种叶绿体蛋白（rbcL/matK 等）
  -F embplant_pt \              # 叶绿体模板
  -R 15 -k 21,45,65,85,105 -t {threads}
```

> 叶绿体结构含 IR（反向重复）区，`circ.fasta` 的环化判断与动物线粒体相同；
> 注释标准为植物叶绿体基因集（~80 PCG + 4 rRNA + ~30 tRNA），使用 GeSeq 或 CPGAVAS2。

## Execution Protocol

GetOrganelle 典型运行 1-6 小时（视数据量与延伸轮数），使用以下四阶段流程。

### Phase 1: 后台启动

```bash
nohup get_organelle_from_reads.py \
  -1 {input_r1} -2 {input_r2} \
  -o {output_dir} \
  -s {seed} -F {template} -R {rounds} -k {kmers} -t {threads} \
  > {output_dir}/organelle_run.log 2>&1 &

echo $! > {output_dir}/organelle.pid
```

### Phase 2: 轮询检测

每隔 10 分钟检查进程状态：

```bash
PID=$(cat {output_dir}/organelle.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/organelle_run.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. 环化基因组存在且长度合理
ls -lh {output_dir}/GetOrganelle_*.circ.fasta
grep -v "^>" {output_dir}/GetOrganelle_*.circ.fasta | tr -d '\n' | wc -c

# 2. 组装图与配置存在
ls -lh {output_dir}/GetOrganelle_*_assembly_graph.gfa {output_dir}/config.txt

# 3. 覆盖度验证（Step 4 命令），平均深度 ≥100x
```

### Phase 4: 向用户汇报

成功时：

```
✅ 线粒体基因组组装完成
- 工具: GetOrganelle (template={template}, R={rounds})
- 环化: 成功（{circ_path}，长度 {length} bp）
- 覆盖度: {mean_depth}x（5'端 {depth5}x / 3'端 {depth3}x，均匀）
- 状态: PASS
下一步: 可进行 MITOS2 注释，或与多物种比对后衔接 phylogenetics 建树。
```

失败时：

```
❌ 线粒体组装未环化/失败
- 错误信息: [从 organelle_run.log 提取最后 5 行]
- 产物: 仅有线性路径（graph1.path.fasta）
- 建议: [根据 Common Pitfalls 给出修复建议]
```

## Common Pitfalls

1. **种子特异性不足** → 拉入核基因组假基因（NUMTs）、产出嵌合 contig。
   换近缘物种 13 PCG **蛋白**种子；不要用单一 COI；确认种子物种与目标物种亲缘度（同科/同属）
2. **无法环化（无 circ.fasta）** → ① 增加 `-R` 至 20-30；② 换更近缘的种子；
   ③ Bandage 打开组装图人工检查环状结构；④ 检查 reads 数据量是否充足
3. **末端覆盖度骤降** → 组装不完整或嵌合污染。检查种子特异性（见 #1）；
   若线性 contig 两端能人工闭环（>5 bp 重叠），补平后重新验证
4. **k-mer 超过读长** → reads 为 100 bp 时 `-k 21,45,65,85,105` 中 105 无效，
   改为 `21,45,65,85`（k 上限必须小于读长）
5. **内存不足（OOM）** → SPAdes 多 k-mer 内存消耗大：减少 k-mer 档数（3 档）、
   降低 `-t` 峰值并行；植物大型细胞器基因组（>150 kb）建议 ≥32 GB 内存
6. **贝类/软体动物重复区** → 部分贝类 mitogenome 含串联重复区，环化失败：
   调整 k-mer 组合、增加 `-R`，或补充长读段混合组装（GetOrganelle 支持）
7. **输入含接头污染** → 组装产生低质量 k-mer 路径。务必使用 fastp 质控后的
   clean reads 作为输入
8. **遗传密码错误** → 注释时动物选择 Metazoa 遗传密码（部分无脊椎动物存在
   密码变异，注释前确认目标物种的密码子表）

## Verification Checklist

- [ ] `GetOrganelle_*.circ.fasta` 存在（环化成功）且长度与近缘物种一致（动物 15-20 kb）
- [ ] `config.txt` 记录完整参数（可复现）
- [ ] 平均覆盖深度 ≥100x 且 5'/3' 末端无骤降
- [ ] 注释后 37 基因齐全（13 PCG + 2 rRNA + 22 tRNA），无提前终止密码子
- [ ] AT 含量与近缘物种接近（动物 55-70%）
- [ ] 种子来源物种与亲缘度已记录
- [ ] 覆盖度分布图已生成并检查均匀性
- [ ] 组装序列已准备就绪（可衔接 phylogenetics 或提交 NCBI）
