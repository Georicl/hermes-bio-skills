---
name: dna-seq-cq
description: Use when performing sex-specific region analysis using CQ (Chromosome Quotient) method. Requires female and male sorted BAM files. Outputs filtered CQ results and interactive visualization reports.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [dna-seq, cq-analysis, sex-specific, chromosome-quotient, gender]
    related_skills: [dna-seq, dna-seq-align]
---

# DNA-seq Optional: Sex-Specific Region Analysis (CQ Tools)

## Overview

DNA-seq 流程的可选步骤，使用 **CQ (Chromosome Quotient)** 方法计算性别特异区域。

基于雌雄样本的比对数据，通过窗口化覆盖度分析和 CPM 标准化，识别性别特异性基因组区域（如 Y 染色体特异区、X 染色体失活区等）。

**核心原理：**
- 将基因组划分为滑动窗口
- 计算每个窗口的 CPM (Counts Per Million) 标准化覆盖度
- 计算 CQ 值 = Female_CPM / Male_CPM
- 过滤低覆盖噪声，识别显著差异区域

**输出：**
- 过滤后的 CQ 结果 TSV 文件
- 染色体长度信息
- 静态分布图 (PNG/PDF)
- 交互式 HTML 报告（支持缩放和悬停详情）

## When to Use

- 需要鉴定物种的性别特异区域（如 Y/W 染色体区域）
- 已有雌雄配对的 sorted BAM 文件
- 研究性染色体进化或剂量补偿机制
- 验证性别决定区域的完整性

**不适用于：**
- 单一样本或缺少雌雄配对数据
- RNA-seq 数据（应使用表达量分析方法）
- 已有明确的性别特异区域注释，只需验证

## Data Bus: sample_info.csv

`sample_info.csv` 位于 `output_dir/` 根目录。

CQ 分析步骤追加以下列：

| 列名 | 说明 |
|------|------|
| `cq_result` | 过滤后的 CQ 结果文件路径 (F_M_CQ.filter.tsv) |
| `chrom_length` | 染色体长度文件路径 (chromosome_length.tsv) |
| `cq_plot_png` | 静态分布图路径 (CQ_distribution.png) |
| `cq_plot_html` | 交互式 HTML 报告路径 (CQ_distribution.html) |
| `cq_genes_tsv` | CQ 特异区域内的基因列表 (CQ_specific_genes.tsv，仅在提供 GFF3 时生成) |
| `cq_status` | PASS / WARN / FAIL |

## Input

### 必需输入

| 参数 | 说明 |
|------|------|
| `female_bam` | 雌性样本排序后 BAM 文件路径 |
| `male_bam` | 雄性样本排序后 BAM 文件路径 |
| `genome` | 参考基因组 FASTA 文件路径 |
| `output_dir` | 输出根目录 |

### 可选参数

| 参数 | 说明 | 默认值 |
|------|------|--------|
| `cq_value` | CQ 过滤阈值 (Female_CPM / Male_CPM)，低于此值的窗口被保留 | 0.2 |
| `threshold` | 雄性 CPM 过滤阈值，M_CPM ≤ 此值的窗口被过滤以排除低覆盖噪声 | 0 |
| `parallel` | 并行处理设置：1=串行，2=并行（多进程计算覆盖度） | 2 |
| `windows_size` | 窗口大小 (bp) | 1000 |
| `step_size` | 滑动步长 (bp) | 500 |
| `threads` | CPU 线程数(最大为2) | 2 |
| `gff3` | GFF3 基因注释文件路径（可选，用于提取 CQ 特异区域内的基因） | 无 |

## Output

### 目录结构

```
output_dir/
├── sample_info.csv                    ← 数据总线（根目录）
├── cq/
│   ├── CQ.log                         ← 执行日志
│   ├── chromosome_windows.tsv         ← 生成的基因组窗口 (BED 格式)
│   ├── chromosome_length.tsv          ← 染色体长度信息
│   ├── F_M_CQ.filter.tsv              ← 过滤后的 CQ 结果
│   ├── CQ_distribution.png            ← 静态分布图
│   ├── CQ_distribution.html           ← 交互式 HTML 报告
│   └── CQ_specific_genes.tsv          ← CQ 特异区域内的基因列表（提供 GFF3 时生成）
└── ...
```

### sample_info.csv 示例（CQ 分析完成后）

```csv
sample_name,bam_data,align_rate,align_status,cq_result,chrom_length,cq_plot_png,cq_plot_html,cq_status
female,/data/align/female_sorted.bam,0.98,PASS,/data/cq/F_M_CQ.filter.tsv,/data/cq/chromosome_length.tsv,/data/cq/CQ_distribution.png,/data/cq/CQ_distribution.html,PASS
```

### F_M_CQ.filter.tsv 文件格式

```tsv
chrom	start	end	F_CPM	M_CPM	CQ
chr1	0	1000	45.2	48.1	0.94
chr1	500	1500	42.8	46.5	0.92
chrY	0	1000	0.5	85.3	0.006
...
```

**字段说明：**
- `chrom`: 染色体名称
- `start`, `end`: 窗口起止位置
- `F_CPM`: 雌性样本 CPM 值
- `M_CPM`: 雄性样本 CPM 值
- `CQ`: CQ 比值 (F_CPM / M_CPM)

## One-Shot Recipe

### 完整 CQ 分析流程

#### 步骤 1: CQ 分析（计算 + 过滤）

```bash
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq \
  --cq-value {cq_value} \
  --threshold {threshold} \
  --parallel {parallel} \
  --windows-size {windows_size} \
  --step-size {step_size}
```

**示例命令：**

```bash
cq-tools cq \
  --fasta /data/genome/hg38.fa \
  --f-bam /data/align/female_sorted.bam \
  --m-bam /data/align/male_sorted.bam \
  --output-dir ./results/cq \
  --cq-value 0.3 \
  --threshold 0 \
  --parallel 2 \
  --windows-size 1000 \
  --step-size 500
```

#### 步骤 2: 可视化（生成图表）

```bash
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.png \
  --html
```

**生成 PDF 高分辨率版本：**

```bash
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.pdf \
  --pdf
```

#### 步骤 3: GFF3 基因注释解读（可选）

如果提供了 GFF3 注释文件，可以提取位于 CQ 特异区域内的基因：

```bash
python extract_cq_genes.py \
    --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
    --gff3 {gff3_file} \
    --output {output_dir}/cq/CQ_specific_genes.tsv
```

**示例命令：**

```bash
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/CQ_specific_genes.tsv
```

## Execution Protocol

当基因组较大（如哺乳动物）或使用 `--parallel 2` 时，cq-tools 运行时间可能超过 5 分钟，使用以下流程：

### Phase 1: 后台启动

```bash
nohup cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq \
  --cq-value {cq_value} \
  --threshold {threshold} \
  --parallel {parallel} \
  --windows-size {windows_size} \
  --step-size {step_size} \
  > {output_dir}/cq/CQ_run.log 2>&1 &

echo $! > {output_dir}/cq/cq.pid
```

### Phase 2: 轮询检测

每隔 3-5 分钟检查进程状态：

```bash
PID=$(cat {output_dir}/cq/cq.pid)
if kill -0 $PID 2>/dev/null; then
  echo "Still running (PID: $PID)"
  tail -3 {output_dir}/cq/CQ_run.log
else
  echo "Process completed"
fi
```

### Phase 3: 产物验证

进程结束后，**立即**执行（不可跳过）：

```bash
# 1. CQ 结果文件存在且非空
ls -lh {output_dir}/cq/F_M_CQ.filter.tsv

# 2. 结果行数检查（> 100 行为佳）
wc -l {output_dir}/cq/F_M_CQ.filter.tsv

# 3. 染色体长度文件存在
ls -lh {output_dir}/cq/chromosome_length.tsv

# 4. 继续执行可视化（cq-tools plot）
cq-tools plot \
  --cq-result {output_dir}/cq/F_M_CQ.filter.tsv \
  --chrom-length {output_dir}/cq/chromosome_length.tsv \
  --output {output_dir}/cq/CQ_distribution.png \
  --html

# 5. 验证图表生成
ls -lh {output_dir}/cq/CQ_distribution.png
ls -lh {output_dir}/cq/CQ_distribution.html
```

验证通过后，更新 `sample_info.csv`（追加 `cq_result`、`chrom_length`、`cq_plot_png`、`cq_plot_html`、`cq_status`）。

### Phase 4: 向用户汇报

**必须**主动向用户输出结构化汇报：

成功时：
```
✅ CQ 分析完成
- 工具: cq-tools
- 窗口参数: size={windows_size}, step={step_size}
- CQ 结果: F_M_CQ.filter.tsv ({n_rows} 行)
- 图表: CQ_distribution.png, CQ_distribution.html
- 基因注释: {CQ_specific_genes.tsv 或 "未提供 GFF3"}
- sample_info.csv 已更新
```

失败时：
```
❌ CQ 分析失败
- 错误信息: [从 CQ_run.log 提取最后 5 行]
- 建议: [根据 Common Pitfalls 给出修复建议，如检查 BAM 索引、内存等]
```

---

## CPM 计算原理

为确保不同测序深度的样本间覆盖度可比，脚本对每个窗口的 reads 数进行 **CPM (Counts Per Million)** 标准化。

**公式：**

$$CPM = \frac{\text{Reads in Window}}{\text{Total Mapped Reads in Sample}} \times 1,000,000$$

- **Total Mapped Reads**: 使用 `samtools view -c -F 4` 统计 BAM 文件中所有比对上的 reads
- **Scaling Factor**: 结果乘以 $10^6$，表示每百万比对 reads 中的 reads 数

## CQ Status 判定规则

| 条件 | cq_status |
|------|------------|
| F_M_CQ.filter.tsv 存在且行数 > 100 | `PASS` |
| F_M_CQ.filter.tsv 存在但行数 ≤ 100（极少特异区域） | `WARN` |
| F_M_CQ.filter.tsv 不存在或为空 | `FAIL` |
| PNG 和 HTML 图表均成功生成 | `PASS`（额外检查） |

## Common Pitfalls

1. **BAM 文件未排序或未建立索引** → CQ tools 要求坐标排序的 BAM，运行前确保已执行 `samtools sort` 和 `samtools index`
2. **雌雄样本标签混淆** → 务必确认 `--f-bam` 是雌性，`--m-bam` 是雄性，否则 CQ 值会颠倒
3. **窗口大小与步长设置不合理** → 
   - 小基因组（如昆虫）：建议 `--windows-size 500 --step-size 250`
   - 大基因组（如哺乳动物）：建议 `--windows-size 1000 --step-size 500`
4. **CQ 阈值过于严格** → `--cq-value 0.3` 适合大多数情况，若物种性染色体分化不明显可调整为 0.5
5. **低覆盖噪声干扰** → 适当提高 `--threshold`（如设为 5 或 10）可过滤低质量窗口
6. **并行模式内存不足** → 大基因组使用 `--parallel 2` 时确保有足够内存，否则改用 `--parallel 1`
7. **参考基因组版本不一致** → 确保 BAM 和 FASTA 使用相同版本的参考基因组
8. **HTML 报告无法打开** → 检查浏览器是否允许加载本地 JavaScript，或使用 `python -m http.server` 启动本地服务器查看

## Verification Checklist

- [ ] `sample_info.csv` 存在且含该样本 `cq_result`、`chrom_length`、`cq_plot_png`、`cq_plot_html`、`cq_status`
- [ ] `F_M_CQ.filter.tsv` 存在且包含有效数据行（> 100 行为佳）
- [ ] `chromosome_length.tsv` 存在且包含所有染色体信息
- [ ] `CQ_distribution.png` 和 `CQ_distribution.html` 均已生成
- [ ] HTML 报告可在浏览器中正常打开并交互（缩放、悬停显示详情）
- [ ] CQ 值分布合理：常染色体接近 1.0，性染色体特异区显著偏离
- [ ] 日志文件 `CQ.log` 无报错信息

## Advanced Usage

### 自定义窗口参数

对于特定研究需求，可以调整窗口大小和步长：

```bash
# 高分辨率分析（小窗口）
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq_hires \
  --windows-size 500 \
  --step-size 100

# 快速概览（大窗口）
cq-tools cq \
  --fasta {genome} \
  --f-bam {female_bam} \
  --m-bam {male_bam} \
  --output-dir {output_dir}/cq_lowres \
  --windows-size 5000 \
  --step-size 2500
```

### 批量分析多个物种

```bash
for species in species1 species2 species3; do
  cq-tools cq \
    --fasta /data/genome/${species}.fa \
    --f-bam /data/align/${species}_female_sorted.bam \
    --m-bam /data/align/${species}_male_sorted.bam \
    --output-dir ./results/${species}/cq \
    --parallel 2
done
```

### 提取特定染色体的 CQ 结果

```python
import pandas as pd

# 读取 CQ 结果
cq_df = pd.read_csv('F_M_CQ.filter.tsv', sep='\t')

# 提取 Y 染色体特异区域（CQ < 0.1）
y_specific = cq_df[(cq_df['chrom'] == 'chrY') & (cq_df['CQ'] < 0.1)]

# 保存结果
y_specific.to_csv('Y_chromosome_specific_regions.tsv', sep='\t', index=False)
print(f"Found {len(y_specific)} Y-specific windows")
```

### GFF3 基因注释解读脚本

以下 Python 脚本可以从 GFF3 文件中提取位于 CQ 特异区域内的基因：

```python
#!/usr/bin/env python3
"""
从 GFF3 文件中提取位于 CQ 特异区域内的基因
用法: python extract_cq_genes.py --cq-result <cq_tsv> --gff3 <gff3_file> --output <output_tsv>
"""

import argparse
import pandas as pd
import sys
from pathlib import Path


def parse_gff3(gff3_path):
    """解析 GFF3 文件，提取 gene 特征"""
    genes = []
    with open(gff3_path, 'r') as f:
        for line in f:
            if line.startswith('#'):
                continue
            fields = line.strip().split('\t')
            if len(fields) < 9:
                continue
            
            chrom, source, feature_type, start, end, score, strand, phase, attributes = fields
            
            # 只提取 gene 类型的特征
            if feature_type.lower() != 'gene':
                continue
            
            # 解析属性字段，提取 Gene ID 和 Name
            attr_dict = {}
            for attr in attributes.split(';'):
                if '=' in attr:
                    key, value = attr.split('=', 1)
                    attr_dict[key] = value
            
            gene_id = attr_dict.get('ID', attr_dict.get('gene_id', 'unknown'))
            gene_name = attr_dict.get('Name', attr_dict.get('gene_name', gene_id))
            
            genes.append({
                'chrom': chrom,
                'start': int(start),
                'end': int(end),
                'strand': strand,
                'gene_id': gene_id,
                'gene_name': gene_name,
                'source': source
            })
    
    return pd.DataFrame(genes)


def find_overlaps(cq_df, genes_df):
    """查找 CQ 区域与基因的交集"""
    overlaps = []
    
    for _, cq_row in cq_df.iterrows():
        cq_chrom = cq_row['chrom']
        cq_start = cq_row['start']
        cq_end = cq_row['end']
        cq_value = cq_row['CQ']
        f_cpm = cq_row['F_CPM']
        m_cpm = cq_row['M_CPM']
        
        # 查找与该 CQ 窗口重叠的基因
        gene_matches = genes_df[
            (genes_df['chrom'] == cq_chrom) &
            (genes_df['start'] <= cq_end) &
            (genes_df['end'] >= cq_start)
        ]
        
        for _, gene_row in gene_matches.iterrows():
            # 计算重叠区域
            overlap_start = max(cq_start, gene_row['start'])
            overlap_end = min(cq_end, gene_row['end'])
            overlap_length = overlap_end - overlap_start + 1
            gene_length = gene_row['end'] - gene_row['start'] + 1
            overlap_ratio = overlap_length / gene_length if gene_length > 0 else 0
            
            overlaps.append({
                'cq_chrom': cq_chrom,
                'cq_start': cq_start,
                'cq_end': cq_end,
                'cq_value': cq_value,
                'f_cpm': f_cpm,
                'm_cpm': m_cpm,
                'gene_chrom': gene_row['chrom'],
                'gene_start': gene_row['start'],
                'gene_end': gene_row['end'],
                'gene_strand': gene_row['strand'],
                'gene_id': gene_row['gene_id'],
                'gene_name': gene_row['gene_name'],
                'overlap_start': overlap_start,
                'overlap_end': overlap_end,
                'overlap_length': overlap_length,
                'gene_length': gene_length,
                'overlap_ratio': round(overlap_ratio, 4),
                'source': gene_row['source']
            })
    
    return pd.DataFrame(overlaps)


def main():
    parser = argparse.ArgumentParser(description='Extract genes within CQ-specific regions from GFF3')
    parser.add_argument('--cq-result', required=True, help='Path to F_M_CQ.filter.tsv')
    parser.add_argument('--gff3', required=True, help='Path to GFF3 annotation file')
    parser.add_argument('--output', required=True, help='Output TSV file path')
    parser.add_argument('--min-overlap-ratio', type=float, default=0.0, 
                        help='Minimum overlap ratio to keep a gene (0-1, default: 0.0)')
    
    args = parser.parse_args()
    
    # 检查输入文件
    cq_path = Path(args.cq_result)
    gff3_path = Path(args.gff3)
    
    if not cq_path.exists():
        print(f"Error: CQ result file not found: {cq_path}", file=sys.stderr)
        sys.exit(1)
    
    if not gff3_path.exists():
        print(f"Error: GFF3 file not found: {gff3_path}", file=sys.stderr)
        sys.exit(1)
    
    # 读取 CQ 结果
    print(f"Loading CQ results from {cq_path}...")
    cq_df = pd.read_csv(cq_path, sep='\t')
    print(f"Loaded {len(cq_df)} CQ windows")
    
    # 解析 GFF3
    print(f"Parsing GFF3 file from {gff3_path}...")
    genes_df = parse_gff3(gff3_path)
    print(f"Found {len(genes_df)} genes in GFF3")
    
    # 查找交集
    print("Finding overlaps between CQ regions and genes...")
    overlaps_df = find_overlaps(cq_df, genes_df)
    print(f"Found {len(overlaps_df)} gene-CQ overlaps")
    
    # 过滤最小重叠比例
    if args.min_overlap_ratio > 0:
        overlaps_df = overlaps_df[overlaps_df['overlap_ratio'] >= args.min_overlap_ratio]
        print(f"After filtering (min overlap ratio={args.min_overlap_ratio}): {len(overlaps_df)} genes")
    
    # 去重（同一基因可能与多个 CQ 窗口重叠）
    unique_genes = overlaps_df.drop_duplicates(subset=['gene_id'])
    print(f"Unique genes in CQ-specific regions: {len(unique_genes)}")
    
    # 保存结果
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    overlaps_df.to_csv(output_path, sep='\t', index=False)
    print(f"Results saved to {output_path}")
    
    # 统计摘要
    if len(overlaps_df) > 0:
        print("\n=== Summary ===")
        print(f"Total overlaps: {len(overlaps_df)}")
        print(f"Unique genes: {len(unique_genes)}")
        print(f"Chromosomes involved: {overlaps_df['cq_chrom'].nunique()}")
        print(f"Average overlap ratio: {overlaps_df['overlap_ratio'].mean():.4f}")
        
        # 按 CQ 值分组统计
        low_cq = overlaps_df[overlaps_df['cq_value'] < 0.1]
        mid_cq = overlaps_df[(overlaps_df['cq_value'] >= 0.1) & (overlaps_df['cq_value'] < 0.5)]
        high_cq = overlaps_df[overlaps_df['cq_value'] >= 0.5]
        
        print(f"\nGenes by CQ range:")
        print(f"  CQ < 0.1 (male-specific): {len(low_cq)} overlaps, {low_cq['gene_id'].nunique()} unique genes")
        print(f"  0.1 ≤ CQ < 0.5: {len(mid_cq)} overlaps, {mid_cq['gene_id'].nunique()} unique genes")
        print(f"  CQ ≥ 0.5: {len(high_cq)} overlaps, {high_cq['gene_id'].nunique()} unique genes")


if __name__ == '__main__':
    main()
```

**输出文件格式 (CQ_specific_genes.tsv)：**

```tsv
cq_chrom	cq_start	cq_end	cq_value	f_cpm	m_cpm	gene_chrom	gene_start	gene_end	gene_strand	gene_id	gene_name	overlap_start	overlap_end	overlap_length	gene_length	overlap_ratio	source
chrY	0	1000	0.006	0.5	85.3	chrY	100	900	+	gene_001	Y_gene_1	100	900	801	801	1.0	ensembl
chrY	500	1500	0.008	0.6	75.2	chrY	1200	2000	-	gene_002	Y_gene_2	1200	1500	301	801	0.376	ensembl
...
```

**字段说明：**
- `cq_*`: CQ 窗口的坐标和数值
- `gene_*`: 基因的坐标、ID、名称和链方向
- `overlap_*`: 重叠区域的详细信息
- `overlap_ratio`: 重叠长度占基因总长度的比例 (0-1)

**高级用法：**

```bash
# 只保留完全包含在 CQ 区域内的基因（重叠比例 ≥ 0.9）
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/CQ_specific_genes_high_confidence.tsv \
    --min-overlap-ratio 0.9

# 提取雄性特异区域内的基因（CQ < 0.1）
python extract_cq_genes.py \
    --cq-result ./results/cq/F_M_CQ.filter.tsv \
    --gff3 /data/annotation/genome.gff3 \
    --output ./results/cq/Male_specific_genes.tsv

# 后续筛选雄性特异基因
awk '$4 < 0.1' ./results/cq/Male_specific_genes.tsv > ./results/cq/Male_specific_only.tsv
```
