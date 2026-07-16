---
name: biopython
description: >
  Use when reading, writing, or analyzing biological sequence data (FASTA, GenBank, GFF, FastQ)
  with BioPython. Covers SeqIO parsing, NCBI Entrez queries, BLAST homology search,
  sequence alignment, GC content, and codon usage. Especially useful for annotating
  non-model aquatic organisms by searching homologs in zebrafish/medaka databases.
version: 1.0.0
author: Yang Xiang
license: MIT
metadata:
  hermes:
    tags: [biopython, sequence, fasta, genbank, ncbi, blast, aquatic-genomics]
    related_skills: [pysam, phylogenetics, bulk-rnaseq, scikit-bio]
---

# BioPython: 生物序列数据处理与同源搜索

## Overview

BioPython 是 Python 生态中最成熟的生物信息学基础库，提供序列读写（SeqIO）、
NCBI 数据库检索（Entrez）、同源比对（BLAST）、多序列比对（Align）以及序列特征
计算（GC 含量、密码子使用偏好）等核心功能。

在水产非模式生物研究中，BioPython 承担关键的"桥梁"角色：当目标物种缺乏参考基因组
或标准基因注释时，可通过 BLAST 将 de novo 组装的转录本与斑马鱼（Danio rerio）、
青鳉（Oryzias latipes）等近缘模式生物的蛋白质/核酸数据库进行同源比对，实现基因
功能注释的初步推断。

## When to Use

- 需要解析、转换或过滤 FASTA / FastQ / GenBank / GFF 格式的序列文件
- 需要通过 NCBI Entrez 批量下载序列或检索物种分类信息
- 需要对非模式水产物种的转录本进行 BLAST 同源搜索（本地或远程）
- 需要计算序列的 GC 含量、分子量、密码子使用频率等基本特征
- 需要进行双序列或多序列比对（pairwise / MSA）
- 需要将 GFF 注释与 FASTA 序列联合分析，提取 CDS 区域

**不适用于：**
- 高通量测序数据的比对与变异检测（使用 pysam）
- 差异表达分析（使用 pydeseq2）
- 系统发育树构建（使用 phylogenetics / scikit-bio）
- 蛋白质结构预测（需要 AlphaFold / PyMOL 等专用工具）

## Installation

```bash
# 推荐使用 pip 安装
pip install biopython

# 或通过 conda 安装（bioconda 频道）
conda install -c conda-forge -c bioconda biopython

# 验证安装
python -c "import Bio; print(Bio.__version__)"
```

如需使用本地 BLAST，还需安装 NCBI BLAST+ 命令行工具：

```bash
# macOS
brew install blast

# Ubuntu/Debian
sudo apt-get install ncbi-blast+

# 或通过 conda
conda install -c bioconda blast
```

## Workflow

### Step 1. 序列读写（SeqIO）

SeqIO 是 BioPython 的序列 I/O 核心接口，支持 20+ 种格式。

```python
from Bio import SeqIO

# 读取 FASTA 文件，逐条遍历序列
for record in SeqIO.parse("transcripts.fasta", "fasta"):
    # record.id: 序列标识符（> 后面的第一个空格前的内容）
    # record.seq: 序列对象
    # record.description: 完整描述行
    print(f">{record.id}  length={len(record.seq)}")

# 批量读取为列表（适合小文件）
records = list(SeqIO.parse("transcripts.fasta", "fasta"))
print(f"共读取 {len(records)} 条序列")

# 写入 FASTA（如过滤后输出）
filtered = [r for r in records if len(r.seq) >= 200]  # 过滤短序列
SeqIO.write(filtered, "filtered_transcripts.fasta", "fasta")

# 格式转换：GenBank -> FASTA
SeqIO.convert("annotation.gb", "genbank", "annotation.fasta", "fasta")

# 读取 GFF 注释文件（需要 BioPython >= 1.80 的 GFF 模块）
from Bio import SeqFeature
# 注意：GFF 解析推荐使用 gffutils 库辅助，BioPython 原生支持有限
```

### Step 2. NCBI Entrez 数据库检索

通过 Entrez 接口查询 NCBI 的核苷酸、蛋白质、分类学等数据库。

```python
from Bio import Entrez

# 必须设置邮箱，NCBI 要求所有 Entrez 请求携带联系方式
Entrez.email = "your_email@example.com"

# 查询斑马鱼（Danio rerio）相关基因信息
# 水产研究中常用：用模式生物数据库辅助注释非模式物种
handle = Entrez.esearch(
    db="nucleotide",
    term="Danio rerio[Organism] AND HSP70[Gene]",
    retmax=10  # 最多返回 10 条
)
search_results = Entrez.read(handle)
handle.close()
print(f"找到 {search_results['Count']} 条记录")
print(f"ID 列表: {search_results['IdList']}")

# 批量下载序列（根据 ID 列表）
if search_results["IdList"]:
    fetch_handle = Entrez.efetch(
        db="nucleotide",
        id=",".join(search_results["IdList"]),
        rettype="fasta",
        retmode="text"
    )
    # 保存到本地文件
    with open("zebrafish_hsp70.fasta", "w") as f:
        f.write(fetch_handle.read())
    fetch_handle.close()

# 查询物种分类信息（适用于鉴定水产物种的分类地位）
tax_handle = Entrez.esearch(db="taxonomy", term="Litopenaeus vannamei[Organism]")
tax_results = Entrez.read(tax_handle)
tax_handle.close()

if tax_results["IdList"]:
    info_handle = Entrez.efetch(db="taxonomy", id=tax_results["IdList"][0])
    tax_info = Entrez.read(info_handle)
    info_handle.close()
    # 输出分类层级
    for lineage in tax_info[0]["LineageEx"]:
        print(f"  {lineage['Rank']}: {lineage['ScientificName']}")
```

### Step 3. BLAST 同源搜索

对非模式水产物种的序列进行同源比对，是功能注释的核心步骤。

```python
from Bio.Blast import NCBIWWW, NCBIXML
from Bio import SeqIO

# ── 远程 BLAST（NCBI 服务器） ──
# 适用于少量序列的快速验证
query_record = next(SeqIO.parse("unknown_fish_transcript.fasta", "fasta"))

# 提交 BLAST 搜索（蛋白质数据库）
result_handle = NCBIWWW.qblast(
    program="blastx",        # 核酸 -> 蛋白质搜索
    database="nr",           # 非冗余蛋白数据库
    sequence=query_record.seq,
    expect=1e-10,            # E-value 阈值
    hitlist_size=10          # 返回 top 10 比对结果
)

# 解析 BLAST XML 结果
blast_records = NCBIXML.parse(result_handle)
for record in blast_records:
    for alignment in record.alignments:
        for hsp in alignment.hsps:
            print(f"Hit: {alignment.hit_def}")
            print(f"  E-value: {hsp.expect:.2e}")
            print(f"  Identity: {hsp.identities}/{hsp.align_length} "
                  f"({hsp.identities/hsp.align_length*100:.1f}%)")
            print(f"  Query range: {hsp.query_start}-{hsp.query_end}")
            break  # 只看每个比对的最佳 HSP
result_handle.close()

# ── 本地 BLAST（推荐用于批量分析） ──
# 1. 先构建本地数据库
# makeblastdb -in zebrafish_proteins.fasta -dbtype prot -out zebrafish_db

# 2. 使用 BioPython 调用本地 BLAST
from Bio.Blast.Applications import NcbiblastxCommandline

blastx_cmd = NcbiblastxCommandline(
    query="transcripts.fasta",
    db="zebrafish_db",
    outfmt=6,                # 制表符分隔的简洁格式
    out="blast_results.tsv",
    evalue=1e-5,
    num_threads=4,
    max_target_seqs=5
)
stdout, stderr = blastx_cmd()
print("本地 BLAST 完成")
```

### Step 4. 序列比对（Align）

```python
from Bio import Align
from Bio.Align import substitution_matrices

# 双序列比对（全局 Needleman-Wunsch）
aligner = Align.PairwiseAligner()
aligner.mode = "global"
# 使用 BLOSUM62 替换矩阵（蛋白质比对）
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10
aligner.extend_gap_score = -0.5

# 比对两条鱼类同源蛋白序列
alignments = aligner.align(protein_seq_1, protein_seq_2)
best = alignments[0]
print(f"比对得分: {best.score}")
print(best)
```

### Step 5. 序列特征计算（SeqUtils）

```python
from Bio.SeqUtils import gc_fraction, molecular_weight
from Bio.Seq import Seq

# 计算 GC 含量（水产物种 GC 含量差异较大，是基因组特征的重要指标）
seq = Seq("ATGCGTACGATCGATCGATCG")
gc = gc_fraction(seq)
print(f"GC 含量: {gc:.2%}")

# 计算分子量（用于蛋白质组学质量验证）
protein = Seq("MKWVTFISLLFLFSSAYS")
mw = molecular_weight(protein, seq_type="protein")
print(f"蛋白质分子量: {mw:.2f} Da")

# 密码子使用频率分析（水产物种密码子偏好与模式生物常有差异）
from collections import Counter

def codon_usage(seq_str):
    """计算密码子使用频率，适用于评估非模式物种的密码子偏好。"""
    codons = [seq_str[i:i+3] for i in range(0, len(seq_str) - 2, 3)]
    counts = Counter(codons)
    total = sum(counts.values())
    # 返回每个密码子的相对使用频率
    return {codon: count / total for codon, count in sorted(counts.items())}

usage = codon_usage(str(seq))
for codon, freq in list(usage.items())[:5]:
    print(f"  {codon}: {freq:.3f}")
```

### Step 6. 非模式物种同源注释流程（水产研究典型场景）

```python
from Bio import SeqIO, Entrez
from Bio.Blast.Applications import NcbimakeblastdbCommandline, NcbiblastxCommandline

Entrez.email = "your_email@example.com"

# 场景：对南美白对虾（Litopenaeus vannamei）的 de novo 转录组进行注释
# 策略：下载斑马鱼参考蛋白 -> 建库 -> 本地 BLAST

# 1. 从 NCBI 下载斑马鱼蛋白质组（示例：仅下载少量用于演示）
print("正在从 NCBI 下载参考序列...")
handle = Entrez.esearch(
    db="protein",
    term="Danio rerio[Organism]",
    retmax=1000  # 实际研究中应下载完整蛋白组
)
result = Entrez.read(handle)
handle.close()

# 2. 下载 FASTA 并保存
fetch_handle = Entrez.efetch(
    db="protein",
    id=",".join(result["IdList"][:500]),  # 分批下载
    rettype="fasta",
    retmode="text"
)
with open("zebrafish_ref_proteins.fasta", "w") as f:
    f.write(fetch_handle.read())
fetch_handle.close()

# 3. 构建本地 BLAST 数据库
makeblastdb = NcbimakeblastdbCommandline(
    input_file="zebrafish_ref_proteins.fasta",
    dbtype="prot",
    out="zebrafish_ref_db"
)
makeblastdb()

# 4. 对虾转录本进行 BLASTX 比对
blastx = NcbiblastxCommandline(
    query="shrimp_transcripts.fasta",
    db="zebrafish_ref_db",
    outfmt="6 qseqid sseqid pident length mismatch gapopen "
           "qstart qend sstart send evalue bitscore stitle",
    out="shrimp_annotation.tsv",
    evalue=1e-5,
    num_threads=8,
    max_target_seqs=1
)
blastx()
print("注释完成，结果保存至 shrimp_annotation.tsv")
```

## Common Pitfalls

1. **Entrez 请求被限流** → 必须设置 `Entrez.email`；无 API key 时限每秒 3 次请求，
   添加 `Entrez.api_key` 可提升至每秒 10 次。批量操作使用 `epost` + `efetch` 组合。

2. **SeqIO 解析大文件内存溢出** → 对大型 FastQ 文件（> 1 GB），使用迭代器逐条处理
   `for record in SeqIO.parse(...)` 而非 `list(SeqIO.parse(...))`。

3. **远程 BLAST 超时或返回空结果** → 序列太短（< 30 bp）时 BLAST 可能无结果；
   批量分析务必使用本地 BLAST+，远程仅用于验证。

4. **BLAST outfmt=6 缺少列名** → `outfmt 6` 输出不含表头，需手动指定列名或用
   `outfmt "6 std stitle"` 等带自定义列名的格式。

5. **SeqRecord 的 id 与 description 混淆** → `record.id` 取 `>` 后第一个空格前的内容，
   `record.description` 取整行。如果 FASTA header 含空格，解析可能不符合预期。

6. **GenBank 文件中 feature 坐标是 0-based** → BioPython 中 GenBank feature 的
   location 使用 Python 切片惯例（0-based, half-open），而 GenBank 原文是 1-based。

## Verification Checklist

- [ ] BioPython 版本 >= 1.80（`python -c "import Bio; print(Bio.__version__)"`）
- [ ] `Entrez.email` 已设置（否则 NCBI 会拒绝请求）
- [ ] 大型序列文件使用迭代器模式处理，未一次性加载到内存
- [ ] 本地 BLAST 数据库已正确构建（`blastdbcmd -info` 验证）
- [ ] BLAST 结果文件的列数与 `outfmt` 定义一致
- [ ] SeqIO 写入后重新读取验证序列数量和长度正确
