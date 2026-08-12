---
name: biopython
description: >
  Use when reading, writing, or analyzing biological sequence data (FASTA, GenBank, GFF, FastQ)
  with BioPython. Covers SeqIO parsing, NCBI Entrez queries, BLAST homology search,
  sequence alignment, GC content, and codon usage. Especially useful for annotating
  non-model aquatic organisms by searching homologs in zebrafish/medaka databases.
version: 1.0.0
author: Yang Xiang, Zhongduo Wang
license: MIT
metadata:
  hermes:
    tags: [biopython, sequence, fasta, genbank, ncbi, blast, aquatic-genomics]
    related_skills: [pysam, phylogenetics, bulk-rnaseq, scikit-bio, comparative-genomics, metagenomics, busco-assessment, sequence-alignment, mitogenome-assembly]
---

# BioPython: Biological Sequence Processing & Homology Search

## Overview

BioPython is the most mature foundational bioinformatics library in the Python
ecosystem, providing sequence I/O (SeqIO), NCBI database queries (Entrez),
homology alignment (BLAST), multiple sequence alignment (Align), and sequence
feature computation (GC content, codon usage preference).

In aquatic non-model organism research, BioPython plays a critical "bridge"
role: when the target species lacks a reference genome or standard gene
annotations, BLAST can align de novo assembled transcripts against the
protein/nucleotide databases of closely related model organisms such as
zebrafish (Danio rerio) and medaka (Oryzias latipes), enabling preliminary
inference of gene function.

## When to Use

- Parsing, converting, or filtering FASTA / FastQ / GenBank / GFF sequence files
- Batch-downloading sequences or retrieving species taxonomy via NCBI Entrez
- BLAST homology searches for transcripts of non-model aquatic species (local or remote)
- Computing basic features such as GC content, molecular weight, codon usage frequency
- Pairwise or multiple sequence alignment (pairwise / MSA)
- Joint GFF + FASTA analysis to extract CDS regions

**Not suitable for:**
- Alignment and variant detection of high-throughput sequencing data (use pysam)
- Differential expression analysis (use pydeseq2)
- Phylogenetic tree building (use phylogenetics / scikit-bio)
- Protein structure prediction (needs dedicated tools such as AlphaFold / PyMOL)

## Installation

```bash
# 推荐使用 pip 安装
pip install biopython

# 或通过 conda 安装（bioconda 频道）
conda install -c conda-forge -c bioconda biopython

# 验证安装
python -c "import Bio; print(Bio.__version__)"
```

For local BLAST, also install the NCBI BLAST+ command-line tools:

```bash
# macOS
brew install blast

# Ubuntu/Debian
sudo apt-get install ncbi-blast+

# 或通过 conda
conda install -c bioconda blast
```

## Workflow

### Step 1. Sequence I/O (SeqIO)

SeqIO is BioPython's core sequence I/O interface, supporting 20+ formats.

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

### Step 2. NCBI Entrez database queries

Query NCBI nucleotide, protein, and taxonomy databases via the Entrez interface.

```python
from Bio import Entrez

# 必须设置邮箱，NCBI 要求所有 Entrez 请求携带联系方式
Entrez.email = "your_email@example.com"

# 查询斑马鱼（Danio rerio）相关基因信息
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

# 查询物种分类信息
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

### Step 3. BLAST homology search

Homology alignment of sequences from non-model aquatic species — the core step
of functional annotation.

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

### Step 4. Sequence alignment (Align)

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

# 双序列全局比对
alignments = aligner.align(protein_seq_1, protein_seq_2)
best = alignments[0]
print(f"比对得分: {best.score}")
print(best)
```

### Step 5. Sequence feature computation (SeqUtils)

```python
from Bio.SeqUtils import gc_fraction, molecular_weight
from Bio.Seq import Seq

# 计算 GC 含量
seq = Seq("ATGCGTACGATCGATCGATCG")
gc = gc_fraction(seq)
print(f"GC 含量: {gc:.2%}")

# 计算分子量（用于蛋白质组学质量验证）
protein = Seq("MKWVTFISLLFLFSSAYS")
mw = molecular_weight(protein, seq_type="protein")
print(f"蛋白质分子量: {mw:.2f} Da")

# 密码子使用频率分析
from collections import Counter

def codon_usage(seq_str):
    """计算密码子使用频率。"""
    codons = [seq_str[i:i+3] for i in range(0, len(seq_str) - 2, 3)]
    counts = Counter(codons)
    total = sum(counts.values())
    # 返回每个密码子的相对使用频率
    return {codon: count / total for codon, count in sorted(counts.items())}

usage = codon_usage(str(seq))
for codon, freq in list(usage.items())[:5]:
    print(f"  {codon}: {freq:.3f}")
```

### Step 6. Homology annotation workflow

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

# 4. 对转录本进行 BLASTX 比对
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

1. **Entrez request throttling** → `Entrez.email` must be set; without an API
   key the limit is 3 requests/second, with `Entrez.api_key` up to 10/second.
   Use the `epost` + `efetch` combination for batch operations.

2. **SeqIO memory overflow on large files** → for large FastQ files (> 1 GB),
   iterate record by record with `for record in SeqIO.parse(...)` instead of
   `list(SeqIO.parse(...))`.

3. **Remote BLAST timeout or empty results** → sequences shorter than 30 bp may
   return nothing; always use local BLAST+ for batch analysis and remote only
   for validation.

4. **BLAST outfmt=6 lacks column names** → `outfmt 6` output has no header;
   specify column names manually or use custom formats like `outfmt "6 std stitle"`.

5. **SeqRecord id vs description confusion** → `record.id` takes the content
   before the first space after `>`, while `record.description` takes the whole
   line. Parsing may differ from expectation if FASTA headers contain spaces.

6. **GenBank feature coordinates are 0-based** → in BioPython, GenBank feature
   locations follow Python slicing conventions (0-based, half-open), while the
   GenBank source text is 1-based.

## Verification Checklist

- [ ] BioPython version >= 1.80 (`python -c "import Bio; print(Bio.__version__)"`)
- [ ] `Entrez.email` set (NCBI rejects requests otherwise)
- [ ] Large sequence files processed in iterator mode, not loaded fully into memory
- [ ] Local BLAST database built correctly (verified with `blastdbcmd -info`)
- [ ] BLAST result column count consistent with the `outfmt` definition
- [ ] SeqIO output re-read to verify sequence count and lengths
