# OrthoPath —— Ortholog Identification via Iterative Penalty Path Search

一个以 **直系同源识别（ortholog identification）** 为核心的工具链：通过 **迭代惩罚路径搜索（IPPS）** 从蛋白家族中准确识别核心直系同源基因，并整合 **物种鉴定（k-mer 指纹）** 与 **系统发育树构建**，提供一站式流程。

---

## 目录

1. [工具概述](#工具概述)
2. [完整流程](#完整流程)
3. [系统要求与依赖](#系统要求与依赖)
4. [编译](#编译)
5. [环节一：物种鉴定（omegamash）](#环节一物种鉴定omegamash)
6. [环节二：核心蛋白聚类与路径挖掘（protein-cluster）](#环节二核心蛋白聚类与路径挖掘protein-cluster)
7. [环节三：系统发育树构建（pipeline）](#环节三系统发育树构建pipeline)
8. [端到端一键流程（orthopath.py）](#端到端一键流程orthopathpy)
9. [输入输出格式](#输入输出格式)
10. [完整示例](#完整示例)
11. [常见问题](#常见问题)

---

## 工具概述

| 组件 | 二进制/脚本 | 功能 | 是否自包含 |
|---|---|---|---|
| **OrthoPath（鉴定）** | `omegamash` | k-mer 指纹库构建 + 物种分类 | ✅ 自包含 |
| **protein-cluster（蛋白聚类）** | `protein-cluster` | 核心蛋白聚类 + IPPS 路径挖掘 + 精比对 | ✅ 自包含 |
| **系统发育（pipeline）** | `omegamash pipeline` / `orthopath.py` | 基因预测 + 比对 + 建树 | ⚠️ 调用外部工具 |

**自包含部分**（只依赖 C++20 + OpenMP，编译后独立运行）：

- 物种鉴定：`omegamash sketch` / `omegamash classify` / `omegamash download` / `omegamash positions`
- 蛋白聚类：`protein-cluster`（k-mer 聚类 → IPPS 路径 → SW 精比对 → OG 拆分）

**依赖外部工具的部分**（系统发育建树）：

- **Prodigal**（基因预测）、**MAFFT**（序列比对）、**IQ-TREE**（建树）

---

## 完整流程

```
┌─────────────────────────────────────────────────────────────┐
│  ① 鉴定环节（omegamash）                                      │
│    download   从 NCBI 下载参考基因组                           │
│    sketch     构建 k-mer 指纹库（DNA k=21 / 蛋白 k=7）         │
│    classify   查询指纹 → 鉴定候选物种                          │
│    positions  提取带基因组位置的 k-mer                         │
├─────────────────────────────────────────────────────────────┤
│  ② 蛋白聚类环节（protein-cluster）                             │
│    蛋白 k-mer 聚类 → 核心家族（core protein families）          │
│    IPPS 路径挖掘 → 核心蛋白路径                                │
│    SW 精比对（--refine）→ 更精确的 identity 边                 │
│    家族拆分（--ogs-output）→ 拆成 OG                           │
├─────────────────────────────────────────────────────────────┤
│  ③ 系统发育环节（pipeline，依赖外部工具）                       │
│    predict   Prodigal 基因预测                                 │
│    align     MAFFT 序列比对                                    │
│    tree      IQ-TREE 建树                                     │
│    pipeline  一键端到端流程                                    │
└─────────────────────────────────────────────────────────────┘
```

---

## 系统要求与依赖

### 必需（自包含，编译时自动满足）

- C++20 编译器（GCC 9+ / Clang 10+）
- CMake 3.20+
- OpenMP（`find_package(OpenMP)`，一般系统自带）

### 外部工具（仅系统发育环节需要）

| 工具 | 用途 | conda 环境名 |
|---|---|---|
| Prodigal | 基因预测 | `prodigal` |
| MAFFT | 序列比对 | `mafft` |
| IQ-TREE | 建树 | `iqtree2` |

```bash
# 安装外部工具（如果还没装）
conda install -c bioconda prodigal mafft iqtree
```

---

## 编译

```bash
cd orthopath
mkdir -p build
cd build
cmake .. -DCMAKE_BUILD_TYPE=Release
cmake --build . -j$(nproc)
```

编译产物：

- `build/omegamash` —— 鉴定 + 系统发育
- `build/protein-cluster` —— 蛋白聚类

> 提示：`build/` 目录已在 `.gitignore` 中，不会被 git 追踪。

---

## 环节一：物种鉴定（omegamash）

### 1.1 构建指纹库（sketch）

```bash
omegamash sketch \
  --input-dir /path/to/genomes/ \
  --db-output reference_db.bin \
  --k-values 21 \
  --sketch-size 10000

# 蛋白 k-mer（k=7 氨基酸，用于蛋白级指纹）
omegamash sketch \
  --input-dir /path/to/proteins/ \
  --db-output protein_db.bin \
  --molecule protein --k-values 7 --sketch-size 1000
```

**关键参数**：

| 参数 | 默认 | 说明 |
|---|---|---|
| `--input` / `--input-dir` / `--input-list` | — | 输入基因组（三选一） |
| `--db-output` | — | 输出指纹库 `.bin` |
| `--k-values` | 21 | k-mer 大小（逗号分隔，如 `15,21,31`） |
| `--molecule` | dna | `dna`（DNA k-mer）/ `protein`（蛋白 k-mer） |
| `--mode` | fixed-hash | `fixed-hash`（固定数量）/ `fracminhash`（FracMinHash） |
| `--sketch-size` | 10000 | 每基因组保留的哈希数 |
| `--scaled` | — | FracMinHash 的 scaled 值 |
| `--threads` | 1 | 线程数 |

### 1.2 查询分类（classify）

```bash
omegamash classify \
  --query query_genome.fna \
  --db reference_db.bin \
  --top-n 50 \
  --json results.json \
  --legacy-output results.txt
```

**关键参数**：

| 参数 | 说明 |
|---|---|
| `--query` | 查询基因组（必需） |
| `--db` | 指纹库（必需） |
| `--top-n` | 报告前 N 个候选（默认 50） |
| `--json` | 输出 JSON（候选物种 + 分数） |
| `--legacy-output` | 输出 Mash 兼容 TSV |
| `--output-dir` | 输出目录（自动命名结果文件） |
| `--meta` | 元数据（accession → 物种名） |

### 1.3 下载基因组（download）

```bash
omegamash download --accession GCF_000123456.1 --output /path/to/out/
```

### 1.4 提取 k-mer 位置（positions）

```bash
omegamash positions --input genome.fna --output positions.tsv --scaled 1000
```

---

## 环节二：核心蛋白聚类与路径挖掘（protein-cluster）

### 2.1 准备蛋白序列（proteins.json）

先用 `protein-cluster merge` 子命令把多个 `.faa` 文件合并成标准输入：

```bash
protein-cluster merge \
  --input-dir /path/to/faa_dir/ \
  --output proteins.json
```

输出格式：`{ "genome_id": { "protein_id": "sequence" } }`

### 2.2 基础聚类（得到核心家族）

```bash
protein-cluster \
  --input proteins.json \
  --output families.json \
  --k 7 --similarity 0.1 --min-coverage 1 --threads 32
```

**核心参数**：

| 参数 | 默认 | 说明 |
|---|---|---|
| `--input` | — | 输入 proteins.json |
| `--output` | — | 输出家族 families.json |
| `--k` | 7 | 蛋白 k-mer 大小 |
| `--similarity` | 0.3 | 最小 Jaccard 相似度（跨种数据建议 0.1） |
| `--min-coverage` | 0.9 | 最小基因组覆盖度（1 = 全覆盖） |
| `--threads` | 1 | 线程数 |
| `--no-rescue` | — | **关闭第二阶段**（零散蛋白种子扩展补全） |
| `--output-filtered` | — | 输出被过滤家族（可选，调试用） |

> **第二阶段（二次聚类）**：默认开启。第一阶段 k-mer 聚类会漏掉「覆盖不满全部基因组」的家族，第二阶段用更低的阈值（0.05）从「零散蛋白」里补回「覆盖 ≥80% 的种子家族」缺失的拷贝，救回更多单拷贝核心家族。

### 2.3 IPPS 路径挖掘

```bash
protein-cluster \
  --input proteins.json --output families.json \
  --k 7 --similarity 0.1 --min-coverage 1 --threads 32 \
  --run-ipps --ipps-output paths.tsv --ipps-min-genomes 50
```

**IPPS 参数**：

| 参数 | 默认 | 说明 |
|---|---|---|
| `--run-ipps` | — | 开启 IPPS 路径挖掘 |
| `--ipps-output` | — | 输出路径 TSV |
| `--ipps-min-genomes` | 2 | 路径至少跨多少个基因组（单拷贝核心基因设 50） |
| `--ipps-hgt-std` | 1.5 | HGT（水平转移）检测阈值 |

**paths.tsv 格式**（7 列）：

```
# OG_ID  Path_Rank  Score  Length  Protein_IDs  Edge_Weights  HGT_Candidates
```

### 2.4 SW 精比对（--refine）

用 Smith-Waterman 精确比对（BLOSUM62 + gap 11/1，与 DIAMOND 一致）替换 k-mer Jaccard 边权：

```bash
protein-cluster \
  --input proteins.json --output families.json \
  --k 7 --similarity 0.1 --min-coverage 1 --threads 32 \
  --run-ipps --ipps-output paths.tsv --ipps-min-genomes 50 \
  --refine --refine-threshold 0.2 --refine-kt 0.9
```

**refine 参数**：

| 参数 | 默认 | 说明 |
|---|---|---|
| `--refine` | — | 开启 SW 精比对（identity 边替换 k-mer 边） |
| `--refine-threshold` | 0.2 | 最小 identity（< 此值不建边） |
| `--refine-kt` | 0.9 | k-mer Jaccard 阈值，≥ 此值用 Mash 公式估算 identity（跳过 SW） |

> **内置 SIMD 加速**：SW 比对用 SSE2 8 路并行，配合 Mash 预筛（Jaccard ≥ 0.9 直接估算），计算量大幅下降。

### 2.5 家族拆分成 OG（--ogs-output）

把 IPPS 挖出的路径扩展成完整 OG（剩余节点按「平均边权最高」分配到最近的路径）：

```bash
protein-cluster \
  --input proteins.json --output families.json \
  --k 7 --similarity 0.1 --min-coverage 1 --threads 32 \
  --run-ipps --ipps-output paths.tsv --ipps-min-genomes 50 \
  --refine --refine-threshold 0.2 --refine-kt 0.9 \
  --ogs-output ogs.json
```

**ogs.json 格式**：

```json
[
  {"og_id": 0, "family_id": 3, "path_rank": 1, "member_count": 50,
   "members": [{"protein_id": "...", "genome_id": "..."}]}
]
```

> 规则：家族只有 1 条路径 → 家族即 OG；多条路径 → 每条路径 + 分配的剩余节点 = 一个 OG。

---

## 环节三：系统发育树构建（pipeline）

> ⚠️ 依赖外部工具 Prodigal / MAFFT / IQ-TREE，请先安装（见[系统要求](#系统要求与依赖)）。

```bash
# 单步执行
omegamash predict --input genome.fna --output proteins.faa
omegamash align   --input proteins.faa --output alignment.fasta
omegamash tree    --input alignment.fasta --output tree.nwk

# 一键端到端
omegamash pipeline --input genome.fna --output out_dir/
```

---

## 端到端一键流程（orthopath.py）

Python 编排脚本，整合「鉴定 → 蛋白聚类 → 建树」全流程：

```bash
python3 scripts/orthopath.py \
  --query query_genome.fna \
  --db reference_db.bin \
  --output output_dir \
  --nearest-n 30 \
  --protein-k 7 \
  --core-coverage 0.90
```

**工作流**：

1. `omegamash classify` → 找最近参考基因组
2. 提取候选基因组蛋白序列
3. `protein-cluster` → 识别核心蛋白
4. MAFFT → 序列比对
5. IQ-TREE → 建树

---

## 输入输出格式

### proteins.json（protein-cluster 输入）

```json
{
  "GCF_000123456.1": {
    "GCF_000123456.1|ORF_00001": "MKKQSST...",
    "GCF_000123456.1|ORF_00002": "MTESTTS..."
  },
  "GCF_000789012.1": { ... }
}
```

- 由 `protein-cluster merge` 生成
- 键 = 基因组 ID，值 = `{ 蛋白 ID: 序列 }`

### families.json（聚类输出）

```json
[
  {
    "family_id": 0,
    "representative_protein": "...",
    "member_count": 50,
    "genomes_covered": 50,
    "genome_coverage": 1.0,
    "members": [{"protein_id": "...", "genome_id": "..."}]
  }
]
```

### paths.tsv（IPPS 输出）

```
# OG_ID	Path_Rank	Score	Length	Protein_IDs	Edge_Weights	HGT_Candidates
OG0	1	49.5	50	pid1,pid2,...,pid50	0.99,0.98,...	-
```

### ogs.json（家族拆分输出）

见 [2.5 节](#25-家族拆分成-ogogs-output)。

---

## 完整示例

### 示例：对 50 个同种基因组做核心蛋白分析

```bash
# 1. 编译
cd orthopath && mkdir -p build && cd build
cmake .. -DCMAKE_BUILD_TYPE=Release && cmake --build . -j$(nproc)
cd ..

# 2. 合并蛋白序列
./build/protein-cluster merge --input-dir faa_dir/ --output proteins.json

# 3. 聚类 + IPPS + 精比对 + OG 拆分（一站式）
./build/protein-cluster \
  --input proteins.json --output families.json \
  --k 7 --similarity 0.1 --min-coverage 1 --threads 32 \
  --run-ipps --ipps-output paths.tsv --ipps-min-genomes 50 \
  --refine --refine-threshold 0.2 --refine-kt 0.9 \
  --ogs-output ogs.json
```

---

## 常见问题

### 1. 编译报错找不到 OpenMP

```bash
# Ubuntu/Debian
sudo apt install libomp-dev
# CentOS/RHEL
sudo yum install libgomp
```

### 2. 蛋白聚类内存不足

- 降低 `--threads`
- 减少输入基因组数量
- 提高 `--similarity`（减少候选对）

### 3. 系统发育环节提示找不到 Prodigal/MAFFT/IQ-TREE

```bash
conda install -c bioconda prodigal mafft iqtree
```

---

## 目录结构

```
orthopath/
├── CMakeLists.txt          # 构建配置（omegamash + protein-cluster）
├── README.md               # 本文档
├── .gitignore
├── include/kmer/           # 头文件
│   ├── sketch.hpp          # 鉴定：指纹
│   ├── classify.hpp        # 鉴定：分类
│   ├── protein_cluster.hpp # 蛋白聚类
│   ├── ipps_engine.hpp     # IPPS 路径挖掘
│   ├── smith_waterman.hpp  # SW 精比对
│   └── pipeline.hpp        # 系统发育（predict/align/tree）
├── src/                    # 源文件
├── tools/
│   └── protein_cluster_cli.cpp  # protein-cluster 入口
└── scripts/                # Python 编排脚本
    ├── orthopath.py        # 端到端流程
    └── protein_extractor.py
```
