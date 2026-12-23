# OrthoPath v0.1.0 算法原理与系统设计文档

> 本文档完整描述 **OrthoPath v0.1.0**（Rust, Edition 2024，源码位于 `/Users/larryivanhan/Documents/Code/OrthoPath`）的数学原理、算法流程、数据结构、并行与异构加速设计，并给出基于源码逐行核查的复杂度、确定性及理论边界分析。
>
> **版本说明**：本仓库为独立重写的 **OrthoPath 0.1**（纯图论、树无关、零 MCL 架构）。它取代了早期 C++ 原型（`/Users/larryivanhan/Desktop/OrthoPath`，包含 `omegamash` 物种鉴定、IPPS 路径搜索与 `simple_mcl`）。文中所有公式、常量与行号均严格对应当前 Rust 源码。

---

## 目录

1. [概述与核心设计哲学](#1-概述与核心设计哲学)
2. [输入加载、外部边与内存架构](#2-输入加载外部边与内存架构)
3. [内置相似性图构建](#3-内置相似性图构建)
4. [Stage 1：锚点无关物种距离与根前四点见证](#4-stage-1锚点无关物种距离与根前四点见证)
5. [Stage 2：`SeqGrow_MST` 与稀疏精确二分匹配](#5-stage-2seqgrow_mst-与稀疏精确二分匹配)
6. [Stage 3：深度感知支流重组与配对直系同源导出](#6-stage-3深度感知支流重组与配对直系同源导出)
7. [预设模式与完整参数速查表](#7-预设模式与完整参数速查表)
8. [复杂度、并行化、确定性与测试覆盖](#8-复杂度并行化确定性与测试覆盖)
9. [深度设计分析：优势、理论局限与源码核查发现](#9-深度设计分析优势理论局限与源码核查发现)

---

## 1. 概述与核心设计哲学

### 1.1 问题定义

给定 $S$ 个物种（$S \ge 2$）的完整蛋白质组集合 $\mathcal{V} = \bigsqcup_{A=1}^{S} V_A$，OrthoPath 在**不输入物种树、不构建多序列比对、不重建基因树、不调用外部 DIAMOND/MMseqs2 或 MCL** 的前提下，同步推断三类相互一致的演化结构：

1. **物种互斥的直系同源主干路径（Ortholog Paths）**：集合 $\mathcal{P}$，满足每条路径 $P \in \mathcal{P}$ 至少包含 2 个蛋白，且在任意物种中**至多包含 1 个拷贝**（$|P \cap V_A| \le 1$），对应单一演化谱系（如 WGD 后的某一支 ohnolog）。
2. **根级别直系同源群（Root-Level Orthogroups, OGs）**：集合 $\mathcal{G}$，每个群包含起源于目标物种集最近共同祖先（LCA / root）单一基因的所有后代（包含根后复制、WGD ohnolog 与物种特有近期复制，同时排除根前古复制的远缘旁系同源群），并满足**严格层级一致性**：$\mathcal{P}$ 中的每条路径唯一归属于某个 $G \in \mathcal{G}$。
3. **自诱导物种演化距离矩阵** $D = [d(A, B)]_{S \times S}$，以及可选的**跨物种直系同源基因对**（`ortholog_pairs.tsv`）。

### 1.2 传统方法的四个核心痛点

| 痛点 | 传统方法表现 | OrthoPath 0.1 的应对 |
|---|---|---|
| **建树与外部工具链开销** | OrthoFinder 等依赖外部 DIAMOND/BLAST + MCL + FastTree/IQ-TREE + DLCpar，在大规模蛋白组上耗时且部署复杂 | 单二进制自包含：Murphy-12 间隔种子 + 两遍 SIMD/GPU Smith-Waterman + 纯图论求解（亦支持 `--edges` 导入外部边） |
| **MCL 膨胀参数失敏与雪球效应** | 扁平 MCL 受限于单一全局 inflation $I$，易在快演化家族过拆、在多结构域超家族过并 | **零 MCL**：用四点见证重加权 + 有界深度感知凝聚聚类替代扁平马尔可夫聚类，并冻结内部内聚度防雪球稀释 |
| **WGD（根后复制）与根前古复制混淆** | 简单 RBH/聚类无法区分“根后 2R/酵母 WGD 的双拷贝”与“根前早已分化的古旁系同源”；全基因树虽能区分但易受单基因构树噪声影响 | 引入 **归一化四点见证** + **单拷贝外群收敛保护** + **Leinster-Cobbold 有效支系数**，直接从图上区分复制发生在根前还是根后 |
| **1:1 路径与完整 OG 割裂** | 常规工具只输出 OG 或只输出两两基因对；若直接取 strict 1:1 会丢弃所有含 WGD 的家族 | **先拆主干、再按深度重组**：Stage 2 精确拆出 1-gene/species 主干路径（可直接用于系统发育基因组学），Stage 3 按复制深度将根后支流重组回完整 OG |

### 1.3 端到端流程总览

```mermaid
flowchart TD
    A["[1/4] FASTA 加载 & 清洗<br/>src/io/fasta.rs"] --> B{"是否提供 --edges?"}
    B -- "是" --> C["零拷贝 mmap edges.bin<br/>或 BLAST6/缓存 TSV 解析<br/>src/io/edges.rs"]
    B -- "否" --> D["Murphy-12 间隔种子 / 精确 k-mer<br/>双位图 Rank + 目标分块 CSR<br/>src/graph/kmer.rs"]
    D --> E{"--no-refine?"}
    E -- "是" --> G["Stage 1a/1b 归一化与构图<br/>src/graph/normalize.rs"]
    E -- "否" --> F1["Round 1: 两遍 SW 精比对 (Scan)<br/>CPU Parasail SIMD / 混合 GPU<br/>src/graph/align.rs, gpu_sw.rs, cuda_sw.rs"]
    F1 --> F2["自适应分量内挽救 + Round 2 SW (Striped)<br/>|C|<=300 全对; |C|>300 Top-40 二跳"]
    F2 --> G
    C --> G
    G -->|"可选 --save-edges"| G0["edges.bin (24B/edge)"]
    G --> H["释放 seq_buf 与原始边<br/>输出 D(A,B) 与局部 CSR ComponentGraph"]
    H --> I["[3/4] 按连通分量 Rayon 并行求解 (大分量优先)<br/>src/algo/mod.rs"]
    subgraph SOLVE["单分量独立求解"]
        I --> S1["Stage 1c: 根前四点见证重加权<br/>src/algo/witness.rs"]
        S1 --> S2["Stage 2: SeqGrow_MST + 稀疏精确二分匹配<br/>+ 多物种坐标上升精炼<br/>src/algo/paths.rs, matching.rs"]
        S2 --> S3{"--strict-pairwise?"}
        S3 -- "否" --> S3a["Stage 3: 残余单点批量挂载<br/>+ 深度感知支流凝聚合并<br/>src/algo/reassemble.rs"]
        S3 -- "是" --> S3b["每条主干路径直接作为独立 OG"]
        S3a --> S4["可选: 提取三类配对直系同源<br/>pairs_with_best"]
        S3b --> S4
    end
    S4 --> J["全局确定性编号 assemble()"]
    J --> K["[4/4] 写出 TSV / JSON / path_seqs FASTA<br/>src/io/writer.rs"]
```

### 1.4 与主流工具的范式对比

| 维度 | OrthoFinder 2/3 | SonicParanoid 2 | OMA | **OrthoPath 0.1** |
|---|---|---|---|---|
| 外部依赖 | DIAMOND + MCL + 建树工具 | MMseqs2 / DIAMOND + ML | 自研全库比对 | **无**（可选 `--edges`） |
| 物种树输入 | 需要（或 STAG 推断） | 不需要 | 可选（HOG 用） | **不需要**（自诱导 $d(A,B)$） |
| 基因树重建 | 是（DendroBLAST/FastTree） | 否 | 否 | **否**（四点见证近似） |
| 聚类核心 | MCL + 基因树调和 | 图划分 + 启发式 | 团（clique）搜索 | **Exact 稀疏二分匹配 + 深度凝聚** |
| 物种采样/库大小敏感性 | BLAST E-value 依赖库大小 | 依赖 | 较低 | E-value 为配对内禀；$S_A$ 自锚定 |
| 同步输出 1:1 路径 + OG | 需二次解析 | 仅 OG / 对 | OMA Groups + HOG | **原生双层同步，100% 一致** |
| 硬件加速 | CPU | CPU | CPU | CPU SIMD + **可选 CUDA / wgpu 混合** |

---

## 2. 输入加载、外部边与内存架构

### 2.1 FASTA 加载与校验（`src/io/fasta.rs`）

- **两种输入模式**：
  - **多文件/目录模式**：单个或多个目录/文件路径（至少 2 个文件），每个文件视为一个物种，路径按字典序排序（`fasta.rs:58`）。支持扩展名 `.faa`、`.fa`、`.fasta`、`.pep`（忽略大小写），以及可选压缩后缀 `.gz`、`.bz2`、`.zst`、`.xz`（`fasta.rs:10-11`）。
  - **单文件合并模式**：仅传入 1 个非目录文件时，按 `--sep`（默认 `"|"`）拆分首词 `Species<sep>GeneID`，保留完整头串作为蛋白名以便与外部边表匹配，并将物种名按字典序重排以保证输出列序确定（`fasta.rs:277-288`）。
- **序列清洗与容量**：借助 `needletail` 解析；仅保留 ASCII 字母并转为大写（自动剥离 `*` 终止符、空白及数字），跳过空序列（`fasta.rs:80-94`）。拒绝重复物种名及同物种内重复蛋白 ID。标识符类型为 `ProteinId = u32`（上限约 42.9 亿）与 `SpeciesId = u16`（上限 65,535，`types.rs:6-9`）。
- **核苷酸误输入检测**：每物种抽样前 500 条序列或前 50,000 个残基（若累计 $\ge 1,000$ 残基），当 `{A, C, G, T, U, N}` 占比 $\ge 95\%$ 时打印警告（`fasta.rs:300-335`）。

### 2.2 外部边加载与零拷贝缓存（`src/io/edges.rs`）

- **二进制缓存 `edges.bin`**：8 字节魔数 `OP01EDGE` + 8 字节小端 `u64` 边数 + 紧凑 `#[repr(C)]` 24 字节 `AlignedEdge` 数组（`u, v: u32; score: f32; aln_len: u32; cov_u, cov_v: f32`，`types.rs:126-138`）。读取时通过 `memmap2` 只读映射并以 `bytemuck::try_cast_slice` 零拷贝转换，同时校验长度与 `u, v < n_prot` 越界（`edges.rs:68-94`）。当同时指定 `--edges` 与 `--save-edges` 时先拷入堆内存，防止写回截断原映射文件（`lib.rs:185-189`）。
- **TSV 自动识别**（`edges.rs:100-110, 242-255`）：
  1. `CachedDiamond10`：10 列基准缓存格式（按 `evalue <= 1e-3` 过滤）。
  2. `CachedSw12`：12 列内置 SW 缓存格式。
  3. `Blast6`：标准 BLAST/DIAMOND/MMseqs2 `-outfmt 6`（$\ge 12$ 列，按 `evalue <= 1e-3` 过滤，按 `(|start - end| + 1) / len` 钳位至 `[0, 1]` 计算覆盖度）。
  - 所有 TSV 均使用 `memchr` + `fast_float2` 扫描，按无向对 `(min(u,v), max(u,v))` 去重并保留**最高分**边，最后按 `(u, v)` 排序。

### 2.3 核心内存结构与分阶段释放

- `ProteomeSet`（`types.rs:66-75`）：所有残基打包在单一连续 `seq_buf: Vec<u8>` 中，`seq_offsets: Vec<usize>` 索引切片；蛋白名使用 `CompactString`（$\le 24$ 字节内联零堆分配）。
- `ComponentGraph`（`types.rs:173-186`）：局部顶点数 `0..n` 的无向 CSR 图，每行 `col_idx` 严格升序排列，支持 $O(\log \deg)$ 二分查边 `find_edge(u, v)`；构造时移除自环，重复边保留**首个最高 `norm_weight`**。
- **峰值内存控制生命周期**（`lib.rs:141-154`）：在 `build_graph` 中先计算自比对中位数，随后立即释放 `seq_buf`（除非开启 `--write-fasta`）；提取完 12 字节 `(u, v, raw_score)` 后立即 `drop(storage)` 释放 24 字节 `AlignedEdge` 数组或 mmap，再释放 `seq_offsets`。在 `refine_and_rescue_csr_with_progress` 中，`rescue_pairs` 结束后亦立即 `drop(candidates)` 再启动 Round 2（`align.rs:484`）。

```mermaid
flowchart LR
    M1["seq_buf + seq_offsets<br/>(FASTA 加载)"] --> M2["+ CandidateCsr<br/>(4B/候选对)"]
    M2 --> M3["+ AlignedEdge<br/>(24B/边)"]
    M3 -->|"计算 self_medians 后<br/>release_residues()"| M4["仅保留 seq_offsets<br/>+ AlignedEdge"]
    M4 -->|"extract_raw_edges 后<br/>drop(storage)"| M5["raw_edges<br/>(12B/边)"]
    M5 -->|"release_sequences()<br/>+ build_components"| M6["ComponentGraph CSR<br/>(仅保留 w >= 0.15)"]
```

---

## 3. 内置相似性图构建

### 3.1 Murphy-12 约化字母表与间隔种子索引（`src/graph/kmer.rs`）

#### 种子编码
默认采用 **Murphy-12** 物理化学约化字母表（`kmer.rs:95-97`），将 20 种标准氨基酸归并为 12 类：

| 编码 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 氨基酸 | `A` | `C` | `DE` | `FYW` | `G` | `H` | `ILVM` | `KR` | `N` | `P` | `Q` | `ST` |

非标准/模糊残基（如 `X, B, Z, U, O, J`）映射为 `0xFF`（高位 `0x80` 置位）。

三种种子模式对比（`kmer.rs:14-21, 166-172`；`cli.rs:175-195`）：

| 模式 | 触发方式 | 模板（重量 / 跨度） | 键空间大小 | 默认 `min_jaccard` | `--sensitive` |
|---|---|---|---|---:|---:|
| `SpacedMurphy12` | 默认 | `1110111`（6 / 7） | $12^6 = 2{,}985{,}984$ | `0.012` | `0.008` |
| `SpacedMurphy12Fast` | `--fast` | `111010111`（7 / 9） | $12^7 = 35{,}831{,}808$ | `0.015` | 冲突禁用 |
| `Exact { k }` | `-k 5` / `-k 6` | 连续 20 字母 | $20^5 = 3.2\text{M}$ / $20^6 = 64\text{M}$ | `0.010` | `0.0025` |

- 间隔种子在忽略位（`0` 位）**允许模糊残基**，仅要求选中位（`1` 位）无 `0x80` 置位（`kmer.rs:139, 147`）；精确 `k`-mer 遇到任意非标准残基则重置滚动窗口（`kmer.rs:120-121`）。
- 每条蛋白提取的种子经 `sort_unstable` + `dedup` 转为**唯一集合** $S(u)$（`kmer.rs:162-163`），并记录 `kcounts[u] = |S(u)|`。

#### 双原子位图 + Rank 压缩与目标分块倒排索引
为在不分配 64M 项稀疏计数数组的情况下完成精确索引，`SeedMeta::build`（`kmer.rs:225-302`）执行两遍并行扫描：

1. **Pass 1（去重单现种子）**：维护两个无锁原子位图 `seen` 与 `repeated`（`Vec<AtomicU64>`；默认模式下每张仅 **373 KB**，可常驻 L2 缓存）。仅出现于 $\ge 2$ 条蛋白的种子在 `repeated` 中置 1；单现种子直接丢弃。随后对 `repeated` 构建前缀 `popcount` 数组 `bases: Vec<u32>`，任意键 `code` 在 $O(1)$ 时间内映射为稠密 ID：
   $$\text{rank}(\text{code}) = \text{bases}[\lfloor \text{code}/64 \rfloor] + \operatorname{popcount}\!\big(\text{repeated}[\lfloor \text{code}/64 \rfloor] \mathbin{\&} (2^{\text{code} \bmod 64} - 1)\big)$$
2. **Pass 2（全局高频裁剪）**：为 `keys` 个重复键分配 `AtomicU32` 计数，更新前检查 `< max_postings + 1`（`max_postings = 2000`）以降低高频结构域上的原子写竞争。频次超过 `2000` 的键将 `global_counts[id]` 置 `0`（全局屏蔽）。
3. **目标分块（Target Blocking）**：设 `MAX_BLOCK_POSTINGS = 25_000_000`（约 **100 MiB** 的 `u32` 倒排表）。若总 posting 数超限，则按目标蛋白区间 $[v_{\text{lo}}, v_{\text{hi}})$ 切分为 $B = \lceil \text{total\_postings} / 2.5\times 10^7 \rceil$ 块逐块建表与扫描；因为过滤判定始终依赖 `global_counts`，**分块结果与单块结果严格一致**（见单测 `target_blocked_csr_matches_single_block_exactly`）。
4. **上三角扫描与 Jaccard 评分**（`kmer.rs:466-519`）：对每个查询 $u \in [0, v_{\text{hi}})$，若 $u \ge v_{\text{lo}}$ 则在排序后的 posting 切片上用 `partition_point(|&v| v <= u)` 仅访问 $v > u$。每个工作线程复用一个长度为 `block_len` 的 `u16` 计数器数组（`saturating_add(1)`），配合 `touched` 列表做惰性清零。计算：
   $$J(u, v) = \frac{\text{inter}}{|S(u)| + |S(v)| - \text{inter}}$$
   满足 $J(u, v) \ge \text{min\_jaccard}$ 时输出。单块快路径直接写入排序后的每行目标 `CandidateCsr`（每对仅占 **4 字节**，`kmer.rs:580-620`）。

### 3.2 两遍无回溯 SIMD Smith-Waterman 精比对（`src/graph/align.rs`）

- **打分体系**：使用 `libparasail-sys` 内置 NCBI **BLOSUM62**，仿射空位罚分与 **NCBI BLASTP 默认 `11/1`**（存在罚分 11、延伸罚分 1，长度为 $L$ 的空位总扣分 $11 + L$）严格等价——在 Parasail 及 GPU 核函数 $o + (L - 1)e$ 的约定下传入 `gap_open = 12`、`gap_extend = 1`（单空位扣 12 分）。
- **Karlin-Altschul 配对内禀 E-value**（`align.rs:17-21, 159-175`）：取 NCBI `blast_stat.c` 对应 BLOSUM62 `11/1` 的精确统计常数 $\lambda_{\text{KA}} = 0.267$、$\ln K = \ln 0.041 \approx -3.1941833$，bitscore 为：
  $$B_{uv} = \frac{\lambda_{\text{KA}} \cdot S_{\text{SW}} - \ln K}{\ln 2}$$
  过滤条件使用**仅依赖两条序列自身长度**的搜索空间 $L_u L_v$（而非全库总大小 $MN$），确保 E-value 严格具备**数据库规模与物种采样不变性**：
  $$L_u L_v \cdot 2^{-B_{uv}} \le E_{\max} = 10^{-8} \iff B_{uv} \ge \log_2\!\left(\frac{L_u L_v}{10^{-8}}\right)$$
  数值示例：$(60, 60)$ 需 $\ge 38.39$ bits；$(400, 400)$ 需 $\ge 43.86$ bits；$(3000, 3000)$ 需 $\ge 49.68$ bits。
- **两遍精确跨度恢复**（`align.rs:270-322`，无需分配 $O(L_u L_v)$ 回溯矩阵）：
  1. **前向扫描**：对同一查询 $u$ 的至多 128 个目标复用一次 16 位 SIMD query profile（Round 1 使用 Daily prefix-scan `parasail_sw_scan_profile_16`，Round 2 使用 Farrar striped `parasail_sw_striped_profile_16`）。若 `parasail_result_is_saturated != 0`（Score 溢出 16 位），自动退回 32 位 `parasail_sw_{scan,striped}_32` 重算。得到 $(S_{\text{SW}}, \text{end}_q, \text{end}_r)$（1-based 开区间终点）。
  2. **前向覆盖度上界剪枝**：因局部比对起点 $\ge 0$，真实比对跨度必满足 $q_{\text{span}} \le \text{end}_q$、$r_{\text{span}} \le \text{end}_r$。若 $\max(\text{end}_q / L_u, \text{end}_r / L_v) < 0.35$，直接跳过反向比对（`align.rs:297-299`）。
  3. **反向扫描**：翻转前缀 `seq_u[..end_q]` 与 `seq_v[..end_r]`，固定调用 `SwKernel::Scan`（含 32 位饱和重试）得到精确跨度 $(q_{\text{span}}, r_{\text{span}})$（若失败则回退至 $(\text{end}_q, \text{end}_r)$）。再次检验 $\max(q_{\text{span}} / L_u, r_{\text{span}} / L_v) \ge 0.35$，记录 `aln_len = max(q_span, r_span)`。

### 3.3 自适应连通分量内挽救（`align.rs:478-574`）

为弥补间隔种子在远缘同源蛋白对上的漏检（尤其是 Stage 1c 四点见证需要 $s_{c_1 c_2}, s_{uc_2}, s_{vc_1}$ 等完整边，且 Stage 3 依赖跨簇边密度），除非开启 `--fast`、`--no-refine` 或 `--rescue-max 0`，Round 1 后立即执行 `rescue_pairs`：

1. 在 Round 1 存活边上用 `UnionFind` 划分连通分量。
2. **中小家族（$|C| \le 300$）**：枚举分量内所有尚未在 Round 1 `CandidateCsr` 中出现过的上三角对 $(u, v)$（通过每行二分查找去重，零重复比对）。
3. **巨型超家族（$|C| > 300$）**：对每个枢纽节点 `hub`，用 `select_nth_unstable_by` 取 `score` 最高的 `two_hop_top_k = 40` 个邻居，枚举这 40 个邻居之间的所有未评估两跳对（分量内用 `HashSet<u64>` 去重，再对 `CandidateCsr` 二分排重），将复杂度从 $O(|C|^2)$ 压至 $O(|C| K^2)$。
4. **Round 2 核切换**：挽救候选对中大量为低分/非同源对，因此前向切换为 **Farrar striped** 核（低分时极少触发 lazy-F 修正循环，比 scan 更快）；反向仍使用 `Scan`（仅对通过 E-value 的高分命中执行）。

### 3.4 可选 CPU + GPU 异构混合加速（`--features gpu`）

涉及 `src/graph/{gpu_sw.rs, cuda_sw.rs, sw.wgsl, sw.cu}` 与 `src/graph/align.rs:576-857`：

- **零配置双后端自动探测**（`gpu_sw.rs:75-81`）：
  - **Linux 优先 CUDA**（`CudaSwContext`）：通过 `cudarc` 的 `dynamic-loading` 运行时动态加载 `libcuda.so` 与 `libnvrtc.so`（编译期无需 `nvcc`，无头容器/Colab/HPC 无需安装 Vulkan），读取 `ctx.compute_capability()` 将 `sw.cu` 即时编译为本机原生架构 `compute_{maj}{min}`（失败时回退默认选项）。
  - **其余平台 / 无 CUDA 回退 `wgpu`**（`WgpuSwContext`）：覆盖 Apple Metal、Windows DX12/Vulkan、Linux AMD/Intel/NVIDIA Vulkan。明确拒绝 `wgpu::DeviceType::Cpu`（`gpu_sw.rs:141-143`），防止掉入 `llvmpipe` 等 CPU 软渲染器倒拖慢计算。若无可用硬件 GPU 则无缝退回纯 CPU Parasail。
- **数据编码与核函数设计**（`sw.cu`, `sw.wgsl`）：
  - 启动时从 Parasail 直接导出精确的 `BLOSUM62` 矩阵与 256 项 ASCII 映射表（`load_parasail_blosum62`），将全部序列按 4 字节/ `u32` 打包后**一次性上传显存**。
  - **8 宽标量寄存器分块 Gotoh 核**：每线程负责 1 对序列，通过 `swapped` 标志始终令较短序列为 $q$（$L_q \le L_t$），通过 `reverse` 标志在核内原位反向索引（免去主机端翻转序列）。BLOSUM62 载入线程块共享内存 `smat[576]`；8 组 `h0..h7`、`e0..e7` 与 `q0..q7` 显式保存在标量寄存器中，避免动态数组索引引发的寄存器溢出（spill）。
  - **Block-local L2 友好 `scratch` 布局与动态分块**：相邻 8 宽条带间的边界 `(hu, fv)` 打包为单个 `u32`（各占 16 位），按线程块局部连续索引：
    $$\text{idx} = (\text{blockIdx} \cdot \text{scratch\_len} + j) \cdot \text{WG} + \text{local\_tid}$$
    在保持 warp/SIMD 组 100% 合并访存的同时，将活跃工作集压缩至 GPU L2 缓存内。CUDA 配置 `WG = 128`、批上限 `65,536`、scratch 池 256 MiB；`wgpu` 配置 `WG = 64`、批上限 `16,384`、scratch 池 64 MiB。最大 GPU 序列长度 `MAX_GPU_LEN = 8192`，由共享辅助函数 `next_chunk_len`（`gpu_sw.rs:406-428`）贪心装箱确保 $\lceil n / \text{WG} \rceil \cdot \max(L_t) \cdot \text{WG} \le \text{scratch\_words}$（$L_t \le 1024$ 跑满整批，长序列平滑缩小批大小）。
  - **饱和回退**：当 `best_s >= 32767` 时在条带边界立即 `break` 并返回 `-1`，由主线程汇总后交给 CPU 32 位 Parasail 精确重算。
- **双向动态工作窃取调度**（`align.rs:620-840`）：
  - 全部候选对先按 `(max_len, min_len)` 升序并行排序。
  - **1 个轻量喂料线程**从左端（短→长，上限 `gpu_limit`）每次领取 `gpu_batch` 对送入 GPU；`score_batch` 内部再按 `(min_len, max_len)` 排序——因外层已按 `max_len` 分桶、内层再按 `min_len` 排序，从而实现 **2D warp 一致性**（同 warp 内外层循环长度均高度接近）。前向命中的对在同一循环内紧接着做反向 GPU 评分。
  - **其余 $\max(1, N_{\text{threads}} - 1)$ 个 Rayon CPU 线程**从右端（长→短，含 $> 8192$ 超长蛋白）窃取任务：尾部 `max_len >= 1500` 时每次取 4 对（消除末尾拖尾），否则取 32 对（按 `u` 排序复用 `RawProfile`），并沿用 `forward_kernel`（Round 1 `Scan` / Round 2 `Striped`）。

---

## 4. Stage 1：锚点无关物种距离与根前四点见证

### 4.1 长度与双覆盖度归一化（`src/graph/normalize.rs:96-135`）

无论边来自内置 SW 还是外部 `--edges`，均先统一检验 `max(cov_u, cov_v) >= 0.35` 与 `passes_pairwise_evalue(B_uv, L_u, L_v, 1e-8)`。随后计算原始归一化分 $s_{uv}$：

$$s_{uv} = \frac{B_{uv}}{\sqrt{L_u L_v}} \cdot \sqrt{\max\!\big(\min(\text{cov}_u, \text{cov}_v),\, 10^{-6}\big)}$$

（当开启 `--no-refine` 时，直接取 $s_{uv} = J_{uv}$。）

**设计动机（抑制嵌合体与单结构域桥接）**：若 300 aa 双结构域蛋白 $A$ 与 100 aa 单结构域蛋白 $B$ 在共享结构域上 100% 相同，$\max(\text{cov}) = 1.0$ 会放行该边，但 $s_{AB}$ 会同时受到几何均值长度分母 $\sqrt{300 \times 100} \approx 173.2$ 与**较小覆盖度平方根** $\sqrt{1/3} \approx 0.577$ 的双重惩罚；而 300 aa 全长同源蛋白 $A'$ 的 $\sqrt{\min(\text{cov})} \approx 1.0$，从而清晰压低跨家族结构域融合桥（见 `test_parasail_chimera_dual_coverage_suppression`）。

### 4.2 锚点无关物种距离与边权归一化（`normalize.rs:77-93, 158-316`）

1. **物种对 RBH 中位数 $M_{AB}$**：对每对无序不同物种 $\{A, B\}$，先找出每条蛋白在对方物种中的严格最优命中（`>`，并列取先出现边），收集所有互为最优的边（RBH）的 $s_{uv}$ 并取中位数：
   $$M_{AB} = \operatorname{median}\big\{ s_{uv} : (u, v) \in \text{RBH}(A, B) \big\}$$
   若 $M_{AB} \le 10^{-9}$ 或无 RBH，则记为 `0`（未观测）。记所有正 $M_{AB}$ 的中位数为 `global_med`（缺省 `1.0`），最大值为 `max_med`（下界 $10^{-9}$）。
2. **锚点无关自比对中位数 $S_A$**：在释放序列前，对物种 $A$ 每条非空蛋白计算 exact BLOSUM62 对角自得分 $S_{\text{diag}}(u) = \sum_{c \in u} \text{B62}[c, c]$（模糊残基计 `0`），转为单位残基 bitscore 后取物种中位数：
   $$S_A^{\text{raw}} = \operatorname{median}_{u \in V_A}\!\left(\frac{\lambda_{\text{KA}} S_{\text{diag}}(u) - \ln K}{L_u \ln 2}\right), \qquad S_A = \max(S_A^{\text{raw}}, \text{max\_med})$$
   （`--no-refine` 时退化为 $S_A = \text{max\_med}$。）与以 $\max_{A \neq B} M_{AB}$ 为基准相比，自比对锚定 $S_A$ 仅取决于物种自身蛋白组成分，增删近缘姐妹物种**不会漂移**其余物种对的距离尺度；下界钳位 $\text{max\_med}$ 保证 $M_{AB} / \sqrt{S_A S_B} \le 1$。
3. **自诱导物种演化距离 $d(A, B)$**：
   $$d(A, B) = \begin{cases} 0, & A = B \\ \max\!\left(0,\; -\ln\!\left(\max\!\left(\dfrac{M_{AB}}{\sqrt{S_A S_B}},\, 10^{-6}\right)\right)\right), & M_{AB} > 0 \end{cases}$$
   对未观测物种对（$M_{AB} = 0$，如极远缘物种间零 RBH），在已观测距离矩阵上执行 **Floyd-Warshall 最短路度量闭包**填补（仅填补 `INFINITY` 项，不覆写已观测项）；若图仍不连通，则回退为 `max_obs_dist`（或 `1.0`）。这避免了远缘缺失物种对被误赋为较小距离。
4. **物种归一化边权 $w_{uv}$**：
   $$w_{uv} = \begin{cases} \dfrac{s_{uv}}{M_{AB}}, & A \neq B,\; M_{AB} > 0 \\[8pt] \dfrac{s_{uv}}{\text{global\_med}}, & A \neq B,\; M_{AB} = 0 \\[8pt] \dfrac{s_{uv}}{M_{A, B^*}}, & A = B \end{cases}$$
   其中 $M_{A, B^*} = \max_{B \neq A} M_{AB}$（无观测时取 `global_med`），即种内旁系直接以物种 $A$ 与其最近邻物种 $B^*$ 的 RBH 中位数归一化（早先使用的 $\sqrt{S_A \cdot M_{A, B^*}}$ 末端枝中点经跨 11 数据集消融证实与 $M_{A, B^*}$ 等效，已简化）。
5. **构图与剪枝**：仅保留 $w_{uv} \ge \text{min\_norm\_weight} = 0.15$ 的边；用 `UnionFind` 划分连通分量，丢弃节点数 $< 2$ 的孤立点，生成局部 CSR `ComponentGraph`，并按**节点数降序**排序（`normalize.rs:376`）以优化后续 Rayon 工作窃取均衡。

### 4.3 树无关根前四点见证重加权（`src/algo/witness.rs`）

这是 OrthoPath 区分**根前古复制（应惩罚）**与**根后复制/WGD（应保留）**的核心引擎。若当前分量中没有任何物种包含 $\ge 2$ 个拷贝，直接返回原始 `norm_weight`（`witness.rs:331-334`）。

```mermaid
flowchart TD
    E["输入边 (u, v), 物种 (A, B)"] --> W["collect_witnesses: 在多拷贝物种 C != A,B 中<br/>寻找满足归一化 4 点条件的见证集合 W"]
    W --> W0{"W 是否为空?"}
    W0 -- "是" --> RET0["保持原权重 w_uv"]
    W0 -- "否" --> SP{"--strict-pairwise?"}
    SP -- "是" --> ACT1["W_act = W, lambda_eff = lambda (3.0)"]
    SP -- "否" --> FL["软根深下界检验:<br/>max(d_wit) < 0.75 * d_root(A,B)?"]
    FL -- "是" --> FL1["lambda_eff = 0.15 * lambda (0.45)"]
    FL -- "否" --> FL2["lambda_eff = lambda (3.0)"]
    FL1 --> OG["collect_single_copy_outgroups:<br/>寻找单拷贝收敛外群, 计算 d_same"]
    FL2 --> OG
    OG --> PO["同深度对等外群覆盖:<br/>n_wit(>=0.75*d_same) >= n_out(>=0.75*d_same)?"]
    PO -- "是" --> ACT2["peer_override = true<br/>W_act = 全部 W"]
    PO -- "否" --> ACT3["W_act = { C in W : d_C > d_same }"]
    ACT1 --> NE["计算 Leinster-Cobbold N_eff(W_act)<br/>w_tilde = w_uv * exp(-lambda_eff * N_eff)"]
    ACT2 --> NE
    ACT3 --> NE
```

#### (1) 归一化四点见证（`collect_witnesses`, `witness.rs`）
设 $f = 1 + \delta$（默认 $\delta = 0.08$，即 $f = 1.08$）。对任意在分量中拥有 $\ge 2$ 个拷贝的候选物种 $C \notin \{A, B\}$（遍历 `covered[u]` 与 `covered[v]` 中较短者），记 $c_1 = \arg\max_{c \in C} w_{uc}$、$c_2 = \arg\max_{c \in C} w_{vc}$。当且仅当同时满足以下 3 条时，$C$ 成为 $(u, v)$ 的复制见证，并记录其深度 $d_C = \min(d(A, C), d(B, C))$：

1. **双拷贝分离**：$c_1, c_2$ 均存在且 $c_1 \neq c_2$。
2. **跨物种边主导**（仅当 $A \neq B$ 时检验）：$w_{uc_1} > f \cdot w_{uv}$ 且 $w_{vc_2} > f \cdot w_{uv}$。
3. **非交叉对角优势**：$w_{uc_1} > f \cdot w_{uc_2}$ 且 $w_{vc_2} > f \cdot w_{vc_1}$。

> **设计说明**：上述条件 3 在消去同物种对分母 $M_{AC}, M_{BC}$ 后即蕴含四点对角乘积不等式 $s_{uc_1} s_{vc_2} > f^2 s_{uc_2} s_{vc_1}$。原实现中的第 4 条 Buneman 原始分乘积条件（$s_{uc_1} s_{vc_2} > f^2 s_{uv} s_{c_1 c_2}$）经 11 数据集留一消融证实在条件 1–3 之上冗余且略微损伤精度（移除后 Open\_Orthobench / YGOB / COG16 全线略升，QfO 78 持平且 TreeFam-A 精确率略升），并可省去每候选物种 3 次二分查找，已移除。

#### (2) 单拷贝外群收敛保护（`collect_single_copy_outgroups`, `witness.rs`）
在默认模式（非 `--strict-pairwise`）下，取固定阈值 $\alpha = 0.70$（`WitnessParams::alpha`；原 `--witness balanced` / `0.50` 在全蛋白组基准上严格弱于 `0.70`，已移除）。遍历分量内每个物种 $O \notin \{A, B\}$，若满足：
1. **单拷贝收敛**：$u$ 与 $v$ 在 $O$ 中的最优命中为**同一蛋白** $o$。
2. **双侧对称性**：$\min(w_{uo}, w_{vo}) \ge \alpha \max(w_{uo}, w_{vo})$（防止远缘旁系单侧搭车）。
3. **外群反向主导**：$w_{uo} \ge \alpha \cdot \text{best\_w}[o, A]$ 且 $w_{vo} \ge \alpha \cdot \text{best\_w}[o, B]$（确保 $o$ 在 $A, B$ 中未更偏好其他拷贝）。

（原第 4 条原始分外群序 $s_{uv} \ge \alpha \min(s_{uo}, s_{vo})$ 经消融证实冗余且在 Open\_Orthobench 上略降精度，已移除。）

记录 $d_O = \min(d(A, O), d(B, O))$，令 $d_{\text{same}} = \max_O d_O$（无外群时为 `-1.0`）。

#### (3) 软根深下界与同深度对等外群覆盖（`witness.rs:254-284`）
- **全局根深**：在**全部全局物种**（含当前分量缺失的物种）上预计算 $d_{\text{root}}(A, B) = \max_{C \notin \{A, B\}} \min(d(A, C), d(B, C))$（`witness.rs:36-60`）。
- **软根深下界**（`root_floor = 0.75`, `shallow_scale = 0.15`）：若所有见证均位于浅层亚支（$\max_{C \in W} d_C < 0.75 \cdot d_{\text{root}}(A, B)$），则将衰减率从 $\lambda = 3.0$ 柔和降至 $\lambda_{\text{eff}} = 0.15 \times 3.0 = 0.45$（保护深层外群恰好丢失时的支系特有 WGD）。
- **同深度对等外群覆盖**：若 $d_{\text{same}} > 0$，设 $\text{cutoff} = 0.75 \cdot d_{\text{same}}$；统计深度 $\ge \text{cutoff}$ 的见证物种数 $n_{\text{wit}}$ 与单拷贝外群数 $n_{\text{out}}$。当 $n_{\text{wit}} > 0$ 且 $n_{\text{wit}} \ge n_{\text{out}}$ 时触发 `peer_override = true`，防止**单个外群发生次生旁系丢失**（伪单拷贝）一票否决真正的根前复制。
- **有效见证集**：若 `--strict-pairwise` 或 `peer_override`，保留全部 $W_{\text{act}} = W$；否则仅保留严格深于外群的见证 $W_{\text{act}} = \{ C \in W : d_C > d_{\text{same}} \}$。

#### (4) Leinster-Cobbold 有效支系数与指数衰减（`witness.rs:64-84, 290-291`）
设全局物种距离直径 $d_{\max} = \max_{X, Y} d(X, Y)$，核尺度 $\sigma = \max(0.5 \cdot d_{\max}, 10^{-6})$。计算 Leinster-Cobbold (2012) 相似度敏感物种丰富度（Hill 数阶 $q = 0$，等权分布下的 $^0 D^Z$）：

$$N_{\text{eff}}(W_{\text{act}}) = \sum_{i \in W_{\text{act}}} \frac{1}{\sum_{j \in W_{\text{act}}} \exp\!\left(-d(i, j) / \sigma\right)}, \qquad \tilde{w}_{uv} = w_{uv} \cdot \exp\!\left(-\lambda_{\text{eff}} \cdot N_{\text{eff}}(W_{\text{act}})\right)$$

- **防采样冗余**：10 个彼此仅隔 $0.1 d_{\max}$ 的近缘物种共同只贡献 $N_{\text{eff}} \approx 1.195$（而非 10）；而 3 个相距 $d_{\max}$ 的远缘门类贡献 $N_{\text{eff}} \approx 2.361$。
- **典型衰减幅度**：1 个深层独立见证（$\lambda = 3.0, N_{\text{eff}} = 1$）保留 $e^{-3} \approx 4.98\%$（压低 ~20×）；2 个独立见证保留 $e^{-6} \approx 0.25\%$（压低 ~403×）；而 1 个浅层见证（$\lambda_{\text{eff}} = 0.45$）仍保留 $e^{-0.45} \approx 63.8\%$。

---

## 5. Stage 2：`SeqGrow_MST` 与稀疏精确二分匹配

### 5.1 竞争缩放边权与隐式全局目标（`src/algo/paths.rs:153-199, 259-270`）

Stage 2 在每个连通分量内求解物种互斥的主干路径划分 $\mathcal{P}$。首先计算**仅用于匹配阶段**的竞争缩放边权 $\hat{w}_{uv}$（MST 排序与 Stage 3 合并仍使用原始 Witness 权重 $\tilde{w}_{uv}$）：
- 种内边（$A = B$）或 $\tilde{w}_{uv} \le 0$ 或 $s_{uv} \le 0$ 时，$\hat{w}_{uv} = 0$。
- 跨物种边（$A \neq B$）：
  $$\hat{w}_{uv} = \tilde{w}_{uv} \cdot \frac{s_{uv}}{b(u, B)} \cdot \frac{s_{uv}}{b(v, A)}, \qquad b(u, B) = \max_{x \in V_B} s_{ux}$$
  RBH 边乘子为 $1$，而仅为最优命中一半的非最优旁系边被二次压低至 $0.25\times$。

将物种 $S$ 的蛋白 $u$ 分配到不含 $S$ 成员的现有路径 $P$ 的整数净收益为（默认 $\tau = 0.25$，`WEIGHT_SCALE = 10^6`）：

$$\pi(u, P) = \operatorname{round}\!\left(10^6 \sum_{v \in P,\; \hat{w}_{uv} > 0} (\hat{w}_{uv} - \tau)\right)$$

注意：缺失边贡献 `0`（不扣 $-\tau$），而存活的弱边（$0 < \hat{w}_{uv} < \tau$）贡献负罚分；**仅 $\pi(u, P) > 0$ 的边**进入二分图。因此，每次为单个物种求解精确最大权部分二分匹配，实质上是对如下对称划分目标函数的**精确块坐标上升（block-coordinate ascent）**：

$$\mathcal{J}(\mathcal{P}) = \sum_{P \in \mathcal{P}} \sum_{\substack{\{u, v\} \subseteq P \\ \hat{w}_{uv} > 0}} (\hat{w}_{uv} - \tau) \qquad \text{s.t.} \quad |P \cap V_S| \le 1,\; \forall P \in \mathcal{P}, \forall S$$

### 5.2 Prim MST 生长与多物种精炼（`paths.rs:31-86, 271-295`）

1. **Prim MST 物种排序**：
   - 根物种：最大化 `(拷贝数, 关联正 Witness 边权和, 物种名)`（优先从拷贝最多的物种——如 WGD 后物种——起步，立即为每个旁系谱系播种独立平行路径）。
   - 后续迭代：每次加入最小化 `(到已选物种集的最小距离 d, Reverse(拷贝数), 物种名)` 的物种。先沿近缘物种逐层生长形成多物种锚点路径，再接入远缘物种，能有效解开局部噪声交叉（见 `test_seqgrow_mst_untangles_paralog_crossover`）。
2. **生长阶段**：按 MST 顺序逐物种调用 `place()`；未匹配蛋白创建新的单点路径。
3. **多物种坐标上升精炼**：按 `(Reverse(拷贝数), 物种名)` 排序，最多执行 `max_sweeps = 15` 轮。每轮依次将物种 $S$ 从当前划分中暂时移出（`exclude_species`，仅保留非空路径作为候选列），重新求解精确部分二分匹配；若某单点仍未匹配且其旧路径为空，则复用原路径 ID 避免虚假 `changed`。任意一整轮无任何成员变动即提前收敛。
4. **过滤输出**：`into_paths()` 仅返回长度 $\ge 2$ 的路径，按首节点局部 ID 升序排列；未成路径的单点留给 Stage 3 处理。

### 5.3 零虚拟列稀疏最大权部分二分匹配（`src/algo/paths/matching.rs`）

常规 Hungarian 算法处理“允许行/列未匹配（收益 0）”需填充 $R$ 个虚拟列并构造稠密矩阵，在巨型超家族上达 $O((R+C)^3)$。`matching.rs` 实现了一个**零虚拟列、稀疏、完全精确的 `i64` 求解器**（在单测 `sparse_matching_equals_kuhn_munkres_profit` 中与 `pathfinding::kuhn_munkres` 逐例验证收益严格相等）：

1. **独立连通块拆分**（`split_blocks`, `matching.rs:54-100`）：用 `UnionFind` 将正收益边拆分为若干互不相交的二分连通块（仅对有边顶点分配节点），保留行序与升序列序；单行或单列块直接 $O(|E_b|)$ 取最大值（并列取最小行/列）。
2. **短边转置与贪心初始化**（`matching.rs:219-259`）：若 $R_b > C_b$ 则转置，始终从较小一侧 $m = \min(R_b, C_b)$ 发起增广。转为最小化负收益 $c_{rc} = -\pi_{rc}$：置列势 $v_c = 0$，行势 $u_r = -\max_c \pi_{rc}$，并贪心匹配每行遇到的首条紧边（$\pi_{rc} = -u_r$ 且列空闲）。
3. **带虚拟未匹配出口的 Dijkstra 最短增广路**（`augment`, `matching.rs:150-214`）：
   - 维护降低费用（reduced cost）$c'_{rc} = -\pi_{rc} - u_r - v_c \ge 0$ 与最小堆 `BinaryHeap<(Reverse<i64>, usize)>`（惰性删除；同距离优先弹出较大列号）。
   - 每访问一行 $r$（距离 $d_r$），同步更新**虚拟未匹配出口** `exit_cost = min(exit_cost, d_r - u_r)`（对应让 $r$ 以收益 0 退出的路径总增广代价，等价于 $m$ 个虚拟列但零内存开销）。
   - 若 `next_column()` 弹出的最小列代价满足 `cost >= exit_cost`（并列时优先保持未匹配以保留原匹配稳定性），则释放 `exit_row` 并沿 `from_row` 翻转交替路回 `start`；若弹出空闲列 `col`，则翻转至 `col`。
   - 对偶势更新（仅遍历已访问行与 `touched` 列并惰性重置）：已访问行若 $d_r < \delta$ 则 $u_r \mathrel{+}= \delta - d_r$；已定标列若 $d_c < \delta$ 则 $v_c \mathrel{-}= \delta - d_c$。

---

## 6. Stage 3：深度感知支流重组与配对直系同源导出

在 `--strict-pairwise` 模式下跳过 Stage 3 合并，每条主干路径直接作为一个独立 OG（`algo/mod.rs:104-113`）。默认模式下调用 `merge_tributaries`（`src/algo/reassemble.rs:346-386`）：

### 6.1 批量原子化的残余单点挂载（`attach_leftover_singletons`, `reassemble.rs:152-199`）

初始群集为 Stage 2 产出的全部主干路径（$|P| \ge 2$）。对分量内每个未分配顶点 $v$（如物种特有近期复制或未能接入路径的片段），遍历其所有**正 Witness 边** $\tilde{w}_{vu} > 0$（**包含种内边**，使近期 in-paralog 可借末端枝中点权重挂回姐妹拷贝所在路径），对每条相邻路径 $P$ 计算：

$$\text{score}(v, P) = \left(\max_{u \in P} \tilde{w}_{vu}\right) \cdot \sqrt{\frac{|\{u \in P : \tilde{w}_{vu} > 0\}|}{|P|}}$$

选取最高分路径（并列取最小路径索引），若 $\text{score} \ge \text{leftover\_thr} = 0.20$ 则暂存待挂载。**所有单点均基于原始路径并行语义完成打分后再一次性批量提交**，保证结果严格与输入蛋白顺序无关，且杜绝单点级联成链。

### 6.2 冻结内部内聚度与对数距离合并预算（`reassemble.rs:83-110, 202-343`）

- **簇状态与冻结内聚度**：对每个簇 $A$ 统计其物种集合 $\text{sp}(A)$、系统发育跨度 $\text{span}(A) = \max_{x, y \in \text{sp}(A)} d(x, y)$，以及（含 6.1 挂载单点后的）内部正 Witness 边之和 `within_sum` 与边数 `within_count`，定义内聚度 $c(A) = \text{within\_sum} / \max(\text{within\_count}, 1)$。**关键设计**：当簇 $A$ 吸收簇 $B$ 时，仅累加各自原有的 `within_sum` 与 `within_count`，**绝不纳入跨簇桥接边**（`reassemble.rs:244-246`），防止合并一条较弱支流后拉低基准内聚度进而诱发与远缘古旁系的雪球式链式合并。
- **跨簇合并评分**：对存在 $k_{AB} > 0$ 条正 Witness 边的簇对 $(A, B)$：
  $$\bar{w}_{AB} = \frac{1}{k_{AB}} \sum_{\substack{u \in A, v \in B \\ \tilde{w}_{uv} > 0}} \tilde{w}_{uv}, \qquad \phi_{AB} = \frac{k_{AB}}{|A| \cdot |B|}, \qquad S(A, B) = \bar{w}_{AB}\sqrt{\phi_{AB}}$$
  参考内聚度取几何均值 $r_{AB} = \sqrt{c(A) c(B)}$（若为 0 则回退 `0.5`），相对内聚比为 $q(A, B) = S(A, B) / r_{AB}$。
- **相对复制深度代理 $\rho(A, B)$**：设全局根跨度 $R = d_{\max}$：
  $$\rho(A, B) = \begin{cases} \operatorname{clamp}\!\left(\dfrac{\min(\text{span}(A), \text{span}(B))}{R},\; 0,\; 1\right), & R > 0 \text{ 且 } \text{sp}(A) \cap \text{sp}(B) \neq \emptyset \\ 0, & \text{否则} \end{cases}$$
- **对数距离合并预算**（默认 $\theta_0 = \text{min\_ratio} = 0.14$，$p = \text{depth\_pow} = 4.0$）：
  $$\theta(\rho) = \theta_0^{\frac{1}{1 + \rho^p}} \iff -\ln \theta(\rho) = \frac{-\ln \theta_0}{1 + \rho^p}$$
  当 $q(A, B) \ge \theta(\rho)$ 时允许合并。在对数距离空间中，允许的额外分化间隙随 $\rho^4$ 平滑收紧至一半：

| $\rho$（相对深度） | 典型演化场景 | 阈值 $\theta(\rho)$ | 相对 $\theta_0$ 倍数 |
|---:|---|---:|---:|
| `0.00` | 物种完全互补（无重叠）或单物种重叠 | `0.1400` | `1.00×` |
| `0.25` | 极浅层近缘复制 | `0.1411` | `1.01×` |
| `0.50` | 支系中层 WGD（跨度占根一半） | `0.1572` | `1.12×` |
| `0.75` | 较深层支系复制 | `0.2246` | `1.60×` |
| `0.90` | 接近根部的古复制 | `0.3051` | `2.18×` |
| `1.00` | 跨根古旁系同源群 | `0.3742` | `2.67×` |

- **稀疏凝聚执行**：维护按 `(score, Reverse(a), Reverse(b))`（$a < b$）排序的最大堆与递增版本号 `version`（`reassemble.rs:51-80, 323-342`）。每次弹出最高分有效候选（跳过版本号过期项），由较小 ID 簇 $a$ 吸收 $b$，合并 $b$ 的双向邻接表至 $a$，并重算 $a$ 的所有相邻边重新入堆。因合并仅对整条路径做并集、从不切分路径，**路径–OG 归属 100% 一致**。

### 6.3 配对直系同源导出（`pairs_with_best`, `reassemble.rs:397-474`）

开启 `--emit-pairs` 或 `--strict-pairwise` 时输出（**不影响 OG 分组**），为以下三类跨物种无向基因对的去重并集，输出权重为直连边的 Witness 权重 $\tilde{w}_{uv}$（若无直连边则记 `0.0`）：

1. **同路径对**：每条主干路径 $P$ 内任意两不同蛋白 $(u, v)$。
2. **全部正分 RBH（含并列）**：跨物种边满足 $s_{uv} > 0$ 且 $s_{uv} = b(u, \text{sp}(v))$ 且 $s_{uv} = b(v, \text{sp}(u))$。
3. **共直系同源（Co-orthologs）**：对每条正分种内边 $(u, p)$（双向检验），若枢轴 $p$ 位于某路径 $P$ 且 $u \notin P$（未分配或位于另一条路径），则对 $P$ 中每个满足 $\text{sp}(v) \neq \text{sp}(u)$ 的蛋白 $v$，当且仅当满足以下条件时输出 $(u, v)$：
   $$s_{up} \ge \max\!\big(s_{pv},\; b(u, \text{sp}(v))\big)$$
   （若 $(p, v)$ 无直连边则 $s_{pv} = 0$。）

### 6.4 全局确定性编号与输出文件（`algo/mod.rs:145-215`, `io/writer.rs`）

- OG 按 `(Reverse(成员数), 最小全局ID对应蛋白名)` 稳定排序，编号 `OG0000001` 起。
- 路径按 `(所属 OG ID, Reverse(成员数), 最小全局ID对应蛋白名)` 稳定排序，编号 `P0000001` 起。
- 配对按 `(min(u, v), max(u, v))` 升序排列。
- 默认输出：`orthogroups.tsv`（OrthoFinder 兼容格式）、`ortholog_paths.tsv`、`species_distances.tsv`（4 位小数）。可选输出：`ortholog_pairs.tsv`（5 位小数）、`edges.bin`、`path_seqs/P0000001.faa`（80 列折行）、`ogs.json`、`run_stats.json`。

---

## 7. 预设模式与完整参数速查表

### 7.1 运行预设与互斥约束（`src/cli.rs`）

| 模式 | 种子模式 | `min_jaccard` | 挽救 `rescue_max` | Witness 保护 | Stage 3 合并 | 冲突选项 |
|---|---|---:|---:|---|---|---|
| 默认 | `m12(1110111)` | `0.012` | `300` | 开启 | 开启 | — |
| `--fast` | `m12(111010111)` | `0.015` | `0`（跳过） | 开启 | 开启 | `--sensitive` |
| `--sensitive` | `m12(1110111)` | `0.008`（`-k` 下 `0.0025`） | `300` | 开启 | 开启 | `--fast`, `--edges`, `--no-refine` |
| `--no-refine` | 同上 | 同上 | `0`（跳过） | 开启 | 开启 | `--sensitive`, `--gpu` |
| `--strict-pairwise` | 沿用 | 沿用 | 沿用 | **关闭外群保护** | **跳过** | —（自动启用 `--emit-pairs`） |

### 7.2 CLI 参数与内部固定常量

| 参数 / 常量 | 默认值 | 定义位置 | 作用 |
|---|---:|---|---|
| `alpha`（内部） | `0.70` | `witness.rs` (`WitnessParams::alpha`) | 单拷贝外群对称与反向主导容忍度 |
| `--delta` ($\delta$) | `0.08` | `cli.rs:141` | 四点见证相对容差（$f = 1 + \delta = 1.08$） |
| `--lambda` ($\lambda$) | `3.0` | `cli.rs:146` | 有效见证支系指数衰减率 |
| `--tau` ($\tau$) | `0.25` | `cli.rs:151` | Stage 2 路径边净收益阈值 |
| `--min-ratio` ($\theta_0$) | `0.14` | `cli.rs:156` | Stage 3 零重叠基准相对内聚阈值 |
| `--min-jaccard` | 依模式（默认 `0.012`） | `cli.rs` | 自定义种子 Jaccard 候选阈值（区间 `(0, 1]`，覆盖预设默认值；与 `--edges` / `--sensitive` 互斥） |
| `--rescue-max` | `300` | `cli.rs:131` | 全对挽救最大分量大小 |
| `max_postings` | `2000` | `kmer.rs:45` | 倒排索引全局高频种子裁剪上限 |
| `MAX_BLOCK_POSTINGS` | `25,000,000` | `kmer.rs:10` | 单块倒排表上限（~100 MiB） |
| `gap_open` / `gap_extend` | `12` / `1` | `align.rs:146-148` | BLOSUM62 仿射空位罚分（Parasail/GPU 约定 `12 + (L-1)*1`，严格等价 NCBI BLAST 默认 `11/1`） |
| `max_pair_evalue` | `1e-8` | `align.rs:148`, `normalize.rs:54` | 配对内禀 Karlin-Altschul E-value 阈值 |
| `min_max_cov` | `0.35` | `align.rs:149`, `normalize.rs:55` | 双端较大覆盖度下限 |
| `two_hop_top_k` | `40` | `align.rs:151` | 巨型分量二跳挽救每节点邻居上限 |
| `MAX_GPU_LEN` | `8192` | `gpu_sw.rs:12` | GPU 处理的最大单序列长度 |
| `min_norm_weight` | `0.15` | `normalize.rs:56` | 归一化边权入图下限 |
| `root_floor` | `0.75` | `witness.rs:29` | 软根深下界与对等外群截断比例 |
| `shallow_scale` | `0.15` | `witness.rs:30` | 浅层见证 $\lambda$ 衰减系数 |
| `max_sweeps` | `15` | `paths.rs:24` | Stage 2 坐标上升精炼最大轮数 |
| `WEIGHT_SCALE` | `1_000_000.0` | `paths.rs:11` | 二分匹配收益定点缩放因子 |
| `leftover_thr` | `0.20` | `reassemble.rs:23` | Stage 3a 残余单点挂载阈值 |
| `depth_pow` ($p$) | `4.0` | `reassemble.rs:24` | Stage 3b 复制深度指数 |
| 外部 TSV `evalue_max` | `1e-3` | `lib.rs:186, 188` | 外部 BLAST6/DIAMOND 导入初筛阈值 |

---

## 8. 复杂度、并行化、确定性与测试覆盖

设 $N$ 为总蛋白数，$S$ 为物种数，$L$ 为平均序列长度，$P$ 为总 posting 数，$E_0$ 为 SW 候选对数，$E$ 为存活边数；单个连通分量记为 $n$ 个节点、$e$ 条边、$s$ 个局部物种。

### 8.1 分阶段复杂度汇总

| 阶段 | 时间复杂度 | 关键空间复杂度 | 并行方式 |
|---|---|---|---|
| 种子索引 (`kmer.rs`) | $O(N L + P \log(\text{avg\_post}) + B \sum_u \sum_{k \in S(u)} |L_k|)$ | $O(\text{key\_space}/4 + \min(P, 2.5\times 10^7) + N_{\text{thr}} \cdot \text{block\_len})$ | Rayon 无锁原子散射 + 64 块并行排序 + 动态 64-行批次扫描 |
| SW 精比对 (`align.rs`) | $O(E_0 L^2 / W_{\text{SIMD}})$（GPU 另分摊） | $O(E_0)$（CSR/边）+ $O(L)$（SIMD 仅存单行） | Rayon 动态 128-目标块；`--gpu` 为 1 喂料线程 + $(T-1)$ CPU 双向窃取 |
| 归一化 (`normalize.rs`) | $O(NL + E \log \deg + S^3)$（仅缺 RBH 时运行 $S^3$） | $O(E + S^2 + N)$ | 单线程顺序扫描（保证 RBH 并列稳定） |
| Stage 1c 见证 (`witness.rs`) | $O(s^2 S + e \cdot (s \log \deg + s^2))$ | $O(n s)$ 稠密 `best_w/best_node` 表 | 外层分量并行；当 $e \ge 8192$ 时边级再启用 Rayon 并行 |
| Stage 2 路径 (`paths.rs`) | $O(s^2 + \text{sweeps} \cdot \sum_{\text{block}} m_b E_b \log V_b)$ | $O(n + e)$ | 外层分量并行（块内顺序求解，无嵌套池开销） |
| Stage 3 重组 (`reassemble.rs`) | $O((e + K^2) \log K)$（稀疏堆，$K$ 为路径数） | $O(n + e)$ | 外层分量并行 |

### 8.2 确定性与顺序不变性

- **跨线程确定性**：同一份输入在 1 线程与 $T$ 线程下，纯 CPU 路径严格确定（`kmer` 每行升序、`align` 输出按 `(u, v)` 排序、`ComponentGraph` 邻接表升序、`witness` 固定物种序、`paths` 使用 `i64` 定点化 + 严格 tie-break、`reassemble` 批量挂载 + 版本号堆 + `(score, Reverse(a), Reverse(b))`）。
- **存在微弱输入顺序依赖的环节**（仅在极端严格并列 `==` 时触发）：
  1. `normalize.rs:189` 与 `witness.rs:348` 中 `best_hit` 使用严格 `>`，同分时取 `(u, v)` 序中先出现的边；
  2. `matching.rs:252` 贪心初始化按邻接表遇边顺序取首条紧边；
  3. `algo/mod.rs:178` 全局排序对成员数相同且首蛋白名相同的极罕见情况保留分量序。

### 8.3 自动化测试矩阵

核心演化正确性由 `tests/evolution_cases.rs` 及各模块内单测（共 33 项，`cargo test --features gpu`）覆盖：
- **索引与内存**：`spaced_seeds_ignore_only_masked_positions`、`target_blocked_csr_matches_single_block_exactly`。
- **比对与嵌合体**：`reverse_pass_keeps_short_local_hit_below_coverage_threshold`、`align_recovers_exact_span_for_shifted_domain`、`pairwise_karlin_altschul_scales_with_protein_lengths`、`gpu_sw_matches_parasail_exactly`、`test_parasail_chimera_dual_coverage_suppression`。
- **距离与见证**：`unobserved_species_pair_uses_metric_closure_and_intra_uses_nearest_median`、`test_four_species_2r_wgd_vs_preroot_end_to_end`。
- **匹配与路径**：`sparse_matching_equals_kuhn_munkres_profit`（随机稀疏/稠密矩形矩阵对比 `kuhn_munkres`）、`equal_cost_exits_keep_the_original_matching`、`test_seqgrow_mst_untangles_paralog_crossover`、`path_competition_penalizes_a_weaker_raw_match`、`test_giant_superfamily_sparse_solver`（40 物种 × 100 亚家族 = 4,000 节点单分量压测）。
- **重组与配对**：`test_duplication_depth_separates_root_spanning_paralogs`、`tied_merges_discard_stale_scores_after_cluster_growth`、`singleton_batch_attachment_is_order_independent`、`reciprocal_hits_include_ties_without_paths_and_never_duplicate_path_pairs`、`copy_must_match_both_the_pivot_and_its_best_alternative`。

---

## 9. 深度设计分析：优势、理论局限与源码核查发现

### 9.1 五大核心设计亮点

1. **全链路尺度与采样不变性**：从配对内禀 E-value（$L_u L_v$）、自比对锚定 $S_A$、最近邻 RBH 中位数归一化，到 Leinster-Cobbold 有效支系数 $N_{\text{eff}}$，每一步都显式消除了库大小与近缘物种冗余采样的耦合，整体逻辑自洽。
2. **参数极简且具物理意义**：核心推理阶段（Stage 1c + 2 + 3）仅 4 个暴露 CLI 参数（$\delta, \lambda, \tau, \theta_0$，另含内部固定 $\alpha = 0.70$），每个都有清晰的概率/度量解释（如 $\ln(1+\delta)$ 为对角优势下界，$-\ln\theta_0$ 为对数距离合并预算）。
3. **“先拆主干、再按深度重组”的双层一致性**：既避开了扁平 MCL 对单参数的脆弱性，又天然产出了无旁系污染的 1:1 路径（适合直接建树）与包含完整 WGD ohnolog 的根级 OG。
4. **工程细节与算法紧密咬合**：双位图 Rank 压缩、目标分块保等价、无回溯两遍 SW + 前向覆盖度剪枝、零虚拟列稀疏匹配、以及分阶段主动释放 `seq_buf`/`AlignedEdge`，使百万蛋白级数据也能在极低内存下运行。
5. **通用且轻量的异构 GPU 设计**：对外仅暴露一个 `--gpu` 开关，Linux 自动用动态 CUDA 绕开无头容器缺失 Vulkan 的痛点，其余平台用 `wgpu` 覆盖 Metal/AMD/Intel/NVIDIA；共用同一双向工作窃取调度器。

### 9.2 理论边界与潜在局限

1. **固定 `max_postings = 2000` 在超大规模（$S \ge 1000$）下的退化**：`kmer.rs:45` 将高频裁剪写死为 2000，且 `kcounts[u]` 计入的是裁剪前的全部唯一种子，因此 `J(u, v)` 是精确 Jaccard 的保守下界。在 10–100 物种下能有效屏蔽泛在结构域；若扩展至数千物种，单个保守单拷贝基因的每个种子都会出现在 $> 2000$ 条蛋白中被屏蔽，届时应将 `max_postings` 改为随 $S$ 自适应缩放（如 $\max(2000, c \cdot S)$）。
2. **未观测物种对的距离与边权回退不对称**（`normalize.rs:269-295, 313`）：当 $M_{AB} = 0$ 时，$d(A, B)$ 通过 Floyd-Warshall 度量闭包赋以较大距离，但边权归一化分母却回退为 `global_med`（全局中位数，通常远高于极远缘物种对的真实预期 $M_{AB}$），会轻微压低极远缘物种间仅存的少数超保守直系同源边。
3. **共直系同源导出不展开 off-path many-to-many 对**（`reassemble.rs:453-470`）：`pairs_with_best` 仅在 $p$ 位于某路径 $P$ 上时将 $p$ 的同物种拷贝 $u$ 与 $P$ 中成员 $v$ 配对；若物种 $A$ 的 $u_1$ 与物种 $B$ 的 $u_2$ 均为挂在主干路径外的残余单点，二者不会通过共直系同源规则彼此配对（除非它们互为 RBH 或各自构成第二条平行路径）。这有利于保持高精度，但在极端高频独立复制家族中可能略微牺牲 many-to-many 召回率。
4. **Stage 1c 稠密 `best_w/best_node` 表在巨型分量上的内存**：`witness.rs:337-338` 为每分量分配 `8 * n * s` 字节（`best_w` 与 `best_node` 各 `4 * n * s`）。在当前 $S \le 100$ 场景下极快且小巧（如 $n = 10{,}000, s = 100$ 仅 8 MB）；若未来面对 $n = 10^5, s = 10^3$ 的单一巨型超家族，单分量即需 ~800 MB，需切换为稀疏表。
5. **非锚定反向 SW 与 CPU/GPU 极微量并列差异**：`align.rs:307` 的反向扫描在翻转前缀上运行无约束局部 SW（而非锚定起点 `(0, 0)`）。当某条蛋白对存在多个得分完全相同的最优局部比对时，CPU Parasail SIMD 与 GPU 8 宽条带扫描在严格 `>` 上的遍历顺序不同，可能选出端点相差几个残基的并列最优解，导致恰好卡在 `cov = 0.35` 边界的极少数边被取舍（实测 12 物种酵母 855,430 条边中仅相差 ~16 条，即 **0.002%**，最终 5,333 个 OG 与 61,439 个已分配蛋白字节级完全一致）。
6. **$\rho(A, B)$ 复用 `span` 对根部采样依赖与 `within_sum` 的初始包含范围**：Stage 3 用 `min(span(A), span(B)) / d_max` 近似复制深度，若数据集本身缺失真正深层外群（如仅含某单一支系），$d_{\max}$ 缩小会使该支系内的浅层 WGD 在 $\rho$ 上接近 1.0 而更难合并（这在定义上符合“相对于输入物种集 LCA 的根级 OG”语义）。此外，Stage 3a 挂载的单点边会先计入初始 `within_sum`，随后 Stage 3b 的跨簇合并桥才被冻结排除（`reassemble.rs:368-374`）。

### 9.3 源码核查发现的微小文档/实现偏差

以下 4 处为本次通读源码时核对出的微小差异（均不影响算法正确性，记录供后续顺手同步）：

1. **`README.md` 块并行描述偏旧**：`README.md:11` 称二分匹配 “parallelized across independent blocks for giant components”，实际 `matching.rs:18-19` 因外层分量已由 Rayon 并行，块循环为顺序执行。
2. **压缩格式文档遗漏 `.xz`**：`README.md:36` 与 `cli.rs:66` 仅列出 `.gz/.bz2/.zst`，而 `fasta.rs:11` 实际已支持 `.xz`。
3. **`--gpu` 帮助文案未提及 CUDA**：`cli.rs:125` 仍写为 “via wgpu”，而 Linux 端 `gpu_sw.rs:76-79` 已改为优先动态加载 CUDA 后端、再回退 `wgpu`。
4. **MST 物种名 tie-break 方向不对称**：`paths.rs:57` 在 `max_by` 中选根物种时并列偏好字典序**较大**的物种名，而 `paths.rs:77` 在 `min_by` 中选后续物种时并列偏好字典序**较小**的物种名（两者均完全确定）。
