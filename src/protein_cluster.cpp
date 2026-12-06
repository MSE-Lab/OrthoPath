#include "kmer/ipps_engine.hpp"
#include "kmer/protein_cluster.hpp"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <numeric>
#include <unordered_set>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace kmer {

namespace {

// ---- MurmurHash3_x64_128-style splitmix64 ----

static uint64_t splitmix64(uint64_t x) {
    x = (x + 0x9e3779b97f4a7c15ULL) & 0xFFFFFFFFFFFFFFFFULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL & 0xFFFFFFFFFFFFFFFFULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL & 0xFFFFFFFFFFFFFFFFULL;
    x = x ^ (x >> 31);
    return x;
}

static uint64_t hash_bytes(const uint8_t* data, size_t len, uint64_t seed) {
    uint64_t h = splitmix64(seed);
    size_t i = 0;
    for (; i + 8 <= len; i += 8) {
        uint64_t chunk;
        std::memcpy(&chunk, data + i, 8);
        h = splitmix64(h ^ chunk);
    }
    if (i < len) {
        uint64_t chunk = 0;
        std::memcpy(&chunk, data + i, len - i);
        h = splitmix64(h ^ chunk);
    }
    h = splitmix64(h ^ len);
    return h;
}

// ---- AA encoding ----

static inline int aa_to_bits(char aa) {
    switch (std::toupper(static_cast<unsigned char>(aa))) {
        case 'A': return 0;  case 'R': return 1;  case 'N': return 2;  case 'D': return 3;
        case 'C': return 4;  case 'E': return 5;  case 'Q': return 6;  case 'G': return 7;
        case 'H': return 8;  case 'I': return 9;  case 'L': return 10; case 'K': return 11;
        case 'M': return 12; case 'F': return 13; case 'P': return 14; case 'S': return 15;
        case 'T': return 16; case 'W': return 17; case 'Y': return 18; case 'V': return 19;
        default:  return 20;
    }
}

// ---- Protein k-mer hashing ----
// 提取所有 k-mer 的哈希值，去重后全部保留，用于 Jaccard 计算

std::vector<uint64_t> build_protein_sketch(const std::string& sequence,
                                            int k, uint64_t seed) {
    const int n = static_cast<int>(sequence.size());
    if (n < k) return {};
    
    // 预分配哈希向量（估算：每个位置约产生一个有效 k-mer）
    std::vector<uint64_t> hashes;
    hashes.reserve(n - k + 1);
    
    // 缓冲区（按 k 动态分配，避免固定数组越界）
    std::vector<uint8_t> buf(static_cast<size_t>(k));
    
    const int last_valid = n - k;
    for (int i = 0; i <= last_valid; ++i) {
        bool valid = true;
        for (int j = 0; j < k; ++j) {
            int bits = aa_to_bits(sequence[i + j]);
            if (bits >= 20) { valid = false; break; }
            buf[j] = static_cast<uint8_t>(bits);
        }
        if (valid) {
            uint64_t h = hash_bytes(buf.data(), static_cast<size_t>(k), seed);
            hashes.push_back(h);
        }
    }

    // 去重
    std::sort(hashes.begin(), hashes.end());
    hashes.erase(std::unique(hashes.begin(), hashes.end()), hashes.end());

    // 返回已排序的去重哈希数组
    return hashes;
}

}  // anonymous namespace

// ---- ProteinClusterer ----

void ProteinClusterer::add_protein(const std::string& protein_id,
                                   const std::string& genome_id,
                                   const std::string& sequence) {
    uint64_t seed = 42;
    auto hashes = build_protein_sketch(sequence, k_, seed);
    if (hashes.empty()) return;

    int idx = static_cast<int>(proteins_.size());
    proteins_.emplace_back(protein_id, genome_id, sequence, std::move(hashes));
    protein_sequences_[protein_id] = sequence;
    protein_to_genome_[protein_id] = genome_id;
    protein_to_idx_[protein_id] = idx;
    idx_to_protein_[idx] = protein_id;
}

double ProteinClusterer::jaccard_similarity(
        const std::vector<uint64_t>& s1, const std::vector<uint64_t>& s2) {
    if (s1.empty() || s2.empty()) return 0.0;
    size_t i = 0, j = 0;
    size_t inter = 0;
    while (i < s1.size() && j < s2.size()) {
        if (s1[i] == s2[j]) { ++inter; ++i; ++j; }
        else if (s1[i] < s2[j]) { ++i; }
        else { ++j; }
    }
    size_t uni = s1.size() + s2.size() - inter;
    return static_cast<double>(inter) / static_cast<double>(uni);
}

// ---- Direct hash index for candidate finding ----
// More efficient than LSH: index each hash and find shared proteins directly
// Since we verify Jaccard similarity anyway, just find any shared hash

std::vector<std::vector<int>> ProteinClusterer::build_lsh_candidates() {
    int n = static_cast<int>(proteins_.size());
    if (n == 0) return {};

    // Direct hash index: hash_value -> [protein_indices]
    std::unordered_map<uint64_t, std::vector<int>> hash_index;
    hash_index.reserve(n * 300);

    for (int i = 0; i < n; ++i) {
        for (uint64_t h : proteins_[i].hashes) {
            hash_index[h].push_back(i);
        }
    }

    // Find all pairs that share at least one hash
    std::vector<std::vector<int>> candidates(n);
    std::unordered_set<uint64_t> seen_pair;

    for (auto& [h, members] : hash_index) {
        int m = static_cast<int>(members.size());
        if (m <= 1 || m > 50000) continue;
        // 注意：超过 5 万个蛋白共享的 k-mer 太通用，跳过以避免候选对爆炸

        for (int i = 0; i < m; ++i) {
            for (int j = i + 1; j < m; ++j) {
                int p1 = members[i];
                int p2 = members[j];
                uint64_t pair_key = (static_cast<uint64_t>(std::min(p1, p2)) << 32) |
                                    static_cast<uint64_t>(std::max(p1, p2));
                if (seen_pair.insert(pair_key).second) {
                    candidates[p1].push_back(p2);
                    candidates[p2].push_back(p1);
                }
            }
        }
    }

    return candidates;
}

std::vector<std::vector<int>> ProteinClusterer::greedy_cluster(
        const std::vector<std::vector<int>>& candidates) {
    int n = static_cast<int>(proteins_.size());
    if (n == 0) return {};

    // Union-Find for single-linkage clustering
    std::vector<int> parent(n), rank(n);
    std::iota(parent.begin(), parent.end(), 0);
    std::fill(rank.begin(), rank.end(), 0);

    auto find = [&](int x) {
        while (parent[x] != x) {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        return x;
    };

    auto unite = [&](int a, int b) {
        int ra = find(a), rb = find(b);
        if (ra == rb) return;
        if (rank[ra] < rank[rb]) std::swap(ra, rb);
        parent[rb] = ra;
        if (rank[ra] == rank[rb]) ++rank[ra];
    };

    // Phase 1: build all edges via candidates and Jaccard similarity
    // Process all candidates: for each protein, iterate through its candidates
    // and compute Jaccard. Use a lock-free approach: each thread builds a
    // local edge list, merge at the end.
    std::vector<std::vector<int>> local_candidates(n);

    #pragma omp parallel for schedule(dynamic, 1000) num_threads(threads_)
    for (int i = 0; i < n; ++i) {
        const auto& h1 = proteins_[i].hashes;
        if (h1.empty()) continue;

        std::vector<int> accepted;
        for (int j : candidates[i]) {
            if (j <= i) continue;  // only forward to avoid duplicate work
            const auto& h2 = proteins_[j].hashes;
            if (h2.empty()) continue;

            size_t a = 0, b = 0, inter = 0;
            while (a < h1.size() && b < h2.size()) {
                if (h1[a] == h2[b]) { ++inter; ++a; ++b; }
                else if (h1[a] < h2[b]) { ++a; }
                else { ++b; }
            }
            size_t uni = h1.size() + h2.size() - inter;
            double sim = uni == 0 ? 0.0 : static_cast<double>(inter) / static_cast<double>(uni);

            if (sim >= similarity_threshold_) {
                accepted.push_back(j);
            }
        }
        local_candidates[i] = std::move(accepted);
    }

    // Phase 2: Union-Find union all accepted edges
    // Also record edges with similarity for IPPS
    for (int i = 0; i < n; ++i) {
        const auto& h1 = proteins_[i].hashes;
        if (h1.empty()) continue;
        for (int j : local_candidates[i]) {
            unite(i, j);
            // Compute and record similarity for IPPS path scoring
            const auto& h2 = proteins_[j].hashes;
            if (!h2.empty()) {
                size_t a = 0, b = 0, inter = 0;
                while (a < h1.size() && b < h2.size()) {
                    if (h1[a] == h2[b]) { ++inter; ++a; ++b; }
                    else if (h1[a] < h2[b]) { ++a; }
                    else { ++b; }
                }
                size_t uni = h1.size() + h2.size() - inter;
                double sim = uni == 0 ? 0.0 : static_cast<double>(inter) / static_cast<double>(uni);
                edges_.push_back({i, j, static_cast<float>(sim)});
            }
        }
    }

    // Phase 3: collect clusters from Union-Find
    std::unordered_map<int, std::vector<int>> comps;
    for (int i = 0; i < n; ++i) {
        comps[find(i)].push_back(i);
    }

    std::vector<std::vector<int>> clusters;
    clusters.reserve(comps.size());
    for (auto& kv : comps) {
        clusters.push_back(std::move(kv.second));
    }
    return clusters;
}

std::vector<std::vector<int>> ProteinClusterer::mcl_cluster(
        const std::vector<std::vector<int>>& candidates,
        const SimpleMCLOptions& options) {
    return run_simple_mcl(proteins_, candidates, options, threads_);
}

std::vector<ProteinFamily> ProteinClusterer::filter_and_build_families(
        const std::vector<std::vector<int>>& clusters) {
    int num_genomes = 0;
    {
        std::unordered_set<std::string> gs;
        for (const auto& p : proteins_) gs.insert(p.genome_id);
        num_genomes = static_cast<int>(gs.size());
    }
    int min_members = std::max(1, static_cast<int>(min_genome_coverage_ * num_genomes));

    // Step 1: 收集通过过滤的家族成员索引
    std::vector<std::vector<int>> filtered_clusters;
    std::vector<int> filtered_by_coverage(static_cast<size_t>(num_genomes) + 1, 0);
    std::vector<std::vector<int>> seed_clusters;   // 覆盖 >= 80% 的种子家族（第二阶段扩展）
    std::ofstream fall;
    if (!filtered_output_path_.empty()) {
        fall.open(filtered_output_path_);   // 可选输出被过滤家族（默认不输出）
    }
    for (const auto& cluster : clusters) {
        std::unordered_set<std::string> gs_in_cluster;
        for (int idx : cluster) gs_in_cluster.insert(proteins_[idx].genome_id);
        const int n_gs = static_cast<int>(gs_in_cluster.size());
        if (n_gs >= min_members) {
            filtered_clusters.push_back(cluster);
        } else {
            filtered_by_coverage[static_cast<size_t>(n_gs)]++;
            if (n_gs * 5 >= num_genomes * 4) {   // 覆盖 >= 80% 基因组，作为种子家族
                seed_clusters.push_back(cluster);
            }
            if (fall.is_open()) {
                fall << n_gs << "\t" << cluster.size() << "\t";
                for (size_t i = 0; i < cluster.size(); ++i) {
                    if (i > 0) fall << ",";
                    fall << proteins_[cluster[i]].protein_id;
                }
                fall << "\n";
            }
        }
    }
    if (fall.is_open()) {
        fall.close();
        std::cerr << "[OrthoPath] Filtered family members written to " << filtered_output_path_ << "\n";
    }
    // 统计被 min-coverage 过滤的家族（覆盖基因组数分布）
    long total_filtered = 0;
    for (int c = 0; c <= num_genomes; ++c) total_filtered += filtered_by_coverage[static_cast<size_t>(c)];
    if (total_filtered > 0) {
        std::cerr << "[OrthoPath] Families filtered by min-coverage (by genome count):\n";
        for (int c = 0; c <= num_genomes; ++c) {
            if (filtered_by_coverage[static_cast<size_t>(c)] > 0) {
                std::cerr << "  " << c << " genomes: "
                          << filtered_by_coverage[static_cast<size_t>(c)] << " families\n";
            }
        }
    }

    if (enable_rescue_) {
    // Step 1.5: 第二阶段（零散蛋白唯一联系补全）
    // 思路: 只从"零散蛋白"(第一阶段没聚进任何全覆盖家族)里, 找和【唯一】一个种子家族
    //       有联系(Jaccard >= 0.05)的蛋白补进去; 和多个家族有联系的舍弃(有歧义)。
    const double refine_threshold = 0.05;

    // occupied = 第一阶段全覆盖家族的蛋白(不能动)
    std::unordered_set<int> occupied;
    for (const auto& cluster : filtered_clusters) {
        for (int idx : cluster) occupied.insert(idx);
    }

    // 种子家族成员 -> 种子家族编号
    std::unordered_map<int, int> seed_member_to_fam;
    for (size_t fi = 0; fi < seed_clusters.size(); ++fi) {
        for (int idx : seed_clusters[fi]) {
            seed_member_to_fam[idx] = static_cast<int>(fi);
        }
    }

    // hash 索引: k-mer -> 种子家族成员(快速找候选, 避免遍历所有蛋白)
    std::unordered_map<uint64_t, std::vector<int>> hash_index;
    for (const auto& [idx, fi] : seed_member_to_fam) {
        for (uint64_t h : proteins_[idx].hashes) {
            hash_index[h].push_back(idx);
        }
    }
    // 跳过"通用 k-mer"(被太多成员共享的), 避免候选爆炸
    const size_t kMaxMembersPerHash = 1000;
    for (auto it = hash_index.begin(); it != hash_index.end(); ) {
        if (it->second.size() > kMaxMembersPerHash) {
            it = hash_index.erase(it);
        } else {
            ++it;
        }
    }

    // 对每个零散蛋白, 找它和哪些种子家族有联系（OpenMP 并行）
    std::unordered_map<int, std::vector<int>> rescue_map;  // 家族编号 -> 补进的零散蛋白
#ifdef _OPENMP
    const int n_threads = omp_get_max_threads();
    std::vector<std::unordered_map<int, std::vector<int>>> thread_rescue(
        static_cast<size_t>(n_threads));
    #pragma omp parallel
    {
        const int tid = omp_get_thread_num();
        auto& local_rescue = thread_rescue[static_cast<size_t>(tid)];
        #pragma omp for schedule(dynamic, 200)
        for (int i = 0; i < static_cast<int>(proteins_.size()); ++i) {
            if (occupied.count(i)) continue;   // 只处理零散蛋白
            // 记录每个种子家族的最大 Jaccard
            std::unordered_map<int, double> best_sim_per_fam;
            std::unordered_set<int> checked;    // 已算过 Jaccard 的成员(去重)
            for (uint64_t h : proteins_[i].hashes) {
                auto it = hash_index.find(h);
                if (it == hash_index.end()) continue;
                for (int idx : it->second) {
                    if (checked.count(idx)) continue;   // 去重
                    checked.insert(idx);
                    const double sim = jaccard_similarity(proteins_[i].hashes,
                                                          proteins_[idx].hashes);
                    if (sim >= refine_threshold) {
                        const int fam = seed_member_to_fam[idx];
                        double& best = best_sim_per_fam[fam];
                        if (sim > best) best = sim;
                    }
                }
            }
            // 选 Jaccard 最高的家族（唯一最高才补，并列舍弃）
            if (!best_sim_per_fam.empty()) {
                int best_fam = -1;
                double best_sim = -1.0;
                bool tie = false;
                for (const auto& [fam, sim] : best_sim_per_fam) {
                    if (sim > best_sim) { best_sim = sim; best_fam = fam; tie = false; }
                    else if (sim == best_sim) { tie = true; }
                }
                if (!tie && best_fam >= 0) {
                    local_rescue[best_fam].push_back(i);
                }
            }
        }
    }
    // 合并各线程的结果
    for (const auto& local : thread_rescue) {
        for (const auto& [fi, idxs] : local) {
            rescue_map[fi].insert(rescue_map[fi].end(), idxs.begin(), idxs.end());
        }
    }
#else
    for (int i = 0; i < static_cast<int>(proteins_.size()); ++i) {
        if (occupied.count(i)) continue;   // 只处理零散蛋白
        std::unordered_map<int, double> best_sim_per_fam;
        std::unordered_set<int> checked;
        for (uint64_t h : proteins_[i].hashes) {
            auto it = hash_index.find(h);
            if (it == hash_index.end()) continue;
            for (int idx : it->second) {
                if (checked.count(idx)) continue;
                checked.insert(idx);
                const double sim = jaccard_similarity(proteins_[i].hashes,
                                                      proteins_[idx].hashes);
                if (sim >= refine_threshold) {
                    const int fam = seed_member_to_fam[idx];
                    double& best = best_sim_per_fam[fam];
                    if (sim > best) best = sim;
                }
            }
        }
        if (!best_sim_per_fam.empty()) {
            int best_fam = -1;
            double best_sim = -1.0;
            bool tie = false;
            for (const auto& [fam, sim] : best_sim_per_fam) {
                if (sim > best_sim) { best_sim = sim; best_fam = fam; tie = false; }
                else if (sim == best_sim) { tie = true; }
            }
            if (!tie && best_fam >= 0) {
                rescue_map[best_fam].push_back(i);
            }
        }
    }
#endif

    // 补进种子家族 + 记录边 + 晋升
    std::vector<std::vector<int>> rescued_clusters;
    for (auto& [fi, idxs] : rescue_map) {
        std::vector<int>& seed = seed_clusters[fi];
        for (int idx : idxs) {
            // 记录边(零散蛋白和种子家族成员的边, Jaccard >= 0.05)
            for (int s : seed) {
                const double sim = jaccard_similarity(proteins_[idx].hashes,
                                                      proteins_[s].hashes);
                if (sim >= refine_threshold) {
                    edges_.push_back({idx, s, static_cast<float>(sim)});
                }
            }
            seed.push_back(idx);
        }
        std::unordered_set<std::string> gs;
        for (int idx : seed) gs.insert(proteins_[idx].genome_id);
        if (static_cast<int>(gs.size()) >= min_members) {
            rescued_clusters.push_back(seed);
        }
    }
    if (!rescued_clusters.empty()) {
        filtered_clusters.insert(filtered_clusters.end(),
                                 rescued_clusters.begin(), rescued_clusters.end());
    }
    std::cerr << "[OrthoPath] Stage-2 rescue: recovered " << rescued_clusters.size()
              << " full-coverage families from " << seed_clusters.size() << " seed families\n";
    }

    // Step 2: 对每个家族内的所有蛋白对计算相似度，确保家族内两两都有边
    // 构建已有边的集合（无向图，用 (min,max) 作为 key）
    std::unordered_set<int64_t> existing_edges;
    for (const auto& e : edges_) {
        int a = e.protein_idx_u, b = e.protein_idx_v;
        if (a > b) std::swap(a, b);
        int64_t key = (static_cast<int64_t>(a) << 32) | static_cast<int64_t>(b);
        existing_edges.insert(key);
    }

    // 对每个家族，补充缺失的边
    for (const auto& cluster : filtered_clusters) {
        int cluster_size = static_cast<int>(cluster.size());
        for (int i = 0; i < cluster_size; ++i) {
            for (int j = i + 1; j < cluster_size; ++j) {
                int idx_i = cluster[i];
                int idx_j = cluster[j];
                int a = idx_i, b = idx_j;
                if (a > b) std::swap(a, b);
                int64_t key = (static_cast<int64_t>(a) << 32) | static_cast<int64_t>(b);

                // 如果这条边不存在，计算相似度
                if (existing_edges.find(key) == existing_edges.end()) {
                    double sim = jaccard_similarity(proteins_[idx_i].hashes,
                                                   proteins_[idx_j].hashes);
                    if (sim >= similarity_threshold_) {
                        edges_.push_back({idx_i, idx_j, static_cast<float>(sim)});
                        existing_edges.insert(key);
                    }
                }
            }
        }
    }

    // Step 3: 构建 ProteinFamily 结构
    std::vector<ProteinFamily> families;
    for (const auto& cluster : filtered_clusters) {
        std::unordered_set<std::string> gs_in_cluster;
        for (int idx : cluster) gs_in_cluster.insert(proteins_[idx].genome_id);

        if (static_cast<int>(gs_in_cluster.size()) < min_members) continue;

        // Pick representative: longest sequence
        int best_idx = cluster[0];
        size_t best_len = proteins_[best_idx].sequence.size();
        for (size_t i = 1; i < cluster.size(); ++i) {
            int idx = cluster[i];
            if (proteins_[idx].sequence.size() > best_len) {
                best_len = proteins_[idx].sequence.size();
                best_idx = idx;
            }
        }

        ProteinFamily fam;
        fam.family_id = static_cast<int>(families.size());
        fam.representative_protein = proteins_[best_idx].protein_id;
        fam.representative_sequence = proteins_[best_idx].sequence;
        fam.member_count = static_cast<int>(cluster.size());
        fam.genomes_covered = static_cast<int>(gs_in_cluster.size());
        fam.genome_coverage = static_cast<double>(gs_in_cluster.size()) / num_genomes;
        fam.members.reserve(cluster.size());
        for (int idx : cluster) {
            fam.members.emplace_back(proteins_[idx].protein_id, proteins_[idx].genome_id);
        }
        families.push_back(std::move(fam));
    }

    std::sort(families.begin(), families.end(),
              [](const ProteinFamily& a, const ProteinFamily& b) {
                  return a.genome_coverage > b.genome_coverage;
              });
    for (size_t i = 0; i < families.size(); ++i) {
        families[i].family_id = static_cast<int>(i);
    }
    return families;
}

std::vector<ProteinFamily> ProteinClusterer::cluster(int64_t max_pairwise) {
    return cluster(max_pairwise, std::nullopt);
}

std::vector<ProteinFamily> ProteinClusterer::cluster(int64_t max_pairwise,
                                                      const std::optional<SimpleMCLOptions>& mcl_options) {
    (void)max_pairwise;  // 预留参数：候选对上限（当前未实现剪枝）
    int n = static_cast<int>(proteins_.size());
    if (n == 0) return {};

    auto candidates = build_lsh_candidates();

    std::vector<std::vector<int>> clusters;
    if (mcl_options.has_value()) {
        clusters = mcl_cluster(candidates, *mcl_options);
    } else {
        clusters = greedy_cluster(candidates);
    }
    return filter_and_build_families(clusters);
}

// ─────────────────────────────────────────────
// 构建邻居索引
// 用于快速查找每个蛋白的邻居集合
// ─────────────────────────────────────────────
void ProteinClusterer::buildNeighborIndex() {
    neighbor_index_.clear();

    for (const auto& edge : edges_) {
        neighbor_index_[edge.protein_idx_u].insert(edge.protein_idx_v);
        neighbor_index_[edge.protein_idx_v].insert(edge.protein_idx_u);
    }
}

// ─────────────────────────────────────────────
// 计算所有边的共同邻居分数和增强相似度
// Enhanced_Weight = λ × similarity + (1-λ) × Jaccard_neighbors
// 其中 Jaccard_neighbors = CN / |N(u) ∪ N(v)|
// CN = |N(u) ∩ N(v)|（共同邻居数量）
// ─────────────────────────────────────────────
void ProteinClusterer::computeCNScore() {
    if (edges_.empty()) {
        return;
    }

    // 先构建邻居索引
    buildNeighborIndex();

    // 对每条边计算 CN 和 AA
    for (auto& edge : edges_) {
        int A = edge.protein_idx_u;
        int B = edge.protein_idx_v;

        auto it_A = neighbor_index_.find(A);
        auto it_B = neighbor_index_.find(B);

        if (it_A == neighbor_index_.end() || it_B == neighbor_index_.end()) {
            edge.enhanced_similarity = edge.similarity;
            continue;
        }

        const auto& neighbors_A = it_A->second;
        const auto& neighbors_B = it_B->second;

        int cn = 0;
        int degree_A = static_cast<int>(neighbors_A.size());
        int degree_B = static_cast<int>(neighbors_B.size());

        for (int X : neighbors_A) {
            if (neighbors_B.count(X) > 0) {
                cn++;
            }
        }

        // 计算 Jaccard 邻居相似度: CN / |N(A) ∪ N(B)| = CN / (degree(A) + degree(B) - CN)
        float jaccard_neighbors = 0.0f;
        int union_size = degree_A + degree_B - cn;
        if (union_size > 0) {
            jaccard_neighbors = static_cast<float>(cn) / static_cast<float>(union_size);
        }

        // 计算增强权重: weight = λ × similarity + (1-λ) × Jaccard_neighbors
        edge.enhanced_similarity = cn_lambda_ * edge.similarity + (1.0f - cn_lambda_) * jaccard_neighbors;
    }

    cn_scores_computed_ = true;
}

// ─────────────────────────────────────────────
// ─────────────────────────────────────────────
// OG 内全对全补边：确保连通性
// 只要共享 >= 1 个 kmer（Jaccard > 0）就建边
// 聚类阈值保持不变（>= similarity_threshold_），补边阈值降到 0
// ─────────────────────────────────────────────
void ProteinClusterer::fillOGEdges(const std::vector<ProteinFamily>& families) {
    std::cout << "[FillOGEdges] Starting OG edge filling...\n";

    // 建立已存在边的集合（用于去重）
    std::unordered_set<uint64_t> existing_edges;
    for (const auto& edge : edges_) {
        uint64_t key = (static_cast<uint64_t>(std::min(edge.protein_idx_u, edge.protein_idx_v)) << 32) |
                       static_cast<uint32_t>(std::max(edge.protein_idx_u, edge.protein_idx_v));
        existing_edges.insert(key);
    }

    // 建立 protein_id -> idx 的映射
    std::unordered_map<std::string, int> pid_to_idx;
    for (const auto& [pid, idx] : protein_to_idx_) {
        pid_to_idx[pid] = idx;
    }

    int64_t new_edges_added = 0;
    int64_t skipped_already_exists = 0;

    // 遍历每个 family（OG）
    for (const auto& family : families) {
        if (family.members.size() < 2) continue;

        // 收集该 OG 内的蛋白索引
        std::vector<int> og_proteins;
        og_proteins.reserve(family.members.size());
        for (const auto& [pid, gid] : family.members) {
            auto it = pid_to_idx.find(pid);
            if (it != pid_to_idx.end()) {
                og_proteins.push_back(it->second);
            }
        }

        if (og_proteins.size() < 2) continue;

        // OG 内全对全计算 Jaccard
        for (size_t i = 0; i < og_proteins.size(); ++i) {
            const auto& hashes1 = proteins_[og_proteins[i]].hashes;
            if (hashes1.empty()) continue;

            for (size_t j = i + 1; j < og_proteins.size(); ++j) {
                int u = og_proteins[i];
                int v = og_proteins[j];

                // 检查边是否已存在
                uint64_t key = (static_cast<uint64_t>(std::min(u, v)) << 32) |
                               static_cast<uint32_t>(std::max(u, v));
                if (existing_edges.count(key)) {
                    ++skipped_already_exists;
                    continue;
                }

                const auto& hashes2 = proteins_[v].hashes;
                if (hashes2.empty()) continue;

                // 计算 Jaccard
                size_t a = 0, b = 0, inter = 0;
                while (a < hashes1.size() && b < hashes2.size()) {
                    if (hashes1[a] == hashes2[b]) { ++inter; ++a; ++b; }
                    else if (hashes1[a] < hashes2[b]) { ++a; }
                    else { ++b; }
                }
                size_t uni = hashes1.size() + hashes2.size() - inter;
                double sim = uni == 0 ? 0.0 : static_cast<double>(inter) / static_cast<double>(uni);

                // 补边阈值：sim > 0（共享 >= 1 个 kmer）
                if (sim > 0.0) {
                    edges_.push_back({
                        u, v,
                        static_cast<float>(sim),  // similarity
                        static_cast<float>(sim)   // enhanced_similarity（未启用 CN boost 时等于 similarity）
                    });
                    existing_edges.insert(key);
                    ++new_edges_added;
                }
            }
        }
    }

    std::cout << "[FillOGEdges] Added " << new_edges_added << " new edges\n";
    std::cout << "[FillOGEdges] Skipped (already exists): " << skipped_already_exists << "\n";
    std::cout << "[FillOGEdges] Total edges now: " << edges_.size() << "\n";
}

}  // namespace kmer
