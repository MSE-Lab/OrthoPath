#pragma once

#include <cstdint>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <optional>

namespace kmer {

// 蛋白之间的相似度边（用于 IPPS）
struct ProteinEdge {
    int protein_idx_u = 0;
    int protein_idx_v = 0;
    float similarity = 0.0f;           // 原始 Jaccard 相似度
    float enhanced_similarity = 0.0f;   // 增强后的相似度（用于 IPPS）
};

struct ProteinSketch {
    std::string protein_id;
    std::string genome_id;
    std::string sequence;
    std::vector<uint64_t> hashes;

    ProteinSketch() = default;
    ProteinSketch(std::string pid, std::string gid, std::string seq, std::vector<uint64_t> h)
        : protein_id(std::move(pid)), genome_id(std::move(gid)),
          sequence(std::move(seq)), hashes(std::move(h)) {}
};

struct ProteinFamily {
    int family_id;
    std::string representative_protein;
    std::string representative_sequence;
    int member_count;
    int genomes_covered;
    double genome_coverage;
    std::vector<std::pair<std::string, std::string>> members;
};

struct SimpleMCLOptions {
    double similarity_threshold = 0.3;
    double inflation = 1.8;
    int max_iterations = 64;
    double epsilon = 1e-4;
    int top_k = 256;
};

class ProteinClusterer {
public:
    ProteinClusterer(int k, double similarity_threshold,
                     double min_genome_coverage, int threads = 1)
        : k_(k), similarity_threshold_(similarity_threshold),
          min_genome_coverage_(min_genome_coverage), threads_(threads) {}

    void add_protein(const std::string& protein_id, const std::string& genome_id,
                     const std::string& sequence);

    std::vector<ProteinFamily> cluster(int64_t max_pairwise);
    std::vector<ProteinFamily> cluster(int64_t max_pairwise,
                                       const std::optional<SimpleMCLOptions>& mcl_options);

    int protein_count() const { return static_cast<int>(proteins_.size()); }

    // 获取所有蛋白之间的相似度边（用于 IPPS）
    const std::vector<ProteinEdge>& get_edges() const { return edges_; }

    // 获取蛋白 ID 到索引的映射
    const std::unordered_map<std::string, int>& get_protein_index() const { return protein_to_idx_; }

    // 获取蛋白索引到基因组 ID 的映射
    std::unordered_map<int, std::string> get_protein_to_genome() const {
        std::unordered_map<int, std::string> result;
        for (const auto& [pid, idx] : protein_to_idx_) {
            auto it = protein_to_genome_.find(pid);
            if (it != protein_to_genome_.end()) {
                result[idx] = it->second;
            }
        }
        return result;
    }

    // 获取蛋白索引到蛋白 ID 的映射（用于 IPPS 输出可读的蛋白 ID）
    const std::unordered_map<int, std::string>& get_idx_to_protein() const { return idx_to_protein_; }

    // 获取蛋白 ID 到序列的映射（用于 --refine 的家族内 SW 精比对）
    const std::unordered_map<std::string, std::string>& get_protein_sequences() const {
        return protein_sequences_;
    }

    // 获取 k-mer 大小（用于 --refine 的 Mash identity 估算）
    int get_k() const { return k_; }

    // 设置是否启用第二阶段（零散蛋白种子扩展补全）
    void setEnableRescue(bool enable) { enable_rescue_ = enable; }

    // 设置被过滤家族输出文件（可选，默认不输出）
    void setFilteredOutput(const std::string& path) { filtered_output_path_ = path; }

    // 设置 CN 加权参数 (weight = λ × similarity + (1-λ) × Jaccard_neighbors)
    void setCNLambda(float lambda) { cn_lambda_ = lambda; }

    // 检查 CN 分数是否已计算
    bool isCNScoreComputed() const { return cn_scores_computed_; }

    // 计算所有边的共同邻居分数和增强相似度（用于 IPPS 路径挖掘）
    void computeCNScore();

    // OG 内全对全补边：确保每个 OG 内部连通（只要共享 >= 1 个 kmer 就建边）
    // 聚类阈值保持不变（>= similarity_threshold_），补边阈值降到 0（> 0）
    void fillOGEdges(const std::vector<ProteinFamily>& families);

    static std::vector<uint64_t> hash_protein_kmer(const std::string& sequence, int k, uint64_t seed);

private:
    int k_;
    double similarity_threshold_;
    double min_genome_coverage_;
    int threads_;

    std::vector<ProteinSketch> proteins_;
    std::unordered_map<std::string, std::string> protein_sequences_;
    std::unordered_map<std::string, std::string> protein_to_genome_;
    std::unordered_map<std::string, int> protein_to_idx_;  // 蛋白 ID → 索引（用于 IPPS）
    std::unordered_map<int, std::string> idx_to_protein_;  // 索引 → 蛋白 ID（用于 IPPS）
    std::vector<ProteinEdge> edges_;                      // 所有蛋白对相似度边（用于 IPPS）
    std::unordered_map<int, std::unordered_set<int>> neighbor_index_;  // 邻居索引: protein_idx -> 邻居集合
    bool cn_scores_computed_ = false;                   // 标记 CN 分数是否已计算
    float cn_lambda_ = 0.7f;                            // CN 加权参数: weight = λ × similarity + (1-λ) × Jaccard_neighbors
    bool enable_rescue_ = true;                         // 第二阶段（零散蛋白种子扩展补全）开关
    std::string filtered_output_path_;                  // 被过滤家族输出文件（可选，空则不输出）

    double jaccard_similarity(const std::vector<uint64_t>& s1, const std::vector<uint64_t>& s2);

    std::vector<std::vector<int>> build_lsh_candidates();

    std::vector<std::vector<int>> greedy_cluster(const std::vector<std::vector<int>>& candidates);

    std::vector<std::vector<int>> mcl_cluster(const std::vector<std::vector<int>>& candidates,
                                               const SimpleMCLOptions& options);

    // 构建邻居索引（用于共同邻居计算）
    void buildNeighborIndex();

    std::vector<ProteinFamily> filter_and_build_families(
        const std::vector<std::vector<int>>& clusters);
};

std::vector<ProteinSketch> load_proteins_from_json(const std::string& json_path);

std::vector<std::vector<int>> run_simple_mcl(
        const std::vector<ProteinSketch>& proteins,
        const std::vector<std::vector<int>>& candidates,
        const SimpleMCLOptions& options,
        int threads);

}  // namespace kmer
