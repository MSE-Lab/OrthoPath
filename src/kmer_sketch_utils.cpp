#include "kmer/kmer_sketch_utils.hpp"

#include <algorithm>
#include <unordered_map>

namespace kmer {

// FracMinHash 的最大哈希值（64 位无符号整数的最大值）
// 与 Sourmash 完全一致
constexpr KmerHash kMinHashMaxHash = 0xFFFFFFFFFFFFFFFFULL;

KmerHash ComputeFracMinHashThreshold(std::size_t scaled) {
    if (scaled == 0) {
        return 0;  // 表示 num minhash 模式
    }
    if (scaled == 1) {
        return kMinHashMaxHash;  // 保留所有哈希
    }
    // 与 Sourmash 一致：max_hash = MINHASH_MAX_HASH / scaled
    // 例如 scaled=1000 时，max_hash = 2^64 / 1000 ≈ 1.84 × 10^19
    return static_cast<KmerHash>(kMinHashMaxHash / static_cast<KmerHash>(scaled));
}

// ============== FixedHash 模式（Num MinHash）==============
// 从所有独特 k-mer 中选择最小的 sketch_size 个
std::vector<KmerCount> SelectTopKmerCounts(const std::vector<KmerHash>& hashes,
                                           std::size_t sketch_size) {
    if (hashes.empty() || sketch_size == 0) {
        return {};
    }

    // 首先统计每个独特哈希值的真实频次
    std::unordered_map<KmerHash, uint32_t> count_map;
    for (KmerHash h : hashes) {
        count_map[h]++;
    }

    // 对独特哈希值排序，选择最小的 sketch_size 个
    std::vector<KmerHash> sorted_unique_hashes;
    sorted_unique_hashes.reserve(count_map.size());
    for (const auto& [hash, count] : count_map) {
        sorted_unique_hashes.push_back(hash);
    }
    std::sort(sorted_unique_hashes.begin(), sorted_unique_hashes.end());

    // 选择最小的 sketch_size 个独特哈希值
    std::size_t take_count = std::min(sketch_size, sorted_unique_hashes.size());
    std::vector<KmerHash> selected_hashes(sorted_unique_hashes.begin(),
                                         sorted_unique_hashes.begin() + take_count);

    // 为每个选中的独特哈希值，记录其在整个基因组中的真实频次
    std::vector<KmerCount> results;
    results.reserve(selected_hashes.size());
    for (KmerHash hash : selected_hashes) {
        uint32_t real_count = count_map[hash];
        results.push_back({hash, real_count});
    }

    // 按哈希值排序（保持一致性）
    std::sort(results.begin(), results.end(),
              [](const KmerCount& a, const KmerCount& b) {
                  return a.hash < b.hash;
              });

    return results;
}

// ============== FracMinHash 模式（与 Sourmash 一致）==============
// 保留所有哈希值小于等于 max_hash 的 k-mer
std::vector<KmerCount> SelectFracMinHash(const std::vector<KmerHash>& hashes,
                                          KmerHash max_hash) {
    if (hashes.empty() || max_hash == 0) {
        return {};
    }

    // 统计满足条件的哈希值的频次
    std::unordered_map<KmerHash, uint32_t> count_map;
    for (KmerHash h : hashes) {
        // FracMinHash 逻辑：只保留 h <= max_hash 的哈希
        if (h <= max_hash) {
            count_map[h]++;
        }
    }

    if (count_map.empty()) {
        return {};
    }

    // 转换为 KmerCount 向量
    std::vector<KmerCount> results;
    results.reserve(count_map.size());
    for (const auto& [hash, count] : count_map) {
        results.push_back({hash, count});
    }

    // 按哈希值排序（保持一致性）
    std::sort(results.begin(), results.end(),
              [](const KmerCount& a, const KmerCount& b) {
                  return a.hash < b.hash;
              });

    return results;
}

// ============== 外部调用接口 ==============

// FixedHash 模式：从基因组中提取代表性 k-mer
std::vector<KmerCount> ExtractRepresentativeKmers(const std::string& fasta_path,
                                                  int k_size,
                                                  std::size_t sketch_size,
                                                  MoleculeType molecule) {
    KmerExtractor extractor(k_size, molecule);
    auto hashes = extractor.ExtractKmers(fasta_path, /*canonical=*/true);
    return SelectTopKmerCounts(hashes, sketch_size);
}

// FracMinHash 模式：从基因组中提取 FracMinHash k-mer
std::vector<KmerCount> ExtractFracMinHashKmers(const std::string& fasta_path,
                                               int k_size,
                                               KmerHash max_hash,
                                               MoleculeType molecule) {
    KmerExtractor extractor(k_size, molecule);
    auto hashes = extractor.ExtractKmers(fasta_path, /*canonical=*/true);
    return SelectFracMinHash(hashes, max_hash);
}

// FULL 模式：提取所有 k-mer（不采样）
std::vector<KmerCount> ExtractAllKmers(const std::string& fasta_path,
                                       int k_size,
                                       MoleculeType molecule) {
    KmerExtractor extractor(k_size, molecule);
    auto hashes = extractor.ExtractKmers(fasta_path, /*canonical=*/true);

    if (hashes.empty()) {
        return {};
    }

    std::unordered_map<KmerHash, uint32_t> count_map;
    for (KmerHash h : hashes) {
        count_map[h]++;
    }

    std::vector<KmerCount> results;
    results.reserve(count_map.size());
    for (const auto& [hash, count] : count_map) {
        results.push_back({hash, count});
    }

    std::sort(results.begin(), results.end(),
              [](const KmerCount& a, const KmerCount& b) {
                  return a.hash < b.hash;
              });

    return results;
}

// 提取 k-mer 并记录位置信息（用于分布分析）
std::vector<KmerHit> ExtractKmersWithPositions(const std::string& fasta_path,
                                               int k_size,
                                               bool canonical,
                                               MoleculeType molecule) {
    KmerExtractor extractor(k_size, molecule);
    return extractor.ExtractKmersWithPositions(fasta_path, canonical);
}

}  // namespace kmer
