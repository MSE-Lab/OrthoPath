#include "kmer/idf_calculator.hpp"

#include <unordered_set>

namespace kmer {

void IDFCalculator::BuildIDFIndex(const std::vector<std::map<int, MinHashSketch>>& all_sketches, 
                                  int k_size) {
    Clear();
    
    // 统计每个 k-mer 在多少个基因组中出现
    std::unordered_map<KmerHash, size_t> kmer_frequency;
    
    // 遍历所有基因组
    for (const auto& genome_sketches : all_sketches) {
        auto it = genome_sketches.find(k_size);
        if (it == genome_sketches.end() || it->second.IsEmpty()) {
            continue;
        }
        
        const auto& sketch = it->second;
        ++total_genomes_;
        
        // 统计该基因组中的所有 k-mer
        std::unordered_set<KmerHash> unique_kmers;
        for (KmerHash hash : sketch.hashes) {
            unique_kmers.insert(hash);
        }
        
        // 更新频率统计
        for (KmerHash hash : unique_kmers) {
            kmer_frequency[hash]++;
        }
    }
    
    // 计算每个 k-mer 的 IDF 值
    for (const auto& [hash, freq] : kmer_frequency) {
        double idf = CalculateIDF(total_genomes_, freq);
        idf_index_[hash] = idf;
    }
}

double IDFCalculator::GetIDF(KmerHash kmer_hash) const {
    auto it = idf_index_.find(kmer_hash);
    if (it != idf_index_.end()) {
        return it->second;
    }
    return 1.0;  // 默认值：如果 k-mer 不在索引中，使用默认权重
}

double IDFCalculator::WeightedJaccardSimilarity(const MinHashSketch& sketch1, 
                                                const MinHashSketch& sketch2) const {
    if (sketch1.IsEmpty() || sketch2.IsEmpty()) {
        return 0.0;
    }
    
    // 计算加权交集和并集
    double weighted_intersection = 0.0;
    double weighted_union = 0.0;
    
    // 使用两个指针遍历已排序的 sketch
    size_t i = 0, j = 0;
    std::unordered_set<KmerHash> processed;  // 避免重复计算
    
    while (i < sketch1.hashes.size() || j < sketch2.hashes.size()) {
        KmerHash hash1 = (i < sketch1.hashes.size()) ? sketch1.hashes[i] : UINT64_MAX;
        KmerHash hash2 = (j < sketch2.hashes.size()) ? sketch2.hashes[j] : UINT64_MAX;
        
        if (hash1 < hash2) {
            // hash1 只在 sketch1 中
            if (processed.find(hash1) == processed.end()) {
                double idf = GetIDF(hash1);
                weighted_union += idf;
                processed.insert(hash1);
            }
            ++i;
        } else if (hash1 > hash2) {
            // hash2 只在 sketch2 中
            if (processed.find(hash2) == processed.end()) {
                double idf = GetIDF(hash2);
                weighted_union += idf;
                processed.insert(hash2);
            }
            ++j;
        } else {
            // hash1 == hash2，在交集中
            if (processed.find(hash1) == processed.end()) {
                double idf = GetIDF(hash1);
                weighted_intersection += idf;
                weighted_union += idf;
                processed.insert(hash1);
            }
            ++i;
            ++j;
        }
    }
    
    if (weighted_union == 0.0) {
        return 0.0;
    }
    
    return weighted_intersection / weighted_union;
}

}  // namespace kmer

