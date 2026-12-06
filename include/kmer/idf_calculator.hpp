#pragma once

#include "kmer/minhash.hpp"
#include <map>
#include <unordered_map>
#include <vector>
#include <cstdint>
#include <cmath>

namespace kmer {

/**
 * IDF（逆文档频率）计算器
 * 用于计算每个 k-mer 的特异性权重
 */
class IDFCalculator {
public:
    /**
     * 从多个 sketch 构建 IDF 索引
     * @param sketches 所有参考基因组的 sketch 列表（每个基因组可能有多个 k 值的 sketch）
     * @param k_size 当前计算的 k 值
     */
    void BuildIDFIndex(const std::vector<std::map<int, MinHashSketch>>& all_sketches, int k_size);
    
    /**
     * 获取 k-mer 的 IDF 值
     * @param kmer_hash k-mer 的哈希值
     * @return IDF 值（如果未找到，返回默认值 1.0）
     */
    double GetIDF(KmerHash kmer_hash) const;
    
    /**
     * 计算加权 Jaccard 相似度
     * @param sketch1 第一个 sketch
     * @param sketch2 第二个 sketch
     * @return 加权相似度 (0-1)
     */
    double WeightedJaccardSimilarity(const MinHashSketch& sketch1, 
                                     const MinHashSketch& sketch2) const;
    
    /**
     * 计算加权 Jaccard 距离
     */
    double WeightedJaccardDistance(const MinHashSketch& sketch1, 
                                   const MinHashSketch& sketch2) const {
        return 1.0 - WeightedJaccardSimilarity(sketch1, sketch2);
    }
    
    /**
     * 清空 IDF 索引
     */
    void Clear() {
        idf_index_.clear();
        total_genomes_ = 0;
    }
    
    /**
     * 获取索引大小
     */
    size_t Size() const {
        return idf_index_.size();
    }

private:
    std::unordered_map<KmerHash, double> idf_index_;  // k-mer hash -> IDF 值
    size_t total_genomes_ = 0;  // 总基因组数
    
    /**
     * 计算 IDF 值
     * IDF = log(N / (freq + 1))
     * N: 总基因组数
     * freq: 包含该 k-mer 的基因组数
     */
    double CalculateIDF(size_t total_genomes, size_t frequency) const {
        if (frequency == 0 || total_genomes == 0) {
            return 1.0;  // 默认值
        }
        return std::log(static_cast<double>(total_genomes) / (frequency + 1.0));
    }
};

}  // namespace kmer

