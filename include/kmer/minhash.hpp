#pragma once

#include "kmer/kmer_extractor.hpp"
#include <vector>
#include <cstdint>
#include <cstddef>
#include <limits>

namespace kmer {

/**
 * MinHash Sketch
 * 存储一个基因组的 k-mer sketch
 * 
 * 支持两种采样模式：
 * 1. FixedHash 模式：保留最小的 N 个哈希值（与 Mash 一致）
 * 2. Scaled 模式：只保留 hash <= UINT64_MAX/scaled 的 k-mer（与 Sourmash 一致）
 */
struct MinHashSketch {
    int k_size = 0;
    size_t sketch_size = 0;       // FixedHash 模式的参数
    uint32_t scaled = 0;         // Scaled 模式的参数
    uint64_t max_hash = 0;        // 计算出的最大哈希阈值 (max_hash = UINT64_MAX / scaled)
    std::vector<KmerHash> hashes;  // 已排序的哈希值列表
    
    MinHashSketch() = default;
    
    MinHashSketch(int k, size_t size) : k_size(k), sketch_size(size) {
        hashes.reserve(size);
    }
    
    // Scaled 模式构造函数
    MinHashSketch(int k, uint32_t scaled_value) : k_size(k), scaled(scaled_value) {
        if (scaled_value > 0) {
            max_hash = std::numeric_limits<uint64_t>::max() / scaled_value;
        }
        hashes.reserve(10000);  // 为 scaled 模式预分配
    }
    
    // 检查是否为空
    bool IsEmpty() const { return hashes.empty(); }
    
    // 获取实际大小
    size_t Size() const { return hashes.size(); }
};

/**
 * MinHash Sketch 生成器
 * 从 k-mer 哈希值列表中选择最小的 N 个值
 */
class MinHashBuilder {
public:
    /**
     * 从 k-mer 哈希值列表生成 MinHash sketch (FixedHash 模式)
     * @param kmer_hashes 所有 k-mer 的哈希值
     * @param sketch_size sketch 大小（保留多少个最小的哈希值）
     * @return MinHash sketch
     */
    static MinHashSketch BuildSketch(const std::vector<KmerHash>& kmer_hashes, 
                                     int k_size, 
                                     size_t sketch_size);
    
    /**
     * 计算两个 sketch 的 Jaccard 相似度
     * @param sketch1 第一个 sketch
     * @param sketch2 第二个 sketch
     * @return Jaccard 相似度 (0-1)
     */
    static double JaccardSimilarity(const MinHashSketch& sketch1, 
                                    const MinHashSketch& sketch2);
    
    /**
     * 计算两个 sketch 的 Jaccard 距离
     * @param sketch1 第一个 sketch
     * @param sketch2 第二个 sketch
     * @return Jaccard 距离 (0-1)，距离 = 1 - 相似度
     */
    static double JaccardDistance(const MinHashSketch& sketch1, 
                                  const MinHashSketch& sketch2) {
        return 1.0 - JaccardSimilarity(sketch1, sketch2);
    }
    
    /**
     * 计算共享的哈希值数量
     */
    static size_t SharedHashes(const MinHashSketch& sketch1, 
                               const MinHashSketch& sketch2);
};

}  // namespace kmer

