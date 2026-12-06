#include "kmer/minhash.hpp"

#include <algorithm>
#include <unordered_set>

namespace kmer {

MinHashSketch MinHashBuilder::BuildSketch(const std::vector<KmerHash>& kmer_hashes, 
                                           int k_size, 
                                           size_t sketch_size) {
    MinHashSketch sketch(k_size, sketch_size);
    
    if (kmer_hashes.empty()) {
        return sketch;
    }
    
    // 去重（使用 unordered_set 快速去重）
    std::unordered_set<KmerHash> unique_hashes(kmer_hashes.begin(), kmer_hashes.end());
    
    // 如果去重后的数量小于 sketch_size，全部保留
    if (unique_hashes.size() <= sketch_size) {
        sketch.hashes.assign(unique_hashes.begin(), unique_hashes.end());
        std::sort(sketch.hashes.begin(), sketch.hashes.end());
    } else {
        // 使用部分排序选择最小的 N 个值
        std::vector<KmerHash> sorted_hashes(unique_hashes.begin(), unique_hashes.end());
        std::partial_sort(sorted_hashes.begin(), 
                         sorted_hashes.begin() + sketch_size, 
                         sorted_hashes.end());
        
        sketch.hashes.assign(sorted_hashes.begin(), sorted_hashes.begin() + sketch_size);
        std::sort(sketch.hashes.begin(), sketch.hashes.end());
    }
    
    return sketch;
}

double MinHashBuilder::JaccardSimilarity(const MinHashSketch& sketch1, 
                                         const MinHashSketch& sketch2) {
    if (sketch1.hashes.empty() || sketch2.hashes.empty()) {
        return 0.0;
    }
    
    // 计算交集大小
    size_t intersection = SharedHashes(sketch1, sketch2);
    
    // 计算并集大小
    // 由于 sketch 已经去重，并集大小 = |A| + |B| - |A ∩ B|
    size_t union_size = sketch1.hashes.size() + sketch2.hashes.size() - intersection;
    
    if (union_size == 0) {
        return 0.0;
    }
    
    return static_cast<double>(intersection) / static_cast<double>(union_size);
}

size_t MinHashBuilder::SharedHashes(const MinHashSketch& sketch1, 
                                    const MinHashSketch& sketch2) {
    // 使用两个指针在已排序的数组上计算交集
    size_t i = 0, j = 0;
    size_t intersection = 0;
    
    while (i < sketch1.hashes.size() && j < sketch2.hashes.size()) {
        if (sketch1.hashes[i] < sketch2.hashes[j]) {
            ++i;
        } else if (sketch1.hashes[i] > sketch2.hashes[j]) {
            ++j;
        } else {
            // 相等，找到交集元素
            ++intersection;
            ++i;
            ++j;
        }
    }
    
    return intersection;
}

}  // namespace kmer

