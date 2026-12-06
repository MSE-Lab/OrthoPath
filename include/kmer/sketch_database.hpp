#pragma once

#include "kmer/minhash.hpp"
#include "kmer/kmer_extractor.hpp"
#include "kmer/idf_calculator.hpp"
#include <string>
#include <vector>
#include <map>
#include <fstream>

namespace kmer {

// 前向声明，避免循环依赖
struct CandidateResult;

/**
 * 参考基因组的信息
 */
struct ReferenceGenome {
    std::string id;           // 基因组 ID（文件名或 accession）
    std::string path;         // 文件路径
    std::string species;      // 物种名称（可选）
    std::map<int, MinHashSketch> sketches;  // 多尺度 sketch: k_size -> sketch
    
    ReferenceGenome() = default;
    
    // 添加一个 k 值的 sketch
    void AddSketch(int k_size, MinHashSketch sketch) {
        sketches[k_size] = std::move(sketch);
    }
    
    // 获取指定 k 值的 sketch
    const MinHashSketch* GetSketch(int k_size) const {
        auto it = sketches.find(k_size);
        return (it != sketches.end()) ? &it->second : nullptr;
    }
};

/**
 * Sketch 数据库
 * 存储多个参考基因组的 sketch
 * 
 * 支持两种采样模式：
 * 1. FixedHash 模式：保留最小的 N 个哈希值
 * 2. Scaled 模式：只保留 hash <= UINT64_MAX/scaled 的 k-mer（与 Sourmash 一致）
 */
class SketchDatabase {
public:
    /**
     * 从单个基因组文件构建多尺度 sketch 并添加到数据库
     */
    bool AddGenomeMultiK(const std::string& genome_path, 
                        const std::vector<int>& k_values,
                        size_t sketch_size,
                        const std::string& species = "");
    
    /**
     * 从查询基因组构建多尺度 sketch
     */
    std::map<int, MinHashSketch> BuildQuerySketchMultiK(const std::string& query_path,
                                                         const std::vector<int>& k_values,
                                                         size_t sketch_size) const;
    
    /**
     * 查询与给定多尺度 sketch 最相似的参考基因组
     * @param query_sketches 查询的多尺度 sketch (k_size -> sketch)
     * @param k_weights k 值的权重 (k_size -> weight)，如果为空则使用默认权重
     * @param query_quality 查询基因组的质量指标（用于质量感知调整）
     * @param use_idf 是否使用 IDF 加权（特异性加权）
     * @param top_n 返回前 N 个结果
     * @return 候选结果列表（按融合得分排序）
     */
    std::vector<CandidateResult> QueryMultiK(const std::map<int, MinHashSketch>& query_sketches,
                                              const std::map<int, double>& k_weights,
                                              const SequenceQuality* query_quality,
                                              bool use_idf,
                                              int top_n) const;
    
    /**
     * 构建 IDF 索引（在添加完所有基因组后调用）
     * @param k_values 要构建 IDF 的 k 值列表
     */
    void BuildIDFIndex(const std::vector<int>& k_values);
    
    /**
     * 根据基因组质量调整 k 值权重
     * @param k_values k 值列表
     * @param quality 基因组质量指标
     * @return 调整后的权重 (k_size -> weight)
     */
    static std::map<int, double> AdjustWeightsByQuality(const std::vector<int>& k_values,
                                                         const SequenceQuality& quality);
    
    /**
     * 获取所有参考基因组（const）
     */
    const std::vector<ReferenceGenome>& GetReferences() const {
        return references_;
    }
    
    /**
     * 获取所有参考基因组（非 const，用于加载）
     */
    std::vector<ReferenceGenome>& GetReferences() {
        return references_;
    }
    
    /**
     * 清空数据库
     */
    void Clear() {
        references_.clear();
    }
    
    /**
     * 获取数据库大小
     */
    size_t Size() const {
        return references_.size();
    }

private:
    std::vector<ReferenceGenome> references_;
    std::map<int, IDFCalculator> idf_calculators_;  // 每个 k 值一个 IDF 计算器
    
    /**
     * 从文件路径提取 ID
     */
    std::string ExtractIdFromPath(const std::string& path) const;
};

}  // namespace kmer

