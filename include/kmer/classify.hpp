#pragma once

#include "kmer/types.hpp"
#include "kmer/sketch_database.hpp"
#include "kmer/minhash.hpp"
#include <vector>
#include <string>

namespace kmer {

struct CandidateResult {
    std::string reference;
    std::string species;
    std::string query;
    double distance = 0.0;
    double p_value = 0.0;
    int shared_hashes = 0;
    double score = 0.0;
    double coverage = 0.0;           // 覆盖度信息，用于输出
    double base_score_ratio = 0.0;    // 归一化相似度，用于诊断输出
    std::map<int, double> per_k_scores;  // 每个 k 值的得分 (k_size -> score)
};

class Classifier {
public:
    explicit Classifier(ClassifyOptions options);

    // Returns 0 on success, non-zero otherwise.
    int Run() const;

private:
    // 使用真正的 k-mer 算法进行分类（从目录加载）
    int RunKmerClassification() const;
    
    // 从二进制数据库加载并分类
    int RunKmerClassificationFromBinary() const;
    
    // 临时实现：包装 Mash 命令并转换输出（向后兼容）
    int RunMashWrapper() const;
    
    void WriteJsonOutput(const std::vector<CandidateResult>& candidates,
                         const std::string& output_path) const;
    void WriteLegacyOutput(const std::vector<CandidateResult>& candidates,
                           const std::string& output_path) const;
    
    // 从目录加载参考基因组（多尺度 k-mer）
    bool LoadDatabaseFromDirectoryMultiK(const std::string& db_dir,
                                         const std::vector<int>& k_values,
                                         size_t sketch_size,
                                         SketchDatabase& db) const;
    
    // 获取默认的 k 值列表
    std::vector<int> GetDefaultKValues() const {
        return {15, 21, 31};  // 默认使用三个 k 值
    }
    
    ClassifyOptions options_;
};

// 自动下载缺失的参考基因组
void AutoDownloadMissingGenomes(const std::vector<CandidateResult>& candidates,
                                 const std::string& download_dir);

}  // namespace kmer

