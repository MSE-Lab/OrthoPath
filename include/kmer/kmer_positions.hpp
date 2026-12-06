#pragma once

#include <string>
#include <vector>

namespace kmer {

struct KmerPositionOptions {
    std::string input_path;     // 输入基因组文件
    std::vector<std::string> input_paths;      // 多个输入文件
    std::vector<std::string> input_lists;      // 输入文件列表（每个文件包含多个路径）
    std::string output_path;    // 输出文件路径
    int k_size = 21;            // k-mer 大小
    bool include_sequence = true; // 是否包含序列信息
    size_t limit = 0;           // 限制输出数量（0=全部）
    // FracMinHash 采样选项
    bool use_fracminhash = false;  // 是否使用 FracMinHash 采样
    size_t scaled = 0;              // scaled 值（--scaled 1000 表示每 1000bp 采样约 1 个）
};

class KmerPositionExtractor {
public:
    explicit KmerPositionExtractor(KmerPositionOptions options);

    int Run() const;

private:
    KmerPositionOptions options_;
};

}  // namespace kmer
