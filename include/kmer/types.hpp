#pragma once

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>
#include <optional>

namespace kmer {

// K-mer 哈希值类型
using KmerHash = uint64_t;

// 分子类型枚举
enum class MoleculeType {
    DNA,     // 脱氧核糖核酸，k=21 (2位编码)
    Protein  // 蛋白质，k=7 (5位编码)
};

// 采样模式枚举
enum class SketchMode {
    FixedHash,    // 固定数量采样（OrthoPath 默认，与 Mash 一致）
    FracMinHash   // FracMinHash 采样（与 Sourmash 一致）
};

struct SketchOptions {
    std::vector<std::string> input_paths;
    std::vector<std::string> input_dirs;
    std::vector<std::string> input_lists;
    std::string metadata_path;
    std::string output_path;
    std::vector<int> k_values{21};
    std::size_t sketch_size = 10'000;
    std::size_t scaled = 0;
    SketchMode mode = SketchMode::FixedHash;
    MoleculeType molecule = MoleculeType::DNA;  // DNA 或蛋白
    int threads = 1;
    bool full_mode = false;
    std::string temp_dir;
    bool track_positions = false;
    std::string positions_output_path;
    std::string positions_genome_name;
};

struct ClassifyOptions {
    std::string query_path;
    std::string database_path;
    std::string output_json;
    std::string legacy_output;
    std::string temp_dir;
    std::string output_dir;
    std::string metadata_path;  // 用于查询时动态加载物种名映射
    std::string auto_download_dir;  // 自动下载缺失基因组的目录
    int top_n = 50;
    // 查询时的 scaled 值（如果未指定，使用数据库的 scaled）
    // 值越小，sketch 越大，用于远缘物种区分
    std::optional<size_t> query_scaled;
};

}  // namespace kmer
