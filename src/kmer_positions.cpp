#include "kmer/kmer_positions.hpp"
#include "kmer/kmer_extractor.hpp"
#include "kmer/kmer_sketch_utils.hpp"

#include <fstream>
#include <iostream>
#include <algorithm>

namespace kmer {

KmerPositionExtractor::KmerPositionExtractor(KmerPositionOptions options)
    : options_(std::move(options)) {}

int KmerPositionExtractor::Run() const {
    std::cout << "[kmer_positions] Extracting k-mers with positions\n";
    std::cout << "  k-size: " << options_.k_size << "\n";
    std::cout << "  Include sequences: " << (options_.include_sequence ? "yes" : "no") << "\n";
    if (options_.limit > 0) {
        std::cout << "  Limit: " << options_.limit << " k-mers\n";
    }

    // 计算 FracMinHash 阈值
    KmerHash fracminhash_threshold = 0;
    if (options_.use_fracminhash && options_.scaled > 0) {
        fracminhash_threshold = ComputeFracMinHashThreshold(options_.scaled);
        std::cout << "  Mode: FracMinHash (scaled=" << options_.scaled
                  << ", threshold=" << fracminhash_threshold << ")\n";
    } else {
        std::cout << "  Mode: All k-mers\n";
    }

    // 收集所有输入文件路径
    std::vector<std::string> input_files;
    if (!options_.input_path.empty()) {
        input_files.push_back(options_.input_path);
    }
    for (const auto& list_path : options_.input_lists) {
        std::ifstream list_file(list_path);
        if (!list_file.is_open()) {
            std::cerr << "[kmer_positions] Warning: Cannot open list file: " << list_path << "\n";
            continue;
        }
        std::string line;
        while (std::getline(list_file, line)) {
            // 跳过空行和注释
            if (line.empty() || line[0] == '#') continue;
            // 去除首尾空白
            while (!line.empty() && std::isspace(line.back())) line.pop_back();
            while (!line.empty() && std::isspace(line.front())) line.erase(line.begin());
            if (!line.empty()) {
                input_files.push_back(line);
            }
        }
        list_file.close();
    }
    input_files.insert(input_files.end(), options_.input_paths.begin(), options_.input_paths.end());

    if (input_files.empty()) {
        std::cerr << "[kmer_positions] Error: No input files provided.\n";
        return 1;
    }

    std::cout << "[kmer_positions] Processing " << input_files.size() << " file(s)\n";

    // 打开输出文件
    std::ofstream out(options_.output_path);
    if (!out.is_open()) {
        std::cerr << "[kmer_positions] Error: Cannot open output file: " << options_.output_path << "\n";
        return 1;
    }

    // 写入头部
    if (options_.include_sequence) {
        out << "#file_index\tfile_name\tkmer_hash\tcontig_id\tposition\tis_canonical\tsequence\n";
    } else {
        out << "#file_index\tfile_name\tkmer_hash\tcontig_id\tposition\tis_canonical\n";
    }

    // 全局计数器
    size_t total_written = 0;
    size_t total_extracted = 0;

    // 处理每个文件
    for (size_t file_idx = 0; file_idx < input_files.size(); ++file_idx) {
        const auto& input_path = input_files[file_idx];
        std::cout << "[kmer_positions] [" << (file_idx + 1) << "/" << input_files.size() << "] "
                  << input_path << "\n";

        // 提取 k-mer 及位置
        KmerExtractor extractor(options_.k_size);
        auto hits = extractor.ExtractKmersWithPositions(input_path, /*canonical=*/true);

        std::cout << "[kmer_positions]   Extracted " << hits.size() << " total k-mers\n";
        total_extracted += hits.size();

        // FracMinHash 过滤
        std::vector<KmerHit> filtered_hits;
        if (options_.use_fracminhash && options_.scaled > 0) {
            filtered_hits.reserve(hits.size() / std::max(options_.scaled, (size_t)1));
            for (const auto& hit : hits) {
                if (hit.hash <= fracminhash_threshold) {
                    filtered_hits.push_back(hit);
                }
            }
            std::cout << "[kmer_positions]   After filtering: " << filtered_hits.size() << " k-mers\n";
            hits.swap(filtered_hits);
        }

        // 应用限制（全局）
        size_t output_count = hits.size();
        if (options_.limit > 0 && total_written + output_count > options_.limit) {
            output_count = options_.limit - total_written;
        }

        // 写入数据
        for (size_t i = 0; i < output_count && i < hits.size(); ++i) {
            const auto& hit = hits[i];
            out << file_idx << "\t"
                << input_path << "\t"
                << hit.hash << "\t"
                << hit.contig_id << "\t"
                << hit.position << "\t"
                << (hit.is_canonical ? "1" : "0");
            if (options_.include_sequence) {
                out << "\t" << hit.sequence;
            }
            out << "\n";
            ++total_written;
        }

        std::cout << "[kmer_positions]   Written " << output_count << " k-mers\n";

        // 检查全局限制
        if (options_.limit > 0 && total_written >= options_.limit) {
            std::cout << "[kmer_positions] Reached global limit of " << options_.limit << " k-mers\n";
            break;
        }
    }

    out.close();
    std::cout << "[kmer_positions] Done. Wrote " << total_written << " k-mers to " << options_.output_path << "\n";
    std::cout << "[kmer_positions] Total extracted: " << total_extracted << " k-mers\n";

    return 0;
}

}  // namespace kmer
