#pragma once

#include "kmer/types.hpp"

#include <string>
#include <vector>
#include <fstream>

namespace kmer {

/**
 * K-mer 命中信息（包含位置）
 */
struct KmerHit {
    KmerHash hash;          // k-mer 的哈希值
    size_t position;       // 在当前片段中的起始位置（0-indexed）
    size_t contig_id;      // 片段/基因 ID
    bool is_canonical;     // 是否使用正链（false=反向互补）
    std::string sequence;  // k-mer 的原始序列（可选，用于调试）
};

// 序列质量指标
struct SequenceQuality {
    size_t total_length = 0;
    size_t contig_count = 0;
    size_t n50 = 0;  // N50 值（中位 contig 长度）
    bool is_fragmented = false;  // 是否高度碎片化
};

/**
 * K-mer 提取器
 * 从 FASTA 文件中提取 k-mer 并计算哈希值
 */
class KmerExtractor {
public:
    explicit KmerExtractor(int k_size, MoleculeType molecule = MoleculeType::DNA);

    std::vector<KmerHash> ExtractKmers(const std::string& fasta_path, bool canonical = true);
    std::vector<KmerHit> ExtractKmersWithPositions(const std::string& fasta_path, bool canonical = true);
    std::vector<KmerHash> ExtractKmersFromSequence(const std::string& sequence, bool canonical = true);
    SequenceQuality AssessQuality(const std::string& fasta_path);

    int GetKSize() const { return k_size_; }
    MoleculeType GetMoleculeType() const { return molecule_; }

private:
    int k_size_;
    MoleculeType molecule_;

    std::vector<std::string> ReadFastaSequences(const std::string& fasta_path);

    void ProcessKmerBitsFromCleanBits(const std::vector<uint64_t>& clean_bits,
                                      bool canonical, std::vector<KmerHash>& hashes);
    void ProcessKmerBitsFromCleanBitsWithPositions(const std::vector<uint64_t>& clean_bits,
                                                   size_t contig_id, size_t segment_offset,
                                                   bool canonical, std::vector<KmerHit>& hits);

    // 蛋白 k-mer 专用
    void ProcessProteinKmers(const std::string& sequence, std::vector<KmerHash>& hashes);
    std::vector<std::string> ReadProteinSequences(const std::string& fasta_path);
};

}  // namespace kmer

