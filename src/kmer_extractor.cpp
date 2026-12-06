#include "kmer/kmer_extractor.hpp"
#include "kmer/mash_hash.hpp"

#include <algorithm>
#include <filesystem>
#include <cstring>

namespace fs = std::filesystem;

namespace kmer {

KmerExtractor::KmerExtractor(int k_size, MoleculeType molecule)
    : k_size_(k_size), molecule_(molecule) {
    if (molecule == MoleculeType::DNA) {
        if (k_size <= 0 || k_size > 32) {
            throw std::invalid_argument("DNA k_size must be between 1 and 32");
        }
    } else {
        if (k_size <= 0 || k_size > 12) {
            throw std::invalid_argument("Protein k_size must be between 1 and 12");
        }
    }
}

std::vector<KmerHash> KmerExtractor::ExtractKmers(const std::string& fasta_path, bool canonical) {
    std::vector<KmerHash> hashes;

    std::vector<std::string> sequences;
    if (molecule_ == MoleculeType::Protein) {
        sequences = ReadProteinSequences(fasta_path);
    } else {
        sequences = ReadFastaSequences(fasta_path);
    }

    for (const auto& seq : sequences) {
        if (molecule_ == MoleculeType::Protein) {
            ProcessProteinKmers(seq, hashes);
        } else {
            auto seq_hashes = ExtractKmersFromSequence(seq, canonical);
            hashes.insert(hashes.end(), seq_hashes.begin(), seq_hashes.end());
        }
    }

    return hashes;
}

std::vector<KmerHit> KmerExtractor::ExtractKmersWithPositions(const std::string& fasta_path, bool canonical) {
    std::vector<KmerHit> hits;

    // 读取所有序列
    auto sequences = ReadFastaSequences(fasta_path);

    // 全局偏移量：累加所有已处理的 contig 长度
    size_t genome_offset = 0;

    // 从每个序列提取 k-mer
    for (size_t contig_id = 0; contig_id < sequences.size(); ++contig_id) {
        const auto& seq = sequences[contig_id];

        if (seq.length() < static_cast<size_t>(k_size_)) {
            // 即使 contig 太短，也要累加其长度到全局偏移
            genome_offset += seq.length();
            continue;
        }

        // 使用动态数组存储清理后的碱基
        std::vector<uint64_t> clean_bits;
        clean_bits.reserve(seq.length());
        size_t contig_start_pos = 0;  // 当前 contig 内部有效片段的起始位置

        for (size_t i = 0; i < seq.length(); ++i) {
            char c = seq[i];
            char upper = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
            uint8_t bits = BaseToBits(upper);

            if (bits < 4) {
                // 有效碱基 A, C, G, T
                clean_bits.push_back(bits);
            } else if (upper == 'N' || upper == 'U') {
                // N 或 U 表示未知碱基，需要分割序列
                if (clean_bits.size() >= static_cast<size_t>(k_size_)) {
                    // 使用全局偏移 + contig 内部偏移
                    ProcessKmerBitsFromCleanBitsWithPositions(
                        clean_bits, contig_id, genome_offset + contig_start_pos, canonical, hits);
                }
                clean_bits.clear();
                contig_start_pos = i + 1;  // 下一个有效片段的起始位置（相对于当前 contig）
            }
            // 其他无效字符直接忽略
        }

        // 处理末尾的 k-mer
        if (clean_bits.size() >= static_cast<size_t>(k_size_)) {
            ProcessKmerBitsFromCleanBitsWithPositions(
                clean_bits, contig_id, genome_offset + contig_start_pos, canonical, hits);
        }

        // 累加当前 contig 长度到全局偏移
        genome_offset += seq.length();
    }

    return hits;
}

// 2 位编码到 DNA 碱基
static inline char BitsToBase(uint8_t bits) {
    static const char bases[] = {'A', 'C', 'G', 'T'};
    return (bits < 4) ? bases[bits] : 'N';
}

// 获取 k-mer 的反向互补的 2 位编码
static inline uint64_t ReverseComplementBits(uint64_t bits, int k_size) {
    uint64_t rc = 0;
    for (int i = 0; i < k_size; ++i) {
        uint8_t base = bits & 3;
        // 互补: A(0)<->T(3), C(1)<->G(2)
        base = 3 - base;
        rc = (rc << 2) | base;
        bits >>= 2;
    }
    return rc;
}

// 将 2 位编码转换为 k-mer 字符串
static inline void BitsToKmer(uint64_t bits, int k, std::string& kmer) {
    kmer.resize(k);
    for (int i = k - 1; i >= 0; --i) {
        kmer[i] = BitsToBase(bits & 3);
        bits >>= 2;
    }
}

// MurmurHash3 wrapper - 与 Sourmash 完全一致
static inline KmerHash HashKmerStr(const char* kmer, int k_size) {
    return HashKmerMurmur(kmer, k_size, kDefaultHashSeed);
}

// 验证 k-mer 中所有碱基是否有效
static inline bool IsValidKmer(const uint64_t* clean_bits, int k) {
    for (int i = 0; i < k; ++i) {
        if (clean_bits[i] >= 4) return false;
    }
    return true;
}

std::vector<KmerHash> KmerExtractor::ExtractKmersFromSequence(const std::string& sequence, bool canonical) {
    std::vector<KmerHash> hashes;
    
    if (sequence.length() < static_cast<size_t>(k_size_)) {
        return hashes;
    }
    
    // 使用动态数组存储清理后的碱基
    std::vector<uint64_t> clean_bits;
    clean_bits.reserve(sequence.length());
    
    for (char c : sequence) {
        char upper = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        uint8_t bits = BaseToBits(upper);
        
        if (bits < 4) {
            // 有效碱基 A, C, G, T
            clean_bits.push_back(bits);
        } else if (upper == 'N' || upper == 'U') {
            // N 或 U 表示未知碱基，需要分割序列
            if (clean_bits.size() >= static_cast<size_t>(k_size_)) {
                ProcessKmerBitsFromCleanBits(clean_bits, canonical, hashes);
            }
            clean_bits.clear();
        }
        // 其他无效字符直接忽略
    }
    
    // 处理末尾的 k-mer
    if (clean_bits.size() >= static_cast<size_t>(k_size_)) {
        ProcessKmerBitsFromCleanBits(clean_bits, canonical, hashes);
    }

    return hashes;
}

// 处理清理后的碱基序列，提取所有 k-mer 并计算哈希
void KmerExtractor::ProcessKmerBitsFromCleanBits(const std::vector<uint64_t>& clean_bits,
                                                 bool canonical, std::vector<KmerHash>& hashes) {
    int k = k_size_;
    size_t n = clean_bits.size();
    
    if (n < static_cast<size_t>(k) || !IsValidKmer(clean_bits.data(), n)) {
        return;
    }
    
    // 构建第一个 k-mer 的 2 位编码
    uint64_t kmer_bits = 0;
    for (int i = 0; i < k; ++i) {
        kmer_bits = (kmer_bits << 2) | clean_bits[i];
    }
    
    // 预分配字符串缓冲区
    std::string kmer(k, 'A');
    std::string rc_kmer(k, 'A');
    
    // 处理第一个 k-mer
    if (canonical) {
        uint64_t rc_bits = ReverseComplementBits(kmer_bits, k);
        // 取 forward 和 reverse complement 中字典序较小的
        // 注意：这里必须将 bits 转换为字符串才能正确比较字典序
        BitsToKmer(kmer_bits, k, kmer);
        BitsToKmer(rc_bits, k, rc_kmer);
        const std::string& min_kmer = (kmer < rc_kmer) ? kmer : rc_kmer;
        hashes.push_back(HashKmerStr(min_kmer.c_str(), k));
    } else {
        BitsToKmer(kmer_bits, k, kmer);
        hashes.push_back(HashKmerStr(kmer.c_str(), k));
    }
    
    // 滑动窗口处理剩余的 k-mer
    uint64_t mask = ((1ULL << (2 * k)) - 1);
    for (size_t i = k; i < n; ++i) {
        kmer_bits = ((kmer_bits << 2) & mask) | clean_bits[i];
        
        if (canonical) {
            uint64_t rc_bits = ReverseComplementBits(kmer_bits, k);
            BitsToKmer(kmer_bits, k, kmer);
            BitsToKmer(rc_bits, k, rc_kmer);
            const std::string& min_kmer = (kmer < rc_kmer) ? kmer : rc_kmer;
            hashes.push_back(HashKmerStr(min_kmer.c_str(), k));
        } else {
            BitsToKmer(kmer_bits, k, kmer);
            hashes.push_back(HashKmerStr(kmer.c_str(), k));
        }
    }
}

// 处理清理后的碱基序列，提取所有 k-mer 并计算哈希（带位置信息）
void KmerExtractor::ProcessKmerBitsFromCleanBitsWithPositions(
    const std::vector<uint64_t>& clean_bits,
    size_t contig_id,
    size_t segment_offset,
    bool canonical,
    std::vector<KmerHit>& hits) {
    
    int k = k_size_;
    size_t n = clean_bits.size();
    
    if (n < static_cast<size_t>(k) || !IsValidKmer(clean_bits.data(), n)) {
        return;
    }
    
    // 构建第一个 k-mer 的 2 位编码
    uint64_t kmer_bits = 0;
    for (int i = 0; i < k; ++i) {
        kmer_bits = (kmer_bits << 2) | clean_bits[i];
    }
    
    // 预分配字符串缓冲区
    std::string kmer(k, 'A');
    std::string rc_kmer(k, 'A');
    
    // 处理第一个 k-mer (位置 0)
    KmerHit hit;
    hit.contig_id = contig_id;
    hit.position = segment_offset;
    
    if (canonical) {
        uint64_t rc_bits = ReverseComplementBits(kmer_bits, k);
        BitsToKmer(kmer_bits, k, kmer);
        BitsToKmer(rc_bits, k, rc_kmer);
        const std::string* min_kmer_ptr;
        if (kmer < rc_kmer) {
            min_kmer_ptr = &kmer;
            hit.is_canonical = true;
        } else {
            min_kmer_ptr = &rc_kmer;
            hit.is_canonical = false;
        }
        hit.sequence = *min_kmer_ptr;
        hit.hash = HashKmerStr(min_kmer_ptr->c_str(), k);
    } else {
        BitsToKmer(kmer_bits, k, kmer);
        hit.sequence = kmer;
        hit.hash = HashKmerStr(kmer.c_str(), k);
        hit.is_canonical = true;
    }
    hits.push_back(hit);
    
    // 滑动窗口处理剩余的 k-mer
    uint64_t mask = ((1ULL << (2 * k)) - 1);
    for (size_t i = k; i < n; ++i) {
        kmer_bits = ((kmer_bits << 2) & mask) | clean_bits[i];
        
        KmerHit hit;
        hit.contig_id = contig_id;
        hit.position = segment_offset + (i - k + 1);  // 起始位置
        
        if (canonical) {
            uint64_t rc_bits = ReverseComplementBits(kmer_bits, k);
            BitsToKmer(kmer_bits, k, kmer);
            BitsToKmer(rc_bits, k, rc_kmer);
            const std::string* min_kmer_ptr;
            if (kmer < rc_kmer) {
                min_kmer_ptr = &kmer;
                hit.is_canonical = true;
            } else {
                min_kmer_ptr = &rc_kmer;
                hit.is_canonical = false;
            }
            hit.sequence = *min_kmer_ptr;
            hit.hash = HashKmerStr(min_kmer_ptr->c_str(), k);
        } else {
            BitsToKmer(kmer_bits, k, kmer);
            hit.sequence = kmer;
            hit.hash = HashKmerStr(kmer.c_str(), k);
            hit.is_canonical = true;
        }
        hits.push_back(hit);
    }
}

std::vector<std::string> KmerExtractor::ReadFastaSequences(const std::string& fasta_path) {
    std::vector<std::string> sequences;
    
    if (!fs::exists(fasta_path)) {
        throw std::runtime_error("FASTA file not found: " + fasta_path);
    }
    
    std::ifstream file(fasta_path);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open FASTA file: " + fasta_path);
    }
    
    std::string line;
    std::string current_sequence;
    
    while (std::getline(file, line)) {
        // 处理 Windows 风格的行尾
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        
        if (line.empty()) {
            continue;
        }
        
        if (line[0] == '>') {
            // 新的序列开始
            if (!current_sequence.empty()) {
                sequences.push_back(current_sequence);
                current_sequence.clear();
            }
        } else {
            // 添加到当前序列
            current_sequence += line;
        }
    }
    
    // 添加最后一个序列
    if (!current_sequence.empty()) {
        sequences.push_back(current_sequence);
    }

    return sequences;
}

SequenceQuality KmerExtractor::AssessQuality(const std::string& fasta_path) {
    SequenceQuality quality;
    
    auto sequences = ReadFastaSequences(fasta_path);
    quality.contig_count = sequences.size();
    
    if (sequences.empty()) {
        return quality;
    }
    
    for (const auto& seq : sequences) {
        quality.total_length += seq.length();
    }
    
    std::vector<size_t> lengths;
    lengths.reserve(sequences.size());
    for (const auto& seq : sequences) {
        lengths.push_back(seq.length());
    }
    
    std::sort(lengths.begin(), lengths.end(), std::greater<size_t>());
    
    size_t cumulative = 0;
    size_t half_total = quality.total_length / 2;
    
    for (size_t len : lengths) {
        cumulative += len;
        if (cumulative >= half_total) {
            quality.n50 = len;
            break;
        }
    }
    
    quality.is_fragmented = (quality.n50 < 10000) || (quality.contig_count > 1000);

    return quality;
}

// ============================================================
// 蛋白 k-mer 处理
// ============================================================

// 氨基酸到 5 位编码
static inline uint8_t AminoAcidToBits(char aa) {
    switch (std::toupper(static_cast<unsigned char>(aa))) {
        case 'A': return 0;  // Alanine
        case 'R': return 1;  // Arginine
        case 'N': return 2;  // Asparagine
        case 'D': return 3;  // Aspartic acid
        case 'C': return 4;  // Cysteine
        case 'E': return 5;  // Glutamic acid
        case 'Q': return 6;  // Glutamine
        case 'G': return 7;  // Glycine
        case 'H': return 8;  // Histidine
        case 'I': return 9;  // Isoleucine
        case 'L': return 10; // Leucine
        case 'K': return 11; // Lysine
        case 'M': return 12; // Methionine
        case 'F': return 13; // Phenylalanine
        case 'P': return 14; // Proline
        case 'S': return 15; // Serine
        case 'T': return 16; // Threonine
        case 'W': return 17; // Tryptophan
        case 'Y': return 18; // Tyrosine
        case 'V': return 19; // Valine
        default:  return 20; // 无效字符 (X, B, Z, U, O, *, -, etc.)
    }
}

// 检查是否是标准氨基酸
static inline bool IsStandardAminoAcid(char aa) {
    return AminoAcidToBits(aa) < 20;
}

// 蛋白 k-mer：5位编码 + MurmurHash3
// k=7 时需要 35 位，k=12 时需要 60 位，都在 uint64_t 范围内
static inline KmerHash HashProteinKmer(const char* aa_seq, int k_size, uint32_t seed = 42) {
    alignas(16) char hash_bytes[16];
    MurmurHash3_x64_128(aa_seq, k_size, seed, hash_bytes);
    KmerHash hash;
    std::memcpy(&hash, hash_bytes, sizeof(KmerHash));
    return hash;
}

void KmerExtractor::ProcessProteinKmers(const std::string& sequence,
                                        std::vector<KmerHash>& hashes) {
    int k = k_size_;
    size_t n = sequence.length();

    if (n < static_cast<size_t>(k)) {
        return;
    }

    // 5 位编码，第一个 k-mer
    uint64_t kmer_bits = 0;
    for (int i = 0; i < k; ++i) {
        uint8_t bits = AminoAcidToBits(sequence[i]);
        if (bits >= 20) {
            // 第一个 k-mer 就含无效字符，跳过
            kmer_bits = UINT64_MAX;  // 标记为无效
            break;
        }
        kmer_bits = (kmer_bits << 5) | bits;
    }

    // 字符串缓冲区
    static const char kAminoAcidChars[] = "ARNDCEGHILKMFPSTWYV";
    std::string kmer_str;
    kmer_str.reserve(k);

    auto finalize_kmer_bits = [&](uint64_t bits) {
        if (bits == UINT64_MAX) return;
        // 转换为字符串并哈希
        kmer_str.resize(k);
        for (int i = k - 1; i >= 0; --i) {
            kmer_str[i] = kAminoAcidChars[bits & 0x1F];
            bits >>= 5;
        }
        hashes.push_back(HashProteinKmer(kmer_str.c_str(), k));
    };

    finalize_kmer_bits(kmer_bits);

    // 滑动窗口
    uint64_t mask = ((1ULL << (5 * k)) - 1);
    for (size_t i = k; i < n; ++i) {
        uint8_t new_bits = AminoAcidToBits(sequence[i]);
        if (new_bits >= 20) {
            // 无效字符，重置
            kmer_bits = UINT64_MAX;
            continue;
        }
        if (kmer_bits != UINT64_MAX) {
            kmer_bits = ((kmer_bits << 5) & mask) | new_bits;
            finalize_kmer_bits(kmer_bits);
        }
    }
}

std::vector<std::string> KmerExtractor::ReadProteinSequences(const std::string& fasta_path) {
    std::vector<std::string> sequences;

    if (!fs::exists(fasta_path)) {
        throw std::runtime_error("Protein FASTA file not found: " + fasta_path);
    }

    std::ifstream file(fasta_path);
    if (!file.is_open()) {
        throw std::runtime_error("Failed to open protein FASTA file: " + fasta_path);
    }

    std::string line;
    std::string current_sequence;

    while (std::getline(file, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty()) {
            continue;
        }
        if (line[0] == '>') {
            if (!current_sequence.empty()) {
                sequences.push_back(current_sequence);
                current_sequence.clear();
            }
        } else {
            current_sequence += line;
        }
    }

    if (!current_sequence.empty()) {
        sequences.push_back(current_sequence);
    }

    return sequences;
}

}  // namespace kmer
