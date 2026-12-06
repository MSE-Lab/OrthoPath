#pragma once

#include "kmer/kmer_extractor.hpp"

#include <cstdint>
#include <string>
#include <vector>

namespace kmer {

struct KmerCount {
    KmerHash hash = 0;
    uint32_t count = 0;
};

/**
 * 根据哈希列表选择最小的 sketch_size 个哈希值（MinHash，不去重），
 * 然后统计这前 N 个中每个唯一 hash 的出现次数。
 * 这样和 Mash 一致：选择最小的 N 个哈希值，但保留频次信息用于后续计算。
 */
std::vector<KmerCount> SelectTopKmerCounts(const std::vector<KmerHash>& hashes,
                                           std::size_t sketch_size);

/**
 * FracMinHash 采样：只保留 hash <= max_hash 的 k-mer。
 * 
 * @param hashes 所有 k-mer 的哈希值列表
 * @param max_hash 最大哈希阈值，只有 hash <= max_hash 的才会被保留
 * @return 采样后的 k-mer 列表及其频次
 */
std::vector<KmerCount> SelectFracMinHash(const std::vector<KmerHash>& hashes,
                                          KmerHash max_hash);

/**
 * 直接从 FASTA 文件中提取代表性的 k-mer（带计数）。
 * 使用 FixedHash 模式：选择哈希值最小的 N 个。
 *
 * @param fasta_path FASTA 文件路径
 * @param k_size k-mer 大小
 * @param sketch_size 保留的哈希数量
 * @param molecule 分子类型 (DNA 或 Protein)
 */
std::vector<KmerCount> ExtractRepresentativeKmers(const std::string& fasta_path,
                                                  int k_size,
                                                  std::size_t sketch_size,
                                                  MoleculeType molecule = MoleculeType::DNA);

/**
 * 直接从 FASTA 文件中提取代表性的 k-mer（带计数）。
 * 使用 FracMinHash 模式：只保留 hash <= max_hash 的 k-mer。
 *
 * @param fasta_path FASTA 文件路径
 * @param k_size k-mer 大小
 * @param max_hash FracMinHash 的最大哈希阈值
 * @param molecule 分子类型 (DNA 或 Protein)
 */
std::vector<KmerCount> ExtractFracMinHashKmers(const std::string& fasta_path,
                                               int k_size,
                                               KmerHash max_hash,
                                               MoleculeType molecule = MoleculeType::DNA);

/**
 * 从 FASTA 文件中提取所有 k-mer（不做 MinHash 采样）。
 * 返回所有独特 k-mer 及其在基因组中的出现次数。
 *
 * @param fasta_path FASTA 文件路径
 * @param k_size k-mer 大小
 * @param molecule 分子类型 (DNA 或 Protein)
 */
std::vector<KmerCount> ExtractAllKmers(const std::string& fasta_path,
                                       int k_size,
                                       MoleculeType molecule = MoleculeType::DNA);

/**
 * 从 FASTA 文件中提取 k-mer 并记录位置信息（用于分布分析）。
 *
 * @param fasta_path FASTA 文件路径
 * @param k_size k-mer 大小
 * @param canonical 是否使用 canonical k-mer
 * @param molecule 分子类型 (DNA 或 Protein)
 */
std::vector<KmerHit> ExtractKmersWithPositions(const std::string& fasta_path,
                                               int k_size,
                                               bool canonical = true,
                                               MoleculeType molecule = MoleculeType::DNA);

/**
 * 根据 scaled 值计算 FracMinHash 的最大哈希阈值。
 * 
 * @param scaled 采样比例（scaled=1000 表示每 1000bp 采样约 1 个 k-mer）
 * @return max_hash 值，只有 hash <= max_hash 的 k-mer 才会被保留
 * 
 * 算法：max_hash = MINHASH_MAX_HASH / scaled
 * 这与 Sourmash 的 FracMinHash 完全一致。
 */
KmerHash ComputeFracMinHashThreshold(std::size_t scaled);

}  // namespace kmer
