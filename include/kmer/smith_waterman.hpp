#pragma once
// smith_waterman.hpp —— Smith-Waterman 局部序列比对（内置，不依赖 DIAMOND）
//
// 用途: 在 k-mer 粗聚类得到的家族内部, 用真实序列比对计算 identity,
//       替换 k-mer Jaccard 作为 IPPS 的边权, 得到更精细的相似度网络。
//
// 参数与 DIAMOND 默认一致:
//   - 打分矩阵: BLOSUM62
//   - gap open = 11, gap extend = 1
//   - 局部比对 (找最优匹配段)

#include <cmath>
#include <string>

namespace kmer {

struct SWResult {
    int best_score = 0;        ///< 最优局部比对得分
    std::string aligned1;      ///< 比对结果序列1 (含 '-')
    std::string aligned2;      ///< 比对结果序列2 (含 '-')
    int matches = 0;           ///< 匹配的氨基酸数 (不含 gap)
    int aligned_length = 0;    ///< 比对长度 (含 gap)
};

/// 用 Mash distance 公式从 k-mer Jaccard 估算 identity。
///   D = -(1/k) * ln(2J/(1+J))     (Mash distance, 每位置替换率)
///   identity ≈ 1 - D
/// 用于"高 Jaccard"的蛋白对: 估算足够准, 跳过 SW 精确比对。
inline float mash_identity(float jaccard, int k) {
    if (jaccard <= 0.0f) return 0.0f;
    if (jaccard >= 1.0f) return 1.0f;
    const double j = static_cast<double>(jaccard);
    const double d = -(1.0 / static_cast<double>(k)) * std::log(2.0 * j / (1.0 + j));
    const double ident = 1.0 - d;
    return static_cast<float>(ident);
}

/// Smith-Waterman 局部比对 (affine gap)。
/// 返回最优局部比对的得分和比对结果。
SWResult smith_waterman(const std::string& seq1, const std::string& seq2,
                        int gap_open = 11, int gap_extend = 1);

#if defined(__x86_64__) || defined(_M_X64)
/// SIMD 加速的 Smith-Waterman（与 smith_waterman 结果等价, 更快）。
SWResult smith_waterman_simd(const std::string& seq1, const std::string& seq2,
                             int gap_open = 11, int gap_extend = 1);
#endif

/// 计算 identity = matches / aligned_length (0~1)。
/// min_length: 最小比对长度, 低于此值返回 0 (等价于 DIAMOND 的 e-value 显著性过滤,
///             避免非同源蛋白的偶然短匹配被当成同源)。
/// min_coverage: 最小覆盖度 (aligned_length / min(len1,len2)), 低于此值返回 0,
///               过滤"只比了一小段"的偶然局部匹配。
float align_identity(const std::string& seq1, const std::string& seq2,
                     int min_length = 30, float min_coverage = 0.7f,
                     int gap_open = 11, int gap_extend = 1);

} // namespace kmer
