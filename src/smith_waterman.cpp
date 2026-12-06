#include "kmer/smith_waterman.hpp"

#include <algorithm>
#include <cstdint>
#include <vector>

#if defined(__x86_64__) || defined(_M_X64)
#include <emmintrin.h>  // SSE2
#define KMER_HAS_SSE2 1
#endif

namespace kmer {

// ────────────────────────── BLOSUM62 ──────────────────────────

// 氨基酸 -> BLOSUM62 行索引 (顺序: A R N D C Q E G H I L K M F P S T W Y V)
static inline int aa_index(char c) {
    switch (c) {
        case 'A': return 0;
        case 'R': return 1;
        case 'N': return 2;
        case 'D': return 3;
        case 'C': return 4;
        case 'Q': return 5;
        case 'E': return 6;
        case 'G': return 7;
        case 'H': return 8;
        case 'I': return 9;
        case 'L': return 10;
        case 'K': return 11;
        case 'M': return 12;
        case 'F': return 13;
        case 'P': return 14;
        case 'S': return 15;
        case 'T': return 16;
        case 'W': return 17;
        case 'Y': return 18;
        case 'V': return 19;
        default: return -1;
    }
}

// BLOSUM62 打分矩阵 (标准表, 20x20)
static const int BLOSUM62[20][20] = {
    // A   R   N   D   C   Q   E   G   H   I   L   K   M   F   P   S   T   W   Y   V
    {  4, -1, -2, -2,  0, -1, -1,  0, -2, -1, -1, -1, -1, -2, -1,  1,  0, -3, -2,  0}, // A
    { -1,  5,  0, -2, -3,  1,  0, -2,  0, -3, -2,  2, -1, -3, -2, -1, -1, -3, -2, -3}, // R
    { -2,  0,  6,  1, -3,  0,  0,  0,  1, -3, -3,  0, -2, -3, -2,  1,  0, -4, -2, -3}, // N
    { -2, -2,  1,  6, -3,  0,  2, -1, -1, -3, -4, -1, -3, -3, -1,  0, -1, -4, -3, -3}, // D
    {  0, -3, -3, -3,  9, -3, -4, -3, -3, -1, -1, -3, -1, -2, -3, -1, -1, -2, -2, -1}, // C
    { -1,  1,  0,  0, -3,  5,  2, -2,  0, -3, -2,  1,  0, -3, -1,  0, -1, -2, -1, -2}, // Q
    { -1,  0,  0,  2, -4,  2,  5, -2,  0, -3, -3,  1, -2, -3, -1,  0, -1, -3, -2, -2}, // E
    {  0, -2,  0, -1, -3, -2, -2,  6, -2, -4, -4, -2, -3, -3, -2,  0, -2, -2, -3, -3}, // G
    { -2,  0,  1, -1, -3,  0,  0, -2,  8, -3, -3, -1, -2, -1, -2, -1, -2, -2,  2, -3}, // H
    { -1, -3, -3, -3, -1, -3, -3, -4, -3,  4,  2, -3,  1,  0, -3, -2, -1, -3, -1,  3}, // I
    { -1, -2, -3, -4, -1, -2, -3, -4, -3,  2,  4, -2,  2,  0, -3, -2, -1, -2, -1,  1}, // L
    { -1,  2,  0, -1, -3,  1,  1, -2, -1, -3, -2,  5, -1, -3, -1,  0, -1, -3, -2, -2}, // K
    { -1, -1, -2, -3, -1,  0, -2, -3, -2,  1,  2, -1,  5,  0, -2, -1, -1, -1, -1,  1}, // M
    { -2, -3, -3, -3, -2, -3, -3, -3, -1,  0,  0, -3,  0,  6, -4, -2, -2,  1,  3, -1}, // F
    { -1, -2, -2, -1, -3, -1, -1, -2, -2, -3, -3, -1, -2, -4,  7, -1, -1, -4, -3, -2}, // P
    {  1, -1,  1,  0, -1,  0,  0,  0, -1, -2, -2,  0, -1, -2, -1,  4,  1, -3, -2, -2}, // S
    {  0, -1,  0, -1, -1, -1, -1, -2, -2, -1, -1, -1, -1, -2, -1,  1,  5, -2, -2,  0}, // T
    { -3, -3, -4, -4, -2, -2, -3, -2, -2, -3, -2, -3, -1,  1, -4, -3, -2, 11,  2, -3}, // W
    { -2, -2, -2, -3, -2, -1, -2, -3,  2, -1, -1, -2, -1,  3, -3, -2, -2,  2,  7, -1}, // Y
    {  0, -3, -3, -3, -1, -2, -2, -3, -3,  3,  1, -2,  1, -1, -2, -2,  0, -3, -1,  4}, // V
};

static inline int blosum_score(char a, char b) {
    int ia = aa_index(a);
    int ib = aa_index(b);
    if (ia < 0 || ib < 0) return -4;  // 非标准氨基酸给惩罚分
    return BLOSUM62[ia][ib];
}

// ────────────────────────── Smith-Waterman ──────────────────────────

SWResult smith_waterman(const std::string& seq1, const std::string& seq2,
                        int gap_open, int gap_extend) {
    SWResult res;
    const int n = static_cast<int>(seq1.size());
    const int m = static_cast<int>(seq2.size());
    if (n == 0 || m == 0) return res;

    const int W = m + 1;
    const size_t total = static_cast<size_t>(n + 1) * W;

    // 扁平化 DP 矩阵
    std::vector<int>  H(total, 0);
    std::vector<int>  E(total, 0);
    std::vector<int>  F(total, 0);
    std::vector<char> trace(total, 0);

    int best_i = 0, best_j = 0, best_score = 0;

    for (int i = 1; i <= n; ++i) {
        const char ai = seq1[i - 1];
        const size_t row = static_cast<size_t>(i) * W;
        const size_t prow = static_cast<size_t>(i - 1) * W;
        for (int j = 1; j <= m; ++j) {
            const size_t idx = row + j;

            // E: gap in seq2 (向上, seq1 对齐到 gap)
            const int e1 = H[prow + j] - gap_open;
            const int e2 = E[prow + j] - gap_extend;
            const int e = (e1 >= e2) ? e1 : e2;

            // F: gap in seq1 (向左, seq2 对齐到 gap)
            const int f1 = H[row + (j - 1)] - gap_open;
            const int f2 = F[row + (j - 1)] - gap_extend;
            const int f = (f1 >= f2) ? f1 : f2;

            // H: 主矩阵
            const int diag = H[prow + (j - 1)] + blosum_score(ai, seq2[j - 1]);
            int h = 0;
            char t = 0;
            if (diag > h) { h = diag; t = 1; }
            if (e > h)    { h = e;    t = 2; }
            if (f > h)    { h = f;    t = 3; }

            H[idx] = h;
            E[idx] = e;
            F[idx] = f;
            trace[idx] = t;

            if (h > best_score) {
                best_score = h;
                best_i = i;
                best_j = j;
            }
        }
    }

    res.best_score = best_score;

    // 回溯
    std::string a1, a2;
    a1.reserve(static_cast<size_t>(std::max(n, m)));
    a2.reserve(static_cast<size_t>(std::max(n, m)));
    int i = best_i, j = best_j;
    while (i > 0 && j > 0) {
        const size_t idx = static_cast<size_t>(i) * W + j;
        if (H[idx] <= 0) break;
        const char t = trace[idx];
        if (t == 1) {
            a1.push_back(seq1[i - 1]);
            a2.push_back(seq2[j - 1]);
            --i; --j;
        } else if (t == 2) {
            a1.push_back(seq1[i - 1]);
            a2.push_back('-');
            --i;
        } else if (t == 3) {
            a1.push_back('-');
            a2.push_back(seq2[j - 1]);
            --j;
        } else {
            break;
        }
    }
    std::reverse(a1.begin(), a1.end());
    std::reverse(a2.begin(), a2.end());

    res.aligned1 = std::move(a1);
    res.aligned2 = std::move(a2);
    res.aligned_length = static_cast<int>(res.aligned1.size());
    res.matches = 0;
    for (size_t k = 0; k < res.aligned1.size(); ++k) {
        const char c1 = res.aligned1[k];
        if (c1 != '-' && c1 == res.aligned2[k]) {
            ++res.matches;
        }
    }

    return res;
}

float align_identity(const std::string& seq1, const std::string& seq2,
                     int min_length, float min_coverage,
                     int gap_open, int gap_extend) {
#if defined(KMER_HAS_SSE2)
    const SWResult r = smith_waterman_simd(seq1, seq2, gap_open, gap_extend);
#else
    const SWResult r = smith_waterman(seq1, seq2, gap_open, gap_extend);
#endif
    if (r.aligned_length < min_length) return 0.0f;
    // coverage 要求：比对长度要覆盖"较短"的序列 >= min_coverage
    // （用 min 而非 max：长度差异大的真同源，比对覆盖短的全长即可，不误杀）
    const size_t min_len = std::min(seq1.size(), seq2.size());
    if (min_len == 0) return 0.0f;
    const float cov = static_cast<float>(r.aligned_length) / static_cast<float>(min_len);
    if (cov < min_coverage) return 0.0f;
    return static_cast<float>(r.matches) / static_cast<float>(r.aligned_length);
}

#if defined(KMER_HAS_SSE2)

// ─────────────────────────────────────────────────────────
// SIMD 加速的 Smith-Waterman（对角线并行, SSE2 8 路 int16）
//
// 与标量版 smith_waterman 完全等价（相同 BLOSUM62 + affine gap）,
// 只是 DP 前向用 SSE2 把同一反斜对角线上的 8 个单元格并行计算。
// 回溯用保存的 trace 矩阵（标量, O(n+m)）。
// ─────────────────────────────────────────────────────────

SWResult smith_waterman_simd(const std::string& seq1, const std::string& seq2,
                             int gap_open, int gap_extend) {
    SWResult res;
    const int n = static_cast<int>(seq1.size());
    const int m = static_cast<int>(seq2.size());
    if (n == 0 || m == 0) return res;

    // trace 矩阵（回溯用, char, 索引 i*(m+1)+j）
    std::vector<char> trace(static_cast<size_t>(n + 1) * (m + 1), 0);

    int best_i = 0, best_j = 0, best_score = 0;

    // 对角线滚动数组（int16）: d-2 的 H, d-1 的 H/E/F
    std::vector<int16_t> H_d2, H_d1, E_d1, F_d1;

    const __m128i v_gap_open   = _mm_set1_epi16(static_cast<int16_t>(-gap_open));
    const __m128i v_gap_extend = _mm_set1_epi16(static_cast<int16_t>(-gap_extend));
    const __m128i v_zero       = _mm_setzero_si128();

    for (int d = 2; d <= n + m; ++d) {
        const int i_start = std::max(1, d - m);
        const int i_end   = std::min(n, d - 1);
        const int len     = i_end - i_start + 1;
        if (len <= 0) continue;

        std::vector<int16_t> H_curr(len, 0);
        std::vector<int16_t> E_curr(len, 0);
        std::vector<int16_t> F_curr(len, 0);

        const int p1_start = std::max(1, (d - 1) - m);   // 对角线 d-1 的 i_start
        const int p2_start = std::max(1, (d - 2) - m);   // 对角线 d-2 的 i_start

        int i = i_start;
        // SSE2 批量处理 8 个单元格
        for (; i + 7 <= i_end; i += 8) {
            const int k = i - i_start;
            const int h2_idx = (i - 1) - p2_start;  // H_d2 的错位索引
            const int e1_idx = (i - 1) - p1_start;  // E_d1 的错位索引
            const int f1_idx = i - p1_start;        // F_d1 的错位索引

            // 边界检查：依赖是否都在存储范围内，越界则走标量
            if (h2_idx < 0 || h2_idx + 7 >= static_cast<int>(H_d2.size()) ||
                e1_idx < 0 || e1_idx + 7 >= static_cast<int>(E_d1.size()) ||
                f1_idx < 0 || f1_idx + 7 >= static_cast<int>(F_d1.size()) ||
                e1_idx + 7 >= static_cast<int>(H_d1.size())) {
                break;
            }

            // 标量查 BLOSUM62 score（8 个），组成 __m128i
            int16_t sc[8];
            for (int t = 0; t < 8; ++t) {
                sc[t] = static_cast<int16_t>(
                    blosum_score(seq1[i + t - 1], seq2[d - (i + t) - 1]));
            }
            const __m128i v_score = _mm_set_epi16(sc[7], sc[6], sc[5], sc[4],
                                                  sc[3], sc[2], sc[1], sc[0]);

            // H[i-1][j-1] : 对角线 d-2 的 i-1 .. i+6
            const __m128i v_H_d2 = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(H_d2.data() + h2_idx));
            // E[i-1][j] : 对角线 d-1 的 i-1 .. i+6
            const __m128i v_E_d1 = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(E_d1.data() + e1_idx));
            // H[i-1][j] : 对角线 d-1 的 i-1 .. i+6
            const __m128i v_H_d1 = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(H_d1.data() + e1_idx));
            // F[i][j-1] : 对角线 d-1 的 i .. i+7
            const __m128i v_F_d1 = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(F_d1.data() + f1_idx));
            // H[i][j-1] : 对角线 d-1 的 i .. i+7
            const __m128i v_H_d1_0 = _mm_loadu_si128(
                reinterpret_cast<const __m128i*>(H_d1.data() + f1_idx));

            // E[i][j] = max(H[i-1][j] - go, E[i-1][j] - ge)
            const __m128i v_E = _mm_max_epi16(
                _mm_add_epi16(v_H_d1, v_gap_open),
                _mm_add_epi16(v_E_d1, v_gap_extend));

            // F[i][j] = max(H[i][j-1] - go, F[i][j-1] - ge)
            const __m128i v_F = _mm_max_epi16(
                _mm_add_epi16(v_H_d1_0, v_gap_open),
                _mm_add_epi16(v_F_d1, v_gap_extend));

            // H[i][j] = max(0, H[i-1][j-1] + score, E, F)
            __m128i v_H = _mm_max_epi16(v_zero,
                          _mm_add_epi16(v_H_d2, v_score));
            v_H = _mm_max_epi16(v_H, v_E);
            v_H = _mm_max_epi16(v_H, v_F);

            _mm_storeu_si128(reinterpret_cast<__m128i*>(H_curr.data() + k), v_H);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(E_curr.data() + k), v_E);
            _mm_storeu_si128(reinterpret_cast<__m128i*>(F_curr.data() + k), v_F);

            // 标量判断 trace（8 个）+ 记录 best
            for (int t = 0; t < 8; ++t) {
                const int ii = i + t;
                const int jj = d - ii;
                const int16_t h = H_curr[k + t];
                const int16_t e = E_curr[k + t];
                const int diag_val = static_cast<int>(H_d2[(ii - 1) - p2_start])
                                     + blosum_score(seq1[ii - 1], seq2[jj - 1]);
                char tr;
                if (h == 0)          tr = 0;
                else if (h == diag_val) tr = 1;
                else if (h == e)     tr = 2;
                else                 tr = 3;
                trace[static_cast<size_t>(ii) * (m + 1) + jj] = tr;
                if (h > best_score) { best_score = h; best_i = ii; best_j = jj; }
            }
        }

        // 标量兜底（含边界单元格）
        for (; i <= i_end; ++i) {
            const int j = d - i;
            const int k = i - i_start;
            const int prev_k  = (i - 1) - p1_start;   // 对角线 d-1 的索引
            const int prev2_k = (i - 1) - p2_start;   // 对角线 d-2 的索引

            const int sc = blosum_score(seq1[i - 1], seq2[j - 1]);
            // 边界: H[i-1][j-1] = 0（越界时）
            const int diag = (prev2_k >= 0 && prev2_k < static_cast<int>(H_d2.size()))
                ? H_d2[prev2_k] + sc : sc;

            // 边界: H[i-1][j] = 0, E[i-1][j] = 0（越界时, 仍要减 gap 惩罚）
            const int e1 = (prev_k >= 0 && prev_k < static_cast<int>(H_d1.size()))
                ? H_d1[prev_k] - gap_open : -gap_open;
            const int e2 = (prev_k >= 0 && prev_k < static_cast<int>(E_d1.size()))
                ? E_d1[prev_k] - gap_extend : -gap_extend;
            const int e = std::max(e1, e2);

            const int f_idx = i - p1_start;
            const int f1 = (f_idx >= 0 && f_idx < static_cast<int>(H_d1.size()))
                ? H_d1[f_idx] - gap_open : -gap_open;
            const int f2 = (f_idx >= 0 && f_idx < static_cast<int>(F_d1.size()))
                ? F_d1[f_idx] - gap_extend : -gap_extend;
            const int f = std::max(f1, f2);

            int h = std::max(0, diag);
            char t = 0;
            if (diag >= h && diag > 0) { h = diag; t = 1; }
            if (e > h) { h = e; t = 2; }
            if (f > h) { h = f; t = 3; }
            if (h == 0) t = 0;

            H_curr[k] = static_cast<int16_t>(h);
            E_curr[k] = static_cast<int16_t>(e);
            F_curr[k] = static_cast<int16_t>(f);
            trace[static_cast<size_t>(i) * (m + 1) + j] = t;

            if (h > best_score) { best_score = h; best_i = i; best_j = j; }
        }

        // 滚动对角线
        H_d2 = std::move(H_d1);
        E_d1 = std::move(E_curr);
        F_d1 = std::move(F_curr);
        H_d1 = std::move(H_curr);
    }

    res.best_score = best_score;

    // 标量回溯（用 trace 矩阵）
    std::string a1, a2;
    a1.reserve(static_cast<size_t>(std::max(n, m)));
    a2.reserve(static_cast<size_t>(std::max(n, m)));
    int i = best_i, j = best_j;
    while (i > 0 && j > 0) {
        const char t = trace[static_cast<size_t>(i) * (m + 1) + j];
        if (t == 0) break;
        if (t == 1) {
            a1.push_back(seq1[i - 1]); a2.push_back(seq2[j - 1]); --i; --j;
        } else if (t == 2) {
            a1.push_back(seq1[i - 1]); a2.push_back('-'); --i;
        } else {
            a1.push_back('-'); a2.push_back(seq2[j - 1]); --j;
        }
    }
    std::reverse(a1.begin(), a1.end());
    std::reverse(a2.begin(), a2.end());

    res.aligned1 = std::move(a1);
    res.aligned2 = std::move(a2);
    res.aligned_length = static_cast<int>(res.aligned1.size());
    res.matches = 0;
    for (size_t t = 0; t < res.aligned1.size(); ++t) {
        if (res.aligned1[t] != '-' && res.aligned1[t] == res.aligned2[t]) {
            ++res.matches;
        }
    }
    return res;
}

#endif  // KMER_HAS_SSE2

} // namespace kmer
