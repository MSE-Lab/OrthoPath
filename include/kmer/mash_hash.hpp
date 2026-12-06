#pragma once

#include "kmer/MurmurHash3.h"
#include "kmer/types.hpp"
#include <cstdint>
#include <cstring>

namespace kmer {

// Mash 使用的默认种子
constexpr uint32_t kDefaultHashSeed = 42;

// DNA 碱基到 2 位编码: A=00(0), C=01(1), G=10(2), T=11(3)
inline uint8_t BaseToBits(char base) {
    switch (base) {
        case 'A': return 0;
        case 'C': return 1;
        case 'G': return 2;
        case 'T': return 3;
        default:  return 4;  // 无效碱基
    }
}

inline KmerHash HashKmerMurmur(const char* kmer, int k_size, uint32_t seed = kDefaultHashSeed) {
    // 使用 MurmurHash3_x64_128，产生 128 位输出
    alignas(16) char hash_bytes[16];
    MurmurHash3_x64_128(kmer, k_size, seed, hash_bytes);
    
    // 取前 64 位（与 Mash 一致）
    KmerHash hash;
    std::memcpy(&hash, hash_bytes, sizeof(KmerHash));
    return hash;
}

}  // namespace kmer
