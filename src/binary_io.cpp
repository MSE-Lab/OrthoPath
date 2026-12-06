#include "kmer/binary_io.hpp"

#include <algorithm>
#include <cstring>
#include <filesystem>

namespace fs = std::filesystem;

namespace {

constexpr char kMagic[8] = {'K', 'M', 'E', 'R', 'M', 'A', 'T', '2'};
// 版本 5: 添加 molecule_type 字段
constexpr uint32_t kFileVersion = 5;

bool ReadVarint(std::ifstream& in, uint64_t& value) {
    value = 0;
    int shift = 0;
    while (true) {
        int c = in.get();
        if (c == EOF) return false;
        uint8_t byte = static_cast<uint8_t>(c);
        value |= static_cast<uint64_t>(byte & 0x7F) << shift;
        if ((byte & 0x80) == 0) break;
        shift += 7;
        if (shift > 63) return false;  // overflow
    }
    return true;
}

std::string ReadString(std::ifstream& in) {
    uint32_t length = 0;
    in.read(reinterpret_cast<char*>(&length), sizeof(length));
    if (!in) return {};
    // 防御：长度上限 1GB，避免损坏文件导致巨量内存分配
    constexpr uint32_t kMaxStringLen = 1u << 30;
    if (length > kMaxStringLen) return {};
    std::string value(length, '\0');
    if (length > 0) {
        in.read(value.data(), length);
        if (!in) value.clear();
    }
    return value;
}

}  // namespace

namespace kmer {

bool FingerprintDatabaseReader::Open(const std::string& path) {
    stream_ = std::ifstream(path, std::ios::binary);
    if (!stream_.is_open()) {
        return false;
    }
    
    stream_.read(reinterpret_cast<char*>(&header_), sizeof(header_));
    if (!stream_ || std::memcmp(header_.magic, kMagic, sizeof(kMagic)) != 0) {
        return false;
    }
    
    // 支持旧版本 (version 3, 4) 和新版本 (version 5)
    // v3: 无 sketch_mode 和 scaled 字段（使用预留字节，值为0）
    // v4: 添加 sketch_mode 和 scaled
    // v5: 添加 molecule_type
    if (header_.version != kFileVersion && header_.version != 3 && header_.version != 4) {
        return false;
    }

    // 防御：基因组数/行数上限，避免损坏文件导致巨量内存分配
    constexpr uint64_t kMaxCount = 100'000'000;
    if (header_.genome_count > kMaxCount || header_.row_count > kMaxCount) {
        return false;
    }

    genomes_.clear();
    genomes_.reserve(static_cast<std::size_t>(header_.genome_count));
    
    for (uint64_t i = 0; i < header_.genome_count; ++i) {
        GenomeMetadata meta;
        stream_.read(reinterpret_cast<char*>(&meta.genome_id), sizeof(meta.genome_id));
        meta.name = ReadString(stream_);
        meta.path = ReadString(stream_);
        meta.species = ReadString(stream_);
        genomes_.push_back(std::move(meta));
    }
    
    // 读取索引
    stream_.seekg(static_cast<std::streamoff>(header_.index_offset), std::ios::beg);
    if (!stream_) {
        return false;
    }
    
    index_hashes_.resize(static_cast<std::size_t>(header_.row_count));
    index_offsets_.resize(static_cast<std::size_t>(header_.row_count));
    for (std::size_t i = 0; i < index_hashes_.size(); ++i) {
        stream_.read(reinterpret_cast<char*>(&index_hashes_[i]), sizeof(KmerHash));
        stream_.read(reinterpret_cast<char*>(&index_offsets_[i]), sizeof(uint64_t));
    }
    
    return stream_.good();
}

bool FingerprintDatabaseReader::FetchPostings(KmerHash hash,
                                              std::vector<KmerPosting>& postings,
                                              uint32_t* doc_freq) const {
    if (index_hashes_.empty()) {
        return false;
    }
    
    auto it = std::lower_bound(index_hashes_.begin(), index_hashes_.end(), hash);
    if (it == index_hashes_.end() || *it != hash) {
        return false;
    }
    std::size_t idx = static_cast<std::size_t>(std::distance(index_hashes_.begin(), it));
    uint64_t offset = index_offsets_[idx];
    
    stream_.clear();
    stream_.seekg(static_cast<std::streamoff>(offset), std::ios::beg);
    if (!stream_) {
        return false;
    }
    
    KmerHash stored_hash = 0;
    stream_.read(reinterpret_cast<char*>(&stored_hash), sizeof(stored_hash));
    if (!stream_ || stored_hash != hash) {
        return false;
    }
    
    uint64_t posting_count64 = 0;
    if (!ReadVarint(stream_, posting_count64)) {
        return false;
    }
    if (posting_count64 > UINT32_MAX) {
        return false;  // 防御：posting 数溢出 uint32
    }
    uint32_t posting_count = static_cast<uint32_t>(posting_count64);
    
    postings.resize(posting_count);
    uint32_t current_id = 0;
    for (uint32_t i = 0; i < posting_count; ++i) {
        uint64_t delta = 0;
        if (!ReadVarint(stream_, delta)) {
            return false;
        }
        current_id += static_cast<uint32_t>(delta);
        postings[i].genome_id = current_id;
        stream_.read(reinterpret_cast<char*>(&postings[i].frequency), sizeof(postings[i].frequency));
        if (!stream_) {
            return false;
        }
    }
    
    if (doc_freq) {
        *doc_freq = posting_count;
    }
    return true;
}

}  // namespace kmer
