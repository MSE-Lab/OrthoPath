#pragma once

#include "kmer/types.hpp"
#include "kmer/kmer_extractor.hpp"

#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace kmer {

struct FingerprintHeader {
    char magic[8];
    uint32_t version = 0;
    uint32_t kmer_size = 0;
    uint32_t sketch_size = 0;  // FixedHash 模式的有效参数
    uint32_t scaled = 0;       // FracMinHash 模式的有效参数
    uint8_t sketch_mode = 0;  // 采样模式 (0=FixedHash, 1=FracMinHash)
    uint8_t molecule_type = 0;  // 分子类型 (0=DNA, 1=Protein)
    uint8_t reserved[6] = {};  // 对齐填充
    uint64_t genome_count = 0;
    uint64_t row_count = 0;
    uint64_t index_offset = 0;
};

struct GenomeMetadata { 
    uint32_t genome_id = 0; 
    std::string name;
    std::string path;
    std::string species;
};

struct KmerPosting {
    uint32_t genome_id = 0;
    uint16_t frequency = 0;
};

struct FingerprintRow {
    KmerHash hash = 0;
    std::vector<KmerPosting> postings;
};

class FingerprintDatabaseReader {
public:
    bool Open(const std::string& path);
    
    int KmerSize() const { return static_cast<int>(header_.kmer_size); }
    std::size_t SketchSize() const { return header_.sketch_size; }
    std::size_t Scaled() const { return header_.scaled; }
    SketchMode Mode() const { 
        return static_cast<SketchMode>(header_.sketch_mode); 
    }
    MoleculeType Molecule() const {
        return static_cast<MoleculeType>(header_.molecule_type);
    }
    std::size_t GenomeCount() const { return genomes_.size(); }
    std::size_t RowCount() const { return header_.row_count; }
    
    const std::vector<GenomeMetadata>& Genomes() const { return genomes_; }
    
    bool FetchPostings(KmerHash hash,
                       std::vector<KmerPosting>& postings,
                       uint32_t* doc_freq = nullptr) const;

private:
    FingerprintHeader header_{};
    std::vector<GenomeMetadata> genomes_;
    std::vector<KmerHash> index_hashes_;
    std::vector<uint64_t> index_offsets_;
    mutable std::ifstream stream_;
};

}  // namespace kmer

