#include "kmer/sketch.hpp"
#include "kmer/binary_io.hpp"
#include "kmer/kmer_sketch_utils.hpp"

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <system_error>
#include <unordered_map>
#include <unordered_set>
#include <mutex>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace fs = std::filesystem;

namespace {

const std::vector<std::string> kSupportedExtensions = {
    ".fna", ".fa", ".fasta", ".ffn", ".faa", ".fas"
};

std::string ToLower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return text;
}

bool HasSupportedExtension(const fs::path& path) {
    std::string ext = ToLower(path.extension().string());
    return std::find(kSupportedExtensions.begin(), kSupportedExtensions.end(), ext) !=
           kSupportedExtensions.end();
}

std::string Trim(const std::string& text) {
    auto begin = std::find_if_not(text.begin(), text.end(), [](unsigned char ch) {
        return std::isspace(ch);
    });
    auto end = std::find_if_not(text.rbegin(), text.rend(), [](unsigned char ch) {
        return std::isspace(ch);
    }).base();
    if (begin >= end) {
        return {};
    }
    return std::string(begin, end);
}

std::unordered_map<std::string, std::string> LoadMetadata(const std::string& path) {
    std::unordered_map<std::string, std::string> mapping;
    if (path.empty()) {
        return mapping;
    }
    std::ifstream in(path);
    if (!in.is_open()) {
        std::cerr << "[OrthoPath] Warning: Failed to read metadata file: " << path << "\n";
        return mapping;
    }
    
    std::string line;
    bool is_first_line = true;
    int accession_col = -1;
    int species_col = -1;
    int filename_col = -1;
    
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') {
            continue;
        }
        
        if (is_first_line) {
            is_first_line = false;
            std::vector<std::string> headers;
            std::istringstream iss(line);
            std::string token;
            while (iss >> token) {
                headers.push_back(ToLower(token));
            }
            
            for (size_t i = 0; i < headers.size(); ++i) {
                if (headers[i] == "accession") {
                    accession_col = static_cast<int>(i);
                } else if (headers[i] == "species") {
                    species_col = static_cast<int>(i);
                } else if (headers[i] == "filename" || headers[i] == "file") {
                    filename_col = static_cast<int>(i);
                }
            }
            
            if (accession_col >= 0 && species_col >= 0) {
                continue;
            } else {
                in.seekg(0, std::ios::beg);
                is_first_line = true;
            }
        }
        
        if (accession_col >= 0 && species_col >= 0) {
            std::vector<std::string> fields;
            std::istringstream iss(line);
            std::string token;
            while (iss >> token) {
                fields.push_back(token);
            }
            
            if (fields.size() > static_cast<size_t>(std::max(accession_col, species_col))) {
                std::string accession = Trim(fields[static_cast<size_t>(accession_col)]);
                std::string species = Trim(fields[static_cast<size_t>(species_col)]);
                
                if (!accession.empty() && !species.empty()) {
                    mapping[accession] = species;
                    
                    if (filename_col >= 0 && fields.size() > static_cast<size_t>(filename_col)) {
                        std::string filename = Trim(fields[static_cast<size_t>(filename_col)]);
                        if (!filename.empty()) {
                            mapping[filename] = species;
                            fs::path file_path(filename);
                            mapping[file_path.stem().string()] = species;
                        }
                    }
                }
            }
        } else {
            size_t pos = line.find('\t');
            if (pos == std::string::npos) {
                pos = line.find(',');
            }
            if (pos == std::string::npos) {
                continue;
            }
            std::string key = Trim(line.substr(0, pos));
            std::string value = Trim(line.substr(pos + 1));
            if (!key.empty() && !value.empty()) {
                mapping[key] = value;
            }
        }
    }
    
    return mapping;
}

std::vector<std::string> BuildLookupKeys(const std::string& original) {
    std::vector<std::string> keys;
    if (!original.empty()) {
        keys.push_back(original);
        fs::path native_path(original);
        keys.push_back(native_path.generic_string());
        keys.push_back(native_path.filename().string());
        keys.push_back(native_path.stem().string());
        std::error_code ec;
        auto absolute_path = fs::absolute(native_path, ec);
        if (!ec) {
            keys.push_back(absolute_path.string());
            keys.push_back(absolute_path.generic_string());
        }
    }
    std::unordered_set<std::string> dedup;
    std::vector<std::string> unique;
    for (const auto& key : keys) {
        if (key.empty()) {
            continue;
        }
        if (dedup.insert(key).second) {
            unique.push_back(key);
        }
    }
    return unique;
}

std::string ExtractAccessionFromPath(const std::string& genome_path) {
    fs::path path(genome_path);
    std::string stem = path.stem().string();
    
    if (stem.find("GCF_") == 0 || stem.find("GCA_") == 0) {
        return stem;
    }
    
    return {};
}

std::string LookupSpecies(const std::unordered_map<std::string, std::string>& metadata,
                          const std::string& genome_path) {
    if (metadata.empty()) {
        return {};
    }
    
    auto candidates = BuildLookupKeys(genome_path);
    for (const auto& key : candidates) {
        auto it = metadata.find(key);
        if (it != metadata.end()) {
            return it->second;
        }
    }
    
    std::string accession = ExtractAccessionFromPath(genome_path);
    if (!accession.empty()) {
        auto it = metadata.find(accession);
        if (it != metadata.end()) {
            return it->second;
        }
    }
    
    return {};
}

bool TryAddGenomePath(const fs::path& candidate,
                      std::vector<std::string>& resolved,
                      std::unordered_set<std::string>& seen) {
    std::error_code ec;
    fs::path normalized = fs::weakly_canonical(candidate, ec);
    if (ec) {
        normalized = fs::absolute(candidate, ec);
    }
    if (normalized.empty()) {
        normalized = candidate;
    }
    if (!fs::exists(normalized)) {
        std::cerr << "[OrthoPath] Warning: Input file not found: "
                  << candidate.string() << "\n";
        return false;
    }
    if (!fs::is_regular_file(normalized)) {
        std::cerr << "[OrthoPath] Warning: Not a regular file: "
                  << candidate.string() << "\n";
        return false;
    }
    if (!HasSupportedExtension(normalized)) {
        std::cerr << "[OrthoPath] Warning: Unsupported extension for "
                  << normalized.string() << " (skipped)\n";
        return false;
    }
    std::string key = normalized.string();
    if (seen.insert(key).second) {
        resolved.push_back(key);
        return true;
    }
    return false;
}

void CollectFromListFile(const std::string& list_path,
                         std::vector<std::string>& resolved,
                         std::unordered_set<std::string>& seen) {
    std::ifstream in(list_path);
    if (!in.is_open()) {
        std::cerr << "[OrthoPath] Warning: Failed to read list file: "
                  << list_path << "\n";
        return;
    }
    std::string line;
    std::size_t added = 0;
    while (std::getline(in, line)) {
        auto trimmed = Trim(line);
        if (trimmed.empty() || trimmed[0] == '#') {
            continue;
        }
        if (TryAddGenomePath(trimmed, resolved, seen)) {
            ++added;
        }
    }
    std::cout << "[OrthoPath] Loaded " << added << " entries from list "
              << list_path << "\n";
}

void CollectFromDirectory(const std::string& dir_path,
                          std::vector<std::string>& resolved,
                          std::unordered_set<std::string>& seen) {
    fs::path root(dir_path);
    if (!fs::exists(root)) {
        std::cerr << "[OrthoPath] Warning: Directory not found: "
                  << dir_path << "\n";
        return;
    }
    if (!fs::is_directory(root)) {
        std::cerr << "[OrthoPath] Warning: Not a directory: "
                  << dir_path << "\n";
        return;
    }
    std::size_t added = 0;
    std::error_code ec;
    for (fs::recursive_directory_iterator it(root, ec), end; it != end; it.increment(ec)) {
        if (ec) {
            std::cerr << "[OrthoPath] Warning: Error while scanning "
                      << dir_path << ": " << ec.message() << "\n";
            break;
        }
        if (!it->is_regular_file()) {
            continue;
        }
        if (HasSupportedExtension(it->path())) {
            if (TryAddGenomePath(it->path(), resolved, seen)) {
                ++added;
            }
        }
    }
    std::cout << "[OrthoPath] Discovered " << added
              << " genomes under " << dir_path << "\n";
}

std::vector<std::string> ResolveInputGenomes(const kmer::SketchOptions& options) {
    std::vector<std::string> resolved;
    std::unordered_set<std::string> seen;

    for (const auto& path : options.input_paths) {
        TryAddGenomePath(path, resolved, seen);
    }
    for (const auto& list_path : options.input_lists) {
        CollectFromListFile(list_path, resolved, seen);
    }
    for (const auto& dir_path : options.input_dirs) {
        CollectFromDirectory(dir_path, resolved, seen);
    }
    return resolved;
}

}  // namespace

namespace kmer {

Sketcher::Sketcher(SketchOptions options) : options_(std::move(options)) {}

namespace {

// Varint helpers (LEB128-style, must match binary_io.cpp)
void WriteVarint(std::ofstream& out, uint64_t value) {
    while (value >= 0x80) {
        uint8_t byte = static_cast<uint8_t>(value) | 0x80;
        out.put(static_cast<char>(byte));
        value >>= 7;
    }
    out.put(static_cast<char>(value));
}

// 合并同一 k-mer 在同一基因组中的多个频次
void MergePostingsForRow(std::vector<KmerPosting>& postings) {
    if (postings.empty()) return;
    
    std::sort(postings.begin(), postings.end(),
              [](const KmerPosting& a, const KmerPosting& b) {
                  return a.genome_id < b.genome_id;
              });
    
    std::vector<KmerPosting> merged;
    merged.reserve(postings.size());
    
    for (const auto& p : postings) {
        if (merged.empty() || merged.back().genome_id != p.genome_id) {
            merged.push_back(p);
        } else {
            // 同一基因组，累加频次
            uint64_t sum = static_cast<uint64_t>(merged.back().frequency) + p.frequency;
            merged.back().frequency = static_cast<uint16_t>(std::min<uint64_t>(sum, 0xFFFF));
        }
    }
    
    postings = std::move(merged);
}

// 写入数据库文件
bool WriteDatabaseFile(const std::string& path,
                       int kmer_size,
                       size_t sketch_size,
                       size_t scaled,
                       SketchMode mode,
                       MoleculeType molecule,
                       const std::vector<GenomeMetadata>& genomes,
                       std::vector<FingerprintRow>& rows) {
    // 确保每个 row 的 postings 都是合并后的
    for (auto& row : rows) {
        MergePostingsForRow(row.postings);
    }
    
    // 按 hash 排序
    std::sort(rows.begin(), rows.end(),
              [](const FingerprintRow& a, const FingerprintRow& b) {
                  return a.hash < b.hash;
              });

    std::ofstream out(path, std::ios::binary);
    if (!out.is_open()) return false;

    // 写入头部
    FingerprintHeader header{};
    std::memcpy(header.magic, "KMERMAT2", 8);
    header.version = 5;
    header.kmer_size = static_cast<uint32_t>(kmer_size);
    header.sketch_size = static_cast<uint32_t>(sketch_size);
    header.scaled = static_cast<uint32_t>(scaled);
    header.sketch_mode = static_cast<uint8_t>(mode);
    header.molecule_type = static_cast<uint8_t>(molecule);
    header.genome_count = static_cast<uint64_t>(genomes.size());
    header.row_count = static_cast<uint64_t>(rows.size());
    header.index_offset = 0;  // 先占位
    out.write(reinterpret_cast<const char*>(&header), sizeof(header));

    // 写入基因组元数据
    for (const auto& g : genomes) {
        out.write(reinterpret_cast<const char*>(&g.genome_id), sizeof(g.genome_id));
        uint32_t len = static_cast<uint32_t>(g.name.size());
        out.write(reinterpret_cast<const char*>(&len), sizeof(len));
        out.write(g.name.data(), len);
        len = static_cast<uint32_t>(g.path.size());
        out.write(reinterpret_cast<const char*>(&len), sizeof(len));
        out.write(g.path.data(), len);
        len = static_cast<uint32_t>(g.species.size());
        out.write(reinterpret_cast<const char*>(&len), sizeof(len));
        out.write(g.species.data(), len);
    }
    
    // 写入数据行
    std::vector<uint64_t> row_offsets(rows.size());
    for (size_t i = 0; i < rows.size(); ++i) {
        row_offsets[i] = static_cast<uint64_t>(out.tellp());
        const auto& row = rows[i];
        out.write(reinterpret_cast<const char*>(&row.hash), sizeof(row.hash));
        uint32_t cnt = static_cast<uint32_t>(row.postings.size());
        WriteVarint(out, cnt);
        
        uint32_t prev_id = 0;
        for (const auto& p : row.postings) {
            uint32_t delta = p.genome_id - prev_id;
            prev_id = p.genome_id;
            // 写入 delta 作为 varint（与 binary_io.cpp 一致）
            WriteVarint(out, delta);
            // 写入 frequency 作为 uint16
            out.write(reinterpret_cast<const char*>(&p.frequency), sizeof(p.frequency));
        }
    }

    // 写入索引
    std::streamoff index_offset = out.tellp();
    for (size_t i = 0; i < rows.size(); ++i) {
        out.write(reinterpret_cast<const char*>(&rows[i].hash), sizeof(KmerHash));
        out.write(reinterpret_cast<const char*>(&row_offsets[i]), sizeof(row_offsets[i]));
    }

    // 回写头部
    header.index_offset = static_cast<uint64_t>(index_offset);
    out.seekp(0);
    out.write(reinterpret_cast<const char*>(&header), sizeof(header));
    out.flush();
    
    return out.good();
}

}  // namespace

int Sketcher::Run() const {
    auto resolved_inputs = ResolveInputGenomes(options_);
    if (resolved_inputs.empty()) {
        std::cerr << "No input genomes provided (use --input, --input-dir, or --input-list).\n";
        return 2;
    }
    if (options_.output_path.empty()) {
        std::cerr << "Missing --db-output parameter.\n";
        return 2;
    }

    auto k_values = options_.k_values;
    if (k_values.empty()) {
        k_values = {21};
    }
    const int kmer_size = k_values.front();
    if (k_values.size() > 1) {
        std::cout << "[OrthoPath] Warning: single k-mer size supported in this mode. "
                  << "Using k=" << kmer_size << ".\n";
    }

    std::cout << "[OrthoPath] Building fingerprint matrix...\n";
    std::cout << "  Output: " << options_.output_path << "\n";
    std::cout << "  Genomes: " << resolved_inputs.size() << "\n";
    std::cout << "  k-mer size: " << kmer_size << "\n";

    // 计算 FracMinHash 的阈值
    KmerHash fracminhash_threshold = 0;
    if (options_.mode == kmer::SketchMode::FracMinHash) {
        fracminhash_threshold = ComputeFracMinHashThreshold(options_.scaled);
    }

    if (options_.full_mode) {
        std::cout << "  Mode: FULL (all k-mers, no sampling)\n";
    } else if (options_.mode == kmer::SketchMode::FracMinHash) {
        std::cout << "  Mode: FracMinHash (scaled=" << options_.scaled << ")\n";
        std::cout << "  Max hash: " << fracminhash_threshold << " (0x"
                  << std::hex << fracminhash_threshold << std::dec << ")\n";
    } else {
        std::cout << "  Mode: FixedHash (sketch_size=" << options_.sketch_size << ")\n";
    }

    auto metadata = LoadMetadata(options_.metadata_path);

    int num_threads = options_.threads;
#ifdef _OPENMP
    if (num_threads > 0) {
        omp_set_num_threads(num_threads);
    } else {
        num_threads = omp_get_max_threads();
    }
#endif
    std::cout << "[OrthoPath] Using " << num_threads << " threads\n";

    // ===== 阶段1: 并行提取所有基因组的 k-mer =====
    std::cout << "[OrthoPath] Phase 1: Extracting k-mers from genomes...\n";
    
    // 预处理：过滤有效基因组文件
    std::vector<std::string> valid_genomes;
    valid_genomes.reserve(resolved_inputs.size());
    for (const auto& path : resolved_inputs) {
        if (fs::exists(path)) {
            valid_genomes.push_back(path);
        }
    }
    
    size_t total_valid = valid_genomes.size();
    if (total_valid == 0) {
        std::cerr << "[OrthoPath] Error: no valid genome files found.\n";
        return 1;
    }
    std::cout << "[OrthoPath] Found " << total_valid << " valid genome files\n";
    
    // 预分配基因组元数据（索引即为 genome_id）
    std::vector<GenomeMetadata> all_genomes;
    all_genomes.reserve(total_valid);
    for (size_t i = 0; i < total_valid; ++i) {
        GenomeMetadata meta;
        meta.genome_id = static_cast<uint32_t>(i);
        meta.path = valid_genomes[i];
        meta.name = fs::path(meta.path).stem().string();
        meta.species = LookupSpecies(metadata, meta.path);
        if (meta.species.empty()) meta.species = meta.name;
        all_genomes.push_back(meta);
    }
    
    // 全局 k-mer 哈希表 (线程安全合并)
    std::unordered_map<KmerHash, std::vector<KmerPosting>> all_postings;
    std::mutex postings_mutex;
    
    // 统计信息
    std::atomic<size_t> total_kmers{0};
    std::atomic<size_t> processed{0};

    // 阶段 0: 位置追踪（如果启用）
    if (options_.track_positions && !options_.positions_output_path.empty()) {
        std::cout << "[OrthoPath] Phase 0: Extracting k-mer positions...\n";

        // 确定要追踪哪些基因组
        std::vector<size_t> target_genome_indices;
        if (!options_.positions_genome_name.empty()) {
            // 查找指定名称的基因组
            for (size_t i = 0; i < all_genomes.size(); ++i) {
                if (all_genomes[i].name.find(options_.positions_genome_name) != std::string::npos) {
                    target_genome_indices.push_back(i);
                    std::cout << "[OrthoPath]   Tracking genome: " << all_genomes[i].name << "\n";
                }
            }
            if (target_genome_indices.empty()) {
                std::cerr << "[OrthoPath] Warning: No genome matches '" << options_.positions_genome_name << "'\n";
            }
        } else {
            // 所有基因组
            for (size_t i = 0; i < all_genomes.size(); ++i) {
                target_genome_indices.push_back(i);
            }
            std::cout << "[OrthoPath]   Tracking all " << all_genomes.size() << " genomes\n";
        }

        // 打开输出文件
        std::ofstream pos_out(options_.positions_output_path);
        if (!pos_out.is_open()) {
            std::cerr << "[OrthoPath] Error: Cannot open positions output: " << options_.positions_output_path << "\n";
            return 1;
        }
        pos_out << "#genome_id\tgenome_name\tcontig_id\tposition\thash\tis_canonical\tsequence\n";

        // 逐个基因组提取位置（顺序处理，因为需要读文件）
        for (size_t idx : target_genome_indices) {
            const auto& meta = all_genomes[idx];
            std::cout << "[OrthoPath]   Extracting: " << meta.name << " (" << (idx + 1) << "/" << target_genome_indices.size() << ")\n";

            auto hits = kmer::ExtractKmersWithPositions(meta.path, kmer_size, /*canonical=*/true, options_.molecule);

            for (const auto& hit : hits) {
                pos_out << meta.genome_id << "\t"
                        << meta.name << "\t"
                        << hit.contig_id << "\t"
                        << hit.position << "\t"
                        << hit.hash << "\t"
                        << (hit.is_canonical ? "1" : "0") << "\t"
                        << hit.sequence << "\n";
            }

            std::cout << "[OrthoPath]     " << hits.size() << " k-mers extracted\n";
        }

        pos_out.close();
        std::cout << "[OrthoPath] Phase 0 complete: Positions written to " << options_.positions_output_path << "\n";
    }

    // 并行处理每个基因组
    #pragma omp parallel
    {
        // 每个线程独立的 k-mer 哈希表
        std::unordered_map<KmerHash, std::vector<KmerPosting>> local_postings;
        
        #pragma omp for schedule(dynamic, 10)
        for (size_t i = 0; i < total_valid; ++i) {
            const auto& genome_path = valid_genomes[i];
            uint32_t genome_id = static_cast<uint32_t>(i);
            
            // 提取 k-mer
            std::vector<KmerCount> counts;
            if (options_.full_mode) {
                counts = ExtractAllKmers(genome_path, kmer_size, options_.molecule);
            } else if (options_.mode == kmer::SketchMode::FracMinHash) {
                counts = ExtractFracMinHashKmers(genome_path, kmer_size, fracminhash_threshold, options_.molecule);
            } else {
                counts = ExtractRepresentativeKmers(genome_path, kmer_size, options_.sketch_size, options_.molecule);
            }
            
            if (counts.empty()) {
                processed.fetch_add(1);
                continue;
            }
            
            // 收集 k-mer 到本地哈希表
            for (const auto& c : counts) {
                KmerPosting p;
                p.genome_id = genome_id;
                p.frequency = static_cast<uint16_t>(std::min<uint32_t>(c.count, 0xFFFF));
                local_postings[c.hash].push_back(p);
            }
            
            total_kmers.fetch_add(counts.size());
            
            size_t current = processed.fetch_add(1) + 1;
            if (current % 500 == 0 || current == total_valid) {
                #pragma omp critical(cout)
                std::cout << "\r[OrthoPath]   " << current << "/" << total_valid 
                          << " genomes, " << total_kmers << " k-mers" << std::flush;
            }
        }
        
        // 将本地哈希表合并到全局哈希表
        #pragma omp critical(postings_mutex)
        {
            for (auto& local_entry : local_postings) {
                const KmerHash& hash = local_entry.first;
                auto& local_vec = local_entry.second;
                
                // 合并到全局
                auto& global_vec = all_postings[hash];
                global_vec.insert(global_vec.end(), 
                                  local_vec.begin(), local_vec.end());
            }
        }
    }
    
    std::cout << "\n[OrthoPath] Phase 1 complete: " << all_genomes.size() << " genomes, "
              << total_kmers << " total k-mers\n";
    
    if (all_genomes.empty()) {
        std::cerr << "[OrthoPath] Error: no genomes processed successfully.\n";
        return 1;
    }

    // ===== 阶段2: 最终合并和去重 =====
    std::cout << "[OrthoPath] Phase 2: Merging and deduplicating...\n";
    
    std::vector<FingerprintRow> rows;
    rows.reserve(all_postings.size());
    
    for (auto& entry : all_postings) {
        MergePostingsForRow(entry.second);
        rows.push_back({entry.first, std::move(entry.second)});
    }
    all_postings.clear();
    
    std::cout << "[OrthoPath] Unique k-mers: " << rows.size() << "\n";

    // ===== 阶段3: 写入数据库 =====
    std::cout << "[OrthoPath] Phase 3: Writing database to " << options_.output_path << "...\n";
    
    // 确保输出目录存在
    fs::path out_path(options_.output_path);
    fs::path parent_dir = out_path.parent_path();
    if (!parent_dir.empty() && !fs::exists(parent_dir)) {
        fs::create_directories(parent_dir);
    }
    
    if (!WriteDatabaseFile(options_.output_path, kmer_size, options_.sketch_size,
                          options_.scaled, options_.mode, options_.molecule,
                          all_genomes, rows)) {
        std::cerr << "[OrthoPath] Error: failed to write database.\n";
        return 1;
    }

    std::cout << "[OrthoPath] Done! Database written to: " << options_.output_path << "\n";
    
    // 打印统计信息
    size_t total_postings = 0;
    for (const auto& row : rows) {
        total_postings += row.postings.size();
    }
    std::cout << "[OrthoPath] Database stats:\n";
    std::cout << "  K-mers: " << rows.size() << "\n";
    std::cout << "  Total postings: " << total_postings << "\n";
    std::cout << "  Avg doc_freq: " << (rows.empty() ? 0.0 : (double)total_postings / rows.size()) << "\n";
    
    return 0;
}

}  // namespace kmer
