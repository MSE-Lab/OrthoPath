#include "kmer/classify.hpp"
#include "kmer/binary_io.hpp"
#include "kmer/kmer_extractor.hpp"
#include "kmer/kmer_sketch_utils.hpp"
#include "kmer/download.hpp"

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <system_error>
#include <unordered_map>
#include <unordered_set>

namespace fs = std::filesystem;

namespace {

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

std::string ToLower(std::string text) {
    std::transform(text.begin(), text.end(), text.begin(),
                   [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
    return text;
}

std::string ExtractAccessionFromPath(const std::string& genome_path) {
    fs::path path(genome_path);
    std::string stem = path.stem().string();
    if (stem.find("GCF_") == 0 || stem.find("GCA_") == 0) {
        return stem;
    }
    return {};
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

std::string LookupSpecies(const std::unordered_map<std::string, std::string>& metadata,
                          const std::string& genome_path) {
    if (metadata.empty()) {
        return {};
    }
    
    // 尝试直接路径匹配
    fs::path path(genome_path);
    std::string filename = path.filename().string();
    std::string stem = path.stem().string();
    
    auto it = metadata.find(genome_path);
    if (it != metadata.end()) {
        return it->second;
    }
    
    it = metadata.find(filename);
    if (it != metadata.end()) {
        return it->second;
    }
    
    it = metadata.find(stem);
    if (it != metadata.end()) {
        return it->second;
    }
    
    // 尝试从文件名提取 accession 并查找
    std::string accession = ExtractAccessionFromPath(genome_path);
    if (!accession.empty()) {
        it = metadata.find(accession);
        if (it != metadata.end()) {
            return it->second;
        }
    }
    
    return {};
}


bool IsDirectoryHint(const std::string& path) {
    if (path.empty()) {
        return false;
    }
    char last = path.back();
    if (last == '/' || last == '\\') {
        return true;
    }
    std::error_code ec;
    fs::path p(path);
    return fs::exists(p, ec) && fs::is_directory(p, ec);
}

std::string DefaultBaseName(const fs::path& query_path) {
    std::string base = query_path.stem().string();
    if (base.empty()) {
        base = "kmer_results";
    }
    return base;
}

fs::path ResolveBaseDir(const std::string& output_dir_option,
                        const fs::path& query_path,
                        const std::string& base_name) {
    if (!output_dir_option.empty()) {
        fs::path custom(output_dir_option);
        if (IsDirectoryHint(output_dir_option) || fs::is_directory(custom)) {
            return custom / base_name;
        }
        return custom;
    }
    if (query_path.has_parent_path()) {
        return query_path.parent_path();
    }
    return fs::current_path();
}

std::string BuildOutputPath(const std::string& requested_path,
                            const fs::path& base_dir,
                            const std::string& base_name,
                            const std::string& suffix) {
    std::error_code ec;
    fs::path target;
    if (!requested_path.empty()) {
        if (IsDirectoryHint(requested_path)) {
            fs::path dir(requested_path);
            if (!dir.empty()) {
                fs::create_directories(dir, ec);
            }
            target = dir / (base_name + suffix);
        } else {
            target = fs::path(requested_path);
        }
    } else {
        fs::path dir = base_dir;
        if (!dir.empty()) {
            fs::create_directories(dir, ec);
        }
        target = dir / (base_name + suffix);
    }
    
    if (target.has_parent_path()) {
        fs::create_directories(target.parent_path(), ec);
    }
    return target.string();
}

}  // namespace

namespace kmer {

Classifier::Classifier(ClassifyOptions options) : options_(std::move(options)) {}

int Classifier::Run() const {
    if (options_.query_path.empty() || options_.database_path.empty()) {
        std::cerr << "Query path and database path are required.\n";
        return 2;
    }

    if (!fs::exists(options_.query_path)) {
        std::cerr << "Query file not found: " << options_.query_path << '\n';
        return 2;
    }

    if (!fs::exists(options_.database_path)) {
        std::cerr << "Fingerprint database not found: " << options_.database_path << '\n';
        return 2;
    }

    // 检查数据库格式
    fs::path db_path(options_.database_path);
    
    // 如果是 .msh 文件，使用 Mash 包装器（向后兼容）
    if (db_path.extension() == ".msh") {
        std::cout << "[OrthoPath] Using Mash wrapper for .msh database\n";
        return RunMashWrapper();
    }
    
    // 如果是 .bin 文件，加载二进制数据库
    if (db_path.extension() == ".bin") {
        std::cout << "[OrthoPath] Loading binary database from: " << options_.database_path << "\n";
        return RunKmerClassificationFromBinary();
    }
    
    // 如果是目录，使用真正的 k-mer 算法（从目录加载或直接使用）
    if (fs::is_directory(db_path)) {
        std::cout << "[OrthoPath] Using native k-mer algorithm\n";
        return RunKmerClassification();
    }
    
    // 其他格式不支持
    std::cerr << "Unsupported database format. Supported formats:\n";
    std::cerr << "  - Directory containing .fna files\n";
    std::cerr << "  - .bin file (binary database)\n";
    std::cerr << "  - .msh file (Mash sketch, uses wrapper)\n";
    return 1;
}

int Classifier::RunKmerClassificationFromBinary() const {
    try {
        FingerprintDatabaseReader reader;
        if (!reader.Open(options_.database_path)) {
            std::cerr << "[OrthoPath] Failed to open fingerprint database: "
                      << options_.database_path << "\n";
            return 1;
        }
        
        if (reader.GenomeCount() == 0 || reader.RowCount() == 0) {
            std::cerr << "[OrthoPath] Error: fingerprint database is empty\n";
            return 1;
        }
        
        std::cout << "[OrthoPath] Loaded " << reader.GenomeCount()
                  << " genomes, " << reader.RowCount() << " unique k-mers "
                  << "(k=" << reader.KmerSize() << ", sketch=" << reader.SketchSize() << ")\n";
        
        // 加载映射文件（如果提供）
        std::unordered_map<std::string, std::string> metadata;
        if (!options_.metadata_path.empty()) {
            std::cout << "[OrthoPath] Loading species metadata from: " << options_.metadata_path << "\n";
            metadata = LoadMetadata(options_.metadata_path);
            if (!metadata.empty()) {
                std::cout << "[OrthoPath] Loaded " << metadata.size() << " species mappings\n";
            }
        }
        
        // 确定查询时使用的 scaled 值
        // 如果用户指定了 --query-scaled，使用用户指定的值；否则使用数据库的 scaled
        size_t query_scaled_value = reader.Scaled();
        if (options_.query_scaled.has_value()) {
            query_scaled_value = *options_.query_scaled;
            std::cout << "[OrthoPath] Using user-specified query-scaled: " << query_scaled_value << "\n";
        }
        
        // 根据数据库的采样模式提取查询的 k-mer
        std::vector<KmerCount> query_kmers;
        if (reader.Mode() == SketchMode::FracMinHash && query_scaled_value > 0) {
            // FracMinHash 模式：使用确定的 scaled 值
            KmerHash threshold = ComputeFracMinHashThreshold(query_scaled_value);
            query_kmers = ExtractFracMinHashKmers(options_.query_path,
                                                  reader.KmerSize(),
                                                  threshold);
        } else {
            // FixedHash 模式
            query_kmers = ExtractRepresentativeKmers(options_.query_path,
                                                      reader.KmerSize(),
                                                      reader.SketchSize());
        }
        
        if (query_kmers.empty()) {
            std::cerr << "[OrthoPath] Failed to extract representative k-mers from query\n";
            return 1;
        }
        
        struct ScoreState {
            double total_idf_score = 0.0;    // 归一化IDF得分之和
            double total_freq_score = 0.0;   // 频次一致性得分之和
            double weighted_freq_sum = 0.0;   // IDF加权后的频次一致性之和
            double idf_weight_sum = 0.0;     // IDF权重之和（用于加权平均）
            uint32_t shared_kmers = 0;       // 总共享 k-mer 数量
            std::unordered_set<KmerHash> matched_hashes; // 已匹配的哈希值集合（避免重复计数）
        };
        std::vector<ScoreState> scores(reader.GenomeCount());
        std::vector<KmerPosting> postings;
        postings.reserve(32);
        
        const double total_genomes = static_cast<double>(reader.GenomeCount()) + 1.0;
        
        // 得分计算：IDF加权 + 频次一致性
        // 两种模式（FixedHash 和 FracMinHash）都使用相同的评分体系：
        // - IDF 权重稀有 k-mer（出现在少数基因组中）
        // - 频次一致性衡量查询和参考基因组中该 k-mer 出现频率的匹配程度
        // 数据库存储的 frequency 是原始 k-mer 频次（未缩放），查询的 count 也是原始频次，
        // 因此两种模式下都可以直接比较频次一致性

        // 第二遍：计算每个参考基因组的得分
        // 为每个匹配的k-mer，同时累加分子（实际得分）和分母（最大可能得分）
        for (const auto& kmer_entry : query_kmers) {
            uint32_t doc_freq = 0;
            if (!reader.FetchPostings(kmer_entry.hash, postings, &doc_freq) || postings.empty()) {
                continue;  // 这个k-mer在数据库中完全没有匹配，跳过
            }

            // 计算该k-mer的IDF权重
            double frequency = (static_cast<double>(doc_freq) + 1.0) / total_genomes;
            double idf = -std::log(frequency);
            double idf_max_theoretical = std::log(total_genomes);
            double idf_normalized = idf / idf_max_theoretical;
            double query_freq = static_cast<double>(kmer_entry.count);

            // 对于每个匹配到的参考基因组
            for (const auto& posting : postings) {
                if (posting.genome_id >= scores.size()) {
                    continue;
                }

                double ref_freq = static_cast<double>(posting.frequency);
                auto& state = scores[posting.genome_id];

                // 频次一致性：双边平滑 (2*min)/(min+max)
                // ref_freq 和 query_freq 都是原始 k-mer 出现频次（未缩放），
                // 因此无论 FixedHash 还是 FracMinHash 模式都可以直接比较
                double freq_consistency = (2.0 * std::min(ref_freq, query_freq)) /
                                          (ref_freq + query_freq + 1e-9);
                state.total_freq_score += freq_consistency;
                state.weighted_freq_sum += idf_normalized * freq_consistency;

                state.total_idf_score += idf_normalized;
                state.idf_weight_sum += idf_normalized;

                // 统计总匹配数：每个独特的k-mer只贡献1次
                if (state.matched_hashes.find(kmer_entry.hash) == state.matched_hashes.end()) {
                    state.matched_hashes.insert(kmer_entry.hash);
                    state.shared_kmers += 1;
                }
            }
        }
        
        double max_score = 0.0;
        std::vector<CandidateResult> candidates;
        candidates.reserve(scores.size());
        const auto& genomes = reader.Genomes();
        
        for (std::size_t i = 0; i < scores.size(); ++i) {
            if (scores[i].shared_kmers == 0) {
                continue;
            }
            
            // 方案1：IDF作为投票权重，对频次一致性进行加权
            // 加权后的频次一致性 = sum(IDF权重 * 频次一致性) / sum(IDF权重)
            // 这样自身匹配时（频次一致性=1.0），得分就是1.0
            double weighted_freq_score = 0.0;
            if (scores[i].idf_weight_sum > 1e-9) {
                weighted_freq_score = scores[i].weighted_freq_sum / scores[i].idf_weight_sum;
            }
            
            // 质量得分直接使用加权频次一致性
            // 稀有k-mer的频次一致性更重要，常见k-mer贡献小
            double quality_score = weighted_freq_score;

            // coverage = 共享 k-mer 数 / 查询基因组的 k-mer 总数
            // FracMinHash 模式下，每个基因组的 k-mer 数量是动态的，
            // 所以用查询基因组的实际 k-mer 数量作为分母
            double coverage = static_cast<double>(scores[i].shared_kmers) /
                              static_cast<double>(query_kmers.size());

            // 结合质量和匹配数量：质量得分乘以覆盖率（匹配k-mer比例）
            double normalized_score = quality_score * coverage;
            
            max_score = std::max(max_score, normalized_score);
            CandidateResult candidate;
            candidate.reference = genomes[i].path;
            candidate.species = genomes[i].species;
            
            // 如果提供了映射文件，尝试更新物种名
            if (!metadata.empty()) {
                std::string mapped_species = LookupSpecies(metadata, genomes[i].path);
                if (!mapped_species.empty()) {
                    candidate.species = mapped_species;
                }
            }
            
            candidate.query = options_.query_path;
            candidate.score = normalized_score;  // 使用归一化后的得分
            candidate.shared_hashes = static_cast<int>(scores[i].shared_kmers);
            candidate.coverage = coverage;
            candidate.base_score_ratio = quality_score;
            
            // 计算 Mash 距离公式：D(k,j) = -1/k * ln(2j / (1 + j))
            // 使用 base_score_ratio（加权相似度得分）替代简单 Jaccard
            // base_score_ratio 考虑了 IDF 加权和频次一致性，比简单的 shared_kmers/sketch_size 更准确
            int kmer_size = reader.KmerSize();
            
            // 使用结合质量和数量的综合得分作为相似度度量
            double weighted_similarity = normalized_score;
            
            if (weighted_similarity >= 1.0 - 1e-9) {
                // 完全匹配（或接近完全匹配），距离为 0
                candidate.distance = 0.0;
            } else if (weighted_similarity <= 1e-9 || scores[i].shared_kmers == 0) {
                // 无匹配或得分极低，距离为 1
                candidate.distance = 1.0; 
            } else {
                // Mash 距离公式：-ln(2j / (1 + j)) / k
                // 使用加权相似度得分替代 Jaccard
                double mash_distance = -std::log(2.0 * weighted_similarity / (1.0 + weighted_similarity)) / static_cast<double>(kmer_size);
                // 限制距离在 [0, 1] 范围内
                candidate.distance = std::min(1.0, std::max(0.0, mash_distance));
            }
            candidate.p_value = 0.0;
            
            candidates.push_back(std::move(candidate));
        }
        
        std::sort(candidates.begin(), candidates.end(),
                  [](const CandidateResult& a, const CandidateResult& b) {
                      if (std::abs(a.score - b.score) < 1e-9) {
                          return a.reference < b.reference;
                      }
                      return a.score > b.score;
                  });
        
        if (candidates.size() > static_cast<std::size_t>(options_.top_n)) {
            candidates.resize(options_.top_n);
        }
        
        fs::path query_fs(options_.query_path);
        std::string base_name = DefaultBaseName(query_fs);
        fs::path base_dir = ResolveBaseDir(options_.output_dir, query_fs, base_name);

        std::string json_output = BuildOutputPath(options_.output_json, base_dir, base_name, "_kmer.json");
        std::string legacy_output = BuildOutputPath(options_.legacy_output, base_dir, base_name, "_kmer.txt");

        WriteJsonOutput(candidates, json_output);
        WriteLegacyOutput(candidates, legacy_output);

        std::cout << "[OrthoPath] JSON results: " << json_output << "\n";
        std::cout << "[OrthoPath] Legacy results: " << legacy_output << "\n";
        
        std::cout << "[OrthoPath] Found " << candidates.size() << " candidates\n";
        
        // 自动下载最近的参考基因组
        if (!options_.auto_download_dir.empty() && !candidates.empty()) {
            AutoDownloadMissingGenomes(candidates, options_.auto_download_dir);
        }
        
        return 0;
        
    } catch (const std::exception& e) {
        std::cerr << "Error during k-mer classification: " << e.what() << "\n";
        return 1;
    }
}

int Classifier::RunKmerClassification() const {
    try {
        // 使用多尺度 k-mer（默认 k=15,21,31）
        std::vector<int> k_values = GetDefaultKValues();
        size_t sketch_size = 10000;
        
        std::cout << "[OrthoPath] Using multi-scale k-mer: ";
        for (size_t i = 0; i < k_values.size(); ++i) {
            std::cout << k_values[i];
            if (i < k_values.size() - 1) std::cout << ", ";
        }
        std::cout << "\n";
        
        std::cout << "[OrthoPath] Building sketch database from directory: " 
                  << options_.database_path << "\n";
        
        // 构建数据库（多尺度）
        SketchDatabase db;
        if (!LoadDatabaseFromDirectoryMultiK(options_.database_path, k_values, sketch_size, db)) {
            std::cerr << "Failed to load database from directory\n";
            return 1;
        }
        
        std::cout << "[OrthoPath] Loaded " << db.Size() << " reference genomes\n";
        
        if (db.Size() == 0) {
            std::cerr << "No reference genomes found in database directory\n";
            return 1;
        }
        
        // 评估查询基因组质量（用于质量感知调整）
        KmerExtractor quality_extractor(k_values[0], MoleculeType::DNA);  // 使用第一个 k 值进行评估
        SequenceQuality query_quality = quality_extractor.AssessQuality(options_.query_path);
        std::cout << "[OrthoPath] Query genome quality: N50=" << query_quality.n50 
                  << ", contigs=" << query_quality.contig_count
                  << ", fragmented=" << (query_quality.is_fragmented ? "yes" : "no") << "\n";
        
        // 构建查询 sketch（多尺度）
        std::cout << "[OrthoPath] Building multi-scale query sketch from: " << options_.query_path << "\n";
        auto query_sketches = db.BuildQuerySketchMultiK(options_.query_path, k_values, sketch_size);
        
        // 检查是否有有效的 sketch
        bool has_valid_sketch = false;
        for (const auto& [k, sketch] : query_sketches) {
            if (!sketch.IsEmpty()) {
                has_valid_sketch = true;
                std::cout << "[OrthoPath] Query sketch k=" << k << " size: " << sketch.Size() << " hashes\n";
            }
        }
        
        if (!has_valid_sketch) {
            std::cerr << "Failed to build query sketch (no valid k-mers found)\n";
            return 1;
        }
        
        // 构建 IDF 索引（如果数据库已加载）
        std::cout << "[OrthoPath] Building IDF index for specificity weighting...\n";
        db.BuildIDFIndex(k_values);
        
        // 查询（多尺度融合，使用质量感知调整和 IDF 加权）
        std::cout << "[OrthoPath] Querying database for top " << options_.top_n << " candidates\n";
        std::map<int, double> k_weights;  // 空权重，让 QueryMultiK 使用质量感知调整
        bool use_idf = true;  // 启用 IDF 加权
        auto candidates = db.QueryMultiK(query_sketches, k_weights, &query_quality, use_idf, options_.top_n);
        
        // 设置查询路径
        for (auto& cand : candidates) {
            cand.query = options_.query_path;
        }
        
        fs::path query_fs(options_.query_path);
        std::string base_name = DefaultBaseName(query_fs);
        fs::path base_dir = ResolveBaseDir(options_.output_dir, query_fs, base_name);

        std::string json_output = BuildOutputPath(options_.output_json, base_dir, base_name, "_kmer.json");
        std::string legacy_output = BuildOutputPath(options_.legacy_output, base_dir, base_name, "_kmer.txt");

        WriteJsonOutput(candidates, json_output);
        WriteLegacyOutput(candidates, legacy_output);

        std::cout << "[OrthoPath] JSON results: " << json_output << "\n";
        std::cout << "[OrthoPath] Legacy results: " << legacy_output << "\n";
        
        std::cout << "[OrthoPath] Found " << candidates.size() << " candidates\n";
        
        // 自动下载最近的参考基因组
        if (!options_.auto_download_dir.empty() && !candidates.empty()) {
            AutoDownloadMissingGenomes(candidates, options_.auto_download_dir);
        }
        
        return 0;
        
    } catch (const std::exception& e) {
        std::cerr << "Error during k-mer classification: " << e.what() << "\n";
        return 1;
    }
}

bool Classifier::LoadDatabaseFromDirectoryMultiK(const std::string& db_dir,
                                                 const std::vector<int>& k_values,
                                                 size_t sketch_size,
                                                 SketchDatabase& db) const {
    try {
        size_t loaded = 0;
        size_t failed = 0;
        
        // 扫描目录中的所有 .fna 文件
        for (const auto& entry : fs::recursive_directory_iterator(db_dir)) {
            if (entry.is_regular_file()) {
                std::string ext = entry.path().extension().string();
                if (ext == ".fna" || ext == ".fa" || ext == ".fasta") {
                    std::string genome_path = entry.path().string();
                    
                    if (db.AddGenomeMultiK(genome_path, k_values, sketch_size)) {
                        ++loaded;
                        if (loaded % 100 == 0) {
                            std::cout << "[OrthoPath] Loaded " << loaded << " genomes...\n";
                        }
                    } else {
                        ++failed;
                        std::cerr << "[OrthoPath] Warning: Failed to load " << genome_path << "\n";
                    }
                }
            }
        }
        
        std::cout << "[OrthoPath] Successfully loaded " << loaded << " genomes";
        if (failed > 0) {
            std::cout << ", " << failed << " failed";
        }
        std::cout << "\n";
        
        return loaded > 0;
        
    } catch (const std::exception& e) {
        std::cerr << "Error loading database: " << e.what() << "\n";
        return false;
    }
}

static std::string shell_quote(const std::string& s) {
    std::string r = "'";
    for (char c : s) {
        if (c == '\'') r += "'\\''";
        else r += c;
    }
    r += "'";
    return r;
}

// 从物种名提取属名：优先按空格，其次下划线分割
static std::string extract_genus(const std::string& species) {
    if (species.empty()) return "";
    const size_t pos = species.find(' ');
    const size_t pos2 = species.find('_');
    const size_t cut = std::min(pos == std::string::npos ? species.size() : pos,
                                pos2 == std::string::npos ? species.size() : pos2);
    return species.substr(0, cut);
}

int Classifier::RunMashWrapper() const {
    // 检查是否有 mash 命令可用
    std::string mash_cmd = "mash dist";
    std::string temp_output = options_.temp_dir.empty() 
        ? (fs::path(options_.query_path).parent_path() / "mash_temp.txt").string()
        : (fs::path(options_.temp_dir) / "mash_temp.txt").string();
    
    // 确保临时目录存在
    if (!options_.temp_dir.empty()) {
        fs::create_directories(options_.temp_dir);
    }
    
    // 构建命令
    std::ostringstream cmd;
    cmd << mash_cmd << " " << shell_quote(options_.database_path)
        << " " << shell_quote(options_.query_path)
        << " > " << shell_quote(temp_output) << " 2>&1";
    
    int ret = std::system(cmd.str().c_str());
    if (ret != 0) {
        std::cerr << "Failed to run Mash command: " << cmd.str() << "\n";
        if (fs::exists(temp_output)) {
            std::ifstream err_file(temp_output);
            std::string err_content((std::istreambuf_iterator<char>(err_file)),
                                   std::istreambuf_iterator<char>());
            std::cerr << "Mash error output: " << err_content << "\n";
        }
        return 1;
    }

    // 解析 Mash 输出并转换为 JSON
    std::vector<CandidateResult> candidates;
    std::ifstream mash_file(temp_output);
    std::string line;
    
    while (std::getline(mash_file, line)) {
        if (line.empty()) continue;
        
        std::istringstream iss(line);
        std::string ref_path, query_path;
        double distance, p_value;
        int shared_hashes = 0;
        
        if (iss >> ref_path >> query_path >> distance >> p_value) {
            // 尝试读取 shared_hashes（可能格式为 "66/10000"）
            std::string shared_str;
            if (iss >> shared_str) {
                size_t slash_pos = shared_str.find('/');
                if (slash_pos != std::string::npos) {
                    shared_hashes = std::stoi(shared_str.substr(0, slash_pos));
                } else {
                    try {
                        shared_hashes = std::stoi(shared_str);
                    } catch (...) {
                        shared_hashes = 0;
                    }
                }
            }
            
            CandidateResult candidate;
            candidate.reference = ref_path;
            candidate.query = query_path;
            candidate.distance = distance;
            candidate.p_value = p_value;
            candidate.shared_hashes = shared_hashes;
            candidate.score = 1.0 - distance;  // 简单的分数转换
            
            candidates.push_back(candidate);
        }
    }
    
    // 按距离排序
    std::sort(candidates.begin(), candidates.end(), 
              [](const CandidateResult& a, const CandidateResult& b) {
                  return a.distance < b.distance;
              });
    
    // 只保留 top_n
    if (candidates.size() > static_cast<size_t>(options_.top_n)) {
        candidates.resize(options_.top_n);
    }
    
    fs::path query_fs(options_.query_path);
    std::string base_name = DefaultBaseName(query_fs);
    fs::path base_dir = ResolveBaseDir(options_.output_dir, query_fs, base_name);
    
    std::string json_output = BuildOutputPath(options_.output_json, base_dir, base_name, "_kmer.json");
    std::string legacy_output = BuildOutputPath(options_.legacy_output, base_dir, base_name, "_kmer.txt");
    
    WriteJsonOutput(candidates, json_output);
    WriteLegacyOutput(candidates, legacy_output);
    
    std::cout << "[OrthoPath] JSON results: " << json_output << "\n";
    std::cout << "[OrthoPath] Legacy results: " << legacy_output << "\n";
    
    // 清理临时文件
    if (fs::exists(temp_output)) {
        fs::remove(temp_output);
    }
    
    return 0;
}

void Classifier::WriteJsonOutput(const std::vector<CandidateResult>& candidates,
                                 const std::string& output_path) const {
    std::ofstream json_file(output_path);
    if (!json_file.is_open()) {
        std::cerr << "Failed to open JSON output file: " << output_path << "\n";
        return;
    }
    
    // 收集所有使用的 k 值
    std::set<int> k_values_set;
    for (const auto& c : candidates) {
        for (const auto& [k, score] : c.per_k_scores) {
            k_values_set.insert(k);
        }
    }
    
    // 如果没有 per_k_scores，使用默认 k=21
    if (k_values_set.empty()) {
        k_values_set.insert(21);
    }
    
    std::vector<int> k_values(k_values_set.begin(), k_values_set.end());
    std::sort(k_values.begin(), k_values.end());
    
    // 物种/属判定：物种阈值 0.8；否则看 top N 是否有 80% 属相同

    std::string call_level = "none";
    std::string call_species;
    std::string call_genus;
    double call_score = 0.0;
    double genus_ratio = 0.0;
    double call_base_score_ratio = 0.0;

    if (!candidates.empty()) {
        const auto& best = candidates.front();
        if (best.score >= 0.8) {
            call_level = "species";
            call_species = best.species;
            call_genus = extract_genus(best.species);
            call_score = best.score;
            call_base_score_ratio = best.base_score_ratio;
        } else {
            // 属级统计
            std::unordered_map<std::string, int> genus_count;
            for (const auto& c : candidates) {
                std::string g = extract_genus(c.species);
                ++genus_count[g];
            }
            int topN = static_cast<int>(candidates.size());
            int max_cnt = 0;
            for (const auto& kv : genus_count) {
                if (kv.second > max_cnt) {
                    max_cnt = kv.second;
                    call_genus = kv.first;
                }
            }
            if (topN > 0) {
                genus_ratio = static_cast<double>(max_cnt) / static_cast<double>(topN);
                if (genus_ratio >= 0.8) {
                    call_level = "genus";
                    call_score = best.score;  // 用最佳分作为参考
                    call_base_score_ratio = best.base_score_ratio;
                }
            }
        }
    }

    json_file << "{\n";
    json_file << "  \"query\": \"" << options_.query_path << "\",\n";
    json_file << "  \"k_values\": [";
    for (size_t i = 0; i < k_values.size(); ++i) {
        json_file << k_values[i];
        if (i < k_values.size() - 1) json_file << ", ";
    }
    json_file << "],\n";
    json_file << "  \"call\": {\n";
    json_file << "    \"level\": \"" << call_level << "\",\n";
    json_file << "    \"species\": \"" << call_species << "\",\n";
    json_file << "    \"genus\": \"" << call_genus << "\",\n";
    json_file << "    \"score\": " << call_score << ",\n";
    json_file << "    \"base_score_ratio\": " << call_base_score_ratio << ",\n";
    json_file << "    \"genus_ratio\": " << genus_ratio << "\n";
    json_file << "  },\n";

    json_file << "  \"candidates\": [\n";
    
    for (size_t i = 0; i < candidates.size(); ++i) {
        const auto& c = candidates[i];
        json_file << "    {\n";
        json_file << "      \"reference\": \"" << c.reference << "\",\n";
        json_file << "      \"species\": \"" << c.species << "\",\n";
        json_file << "      \"score\": " << c.score << ",\n";
        json_file << "      \"distance\": " << c.distance << ",\n";
        json_file << "      \"p_value\": " << c.p_value << ",\n";
        json_file << "      \"shared_hashes\": " << c.shared_hashes << ",\n";
        
        // 输出 per_k 得分
        json_file << "      \"per_k\": {";
        if (!c.per_k_scores.empty()) {
            size_t k_idx = 0;
            for (const auto& [k, score] : c.per_k_scores) {
                json_file << "\"" << k << "\": " << score;
                if (++k_idx < c.per_k_scores.size()) json_file << ", ";
            }
        } else {
            // 向后兼容：如果没有 per_k_scores，使用总得分
            json_file << "\"" << (k_values.empty() ? 21 : k_values[0]) << "\": " << c.score;
        }
        json_file << "},\n";
        
        json_file << "      \"quality\": {\"shared_hashes\": " << c.shared_hashes
                  << ", \"coverage\": " << c.coverage
                  << ", \"base_score_ratio\": " << c.base_score_ratio << "}\n";
        json_file << "    }";
        if (i < candidates.size() - 1) {
            json_file << ",";
        }
        json_file << "\n";
    }
    
    json_file << "  ]\n";
    json_file << "}\n";
}

void Classifier::WriteLegacyOutput(const std::vector<CandidateResult>& candidates,
                                   const std::string& output_path) const {
    std::ofstream legacy_file(output_path);
    if (!legacy_file.is_open()) {
        std::cerr << "Failed to open legacy output file: " << output_path << "\n";
        return;
    }

    std::string call_level = "none";
    std::string call_species;
    std::string call_genus;
    double call_score = 0.0;
    double genus_ratio = 0.0;

    if (!candidates.empty()) {
        const auto& best = candidates.front();
        // score 是 0-1 范围的值
        if (best.score >= 0.8) {
            call_level = "species";
            call_species = best.species;
            call_genus = extract_genus(best.species);
            call_score = best.score;
        } else {
            std::unordered_map<std::string, int> genus_count;
            for (const auto& c : candidates) {
                std::string g = extract_genus(c.species);
                ++genus_count[g];
            }
            int topN = static_cast<int>(candidates.size());
            int max_cnt = 0;
            for (const auto& kv : genus_count) {
                if (kv.second > max_cnt) {
                    max_cnt = kv.second;
                    call_genus = kv.first;
                }
            }
            if (topN > 0) {
                genus_ratio = static_cast<double>(max_cnt) / static_cast<double>(topN);
                if (genus_ratio >= 0.8) {
                    call_level = "genus";
                    call_score = best.score;
                }
            }
        }
    }

    // 输出一行调用信息
    legacy_file << "#CALL\t" << call_level
                << "\t" << (call_level == "species" ? call_species : call_genus)
                << "\tgenus_ratio=" << genus_ratio
                << "\tbest_score=" << call_score << "\n";
    
    for (const auto& c : candidates) {
        legacy_file << c.reference << "\t" 
                   << c.species << "\t"
                   << c.query << "\t" 
                   << c.score << "\t" 
                   << c.distance << "\t"
                   << c.shared_hashes << "\n";
    }
}

// 前向声明
bool ParseAccessionForDownload(const std::string& accession,
                                std::string* prefix,
                                std::string* middle,
                                std::string* suffix);

void AutoDownloadMissingGenomes(const std::vector<CandidateResult>& candidates, 
                                 const std::string& download_dir) {
    std::cout << "\n[OrthoPath] Checking for missing reference genomes...\n";
    
    int missing_count = 0;
    int existing_count = 0;
    std::vector<std::string> accessions_to_download;
    
    for (const auto& candidate : candidates) {
        // 从路径中提取 accession
        fs::path ref_path(candidate.reference);
        std::string stem = ref_path.stem().string();
        
        // 尝试提取 GCF 或 GCA accession
        std::string accession;
        if (stem.find("GCF_") == 0 || stem.find("GCA_") == 0) {
            accession = stem;
        }
        
        if (accession.empty()) {
            continue;
        }
        
        // 检查文件是否存在（尝试多种扩展名）
        bool file_exists = false;
        std::vector<std::string> extensions = {".fna.gz", ".fna", ".fa.gz", ".fa", ".fasta.gz", ".fasta"};
        for (const auto& ext : extensions) {
            fs::path test_path = ref_path.parent_path() / (stem + ext);
            if (fs::exists(test_path)) {
                file_exists = true;
                break;
            }
            // 也检查下载目录
            fs::path dl_path(download_dir + "/" + accession + ext);
            if (fs::exists(dl_path)) {
                file_exists = true;
                break;
            }
        }
        
        if (file_exists) {
            existing_count++;
        } else {
            missing_count++;
            accessions_to_download.push_back(accession);
        }
    }
    
    std::cout << "[OrthoPath] Found " << existing_count << " existing, " << missing_count << " missing genomes\n";
    
    if (accessions_to_download.empty()) {
        return;
    }
    
    // 询问用户是否下载
    std::cout << "[OrthoPath] Accessions to download:\n";
    for (const auto& acc : accessions_to_download) {
        std::cout << "  - " << acc << "\n";
    }
    std::cout << "[OrthoPath] Downloading to: " << download_dir << "\n";
    
    // 自动下载
    for (const auto& accession : accessions_to_download) {
        std::cout << "\n[OrthoPath] Downloading " << accession << "...\n";
        
        std::string url = std::string("https://ftp.ncbi.nlm.nih.gov/genomes/all/");
        
        // 解析 accession 获取下载路径
        std::string prefix, middle, suffix;
        if (!ParseAccessionForDownload(accession, &prefix, &middle, &suffix)) {
            std::cerr << "[OrthoPath] Failed to parse accession: " << accession << "\n";
            continue;
        }
        
        // 构建 URL
        std::string filename = accession + "_genomic.fna.gz";
        std::string ftp_url = url + prefix + middle + "/" + suffix + "/" + filename;
        
        // 构建 wget 命令
        std::string output_path = download_dir + "/" + filename;
        std::string mkdir_cmd = "mkdir -p " + shell_quote(download_dir);
        std::system(mkdir_cmd.c_str());
        
        std::ostringstream cmd;
        cmd << "wget -q --show-progress";
        cmd << " --timeout=300";
        cmd << " -O " << shell_quote(output_path);
        cmd << " " << shell_quote(ftp_url);
        cmd << " 2>&1";
        
        int ret = std::system(cmd.str().c_str());
        if (ret == 0) {
            std::cout << "[OrthoPath] Successfully downloaded: " << accession << "\n";
        } else {
            std::cerr << "[OrthoPath] Failed to download: " << accession << "\n";
        }
    }
}

bool ParseAccessionForDownload(const std::string& accession,
                                std::string* prefix,
                                std::string* middle,
                                std::string* suffix) {
    if (accession.length() < 10) {
        return false;
    }

    std::string prefix_part = accession.substr(0, 3);
    std::string num_part = accession.substr(4);

    size_t dot_pos = num_part.find('.');
    if (dot_pos == std::string::npos || dot_pos < 6) {
        return false;
    }

    std::string num = num_part.substr(0, dot_pos);
    std::string p1 = num.substr(0, 3);
    std::string p2 = num.substr(3, 3);
    std::string p3;
    if (num.length() >= 9) {
        p3 = "/" + num.substr(6, 3);
    }

    *prefix = prefix_part;
    *middle = "/" + p1 + "/" + p2 + p3;
    *suffix = accession;

    return true;
}

}  // namespace kmer

