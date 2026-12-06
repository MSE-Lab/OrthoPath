#include "kmer/sketch_database.hpp"
#include "kmer/classify.hpp"

#include <algorithm>
#include <map>
#include <filesystem>

namespace fs = std::filesystem;

namespace kmer {

bool SketchDatabase::AddGenomeMultiK(const std::string& genome_path, 
                                     const std::vector<int>& k_values,
                                     size_t sketch_size,
                                     const std::string& species) {
    if (!fs::exists(genome_path)) {
        return false;
    }
    
    try {
        ReferenceGenome ref;
        ref.path = genome_path;
        ref.id = ExtractIdFromPath(genome_path);
        ref.species = species.empty() ? ref.id : species;
        
        // 为每个 k 值构建 sketch
        for (int k_size : k_values) {
            KmerExtractor extractor(k_size);
            auto kmer_hashes = extractor.ExtractKmers(genome_path, true);
            auto sketch = MinHashBuilder::BuildSketch(kmer_hashes, k_size, sketch_size);
            ref.AddSketch(k_size, std::move(sketch));
        }
        
        references_.push_back(std::move(ref));
        return true;
    } catch (const std::exception& e) {
        return false;
    }
}

std::map<int, MinHashSketch> SketchDatabase::BuildQuerySketchMultiK(const std::string& query_path,
                                                                    const std::vector<int>& k_values,
                                                                    size_t sketch_size) const {
    std::map<int, MinHashSketch> query_sketches;
    
    for (int k_size : k_values) {
        KmerExtractor extractor(k_size);
        auto kmer_hashes = extractor.ExtractKmers(query_path, true);
        auto sketch = MinHashBuilder::BuildSketch(kmer_hashes, k_size, sketch_size);
        query_sketches[k_size] = std::move(sketch);
    }
    
    return query_sketches;
}

std::map<int, double> SketchDatabase::AdjustWeightsByQuality(const std::vector<int>& k_values,
                                                             const SequenceQuality& quality) {
    std::map<int, double> weights;
    
    // 如果基因组高度碎片化，提升短 k-mer 的权重
    if (quality.is_fragmented) {
        // 碎片化基因组：k=15: 0.5, k=21: 0.4, k=31: 0.1
        for (int k : k_values) {
            if (k == 15) {
                weights[k] = 0.5;
            } else if (k == 21) {
                weights[k] = 0.4;
            } else if (k == 31) {
                weights[k] = 0.1;
            } else if (k < 21) {
                // 其他短 k 值：较高权重
                weights[k] = 0.4;
            } else {
                // 其他长 k 值：较低权重
                weights[k] = 0.1;
            }
        }
    } else {
        // 高质量基因组：k=15: 0.2, k=21: 0.5, k=31: 0.3
        for (int k : k_values) {
            if (k == 15) {
                weights[k] = 0.2;
            } else if (k == 21) {
                weights[k] = 0.5;
            } else if (k == 31) {
                weights[k] = 0.3;
            } else if (k < 21) {
                // 其他短 k 值：较低权重
                weights[k] = 0.2;
            } else {
                // 其他长 k 值：较高权重
                weights[k] = 0.3;
            }
        }
    }
    
    // 归一化权重
    double total_weight = 0.0;
    for (const auto& [k, w] : weights) {
        total_weight += w;
    }
    if (total_weight > 0.0) {
        for (auto& [k, w] : weights) {
            w /= total_weight;
        }
    }
    
    return weights;
}

void SketchDatabase::BuildIDFIndex(const std::vector<int>& k_values) {
    // 收集所有基因组的 sketch
    std::vector<std::map<int, MinHashSketch>> all_sketches;
    for (const auto& ref : references_) {
        all_sketches.push_back(ref.sketches);
    }
    
    // 为每个 k 值构建 IDF 索引
    for (int k_size : k_values) {
        IDFCalculator calculator;
        calculator.BuildIDFIndex(all_sketches, k_size);
        idf_calculators_[k_size] = std::move(calculator);
    }
}

std::vector<CandidateResult> SketchDatabase::QueryMultiK(const std::map<int, MinHashSketch>& query_sketches,
                                                          const std::map<int, double>& k_weights,
                                                          const SequenceQuality* query_quality,
                                                          bool use_idf,
                                                          int top_n) const {
    std::vector<CandidateResult> candidates;
    
    if (query_sketches.empty()) {
        return candidates;
    }
    
    // 计算权重：优先使用质量感知调整，其次使用提供的权重，最后使用默认权重
    std::map<int, double> weights = k_weights;
    if (weights.empty()) {
        if (query_quality) {
            // 使用质量感知调整
            std::vector<int> k_values;
            for (const auto& [k, sketch] : query_sketches) {
                k_values.push_back(k);
            }
            weights = AdjustWeightsByQuality(k_values, *query_quality);
        } else {
            // 使用默认权重：k=15: 0.3, k=21: 0.4, k=31: 0.3
            for (const auto& [k, sketch] : query_sketches) {
                if (k == 15) {
                    weights[k] = 0.3;
                } else if (k == 21) {
                    weights[k] = 0.4;
                } else if (k == 31) {
                    weights[k] = 0.3;
                } else {
                    // 其他 k 值：平均分配剩余权重
                    weights[k] = 1.0 / query_sketches.size();
                }
            }
            
            // 归一化权重
            double total_weight = 0.0;
            for (const auto& [k, w] : weights) {
                total_weight += w;
            }
            if (total_weight > 0.0) {
                for (auto& [k, w] : weights) {
                    w /= total_weight;
                }
            }
        }
    }
    if (weights.empty()) {
        // 默认权重：k=15: 0.3, k=21: 0.4, k=31: 0.3
        for (const auto& [k, sketch] : query_sketches) {
            if (k == 15) {
                weights[k] = 0.3;
            } else if (k == 21) {
                weights[k] = 0.4;
            } else if (k == 31) {
                weights[k] = 0.3;
            } else {
                // 其他 k 值：平均分配剩余权重
                weights[k] = 1.0 / query_sketches.size();
            }
        }
        
        // 归一化权重
        double total_weight = 0.0;
        for (const auto& [k, w] : weights) {
            total_weight += w;
        }
        if (total_weight > 0.0) {
            for (auto& [k, w] : weights) {
                w /= total_weight;
            }
        }
    }
    
    // 与所有参考基因组比较
    for (const auto& ref : references_) {
        double total_distance = 0.0;
        double total_score = 0.0;
        size_t total_shared = 0;
        int valid_k_count = 0;
        std::map<int, double> per_k_scores;  // 用于 JSON 输出
        double coverage_accum = 0.0;
        
        // 对每个 k 值计算距离
        for (const auto& [k_size, query_sketch] : query_sketches) {
            if (query_sketch.IsEmpty()) {
                continue;
            }
            
            const MinHashSketch* ref_sketch = ref.GetSketch(k_size);
            if (!ref_sketch || ref_sketch->IsEmpty()) {
                continue;
            }
            
            // 根据 use_idf 选择使用加权或普通 Jaccard 距离
            double distance;
            double similarity;
            size_t shared = MinHashBuilder::SharedHashes(query_sketch, *ref_sketch);
            
            if (use_idf) {
                // 使用 IDF 加权
                auto idf_it = idf_calculators_.find(k_size);
                if (idf_it != idf_calculators_.end()) {
                    similarity = idf_it->second.WeightedJaccardSimilarity(query_sketch, *ref_sketch);
                    distance = 1.0 - similarity;
                } else {
                    // 如果没有 IDF 索引，回退到普通 Jaccard
                    distance = MinHashBuilder::JaccardDistance(query_sketch, *ref_sketch);
                    similarity = 1.0 - distance;
                }
            } else {
                // 使用普通 Jaccard 距离
                distance = MinHashBuilder::JaccardDistance(query_sketch, *ref_sketch);
                similarity = 1.0 - distance;
            }
            
            // 覆盖度：交集占最小 sketch 大小，避免一侧过小导致高分
            double denom = static_cast<double>(
                std::max<std::size_t>(1, std::min(query_sketch.Size(), ref_sketch->Size())));
            double coverage = static_cast<double>(shared) / denom;
            
            double weight = weights.count(k_size) ? weights.at(k_size) : (1.0 / query_sketches.size());
            
            total_distance += distance * weight * coverage;
            total_score += similarity * weight * coverage;
            total_shared += shared;
            per_k_scores[k_size] = similarity * coverage;
            coverage_accum += coverage * weight;
            ++valid_k_count;
        }
        
        // 如果没有任何有效的 k 值匹配，跳过
        if (valid_k_count == 0) {
            continue;
        }
        
        CandidateResult candidate;
        candidate.reference = ref.path;
        candidate.species = ref.species.empty() ? ExtractIdFromPath(ref.path) : ref.species;
        candidate.query = "";
        candidate.distance = total_distance;
        candidate.p_value = 0.0;
        candidate.shared_hashes = static_cast<int>(total_shared);
        candidate.score = total_score;
        candidate.per_k_scores = per_k_scores;  // 保存每个 k 值的得分
        candidate.coverage = coverage_accum;
        
        candidates.push_back(candidate);
    }
    
    // 按融合得分排序（得分越高越好，即距离越小越好）
    std::sort(candidates.begin(), candidates.end(), 
              [](const CandidateResult& a, const CandidateResult& b) {
                  // 优先按得分排序，得分相同时按距离排序
                  if (std::abs(a.score - b.score) < 1e-9) {
                      return a.distance < b.distance;
                  }
                  return a.score > b.score;
              });
    
    // 只返回前 top_n 个
    if (candidates.size() > static_cast<size_t>(top_n)) {
        candidates.resize(top_n);
    }
    
    return candidates;
}

std::string SketchDatabase::ExtractIdFromPath(const std::string& path) const {
    fs::path p(path);
    std::string filename = p.filename().string();
    
    // 移除扩展名
    size_t dot_pos = filename.find_last_of('.');
    if (dot_pos != std::string::npos) {
        filename = filename.substr(0, dot_pos);
    }
    
    return filename;
}

}  // namespace kmer
