#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include <unordered_set>
#include <unordered_map>
#include <chrono>
#include <functional>
#include <algorithm>
#include <filesystem>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "kmer/protein_cluster.hpp"
#include "kmer/ipps_engine.hpp"
#include "kmer/smith_waterman.hpp"

// Simple JSON output without external dependency
namespace json_writer {

inline void write_escape_json(std::ostream& os, const std::string& s) {
    for (char c : s) {
        if (c == '"') os << "\\\"";
        else if (c == '\\') os << "\\\\";
        else if (c == '\n') os << "\\n";
        else if (c == '\r') os << "\\r";
        else if (c == '\t') os << "\\t";
        else os << c;
    }
}

inline void write_families_json(std::ostream& os,
                                const std::vector<kmer::ProteinFamily>& families) {
    os << "[\n";
    for (size_t i = 0; i < families.size(); ++i) {
        const auto& f = families[i];
        os << "  {\n";
        os << "    \"family_id\": " << f.family_id << ",\n";
        os << "    \"representative_protein\": \"";
        write_escape_json(os, f.representative_protein);
        os << "\",\n";
        os << "    \"representative_sequence\": \"";
        write_escape_json(os, f.representative_sequence);
        os << "\",\n";
        os << "    \"member_count\": " << f.member_count << ",\n";
        os << "    \"genomes_covered\": " << f.genomes_covered << ",\n";
        os << "    \"genome_coverage\": " << f.genome_coverage << ",\n";
        os << "    \"members\": [\n";
        for (size_t j = 0; j < f.members.size(); ++j) {
            const auto& m = f.members[j];
            os << "      {\"protein_id\": \"";
            write_escape_json(os, m.first);
            os << "\", \"genome_id\": \"";
            write_escape_json(os, m.second);
            os << "\"}";
            if (j + 1 < f.members.size()) os << ",";
            os << "\n";
        }
        os << "    ]\n";
        os << "  }";
        if (i + 1 < families.size()) os << ",";
        os << "\n";
    }
    os << "]\n";
}

}  // namespace json_writer

// 收集一个家族的边：
//   refine=true  时, 用家族内 Smith-Waterman 精比对得到 identity 边（边权 = identity）
//   refine=false 时, 用 k-mer Jaccard 边（或 CN 增强边）
static double collect_cluster_edges(
    const kmer::ProteinClusterer& clusterer,
    const std::unordered_set<int>& cluster_proteins,
    bool refine, float refine_threshold, float refine_kt,
    std::vector<kmer::IPPSRawEdge>& cluster_edges) {

    cluster_edges.clear();

    if (refine) {
        const auto t0 = std::chrono::high_resolution_clock::now();

        const auto& sequences = clusterer.get_protein_sequences();
        const auto& idx_to_protein = clusterer.get_idx_to_protein();
        const auto& edges = clusterer.get_edges();
        const int k = clusterer.get_k();

        // 需要 SW 的蛋白对 (Jaccard < refine_kt)
        std::vector<std::pair<int, int>> need_sw;

        for (const auto& edge : edges) {
            if (!cluster_proteins.count(edge.protein_idx_u) ||
                !cluster_proteins.count(edge.protein_idx_v)) {
                continue;
            }
            const float jaccard = edge.similarity;
            if (jaccard >= refine_kt) {
                // 高阈值：Mash 估算 identity，跳过 SW
                const float ident = kmer::mash_identity(jaccard, k);
                if (ident > refine_threshold) {
                    cluster_edges.push_back({
                        static_cast<uint32_t>(edge.protein_idx_u),
                        static_cast<uint32_t>(edge.protein_idx_v),
                        ident
                    });
                }
            } else {
                need_sw.push_back({edge.protein_idx_u, edge.protein_idx_v});
            }
        }

        // 对 Jaccard < refine_kt 的蛋白对做 SW 精确比对
        for (const auto& [u, v] : need_sw) {
            auto it_u = idx_to_protein.find(u);
            auto it_v = idx_to_protein.find(v);
            if (it_u == idx_to_protein.end() || it_v == idx_to_protein.end()) continue;
            auto it_su = sequences.find(it_u->second);
            auto it_sv = sequences.find(it_v->second);
            if (it_su == sequences.end() || it_sv == sequences.end()) continue;
            const float ident = kmer::align_identity(it_su->second, it_sv->second, 30, 0.7f);
            if (ident > refine_threshold) {
                cluster_edges.push_back({
                    static_cast<uint32_t>(u),
                    static_cast<uint32_t>(v),
                    ident
                });
            }
        }

        const auto t1 = std::chrono::high_resolution_clock::now();
        return std::chrono::duration<double>(t1 - t0).count();
    } else {
        const auto& edges = clusterer.get_edges();
        const bool use_enhanced = clusterer.isCNScoreComputed();
        for (const auto& edge : edges) {
            if (cluster_proteins.count(edge.protein_idx_u) &&
                cluster_proteins.count(edge.protein_idx_v)) {
                const float weight = use_enhanced ? edge.enhanced_similarity : edge.similarity;
                cluster_edges.push_back({
                    static_cast<uint32_t>(edge.protein_idx_u),
                    static_cast<uint32_t>(edge.protein_idx_v),
                    weight
                });
            }
        }
        return 0.0;
    }
}

// 家族拆分成 OG：把"剩余节点"（没进路径的）分配到"平均边权最高"的路径
// 返回: 每条路径的节点列表（含分配的剩余节点）
static std::vector<std::vector<int>> split_family_to_ogs(
    const std::vector<int>& node_to_protein_idx,
    const std::vector<kmer::IPPSRawEdge>& cluster_edges,
    const std::vector<kmer::PathResult>& paths) {
    const int n_nodes = static_cast<int>(node_to_protein_idx.size());

    // 边权映射: (min,max) -> weight
    std::unordered_map<int64_t, float> ew;
    for (const auto& e : cluster_edges) {
        int a = std::min(static_cast<int>(e.u), static_cast<int>(e.v));
        int b = std::max(static_cast<int>(e.u), static_cast<int>(e.v));
        ew[(static_cast<int64_t>(a) << 32) | static_cast<uint32_t>(b)] = e.weight;
    }

    // 路径节点集合
    std::unordered_set<int> in_path;
    for (const auto& p : paths)
        for (uint32_t n : p.node_ids) in_path.insert(static_cast<int>(n));

    // 每条路径的成员（先放路径节点）
    std::vector<std::vector<int>> og_members(paths.size());
    for (size_t pi = 0; pi < paths.size(); ++pi)
        for (uint32_t n : paths[pi].node_ids) og_members[pi].push_back(static_cast<int>(n));

    // 剩余节点分配到平均边权最高的路径
    for (int v = 0; v < n_nodes; ++v) {
        if (in_path.count(v)) continue;
        int best = -1;
        double best_avg = 0.0;
        for (size_t pi = 0; pi < paths.size(); ++pi) {
            double sum = 0.0;
            for (uint32_t u : paths[pi].node_ids) {
                int a = std::min(v, static_cast<int>(u));
                int b = std::max(v, static_cast<int>(u));
                auto it = ew.find((static_cast<int64_t>(a) << 32) | static_cast<uint32_t>(b));
                sum += (it != ew.end()) ? it->second : 0.0;
            }
            const double avg = paths[pi].node_ids.empty() ? 0.0 : sum / static_cast<double>(paths[pi].node_ids.size());
            if (avg > best_avg) { best_avg = avg; best = static_cast<int>(pi); }
        }
        if (best >= 0 && best_avg > 0.0) {   // 平均边权 > 0 才分配（避免硬塞）
            og_members[best].push_back(v);
        }
    }
    return og_members;
}

// 输出 OG JSON（一条路径 + 分配的节点 = 一个 OG）
static void write_ogs_json(
    std::ostream& os,
    const std::vector<std::vector<int>>& og_members,
    int family_id,
    const std::vector<int>& node_to_protein_idx,
    const std::vector<std::string>& protein_ids,
    const std::unordered_map<int, std::string>& protein_to_genome,
    int& og_counter) {
    for (size_t pi = 0; pi < og_members.size(); ++pi) {
        if (og_counter > 0) os << ",\n";
        os << "  {\"og_id\": " << og_counter
           << ", \"family_id\": " << family_id
           << ", \"path_rank\": " << (pi + 1)
           << ", \"member_count\": " << og_members[pi].size()
           << ", \"members\": [";
        for (size_t mi = 0; mi < og_members[pi].size(); ++mi) {
            const int node = og_members[pi][mi];
            const int pidx = node_to_protein_idx[node];
            const std::string pid = protein_ids[node];
            std::string gid = "unknown";
            auto it = protein_to_genome.find(pidx);
            if (it != protein_to_genome.end()) gid = it->second;
            if (mi > 0) os << ", ";
            os << "{\"protein_id\": \"";
            json_writer::write_escape_json(os, pid);
            os << "\", \"genome_id\": \"";
            json_writer::write_escape_json(os, gid);
            os << "\"}";
        }
        os << "]}";
        ++og_counter;
    }
}

// 处理单个家族的 IPPS：收集簇 → 建图 → 跑 IPPS → 输出路径/OG
// 单线程和 OpenMP 版本共用此函数；输出用 critical 保护（OpenMP 下生效）
static void run_family_ipps(
    const kmer::ProteinFamily& family,
    kmer::ProteinClusterer& clusterer,
    bool refine, float refine_threshold, float refine_kt,
    int min_genomes, float hgt_std_thresh,
    std::ostream& outfile,
    std::ofstream& og_out,
    int64_t& total_paths,
    int& og_counter,
    const std::unordered_map<std::string, uint32_t>& genome_to_id,
    const std::unordered_map<int, std::string>& protein_to_genome,
    const std::unordered_map<int, std::string>& idx_to_protein,
    const std::unordered_map<std::string, int>& protein_index,
    double& sw_seconds) {
    if (family.members.empty()) return;

    // 收集该簇中的蛋白索引
    std::unordered_set<int> cluster_proteins;
    for (const auto& [pid, gid] : family.members) {
        auto it = protein_index.find(pid);
        if (it != protein_index.end()) cluster_proteins.insert(it->second);
    }
    if (cluster_proteins.size() < 2) return;

    // 收集该簇中的边
    std::vector<kmer::IPPSRawEdge> cluster_edges;
    const double local_sw = collect_cluster_edges(clusterer, cluster_proteins, refine, refine_threshold, refine_kt, cluster_edges);
#ifdef _OPENMP
    #pragma omp critical(SW_TIME)
#endif
    { sw_seconds += local_sw; }
    if (cluster_edges.empty()) return;

    // 构建节点映射
    std::unordered_map<int, uint32_t> protein_idx_to_node_id;
    std::vector<int> node_to_protein_idx;
    uint32_t next_node_id = 0;
    for (int pidx : cluster_proteins) {
        protein_idx_to_node_id[pidx] = next_node_id++;
        node_to_protein_idx.push_back(pidx);
    }

    // 构建节点、基因组、蛋白 ID 列表
    std::vector<uint32_t> node_ids, genome_ids;
    std::vector<std::string> protein_ids;
    node_ids.reserve(node_to_protein_idx.size());
    genome_ids.reserve(node_to_protein_idx.size());
    protein_ids.reserve(node_to_protein_idx.size());
    for (int pidx : node_to_protein_idx) {
        node_ids.push_back(protein_idx_to_node_id[pidx]);
        auto it_g = protein_to_genome.find(pidx);
        if (it_g != protein_to_genome.end()) {
            auto it_gi = genome_to_id.find(it_g->second);
            genome_ids.push_back((it_gi != genome_to_id.end()) ? it_gi->second : 0);
        } else {
            genome_ids.push_back(0);
        }
        auto it_protein = idx_to_protein.find(pidx);
        protein_ids.push_back((it_protein != idx_to_protein.end()) ? it_protein->second : std::to_string(pidx));
    }

    // 转换边的节点 ID
    for (auto& e : cluster_edges) {
        auto it_u = protein_idx_to_node_id.find(static_cast<int>(e.u));
        auto it_v = protein_idx_to_node_id.find(static_cast<int>(e.v));
        if (it_u != protein_idx_to_node_id.end() && it_v != protein_idx_to_node_id.end()) {
            e.u = it_u->second;
            e.v = it_v->second;
        }
    }

    // 配置并运行 IPPS
    kmer::IPPSConfig config;
    config.min_genomes = min_genomes;
    config.hgt_std_thresh = hgt_std_thresh;
    config.dfs.max_depth = 200;
    config.dfs.max_nodes_visited = 10000;
    config.dfs.top_k_paths = 3;
    kmer::SSNPathManager manager(config);
    manager.buildGraph(node_ids, genome_ids, cluster_edges, protein_ids);
    auto result = manager.run();

    if (!result.paths.empty()) {
        std::string og_id = "OG" + std::to_string(family.family_id);
#ifdef _OPENMP
        #pragma omp critical(WRITE_RESULT)
#endif
        {
            manager.exportTSV(result, og_id, outfile);
            total_paths += result.paths.size();
            if (og_out.is_open()) {
                auto og_members = split_family_to_ogs(node_to_protein_idx, cluster_edges, result.paths);
                write_ogs_json(og_out, og_members, family.family_id, node_to_protein_idx, protein_ids, protein_to_genome, og_counter);
            }
        }
    } else {
#ifdef _OPENMP
        #pragma omp critical(STDERR)
#endif
        {
            std::cerr << "[OrthoPath] OG" << family.family_id << " failed: " << result.stop_reason
                      << " (nodes=" << cluster_proteins.size() << ", edges=" << cluster_edges.size() << ")\n";
        }
    }
}

// 运行 IPPS 对每个粗簇进行路径挖掘
// 使用增强相似度（如果已通过 computeCNScore() 计算）
// 支持多线程并行处理各簇
bool run_ipps_for_clusters(kmer::ProteinClusterer& clusterer,
                          const std::vector<kmer::ProteinFamily>& families,
                          const std::string& output_path,
                          int min_genomes,
                          float hgt_std_thresh,
                          int num_threads,
                          bool refine = false,
                          float refine_threshold = 0.2f,
                          float refine_kt = 0.9f,
                          const std::string& ogs_output_path = "") {
    // 家族拆分输出（OG JSON）
    std::ofstream og_out;
    int og_counter = 0;
    if (!ogs_output_path.empty()) {
        og_out.open(ogs_output_path);
        og_out << "[\n";
    }

    const auto& edges = clusterer.get_edges();
    const auto& protein_index = clusterer.get_protein_index();
    const auto& idx_to_protein = clusterer.get_idx_to_protein();
    auto protein_to_genome = clusterer.get_protein_to_genome();

    if (edges.empty()) {
        std::cerr << "[OrthoPath] Warning: No edges recorded, skipping IPPS\n";
        return false;
    }

    if (families.empty()) {
        std::cerr << "[OrthoPath] Warning: No families, skipping IPPS\n";
        return false;
    }

    std::cout << "[OrthoPath] IPPS: processing " << families.size() << " clusters with "
              << edges.size() << " edges...\n";

    // 为每个粗簇构建 OG，然后运行 IPPS
    // 收集所有唯一的基因组 ID 并映射为整数
    std::unordered_set<std::string> all_genomes;
    for (const auto& [pid, idx] : protein_index) {
        auto it = protein_to_genome.find(idx);
        if (it != protein_to_genome.end()) {
            all_genomes.insert(it->second);
        }
    }

    // 基因组 ID → 整数 ID
    std::unordered_map<std::string, uint32_t> genome_to_id;
    uint32_t next_genome_id = 0;
    for (const auto& g : all_genomes) {
        genome_to_id[g] = next_genome_id++;
    }

    std::cout << "[OrthoPath] Found " << all_genomes.size() << " unique genomes\n";

    // 打开输出文件
    std::ofstream outfile(output_path);
    if (!outfile.is_open()) {
        std::cerr << "[OrthoPath] Error: Cannot open output file: " << output_path << "\n";
        return false;
    }

    // 写入 TSV 表头（包含边权重和HGT候选）
    outfile << "# OG_ID\tPath_Rank\tScore\tLength\tProtein_IDs\tEdge_Weights\tHGT_Candidates\n";

    int64_t total_paths = 0;
    double sw_seconds = 0.0;   // --refine 模式 SW 比对累计耗时

    if (num_threads <= 1) {
        // 单线程版本：按顺序处理
        for (const auto& family : families) {
            run_family_ipps(family, clusterer, refine, refine_threshold, refine_kt,
                            min_genomes, hgt_std_thresh, outfile, og_out,
                            total_paths, og_counter, genome_to_id, protein_to_genome,
                            idx_to_protein, protein_index, sw_seconds);
        }
    } else {
        // 多线程版本：各簇独立并行处理
#ifdef _OPENMP
        omp_set_num_threads(num_threads);   // 让 --threads 真正生效
        #pragma omp parallel for schedule(dynamic, 1)
        for (size_t fi = 0; fi < families.size(); ++fi) {
            run_family_ipps(families[fi], clusterer, refine, refine_threshold, refine_kt,
                            min_genomes, hgt_std_thresh, outfile, og_out,
                            total_paths, og_counter, genome_to_id, protein_to_genome,
                            idx_to_protein, protein_index, sw_seconds);
        }
#else
        // OpenMP 未启用，回退到单线程
        for (const auto& family : families) {
            run_family_ipps(family, clusterer, refine, refine_threshold, refine_kt,
                            min_genomes, hgt_std_thresh, outfile, og_out,
                            total_paths, og_counter, genome_to_id, protein_to_genome,
                            idx_to_protein, protein_index, sw_seconds);
        }
#endif
    }

    outfile.close();
    if (og_out.is_open()) {
        og_out << "\n]\n";
        og_out.close();
        std::cout << "[OrthoPath] OG split output written to " << ogs_output_path
                  << " (" << og_counter << " OGs)\n";
    }
    std::cout << "[OrthoPath] IPPS: found " << total_paths << " core paths\n";
    if (refine) {
        std::cout << "[OrthoPath] IPPS: SW refinement time: " << sw_seconds << "s (CPU)\n";
    }
    return true;
}

void PrintHelp() {
    std::cout << "OrthoPath protein-cluster - Ortholog identification via iterative penalty path search\n"
              << "\n"
              << "USAGE\n"
              << "  protein-cluster merge --input-dir <dir> --output <file>\n"
              << "      Merge multiple .faa files into a proteins.json input file\n"
              << "  protein-cluster [options]\n"
              << "\n"
              << "CORE CLUSTERING\n"
              << "  --input <file>          Input proteins JSON ({genome_id: {protein_id: sequence}})\n"
              << "  --output <file>         Output families JSON\n"
              << "  --k <N>                 K-mer size (default: 7)\n"
              << "  --similarity <F>        Min Jaccard similarity (default: 0.3; 0.1 for cross-species)\n"
              << "  --min-coverage <F>      Min genome coverage, 1.0 = full (default: 0.9)\n"
              << "  --threads <N>           Threads (default: 1)\n"
              << "  --max-pairs <N>         Max candidate pairs, 0 = unlimited (default: 0)\n"
              << "  --no-rescue             Disable stage-2 rescue of scattered proteins\n"
              << "  --output-filtered <file> Output filtered families (optional, for debugging)\n"
              << "\n"
              << "MCL CLUSTERING (optional)\n"
              << "  --use-mcl               Use simplified MCL clustering\n"
              << "  --mcl-inflation <F>     MCL inflation power (default: 1.8)\n"
              << "  --mcl-max-iterations <N> MCL max iterations (default: 64)\n"
              << "  --mcl-epsilon <F>       MCL convergence epsilon (default: 1e-4)\n"
              << "  --mcl-top-k <N>         MCL top-k neighbors (default: 256)\n"
              << "\n"
              << "IPPS PATH MINING\n"
              << "  --run-ipps              Run IPPS to mine core paths after clustering\n"
              << "  --ipps-output <file>    Output IPPS core paths (TSV)\n"
              << "  --ipps-min-genomes <N>  Min genomes a path must span (default: 2; 50 for single-copy)\n"
              << "  --ipps-hgt-std <F>      HGT detection: mean - N*std (default: 1.5)\n"
              << "  --enable-cn-boost       Enable common-neighbor boosting (default: off)\n"
              << "  --cn-lambda <F>         CN weight: lambda*sim + (1-lambda)*jaccard (default: 0.7)\n"
              << "\n"
              << "REFINEMENT (optional)\n"
              << "  --refine                Refine edges with Smith-Waterman alignment (identity)\n"
              << "  --refine-threshold <F>  Min identity to keep an edge (default: 0.2)\n"
              << "  --refine-kt <F>         K-mer Jaccard threshold for Mash identity (default: 0.9)\n"
              << "\n"
              << "OG SPLITTING\n"
              << "  --ogs-output <file>     Output OG split JSON (paths + assigned leftovers)\n"
              << "\n"
              << "ALIASES\n"
              << "  --input-json = --input, --output-json = --output, --similarity-threshold = --similarity\n"
              << "\n"
              << "EXAMPLE\n"
              << "  protein-cluster merge --input-dir faa/ --output proteins.json\n"
              << "  protein-cluster --input proteins.json --output families.json \\\n"
              << "      --k 7 --similarity 0.1 --min-coverage 1 --threads 32 \\\n"
              << "      --run-ipps --ipps-output paths.tsv --ipps-min-genomes 50 \\\n"
              << "      --refine --ogs-output ogs.json\n"
              << "\n"
              << "  --help, -h              Show this help message\n";
}

// ---- protein-cluster merge：合并多个 .faa 文件成 proteins.json ----
// 用法: protein-cluster merge --input-dir DIR [--input f1.faa f2.faa ...] --output proteins.json
static int run_merge(int argc, char** argv) {
    std::string input_dir;
    std::vector<std::string> input_files;
    std::string output;
    std::vector<std::string> exts = {".faa", ".fa", ".fasta"};

    for (int i = 0; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--input-dir" && i + 1 < argc) {
            input_dir = argv[++i];
        } else if (a == "--input") {
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                input_files.push_back(argv[++i]);
            }
        } else if (a == "--output" && i + 1 < argc) {
            output = argv[++i];
        } else if (a == "--ext") {
            exts.clear();
            while (i + 1 < argc && argv[i + 1][0] != '-') {
                exts.push_back(argv[++i]);
            }
        }
    }

    if (output.empty()) {
        std::cerr << "[OrthoPath] Error: --output required\n";
        return 2;
    }

    auto has_ext = [&](const std::string& n) {
        for (const auto& ext : exts) {
            if (n.size() >= ext.size() &&
                n.compare(n.size() - ext.size(), ext.size(), ext) == 0) return true;
        }
        return false;
    };
    auto strip_ext = [&](std::string g) {
        for (const auto& ext : exts) {
            if (g.size() >= ext.size() &&
                g.compare(g.size() - ext.size(), ext.size(), ext) == 0) {
                return g.substr(0, g.size() - ext.size());
            }
        }
        return g;
    };

    // 收集 .faa 文件（目录模式：排序 + 匹配扩展名）
    std::vector<std::string> faa_files;
    if (!input_dir.empty()) {
        namespace fs = std::filesystem;
        std::vector<std::string> names;
        std::error_code ec;
        for (const auto& e : fs::directory_iterator(input_dir, ec)) {
            if (e.is_regular_file()) names.push_back(e.path().string());
        }
        std::sort(names.begin(), names.end());
        for (const auto& n : names) {
            if (has_ext(n)) faa_files.push_back(n);
        }
    }
    for (const auto& f : input_files) faa_files.push_back(f);

    if (faa_files.empty()) {
        std::cerr << "[OrthoPath] Error: no .faa files found\n";
        return 1;
    }

    // 解析 FASTA + 输出 JSON
    std::ofstream out(output);
    if (!out.is_open()) {
        std::cerr << "[OrthoPath] Error: cannot open output: " << output << "\n";
        return 1;
    }

    out << "{\n";
    int n_genomes = 0;
    int64_t n_proteins = 0;
    for (const auto& path : faa_files) {
        // genome_id = 文件名去掉扩展名
        std::string base = path;
        const size_t slash = base.find_last_of("/\\");
        if (slash != std::string::npos) base = base.substr(slash + 1);
        const std::string genome_id = strip_ext(base);

        // 解析 FASTA
        std::ifstream in(path);
        if (!in.is_open()) continue;
        std::vector<std::pair<std::string, std::string>> proteins;
        std::string cur_id, cur_seq, line;
        bool has_id = false;
        while (std::getline(in, line)) {
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (has_id) proteins.emplace_back(cur_id, cur_seq);
                cur_id = line.substr(1);
                const size_t sp = cur_id.find_first_of(" \t");
                if (sp != std::string::npos) cur_id = cur_id.substr(0, sp);
                cur_seq.clear();
                has_id = true;
            } else {
                cur_seq += line;
            }
        }
        if (has_id) proteins.emplace_back(cur_id, cur_seq);

        if (n_genomes > 0) out << ",\n";
        out << " \""; json_writer::write_escape_json(out, genome_id); out << "\": {\n";
        for (size_t pi = 0; pi < proteins.size(); ++pi) {
            std::string pid = proteins[pi].first;
            const size_t pos = pid.rfind('|');
            if (pos != std::string::npos) pid = pid.substr(pos + 1);
            const std::string full_id = genome_id + "|" + pid;
            if (pi > 0) out << ",\n";
            out << "   \""; json_writer::write_escape_json(out, full_id);
            out << "\": \""; json_writer::write_escape_json(out, proteins[pi].second);
            out << "\"";
            ++n_proteins;
        }
        out << "\n }";
        ++n_genomes;
    }
    out << "\n}\n";
    out.close();

    std::cout << "[OrthoPath] Merge: " << n_genomes << " genomes, " << n_proteins << " proteins\n";
    std::cout << "[OrthoPath] Merge: output written to " << output << "\n";
    return 0;
}

// Minimal JSON parser for { "genome_id": { "protein_id": "sequence" } }
namespace json_parser {

inline void skip_ws(const std::string& s, size_t& i, size_t n) {
    while (i < n && (s[i] == ' ' || s[i] == '\t' || s[i] == '\n' || s[i] == '\r')) ++i;
}

inline bool expect(const std::string& s, size_t& i, size_t n, char c) {
    skip_ws(s, i, n);
    if (i < n && s[i] == c) { ++i; return true; }
    return false;
}

inline bool parse_string(const std::string& s, size_t& i, size_t n, std::string& out) {
    skip_ws(s, i, n);
    if (i >= n || s[i] != '"') return false;
    ++i;
    out.clear();
    while (i < n && s[i] != '"') {
        if (s[i] == '\\' && i + 1 < n) {
            ++i;
            if (s[i] == 'n') out += '\n';
            else if (s[i] == 'r') out += '\r';
            else if (s[i] == 't') out += '\t';
            else if (s[i] == '"') out += '"';
            else if (s[i] == '\\') out += '\\';
            else if (s[i] == 'u' && i + 4 < n) {
                // Unicode escape \uXXXX — just copy as-is for now
                out += s[i++]; out += s[i++]; out += s[i++]; out += s[i++];
            } else { out += s[i]; }
        } else { out += s[i]; }
        ++i;
    }
    if (i < n && s[i] == '"') ++i;
    return true;
}

inline bool parse_object(const std::string& s, size_t& i, size_t n,
                          const std::function<bool(const std::string& genome_id,
                                                   const std::string& protein_id,
                                                   const std::string& sequence)>& on_protein) {
    skip_ws(s, i, n);
    if (!expect(s, i, n, '{')) return false;
    skip_ws(s, i, n);
    if (i < n && s[i] == '}') { ++i; return true; }

    while (true) {
        std::string genome_id;
        if (!parse_string(s, i, n, genome_id)) return false;
        skip_ws(s, i, n);
        if (!expect(s, i, n, ':')) return false;

        // Inner object: { protein_id: sequence, ... }
        skip_ws(s, i, n);
        if (!expect(s, i, n, '{')) return false;
        skip_ws(s, i, n);
        if (i < n && s[i] == '}') { ++i; skip_ws(s, i, n); }
        else {
            while (true) {
                std::string protein_id;
                if (!parse_string(s, i, n, protein_id)) return false;
                skip_ws(s, i, n);
                if (!expect(s, i, n, ':')) return false;

                std::string sequence;
                if (!parse_string(s, i, n, sequence)) return false;

                on_protein(genome_id, protein_id, sequence);

                skip_ws(s, i, n);
                if (s[i] == '}') { ++i; break; }
                if (s[i] == ',') { ++i; skip_ws(s, i, n); continue; }
                return false;
            }
        }

        skip_ws(s, i, n);
        if (s[i] == '}') { ++i; break; }
        if (s[i] == ',') { ++i; continue; }
        return false;
    }
    return true;
}

inline bool parse(const std::string& content,
                  const std::function<bool(const std::string& genome_id,
                                           const std::string& protein_id,
                                           const std::string& sequence)>& on_protein) {
    size_t i = 0;
    return parse_object(content, i, content.size(), on_protein);
}

}  // namespace json_parser

// Run clustering

int main(int argc, char** argv) {
    // 子命令: merge（合并 .faa 成 proteins.json）
    if (argc > 1 && std::string(argv[1]) == "merge") {
        return run_merge(argc - 1, argv + 1);
    }

    const auto t_total_start = std::chrono::high_resolution_clock::now();

    std::string input_path;
    std::string output_path;
    int k = 7;
    double similarity_threshold = 0.3;
    double min_genome_coverage = 0.9;
    int threads = 1;
    int64_t max_pairs = 0;
    bool run_ipps = false;
    std::string ipps_output_path;
    int ipps_min_genomes = 2;
    float ipps_hgt_std_thresh = 1.5f;  // HGT检测阈值系数
    bool use_mcl = false;
    double mcl_inflation = 1.8;
    int mcl_max_iterations = 64;
    double mcl_epsilon = 1e-4;
    int mcl_top_k = 256;
    bool enable_cn_boost = false;  // 是否启用共同邻居增强
    float cn_lambda = 0.7f;        // CN 加权参数: weight = λ × similarity + (1-λ) × Jaccard_neighbors
    bool refine = false;           // 是否用家族内 SW 精比对替换 k-mer 边
    float refine_threshold = 0.2f; // SW identity 边阈值（> 此值才建边）
    float refine_kt = 0.9f;        // Mash 估算阈值（k-mer Jaccard >= 此值跳过 SW）
    bool no_rescue = false;        // 是否关闭第二阶段（零散蛋白种子扩展补全）
    std::string ogs_output_path;   // 家族拆分 OG 输出（JSON，可选）
    std::string filtered_output_path;  // 被过滤家族输出（可选）

    // Parse arguments
    try {
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--help" || arg == "-h") {
            PrintHelp();
            return 0;
        } else if (arg == "--input-json" && i + 1 < argc) {
            input_path = argv[++i];
        } else if (arg == "--output-json" && i + 1 < argc) {
            output_path = argv[++i];
        } else if (arg == "--input" && i + 1 < argc) {
            input_path = argv[++i];
        } else if (arg == "--output" && i + 1 < argc) {
            output_path = argv[++i];
        } else if (arg == "--k" && i + 1 < argc) {
            k = std::stoi(argv[++i]);
        } else if (arg == "--similarity-threshold" && i + 1 < argc) {
            similarity_threshold = std::stod(argv[++i]);
        } else if (arg == "--similarity" && i + 1 < argc) {
            similarity_threshold = std::stod(argv[++i]);
        } else if (arg == "--min-coverage" && i + 1 < argc) {
            min_genome_coverage = std::stod(argv[++i]);
        } else if (arg == "--threads" && i + 1 < argc) {
            threads = std::stoi(argv[++i]);
        } else if (arg == "--max-pairs" && i + 1 < argc) {
            max_pairs = std::stoll(argv[++i]);
        } else if (arg == "--run-ipps") {
            run_ipps = true;
        } else if (arg == "--ipps-output" && i + 1 < argc) {
            ipps_output_path = argv[++i];
            run_ipps = true;
        } else if (arg == "--ipps-min-genomes" && i + 1 < argc) {
            ipps_min_genomes = std::stoi(argv[++i]);
        } else if (arg == "--ipps-hgt-std" && i + 1 < argc) {
            ipps_hgt_std_thresh = std::stof(argv[++i]);
        } else if (arg == "--use-mcl") {
            use_mcl = true;
        } else if (arg == "--mcl-inflation" && i + 1 < argc) {
            mcl_inflation = std::stod(argv[++i]);
        } else if (arg == "--mcl-max-iterations" && i + 1 < argc) {
            mcl_max_iterations = std::stoi(argv[++i]);
        } else if (arg == "--mcl-epsilon" && i + 1 < argc) {
            mcl_epsilon = std::stod(argv[++i]);
        } else if (arg == "--mcl-top-k" && i + 1 < argc) {
            mcl_top_k = std::stoi(argv[++i]);
        } else if (arg == "--enable-cn-boost") {
            enable_cn_boost = true;
        } else if (arg == "--cn-lambda" && i + 1 < argc) {
            cn_lambda = std::stof(argv[++i]);
        } else if (arg == "--refine") {
            refine = true;
        } else if (arg == "--refine-threshold" && i + 1 < argc) {
            refine_threshold = std::stof(argv[++i]);
        } else if (arg == "--refine-kt" && i + 1 < argc) {
            refine_kt = std::stof(argv[++i]);
        } else if (arg == "--no-rescue") {
            no_rescue = true;
        } else if (arg == "--ogs-output" && i + 1 < argc) {
            ogs_output_path = argv[++i];
        } else if (arg == "--output-filtered" && i + 1 < argc) {
            filtered_output_path = argv[++i];
        } else {
            std::cerr << "Unknown option: " << arg << "\n";
            std::cerr << "Use --help for usage information.\n";
            return 1;
        }
    }
    } catch (const std::exception& e) {
        std::cerr << "[OrthoPath] Error: invalid numeric argument (" << e.what() << ")\n";
        std::cerr << "Use --help for usage information.\n";
        return 1;
    }

    if (input_path.empty()) {
        std::cerr << "Error: --input is required\n";
        std::cerr << "Use --help for usage information.\n";
        return 1;
    }

    if (output_path.empty()) {
        std::cerr << "Error: --output is required\n";
        std::cerr << "Use --help for usage information.\n";
        return 1;
    }

    std::cout << "OrthoPath v0.1.0 - Ortholog Identification via Iterative Penalty Path Search\n"
              << "============================================================\n";

#ifdef _OPENMP
    if (threads > 1) {
        std::cout << "[OrthoPath] Using " << threads << " threads (OpenMP enabled)\n";
    }
#endif

    // Load proteins using pure C++ JSON parser (no Python dependency)
    std::cout << "[OrthoPath] Loading proteins from " << input_path << "...\n";

    kmer::ProteinClusterer clusterer(k, similarity_threshold, min_genome_coverage, threads);
    clusterer.setEnableRescue(!no_rescue);
    if (!filtered_output_path.empty()) {
        clusterer.setFilteredOutput(filtered_output_path);
    }

    // Read entire file into memory
    std::ifstream file_stream(input_path);
    if (!file_stream.is_open()) {
        std::cerr << "[OrthoPath] Error: Cannot open input file: " << input_path << "\n";
        return 1;
    }
    std::stringstream buffer;
    buffer << file_stream.rdbuf();
    std::string content = buffer.str();

    int protein_count = 0;
    std::unordered_set<std::string> unique_genomes;

    bool ok = json_parser::parse(content,
        [&](const std::string& genome_id,
            const std::string& protein_id,
            const std::string& sequence) {
            std::string full_id = genome_id + "|" + protein_id;
            clusterer.add_protein(full_id, genome_id, sequence);
            unique_genomes.insert(genome_id);
            ++protein_count;
            return true;
        });

    if (!ok) {
        std::cerr << "[OrthoPath] Error: Failed to parse JSON\n";
        return 1;
    }

    std::cout << "[OrthoPath] Loaded " << protein_count << " proteins from "
              << unique_genomes.size() << " genomes\n";

    if (protein_count == 0) {
        std::cerr << "[OrthoPath] Error: No proteins loaded!\n";
        return 1;
    }

    // Run clustering
    std::cout << "[OrthoPath] Parameters:\n";
    std::cout << "  K-mer size: " << k << "\n";
    std::cout << "  Similarity threshold: " << similarity_threshold << "\n";
    std::cout << "  Min genome coverage: " << min_genome_coverage << "\n";
    std::cout << "  Algorithm: " << (use_mcl ? "simple MCL" : "greedy") << "\n";
    std::cout << "  CN boost: " << (enable_cn_boost ? "enabled" : "disabled") << "\n";
    if (enable_cn_boost) {
        std::cout << "  CN lambda: " << cn_lambda << " (weight = λ × similarity + (1-λ) × Jaccard_neighbors)\n";
    }
    if (refine) {
        std::cout << "  Refine: SW identity (threshold " << refine_threshold
                  << ", Mash kt " << refine_kt << ")\n";
    }

    auto t0 = std::chrono::high_resolution_clock::now();

    std::vector<kmer::ProteinFamily> families;
    if (use_mcl) {
        kmer::SimpleMCLOptions mcl_options;
        mcl_options.similarity_threshold = similarity_threshold;
        mcl_options.inflation = mcl_inflation;
        mcl_options.max_iterations = mcl_max_iterations;
        mcl_options.epsilon = mcl_epsilon;
        mcl_options.top_k = mcl_top_k;
        families = clusterer.cluster(max_pairs, mcl_options);
    } else {
        families = clusterer.cluster(max_pairs);
    }

    auto t1 = std::chrono::high_resolution_clock::now();

    auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(t1 - t0).count();
    std::cout << "[OrthoPath] Clustering completed in " << elapsed / 1000.0 << "s\n";
    std::cout << "[OrthoPath] Found " << families.size() << " core protein families\n";

    // OG 内全对全补边：保证每个 OG 内部连通
    // 只要共享 >= 1 个 kmer 就建边（聚类阈值不变，只是补边让连通性更好）
    std::cout << "[OrthoPath] Filling OG edges (ensure connectivity within each OG)...\n";
    clusterer.fillOGEdges(families);

    // 计算共同邻居分数和增强相似度（用于 IPPS 路径挖掘）
    // 只有在启用 CN boost 时才计算
    if (enable_cn_boost) {
        std::cout << "[OrthoPath] Computing enhanced similarity scores (CN-based boosting)...\n";
        clusterer.setCNLambda(cn_lambda);
        clusterer.computeCNScore();
        std::cout << "[OrthoPath] CN scores computed for " << clusterer.get_edges().size() << " edges\n";
    } else {
        std::cout << "[OrthoPath] Using raw Jaccard similarity for IPPS (CN boost disabled)\n";
    }

    // Calculate statistics
    if (!families.empty()) {
        double avg_coverage = 0;
        int total_members = 0;
        for (const auto& f : families) {
            avg_coverage += f.genome_coverage;
            total_members += f.member_count;
        }
        avg_coverage /= families.size();
        std::cout << "[OrthoPath] Average genome coverage: " << avg_coverage << "\n";
        std::cout << "[OrthoPath] Total core proteins: " << total_members << "\n";
    }

    // Write output JSON
    std::cout << "[OrthoPath] Writing results to " << output_path << "...\n";
    std::ofstream outfile(output_path);
    if (!outfile.is_open()) {
        std::cerr << "Error: Cannot open output file: " << output_path << "\n";
        return 1;
    }

    json_writer::write_families_json(outfile, families);
    outfile.close();

    std::cout << "[OrthoPath] Done!\n";

    // 运行 IPPS（如果启用）
    if (run_ipps) {
        if (ipps_output_path.empty()) {
            std::cerr << "[OrthoPath] Error: --ipps-output is required when --run-ipps is set\n";
            return 1;
        }
        std::cout << "[OrthoPath] Starting IPPS path mining...\n";
        if (!run_ipps_for_clusters(clusterer, families, ipps_output_path, ipps_min_genomes, ipps_hgt_std_thresh, threads, refine, refine_threshold, refine_kt, ogs_output_path)) {
            std::cerr << "[OrthoPath] Warning: IPPS processing encountered issues\n";
        }
        std::cout << "[OrthoPath] Complete!\n";
    }

    const auto t_total_end = std::chrono::high_resolution_clock::now();
    const double total_sec = std::chrono::duration_cast<std::chrono::milliseconds>(
        t_total_end - t_total_start).count() / 1000.0;
    std::cout << "[Total] Total elapsed time: " << total_sec << "s\n";

    return 0;
}
