#pragma once

#include <array>
#include <cstdio>
#include <cstdlib>
#include <unistd.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <map>
#include <filesystem>

namespace fs = std::filesystem;

namespace kmer {

// ============================================================================
// Utility: Get executable path
// ============================================================================

inline std::string get_executable_path() {
    char buf[1024];
    ssize_t len = readlink("/proc/self/exe", buf, sizeof(buf) - 1);
    if (len != -1) {
        buf[len] = '\0';
        return std::string(buf);
    }
    return "";
}

inline std::string get_executable_dir() {
    std::string exe_path = get_executable_path();
    if (!exe_path.empty()) {
        return fs::path(exe_path).parent_path().string();
    }
    return "";
}

// ============================================================================
// Utility: Run external command
// ============================================================================

inline int run_command(const std::string& cmd) {
    std::cout << "[OrthoPath] Running: " << cmd << "\n";
    return system(cmd.c_str());
}

inline std::string run_command_capture(const std::string& cmd) {
    std::cout << "[OrthoPath] Running: " << cmd << "\n";
    std::array<char, 128> buffer;
    std::string result;
    FILE* pipe = popen(cmd.c_str(), "r");
    if (!pipe) {
        std::cerr << "[OrthoPath] Error: Failed to run command\n";
        return "";
    }
    while (fgets(buffer.data(), buffer.size(), pipe) != nullptr) {
        result += buffer.data();
    }
    int ret = pclose(pipe);
    if (ret != 0) {
        std::cerr << "[OrthoPath] Command returned non-zero: " << ret << "\n";
    }
    return result;
}

inline bool command_exists(const std::string& cmd) {
    // If it contains a path separator, check if file exists and is executable
    if (cmd.find('/') != std::string::npos) {
        return fs::exists(cmd) && ((fs::status(cmd).permissions() & fs::perms::owner_exec) != fs::perms::none);
    }
    // Otherwise use which
    std::string which_cmd = "which " + cmd + " > /dev/null 2>&1";
    return system(which_cmd.c_str()) == 0;
}

inline std::string find_executable(const std::string& name) {
    // Check if it's a full path
    if (fs::exists(name) && ((fs::status(name).permissions() & fs::perms::owner_exec) != fs::perms::none)) {
        return name;
    }
    
    // Try "which" command
    std::string result = run_command_capture("which " + name);
    if (!result.empty() && result.find("not found") == std::string::npos) {
        // Remove trailing newline
        size_t pos = result.find('\n');
        if (pos != std::string::npos) result = result.substr(0, pos);
        pos = result.find('\r');
        if (pos != std::string::npos) result = result.substr(0, pos);
        if (!result.empty() && fs::exists(result)) {
            return result;
        }
    }
    
    return "";
}

inline std::string find_prodigal() {
    // Common installation paths
    std::vector<std::string> search_paths = {
        "prodigal",
        "/usr/bin/prodigal",
        "/usr/local/bin/prodigal",
        "/opt/miniconda3/bin/prodigal",
        "/opt/miniconda3/envs/prodigal/bin/prodigal",
        "/home/*/.conda/envs/*/bin/prodigal",
        "/home/*/miniconda3/bin/prodigal",
        "/home/*/miniconda3/envs/*/bin/prodigal",
        "/Users/*/miniconda3/envs/*/bin/prodigal",
        "/Users/*/anaconda3/envs/*/bin/prodigal",
    };
    
    for (const auto& path : search_paths) {
        if (path.find('*') != std::string::npos) {
            // Glob pattern - use shell expansion
            FILE* pipe = popen(("ls " + path + " 2>/dev/null").c_str(), "r");
            if (pipe) {
                char buf[256];
                if (fgets(buf, sizeof(buf), pipe) != nullptr) {
                    pclose(pipe);
                    std::string found = buf;
                    found.erase(found.find_last_not_of(" \n\r") + 1);
                    if (!found.empty() && fs::exists(found)) {
                        std::cout << "[AutoDetect] Found prodigal: " << found << "\n";
                        return found;
                    }
                }
                pclose(pipe);
            }
        } else {
            if (command_exists(path)) {
                std::cout << "[AutoDetect] Found prodigal: " << path << "\n";
                return path;
            }
        }
    }
    
    return "prodigal";  // Fall back to PATH lookup
}

// ============================================================================
// Utility: File operations
// ============================================================================

inline bool file_exists(const std::string& path) {
    return fs::exists(path);
}

inline std::string get_stem(const std::string& path) {
    return fs::path(path).stem().string();
}

inline void ensure_dir(const std::string& path) {
    fs::create_directories(path);
}

// ============================================================================
// Utility: FASTA operations
// ============================================================================

inline std::vector<std::pair<std::string, std::string>> read_fasta(const std::string& path) {
    std::vector<std::pair<std::string, std::string>> sequences;
    std::ifstream file(path);
    if (!file.is_open()) {
        std::cerr << "[OrthoPath] Error: Cannot open " << path << "\n";
        return sequences;
    }
    
    std::string line, current_id, current_seq;
    while (std::getline(file, line)) {
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!current_id.empty()) {
                sequences.emplace_back(current_id, current_seq);
            }
            current_id = line.substr(1);
            // Remove everything after first space
            size_t space = current_id.find(' ');
            if (space != std::string::npos) {
                current_id = current_id.substr(0, space);
            }
            current_seq.clear();
        } else {
            current_seq += line;
        }
    }
    if (!current_id.empty()) {
        sequences.emplace_back(current_id, current_seq);
    }
    return sequences;
}

// ============================================================================
// Utility: JSON operations
// ============================================================================

inline std::string escape_json(const std::string& s) {
    std::string result;
    for (char c : s) {
        if (c == '"') result += "\\\"";
        else if (c == '\\') result += "\\\\";
        else if (c == '\n') result += "\\n";
        else if (c == '\r') result += "\\r";
        else if (c == '\t') result += "\\t";
        else result += c;
    }
    return result;
}

// ============================================================================
// Options structures
// ============================================================================

struct PredictOptions {
    std::string input_path;
    std::string output_faa;
    std::string prodigal_path = "prodigal";
    int threads = 1;
};

struct AlignOptions {
    std::string input_fa;
    std::string output_aln;
    std::string mafft_path = "mafft";
    int threads = 1;
};

struct TreeOptions {
    std::string input_phy;
    std::string output_tree;
    std::string iqtree_path = "iqtree";
    std::string model = "AUTO";
    int threads = 1;
    int bootstrap = 1000;
};

struct PipelineOptions {
    std::string query_genome;
    std::string database;
    std::string output_dir;
    int nearest_n = 30;
    int protein_k = 7;
    double similarity_threshold = 0.3;
    double min_coverage = 0.90;
    int threads = 4;
    std::string omegamash_path = "omegamash";
    std::string prodigal_path = "prodigal";
    std::string mafft_path = "mafft";
    std::string iqtree_path = "iqtree";
    bool skip_proteins = false;
    bool skip_tree = false;
    bool use_mcl = false;
    double mcl_inflation = 2.0;
    int mcl_max_iterations = 32;
    double mcl_epsilon = 1e-6;
    int mcl_top_k = 48;
};

// ============================================================================
// Step 1: Prodigal gene prediction
// ============================================================================

inline int run_prodigal_predict(const PredictOptions& opts) {
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "STEP 1: Gene prediction with Prodigal\n";
    std::cout << std::string(60, '=') << "\n";
    
    if (!file_exists(opts.input_path)) {
        std::cerr << "[Step1] Error: Input file not found: " << opts.input_path << "\n";
        return 1;
    }
    
    // Check prodigal exists
    std::string prodigal_to_use = opts.prodigal_path;
    if (!command_exists(prodigal_to_use)) {
        std::cout << "[AutoDetect] prodigal not found in PATH, searching...\n";
        std::string auto_path = find_prodigal();
        if (!auto_path.empty()) {
            prodigal_to_use = auto_path;
        } else {
            std::cerr << "[Step1] Error: Prodigal not found.\n";
            std::cerr << "[Step1] Please install Prodigal or provide path with --prodigal\n";
            return 1;
        }
    }
    std::cout << "[Step1] Using Prodigal: " << prodigal_to_use << "\n";

    std::string cmd = prodigal_to_use
        + " -i " + opts.input_path
        + " -o /dev/null"
        + " -a " + opts.output_faa
        + " -f gff"
        + " -p single"  // single genome mode
        + " -q";  // quiet
    
    int ret = run_command(cmd);
    
    if (ret != 0 || !file_exists(opts.output_faa)) {
        std::cerr << "[Step1] Error: Prodigal failed\n";
        return 1;
    }
    
    std::cout << "[Step1] Proteins saved to: " << opts.output_faa << "\n";
    return 0;
}

// ============================================================================
// Step 2: Batch protein extraction (multiple genomes)
// ============================================================================

inline int run_batch_prodigal(const std::vector<std::string>& genomes,
                       const std::string& output_json,
                       const std::string& prodigal_path,
                       int threads) {
    (void)threads;  // 预留参数：批量 Prodigal 并行线程数
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "STEP 2: Batch protein extraction\n";
    std::cout << std::string(60, '=') << "\n";
    
    // Check prodigal
    if (!command_exists(prodigal_path)) {
        std::cerr << "[Step2] Error: Prodigal not found: " << prodigal_path << "\n";
        return 1;
    }
    
    ensure_dir(fs::path(output_json).parent_path().string());
    
    // Create temp dir
    std::string temp_dir = output_json + "_temp";
    ensure_dir(temp_dir);
    
    // Process each genome
    std::vector<std::pair<std::string, std::string>> all_proteins;  // (genome_id, sequence)
    
    for (size_t i = 0; i < genomes.size(); ++i) {
        const auto& genome = genomes[i];
        std::string genome_id = get_stem(genome);
        std::string protein_faa = temp_dir + "/" + genome_id + ".faa";
        
        std::cout << "[Step2] Processing " << (i + 1) << "/" << genomes.size() 
                  << ": " << genome_id << "\n";
        
        std::string cmd = prodigal_path 
            + " -i " + genome
            + " -o /dev/null"
            + " -a " + protein_faa
            + " -f gff"
            + " -p single"
            + " -q";
        
        int ret = run_command(cmd);
        
        if (ret == 0 && file_exists(protein_faa)) {
            // Parse and add proteins
            auto sequences = read_fasta(protein_faa);
            for (auto& [pid, seq] : sequences) {
                pid = genome_id + "|" + pid;
                all_proteins.emplace_back(pid, seq);
            }
        }
        
        if ((i + 1) % 10 == 0) {
            std::cout << "[Step2] Processed " << (i + 1) << "/" << genomes.size() << " genomes\n";
        }
    }
    
    // Write JSON output (nested format: {genome_id: {protein_id: sequence}})
    std::ofstream out(output_json);
    if (!out.is_open()) {
        std::cerr << "[Step2] Error: Cannot write to " << output_json << "\n";
        return 1;
    }
    
    // Group proteins by genome
    std::map<std::string, std::vector<std::pair<std::string, std::string>>> proteins_by_genome;
    for (const auto& [pid, seq] : all_proteins) {
        // Extract genome_id from protein_id (format: "genome_id|protein_id")
        std::string gid = pid;
        size_t pipe_pos = pid.find('|');
        if (pipe_pos != std::string::npos) {
            gid = pid.substr(0, pipe_pos);
        }
        std::string actual_pid = pid;
        if (pipe_pos != std::string::npos) {
            actual_pid = pid.substr(pipe_pos + 1);
        }
        proteins_by_genome[gid].emplace_back(actual_pid, seq);
    }
    
    // Write nested JSON
    out << "{\n";
    bool first_genome = true;
    for (const auto& [genome_id, proteins] : proteins_by_genome) {
        if (!first_genome) out << ",\n";
        first_genome = false;
        out << "  \"" << escape_json(genome_id) << "\": {\n";
        for (size_t i = 0; i < proteins.size(); ++i) {
            const auto& [pid, seq] = proteins[i];
            out << "    \"" << escape_json(pid) << "\": \"" << escape_json(seq) << "\"";
            if (i + 1 < proteins.size()) out << ",";
            out << "\n";
        }
        out << "  }";
    }
    out << "\n}\n";
    
    std::cout << "[Step2] Extracted " << all_proteins.size() << " proteins from " 
              << genomes.size() << " genomes\n";
    std::cout << "[Step2] Saved to: " << output_json << "\n";
    
    // Cleanup temp dir
    fs::remove_all(temp_dir);
    
    return 0;
}

// ============================================================================
// Step 3: MAFFT alignment
// ============================================================================

inline int run_mafft_align(const AlignOptions& opts) {
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "ALIGNMENT: Running MAFFT\n";
    std::cout << std::string(60, '=') << "\n";
    
    if (!file_exists(opts.input_fa)) {
        std::cerr << "[Align] Error: Input file not found: " << opts.input_fa << "\n";
        return 1;
    }
    
    std::string mafft_to_use = opts.mafft_path;
    if (!command_exists(mafft_to_use)) {
        std::cerr << "[Align] MAFFT not found: " << mafft_to_use << "\n";
        std::string auto_path = find_executable("mafft");
        if (!auto_path.empty()) {
            mafft_to_use = auto_path;
        } else {
            std::cerr << "[Align] Please install MAFFT or provide path with --mafft\n";
            return 1;
        }
    }
    
    std::string cmd = mafft_to_use
        + " --auto"
        + " --thread " + std::to_string(opts.threads)
        + " --quiet"
        + " " + opts.input_fa
        + " > " + opts.output_aln;
    
    int ret = run_command(cmd);
    
    if (ret != 0 || !file_exists(opts.output_aln)) {
        std::cerr << "[Align] Error: MAFFT failed\n";
        return 1;
    }
    
    std::cout << "[Align] Alignment saved to: " << opts.output_aln << "\n";
    return 0;
}

// ============================================================================
// Step 4: IQ-TREE phylogeny
// ============================================================================

inline int run_iqtree(const TreeOptions& opts) {
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "TREE: Building phylogeny with IQ-TREE\n";
    std::cout << std::string(60, '=') << "\n";
    
    if (!file_exists(opts.input_phy)) {
        std::cerr << "[Tree] Error: Input file not found: " << opts.input_phy << "\n";
        return 1;
    }
    
    std::string iqtree_to_use = opts.iqtree_path;
    if (!command_exists(iqtree_to_use)) {
        std::cerr << "[Tree] IQ-TREE not found: " << iqtree_to_use << "\n";
        std::string auto_path = find_executable("iqtree");
        if (!auto_path.empty()) {
            iqtree_to_use = auto_path;
        } else {
            std::cerr << "[Tree] Skipping tree building.\n";
            return 1;
        }
    }
    
    std::string prefix = opts.output_tree + ".iqtree";
    std::string cmd = iqtree_to_use
        + " -s " + opts.input_phy
        + " -m " + opts.model
        + " -nt " + std::to_string(opts.threads)
        + " -bb " + std::to_string(opts.bootstrap)
        + " -pre " + prefix
        + " -quiet";
    
    run_command(cmd);

    // IQ-TREE outputs .treefile
    std::string treefile = prefix + ".treefile";
    if (file_exists(treefile)) {
        fs::rename(treefile, opts.output_tree);
        std::cout << "[Tree] Tree saved to: " << opts.output_tree << "\n";
        return 0;
    }
    
    std::cerr << "[Tree] Error: IQ-TREE did not produce output\n";
    return 1;
}

// ============================================================================
// Full pipeline
// ============================================================================

inline int run_pipeline(const PipelineOptions& opts) {
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "OMEGAMASH FULL PIPELINE\n";
    std::cout << std::string(60, '=') << "\n";
    std::cout << "Query: " << opts.query_genome << "\n";
    std::cout << "Database: " << opts.database << "\n";
    std::cout << "Output: " << opts.output_dir << "\n";
    
    ensure_dir(opts.output_dir);
    
    int step = 0;
    std::string candidates_json = opts.output_dir + "/step1_candidates.json";
    std::string candidates_tsv = opts.output_dir + "/step1_candidates.tsv";
    std::string proteins_json = opts.output_dir + "/step2_proteins.json";
    std::string core_families_json = opts.output_dir + "/step3_core_proteins.json";
    std::string msa_dir = opts.output_dir + "/step4_alignments";
    std::string concat_phy = opts.output_dir + "/step4_concat.phy";
    std::string tree_path = opts.output_dir + "/step5_tree.treefile";
    
    // Get executable directory for subcommands
    std::string exe_dir = get_executable_dir();
    std::string exe_path_for_subcommands;
    if (!exe_dir.empty()) {
        exe_path_for_subcommands = exe_dir + "/";
    }
    
    // ========== STEP 1: Classify (find nearest genomes) ==========
    step++;
    std::cout << "\n[Pipeline] Step " << step << ": Finding nearest genomes...\n";
    
    {
        std::string omegamash_bin = exe_path_for_subcommands.empty()
            ? "omegamash" : exe_path_for_subcommands + "omegamash";
        if (opts.omegamash_path != "omegamash") {
            omegamash_bin = opts.omegamash_path;  // 用户通过 --omegamash 指定了路径
        }
        std::string omegamash_cmd = omegamash_bin + " classify"
            + " --query " + opts.query_genome
            + " --db " + opts.database
            + " --json " + candidates_json
            + " --legacy " + candidates_tsv
            + " --top-n " + std::to_string(opts.nearest_n);
        
        int ret = run_command(omegamash_cmd);
        if (ret != 0) {
            std::cerr << "[Pipeline] Error: Classify step failed\n";
            return 1;
        }
    }
    
    // Parse candidates
    std::vector<std::string> candidate_genomes;
    if (file_exists(candidates_json)) {
        std::ifstream f(candidates_json);
        std::string content((std::istreambuf_iterator<char>(f)),
                            std::istreambuf_iterator<char>());
        // Simple parsing - find "reference" values
        size_t pos = 0;
        while ((pos = content.find("\"reference\"", pos)) != std::string::npos) {
            size_t colon = content.find(":", pos);
            size_t start = content.find("\"", colon);
            size_t end = content.find("\"", start + 1);
            if (start != std::string::npos && end != std::string::npos) {
                candidate_genomes.push_back(content.substr(start + 1, end - start - 1));
            }
            pos = end;
        }
    }
    
    std::cout << "[Pipeline] Found " << candidate_genomes.size() << " candidate genomes\n";
    
    // Add query to candidates
    candidate_genomes.push_back(opts.query_genome);
    
    // ========== STEP 2: Extract proteins ==========
    if (!opts.skip_proteins) {
        step++;
        std::cout << "\n[Pipeline] Step " << step << ": Extracting proteins...\n";
        
        std::string prodigal_path = opts.prodigal_path;
        if (prodigal_path.empty() || !command_exists(prodigal_path)) {
            std::cout << "[AutoDetect] prodigal not found in PATH, searching common locations...\n";
            prodigal_path = find_prodigal();
        }
        
        int ret = run_batch_prodigal(candidate_genomes, proteins_json,
                                     prodigal_path, opts.threads);
        if (ret != 0) {
            std::cerr << "[Pipeline] Warning: Protein extraction had issues\n";
        }
    }
    
    if (!file_exists(proteins_json)) {
        std::cerr << "[Pipeline] Error: Proteins JSON not found: " << proteins_json << "\n";
        return 1;
    }
    
    // ========== STEP 3: Protein clustering ==========
    step++;
    std::cout << "\n[Pipeline] Step " << step << ": Protein clustering...\n";
    
    {
        // Find protein-cluster executable in same directory
        std::string pc_path = exe_path_for_subcommands + "protein-cluster";
        
        std::string cmd = pc_path
            + " --input " + proteins_json
            + " --output " + core_families_json
            + " --k " + std::to_string(opts.protein_k)
            + " --similarity " + std::to_string(opts.similarity_threshold)
            + " --min-coverage " + std::to_string(opts.min_coverage)
            + " --threads " + std::to_string(opts.threads);
        
        if (opts.use_mcl) {
            cmd += " --use-mcl";
            cmd += " --mcl-inflation " + std::to_string(opts.mcl_inflation);
            cmd += " --mcl-max-iterations " + std::to_string(opts.mcl_max_iterations);
            cmd += " --mcl-epsilon " + std::to_string(opts.mcl_epsilon);
            cmd += " --mcl-top-k " + std::to_string(opts.mcl_top_k);
        }
        
        int ret = run_command(cmd);
        if (ret != 0) {
            std::cerr << "[Pipeline] Warning: Protein clustering had issues\n";
        }
    }
    
    if (!file_exists(core_families_json)) {
        std::cerr << "[Pipeline] Error: Core families JSON not found: " << core_families_json << "\n";
        return 1;
    }
    
    // ========== STEP 4: MSA ==========
    step++;
    std::cout << "\n[Pipeline] Step " << step << ": Multiple sequence alignment...\n";
    
    ensure_dir(msa_dir);
    
    // Read core families and proteins
    // Note: For full integration, we'd parse JSON here
    // For now, we'll use protein-cluster which already does this
    
    std::cout << "[Pipeline] MSA alignments in: " << msa_dir << "\n";
    std::cout << "[Pipeline] Concatenated alignment: " << concat_phy << "\n";
    std::cout << "[Pipeline] Note: Run 'omegamash align' manually for MSA step\n";
    
    // ========== STEP 5: Build tree ==========
    if (!opts.skip_tree && file_exists(concat_phy)) {
        step++;
        std::cout << "\n[Pipeline] Step " << step << ": Building phylogeny...\n";
        
        TreeOptions tree_opts;
        tree_opts.input_phy = concat_phy;
        tree_opts.output_tree = tree_path;
        tree_opts.iqtree_path = opts.iqtree_path;
        tree_opts.threads = opts.threads;
        tree_opts.bootstrap = 1000;
        
        run_iqtree(tree_opts);
    }
    
    std::cout << "\n" << std::string(60, '=') << "\n";
    std::cout << "PIPELINE COMPLETE\n";
    std::cout << std::string(60, '=') << "\n";
    std::cout << "Output directory: " << opts.output_dir << "\n";
    std::cout << "\nIntermediate files:\n";
    std::cout << "  - " << candidates_json << "\n";
    std::cout << "  - " << proteins_json << "\n";
    std::cout << "  - " << core_families_json << "\n";
    if (file_exists(tree_path)) {
        std::cout << "  - " << tree_path << "\n";
    }
    
    return 0;
}

// ============================================================================
// Argument parsing
// ============================================================================

inline bool ParsePredictArgs(const std::vector<std::string>& args, PredictOptions* opts, std::string* error) {
    for (size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            std::cout << "Usage: OrthoPath predict [options]\n"
                      << "\nOptions:\n"
                      << "  --input <file>        Input genome file (.fna, .fa, .fasta)\n"
                      << "  --output <file>       Output protein file (.faa)\n"
                      << "  --prodigal <path>     Path to Prodigal (default: prodigal)\n"
                      << "  --threads <N>         Number of threads (default: 1)\n"
                      << "\nExample:\n"
                      << "  OrthoPath predict --input genome.fna --output proteins.faa\n";
            return false;
        } else if (token == "--input") {
            if (++i >= args.size()) { *error = "Missing value after --input"; return false; }
            opts->input_path = args[i];
        } else if (token == "--output") {
            if (++i >= args.size()) { *error = "Missing value after --output"; return false; }
            opts->output_faa = args[i];
        } else if (token == "--prodigal") {
            if (++i >= args.size()) { *error = "Missing value after --prodigal"; return false; }
            opts->prodigal_path = args[i];
        } else if (token == "--threads") {
            if (++i >= args.size()) { *error = "Missing value after --threads"; return false; }
            try { opts->threads = std::stoi(args[i]); } catch (...) {
                *error = "Invalid thread count: " + args[i]; return false;
            }
        } else {
            *error = "Unknown option: " + token;
            return false;
        }
    }
    
    if (opts->input_path.empty()) {
        *error = "--input is required";
        return false;
    }
    if (opts->output_faa.empty()) {
        *error = "--output is required";
        return false;
    }
    return true;
}

inline bool ParseAlignArgs(const std::vector<std::string>& args, AlignOptions* opts, std::string* error) {
    for (size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            std::cout << "Usage: OrthoPath align [options]\n"
                      << "\nOptions:\n"
                      << "  --input <file>       Input FASTA file\n"
                      << "  --output <file>      Output alignment file\n"
                      << "  --mafft <path>       Path to MAFFT (default: mafft)\n"
                      << "  --threads <N>        Number of threads (default: 1)\n"
                      << "\nExample:\n"
                      << "  OrthoPath align --input proteins.fa --output alignment.fa\n";
            return false;
        } else if (token == "--input") {
            if (++i >= args.size()) { *error = "Missing value after --input"; return false; }
            opts->input_fa = args[i];
        } else if (token == "--output") {
            if (++i >= args.size()) { *error = "Missing value after --output"; return false; }
            opts->output_aln = args[i];
        } else if (token == "--mafft") {
            if (++i >= args.size()) { *error = "Missing value after --mafft"; return false; }
            opts->mafft_path = args[i];
        } else if (token == "--threads") {
            if (++i >= args.size()) { *error = "Missing value after --threads"; return false; }
            try { opts->threads = std::stoi(args[i]); } catch (...) {
                *error = "Invalid thread count: " + args[i]; return false;
            }
        } else {
            *error = "Unknown option: " + token;
            return false;
        }
    }
    
    if (opts->input_fa.empty()) {
        *error = "--input is required";
        return false;
    }
    if (opts->output_aln.empty()) {
        *error = "--output is required";
        return false;
    }
    return true;
}

inline bool ParseTreeArgs(const std::vector<std::string>& args, TreeOptions* opts, std::string* error) {
    for (size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            std::cout << "Usage: OrthoPath tree [options]\n"
                      << "\nOptions:\n"
                      << "  --input <file>       Input PHYLIP alignment file\n"
                      << "  --output <file>      Output tree file\n"
                      << "  --iqtree <path>      Path to IQ-TREE (default: iqtree)\n"
                      << "  --model <model>      Substitution model (default: AUTO)\n"
                      << "  --threads <N>        Number of threads (default: 1)\n"
                      << "  --bootstrap <N>      Bootstrap replicates (default: 1000)\n"
                      << "\nExample:\n"
                      << "  OrthoPath tree --input alignment.phy --output tree.newick\n";
            return false;
        } else if (token == "--input") {
            if (++i >= args.size()) { *error = "Missing value after --input"; return false; }
            opts->input_phy = args[i];
        } else if (token == "--output") {
            if (++i >= args.size()) { *error = "Missing value after --output"; return false; }
            opts->output_tree = args[i];
        } else if (token == "--iqtree") {
            if (++i >= args.size()) { *error = "Missing value after --iqtree"; return false; }
            opts->iqtree_path = args[i];
        } else if (token == "--model") {
            if (++i >= args.size()) { *error = "Missing value after --model"; return false; }
            opts->model = args[i];
        } else if (token == "--threads") {
            if (++i >= args.size()) { *error = "Missing value after --threads"; return false; }
            try { opts->threads = std::stoi(args[i]); } catch (...) {
                *error = "Invalid thread count: " + args[i]; return false;
            }
        } else if (token == "--bootstrap") {
            if (++i >= args.size()) { *error = "Missing value after --bootstrap"; return false; }
            try { opts->bootstrap = std::stoi(args[i]); } catch (...) {
                *error = "Invalid bootstrap value: " + args[i]; return false;
            }
        } else {
            *error = "Unknown option: " + token;
            return false;
        }
    }
    
    if (opts->input_phy.empty()) {
        *error = "--input is required";
        return false;
    }
    if (opts->output_tree.empty()) {
        *error = "--output is required";
        return false;
    }
    return true;
}

inline bool ParsePipelineArgs(const std::vector<std::string>& args, PipelineOptions* opts, std::string* error) {
    for (size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            std::cout << "Usage: OrthoPath pipeline [options]\n"
                      << "\nEnd-to-end phylogenomic pipeline combining all steps.\n"
                      << "\nInput/Output:\n"
                      << "  --query <file>        Query genome file (.fna, .fa)\n"
                      << "  --db <file>           Reference database (.bin)\n"
                      << "  --output <dir>        Output directory\n"
                      << "\nOrthoPath options:\n"
                      << "  --nearest-n <N>       Number of nearest genomes (default: 30)\n"
                      << "  --omegamash <path>    Path to OrthoPath (default: omegamash)\n"
                      << "\nProtein clustering options:\n"
                      << "  --protein-k <N>       Protein k-mer size (default: 7)\n"
                      << "  --similarity <f>      Similarity threshold (default: 0.3)\n"
                      << "  --coverage <f>        Min genome coverage (default: 0.90)\n"
                      << "  --skip-proteins       Skip protein extraction\n"
                      << "\nExternal tools:\n"
                      << "  --prodigal <path>     Path to Prodigal\n"
                      << "  --mafft <path>        Path to MAFFT\n"
                      << "  --iqtree <path>       Path to IQ-TREE\n"
                      << "  --skip-tree           Skip tree building\n"
                      << "\nProtein clustering options:\n"
                      << "  --use-mcl             Use MCL clustering (default: greedy)\n"
                      << "  --mcl-inflation <f>   MCL inflation power (default: 2.0)\n"
                      << "  --mcl-max-iterations <N> MCL max iterations (default: 32)\n"
                      << "  --mcl-epsilon <f>     MCL convergence epsilon (default: 1e-06)\n"
                      << "  --mcl-top-k <N>       MCL top-k neighbors (default: 48)\n"
                      << "\nOther:\n"
                      << "  --threads <N>          Number of threads (default: 4)\n"
                      << "\nExample:\n"
                      << "  OrthoPath pipeline --query genome.fna --db ref.bin --output results/\n";
            return false;
        } else if (token == "--query") {
            if (++i >= args.size()) { *error = "Missing value after --query"; return false; }
            opts->query_genome = args[i];
        } else if (token == "--db") {
            if (++i >= args.size()) { *error = "Missing value after --db"; return false; }
            opts->database = args[i];
        } else if (token == "--output") {
            if (++i >= args.size()) { *error = "Missing value after --output"; return false; }
            opts->output_dir = args[i];
        } else if (token == "--nearest-n") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->nearest_n = std::stoi(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--protein-k") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->protein_k = std::stoi(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--similarity") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->similarity_threshold = std::stod(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--coverage") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->min_coverage = std::stod(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--threads") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->threads = std::stoi(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--omegamash") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            opts->omegamash_path = args[i];
        } else if (token == "--prodigal") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            opts->prodigal_path = args[i];
        } else if (token == "--mafft") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            opts->mafft_path = args[i];
        } else if (token == "--iqtree") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            opts->iqtree_path = args[i];
        } else if (token == "--skip-proteins") {
            opts->skip_proteins = true;
        } else if (token == "--skip-tree") {
            opts->skip_tree = true;
        } else if (token == "--use-mcl") {
            opts->use_mcl = true;
        } else if (token == "--mcl-inflation") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->mcl_inflation = std::stod(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--mcl-max-iterations") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->mcl_max_iterations = std::stoi(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--mcl-epsilon") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->mcl_epsilon = std::stod(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else if (token == "--mcl-top-k") {
            if (++i >= args.size()) { *error = "Missing value"; return false; }
            try { opts->mcl_top_k = std::stoi(args[i]); } catch (...) {
                *error = "Invalid value"; return false;
            }
        } else {
            *error = "Unknown option: " + token;
            return false;
        }
    }
    
    if (opts->query_genome.empty()) {
        *error = "--query is required";
        return false;
    }
    if (opts->database.empty()) {
        *error = "--db is required";
        return false;
    }
    if (opts->output_dir.empty()) {
        *error = "--output is required";
        return false;
    }
    return true;
}

}  // namespace kmer
