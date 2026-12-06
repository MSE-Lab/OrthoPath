#include <cstdlib>
#include <iostream>
#include <optional>
#include <string>
#include <vector>

#include "kmer/classify.hpp"
#include "kmer/download.hpp"
#include "kmer/sketch.hpp"
#include "kmer/kmer_positions.hpp"
#include "kmer/types.hpp"
#include "kmer/pipeline.hpp"

namespace {

void PrintUsage() {
    std::cout << "OrthoPath - Ortholog Identification via Iterative Penalty Path Search\n"
              << "\n"
              << "USAGE\n"
              << "  omegamash <command> [options]\n"
              << "\n"
              << "COMMANDS\n"
              << "  sketch     Build k-mer fingerprints (DNA or protein)\n"
              << "  classify   Query fingerprints for candidate species\n"
              << "  positions  Extract k-mers with genomic positions\n"
              << "  download   Download genome sequences from NCBI\n"
              << "  predict    Run Prodigal for gene prediction\n"
              << "  align      Run MAFFT for sequence alignment\n"
              << "  tree       Run IQ-TREE for phylogeny\n"
              << "  pipeline   End-to-end phylogenomic pipeline\n"
              << "\n"
              << "Run 'omegamash <command> --help' for detailed options.\n";
}

void PrintSketchHelp() {
    std::cout << "Usage: OrthoPath sketch [options]\n"
              << "\nInput options:\n"
              << "  --input <file>         Input genome file (.fna, .fa, .fasta)\n"
              << "  --input-dir <dir>       Input directory containing genome files\n"
              << "  --input-list <file>    Input file with list of genome paths\n"
              << "  --db-output <file>     Output database file path\n"
              << "\nSketch options:\n"
              << "  --k-values <k1,k2,...> K-mer sizes to use (default: 21)\n"
              << "  --molecule <type>      Molecule type: dna (default) or protein\n"
              << "                          dna     - nucleotide k-mers (k=21, 2-bit encoding)\n"
              << "                          protein - amino acid k-mers (k=7, 5-bit encoding)\n"
              << "  --mode <mode>          Sampling mode:\n"
              << "                          fixed-hash  - Fixed number of hashes per genome (default)\n"
              << "                          fracminhash - FracMinHash sampling (similar to Sourmash)\n"
              << "  --sketch-size <N>      Number of hashes to keep (for fixed-hash mode, default: 10000)\n"
              << "  --scaled <N>           Sampling scaled value (for fracminhash mode)\n"
              << "                          scaled=1000 means ~1 hash per 1000bp\n"
              << "\nOther options:\n"
              << "  --full                 Extract ALL k-mers (no sampling, may be very large)\n"
              << "  --threads <N>          Number of threads (default: 1)\n"
              << "  --temp-dir <dir>       Temporary directory (if needed)\n"
              << "  --meta <file>          Metadata file (accession -> species mapping)\n"
              << "\nPosition tracking options:\n"
              << "  --track-positions      Enable k-mer position tracking during sketch\n"
              << "  --positions-output <f> Output file for k-mer positions TSV\n"
              << "  --positions-genome <n> Track only genomes containing this name (default: all)\n"
              << "\nExamples:\n"
              << "  # DNA k-mers (default, like Mash):\n"
              << "  OrthoPath sketch --input genome.fna --db-output db.bin --sketch-size 10000\n"
              << "\n"
              << "  # Protein k-mers (k=7 amino acid):\n"
              << "  OrthoPath sketch --input proteins.faa --db-output protein_db.bin \\\n"
              << "       --molecule protein --k-values 7 --sketch-size 1000\n"
              << "\n"
              << "  # Protein sketch with FracMinHash:\n"
              << "  OrthoPath sketch --input-dir proteins/ --db-output protein_db.bin \\\n"
              << "       --molecule protein --mode fracminhash --scaled 100\n";
}

void PrintPositionsHelp() {
    std::cout << "Usage: OrthoPath positions [options]\n"
              << "\nExtract k-mers with their genomic positions.\n"
              << "\nInput options:\n"
              << "  --input <file>         Input genome file (.fna, .fa, .fasta)\n"
              << "  --input-list <file>    Input file containing list of genome file paths\n"
              << "  --output <file>        Output TSV file path\n"
              << "\nOptions:\n"
              << "  --k <N>                k-mer size (default: 21)\n"
              << "  --scaled <N>           FracMinHash scaled value (e.g., 1000)\n"
              << "                         If set, only extract k-mers with hash <= max_hash\n"
              << "  --no-sequence          Don't include k-mer sequences in output (smaller file)\n"
              << "  --limit <N>            Limit output to N k-mers (0 = all, default: 0)\n"
              << "\nOutput format (TSV):\n"
              << "  #kmer_hash\\tcontig_id\\tposition\\tis_canonical\\tsequence\n"
              << "\nExamples:\n"
              << "  # Extract from single genome:\n"
              << "  OrthoPath positions --input genome.fna --output positions.tsv --scaled 1000\n"
              << "\n"
              << "  # Extract from list of genomes:\n"
              << "  OrthoPath positions --input-list paths.txt --output positions.tsv --scaled 1000\n"
              << "\n"
              << "  # Without sequences (faster, smaller output):\n"
              << "  OrthoPath positions --input-list paths.txt --output positions.tsv --scaled 1000 --no-sequence\n";
}

std::vector<std::string> ToVector(int argc, char** argv, int start_index) {
    std::vector<std::string> tokens;
    for (int i = start_index; i < argc; ++i) {
        tokens.emplace_back(argv[i]);
    }
    return tokens;
}

bool ConsumeValue(const std::vector<std::string>& args, std::size_t& idx,
                  std::string* value, std::string* error) {
    if (idx + 1 >= args.size()) {
        *error = "Missing value after " + args[idx];
        return false;
    }
    *value = args[++idx];
    return true;
}

std::optional<int> ParseInt(const std::string& text) {
    try {
        return std::stoi(text);
    } catch (...) {
        return std::nullopt;
    }
}

std::optional<std::size_t> ParseSize(const std::string& text) {
    try {
        return static_cast<std::size_t>(std::stoll(text));
    } catch (...) {
        return std::nullopt;
    }
}

std::vector<int> ParseIntList(const std::string& text) {
    std::vector<int> values;
    std::string current;
    for (char ch : text) {
        if (ch == ',') {
            if (!current.empty()) {
                if (auto value = ParseInt(current)) {
                    values.push_back(*value);
                }
                current.clear();
            }
        } else {
            current.push_back(ch);
        }
    }
    if (!current.empty()) {
        if (auto value = ParseInt(current)) {
            values.push_back(*value);
        }
    }
    return values;
}

bool ParseSketchArgs(const std::vector<std::string>& args, kmer::SketchOptions* options,
                     std::string* error) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            PrintSketchHelp();
            return false;
        } else if (token == "--input") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            options->input_paths.push_back(value);
        } else if (token == "--input-dir") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            options->input_dirs.push_back(value);
        } else if (token == "--input-list") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            options->input_lists.push_back(value);
        } else if (token == "--db-output") {
            if (!ConsumeValue(args, i, &options->output_path, error)) {
                return false;
            }
        } else if (token == "--meta") {
            if (!ConsumeValue(args, i, &options->metadata_path, error)) {
                return false;
            }
        } else if (token == "--k-values") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto parsed = ParseIntList(value);
            if (!parsed.empty()) {
                options->k_values = parsed;
            }
        } else if (token == "--molecule") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            if (value == "dna" || value == "DNA") {
                options->molecule = kmer::MoleculeType::DNA;
            } else if (value == "protein" || value == "PROTEIN") {
                options->molecule = kmer::MoleculeType::Protein;
            } else {
                *error = "Invalid molecule type: " + value + ". Valid options: dna, protein";
                return false;
            }
        } else if (token == "--mode") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            if (value == "fixed-hash") {
                options->mode = kmer::SketchMode::FixedHash;
            } else if (value == "fracminhash") {
                options->mode = kmer::SketchMode::FracMinHash;
            } else {
                *error = "Invalid mode: " + value + ". Valid options: fixed-hash, fracminhash";
                return false;
            }
        } else if (token == "--sketch-size") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_size = ParseSize(value);
            if (!maybe_size) {
                *error = "Invalid sketch size: " + value;
                return false;
            }
            options->sketch_size = *maybe_size;
        } else if (token == "--scaled") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_scaled = ParseSize(value);
            if (!maybe_scaled) {
                *error = "Invalid scaled value: " + value;
                return false;
            }
            options->scaled = *maybe_scaled;
        } else if (token == "--threads") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_threads = ParseInt(value);
            if (!maybe_threads) {
                *error = "Invalid thread count: " + value;
                return false;
            }
            options->threads = *maybe_threads;
        } else if (token == "--full") {
            options->full_mode = true;
        } else if (token == "--temp-dir") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            options->temp_dir = value;
        } else if (token == "--track-positions") {
            options->track_positions = true;
        } else if (token == "--positions-output") {
            if (!ConsumeValue(args, i, &options->positions_output_path, error)) {
                return false;
            }
        } else if (token == "--positions-genome") {
            if (!ConsumeValue(args, i, &options->positions_genome_name, error)) {
                return false;
            }
        } else {
            *error = "Unknown option for sketch command: " + token;
            return false;
        }
    }

    if (options->input_paths.empty() && options->input_dirs.empty() && options->input_lists.empty()) {
        *error = "Provide at least one genome via --input, --input-dir, or --input-list.";
        return false;
    }
    if (options->output_path.empty()) {
        *error = "--db-output is required.";
        return false;
    }
    if (options->mode == kmer::SketchMode::FracMinHash && options->scaled == 0) {
        *error = "--scaled is required for fracminhash mode.";
        return false;
    }
    return true;
}

bool ParseClassifyArgs(const std::vector<std::string>& args, kmer::ClassifyOptions* options,
                       std::string* error) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            std::cout << "Usage: OrthoPath classify --query genome.fna --db fingerprints.bin\n"
                      << "                         [--json candidates.json|/path/to/dir/]\n"
                      << "                         [--legacy-output legacy.tsv|/path/to/dir/]\n"
                      << "                         [--output-dir /path/to/dir]\n"
                      << "                         [--meta metadata.tsv]\n"
                      << "                         [--top-n 50]\n"
                      << "                         [--tmp-dir work]\n"
                      << "                         [--query-scaled N]\n"
                      << "                         [--auto-download /path/to/dir]\n"
                      << "\nQuery scaled options:\n"
                      << "  --query-scaled <N>   Scaled value for query sketch (default: use database's scaled)\n"
                      << "                         Smaller value = larger sketch = better distant species detection\n"
                      << "                         Example: --query-scaled 100 (10x more k-mers than scaled=1000)\n"
                      << "\nAuto download options:\n"
                      << "  --auto-download <dir>  Download missing reference genomes to specified directory\n"
                      << "                         After classification, checks if top reference genomes exist\n"
                      << "                         and auto-downloads them from NCBI if missing.\n";
            return false;
        } else if (token == "--query") {
            if (!ConsumeValue(args, i, &options->query_path, error)) {
                return false;
            }
        } else if (token == "--db") {
            if (!ConsumeValue(args, i, &options->database_path, error)) {
                return false;
            }
        } else if (token == "--json") {
            if (!ConsumeValue(args, i, &options->output_json, error)) {
                return false;
            }
        } else if (token == "--legacy-output" || token == "--legacy") {
            if (!ConsumeValue(args, i, &options->legacy_output, error)) {
                return false;
            }
        } else if (token == "--top-n") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_top = ParseInt(value);
            if (!maybe_top || *maybe_top <= 0) {
                *error = "Invalid top-n value: " + value;
                return false;
            }
            options->top_n = *maybe_top;
        } else if (token == "--tmp-dir") {
            if (!ConsumeValue(args, i, &options->temp_dir, error)) {
                return false;
            }
        } else if (token == "--output-dir") {
            if (!ConsumeValue(args, i, &options->output_dir, error)) {
                return false;
            }
        } else if (token == "--meta") {
            if (!ConsumeValue(args, i, &options->metadata_path, error)) {
                return false;
            }
        } else if (token == "--query-scaled") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_scaled = ParseSize(value);
            if (!maybe_scaled || *maybe_scaled == 0) {
                *error = "Invalid query-scaled value: " + value + " (must be > 0)";
                return false;
            }
            options->query_scaled = *maybe_scaled;
        } else if (token == "--auto-download") {
            if (!ConsumeValue(args, i, &options->auto_download_dir, error)) {
                return false;
            }
        } else {
            *error = "Unknown option for classify command: " + token;
            return false;
        }
    }

    if (options->query_path.empty()) {
        *error = "--query path is required.";
        return false;
    }
    if (options->database_path.empty()) {
        *error = "--db path is required.";
        return false;
    }
    return true;
}

bool ParsePositionsArgs(const std::vector<std::string>& args, kmer::KmerPositionOptions* options,
                        std::string* error) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];
        if (token == "--help" || token == "-h") {
            PrintPositionsHelp();
            return false;
        } else if (token == "--input") {
            if (!ConsumeValue(args, i, &options->input_path, error)) {
                return false;
            }
        } else if (token == "--output") {
            if (!ConsumeValue(args, i, &options->output_path, error)) {
                return false;
            }
        } else if (token == "--k") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_k = ParseInt(value);
            if (!maybe_k || *maybe_k <= 0 || *maybe_k > 32) {
                *error = "Invalid k value: " + value + " (must be 1-32)";
                return false;
            }
            options->k_size = *maybe_k;
        } else if (token == "--no-sequence") {
            options->include_sequence = false;
        } else if (token == "--limit") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_limit = ParseSize(value);
            if (!maybe_limit) {
                *error = "Invalid limit value: " + value;
                return false;
            }
            options->limit = *maybe_limit;
        } else if (token == "--scaled") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            auto maybe_scaled = ParseSize(value);
            if (!maybe_scaled || *maybe_scaled == 0) {
                *error = "Invalid scaled value: " + value + " (must be > 0)";
                return false;
            }
            options->use_fracminhash = true;
            options->scaled = *maybe_scaled;
        } else if (token == "--input-list") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) {
                return false;
            }
            options->input_lists.push_back(value);
        } else {
            *error = "Unknown option for positions command: " + token;
            return false;
        }
    }

    // 检查至少有一种输入方式
    if (options->input_path.empty() && options->input_lists.empty() && options->input_paths.empty()) {
        *error = "Provide input via --input or --input-list.";
        return false;
    }
    if (options->output_path.empty()) {
        *error = "--output path is required.";
        return false;
    }
    return true;
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        PrintUsage();
        return EXIT_FAILURE;
    }

    const std::string command = argv[1];
    const auto args = ToVector(argc, argv, 2);
    std::string error;

    if (command == "sketch") {
        kmer::SketchOptions options;
        if (!ParseSketchArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        kmer::Sketcher sketcher(std::move(options));
        return sketcher.Run();
    }

    if (command == "classify") {
        kmer::ClassifyOptions options;
        if (!ParseClassifyArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        kmer::Classifier classifier(std::move(options));
        return classifier.Run();
    }

    if (command == "positions") {
        kmer::KmerPositionOptions options;
        if (!ParsePositionsArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        kmer::KmerPositionExtractor extractor(std::move(options));
        return extractor.Run();
    }

    if (command == "download") {
        kmer::DownloadOptions options;
        if (!kmer::ParseDownloadArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        kmer::Downloader downloader(std::move(options));
        return downloader.Run();
    }

    // ========== New pipeline commands ==========

    if (command == "predict") {
        kmer::PredictOptions options;
        if (!kmer::ParsePredictArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        return kmer::run_prodigal_predict(options);
    }

    if (command == "align") {
        kmer::AlignOptions options;
        if (!kmer::ParseAlignArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        return kmer::run_mafft_align(options);
    }

    if (command == "tree") {
        kmer::TreeOptions options;
        if (!kmer::ParseTreeArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        return kmer::run_iqtree(options);
    }

    if (command == "pipeline") {
        kmer::PipelineOptions options;
        if (!kmer::ParsePipelineArgs(args, &options, &error)) {
            if (!error.empty()) {
                std::cerr << error << '\n';
            }
            return error.empty() ? EXIT_SUCCESS : EXIT_FAILURE;
        }
        return kmer::run_pipeline(options);
    }

    PrintUsage();
    std::cerr << "Unknown command: " << command << '\n';
    return EXIT_FAILURE;
}

