#include "kmer/download.hpp"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <mutex>
#include <optional>
#include <sstream>
#include <thread>

namespace kmer {

namespace {

constexpr const char* kNCBIFTPBase = "https://ftp.ncbi.nlm.nih.gov/genomes/all";

const std::map<SequenceType, SeqTypeInfo> kSeqTypeMap = {
    {SequenceType::Genomic, {"_genomic.fna.gz", ".fna.gz", "genomic DNA"}},
    {SequenceType::Protein, {"_protein.faa.gz", ".faa.gz", "protein sequences"}},
    {SequenceType::GFF, {"_genomic.gff.gz", ".gff.gz", "gene annotations"}},
    {SequenceType::CDS, {"_cds_from_genomic.fna.gz", "_cds.fna.gz", "CDS sequences"}},
    {SequenceType::RNA, {"_rna_from_genomic.fna.gz", "_rna.fna.gz", "RNA sequences"}},
};

}  // namespace

// Helper functions
void PrintProgress(int current, int total) {
    int bar_width = 50;
    float progress = static_cast<float>(current) / total;
    int pos = static_cast<int>(bar_width * progress);

    std::cout << "\r[";
    for (int i = 0; i < bar_width; ++i) {
        if (i < pos) std::cout << "=";
        else if (i == pos) std::cout << ">";
        else std::cout << " ";
    }
    std::cout << "] " << current << "/" << total << " (" << static_cast<int>(progress * 100) << "%)";
    std::cout.flush();
}

std::string FormatBytes(uint64_t bytes) {
    const char* units[] = {"B", "KB", "MB", "GB", "TB"};
    int unit_idx = 0;
    double size = static_cast<double>(bytes);

    while (size >= 1024 && unit_idx < 4) {
        size /= 1024;
        ++unit_idx;
    }

    std::ostringstream oss;
    oss << std::fixed << std::setprecision(2) << size << " " << units[unit_idx];
    return oss.str();
}

std::optional<int> ParseInt(const std::string& text) {
    try {
        return std::stoi(text);
    } catch (...) {
        return std::nullopt;
    }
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

Downloader::Downloader(DownloadOptions options) : options_(std::move(options)) {}

int Downloader::Run() {
    std::vector<std::string> all_accessions;

    // Collect all accessions
    for (const auto& acc : options_.accessions) {
        all_accessions.push_back(acc);
    }

    for (const auto& list_file : options_.accession_lists) {
        std::ifstream infile(list_file);
        if (!infile.is_open()) {
            std::cerr << "Error: Cannot open accession list: " << list_file << "\n";
            return EXIT_FAILURE;
        }
        std::string line;
        while (std::getline(infile, line)) {
            if (line.empty() || line[0] == '#') continue;
            line.erase(0, line.find_first_not_of(" \t\r\n"));
            line.erase(line.find_last_not_of(" \t\r\n") + 1);
            if (!line.empty()) {
                all_accessions.push_back(line);
            }
        }
    }

    if (all_accessions.empty()) {
        std::cerr << "Error: No accessions provided.\n";
        return EXIT_FAILURE;
    }

    // Remove duplicates
    std::sort(all_accessions.begin(), all_accessions.end());
    all_accessions.erase(std::unique(all_accessions.begin(), all_accessions.end()),
                         all_accessions.end());

    stats_.total = static_cast<int>(all_accessions.size());

    if (!EnsureOutputDir()) {
        return EXIT_FAILURE;
    }

    // Show dry run info
    if (options_.dry_run) {
        std::cout << "Dry run mode - URLs to be downloaded:\n\n";
        for (const auto& acc : all_accessions) {
            std::string url = BuildFTPURL(acc, options_.seq_type);
            std::cout << acc << "\n  -> " << url << "\n\n";
        }
        std::cout << "Total: " << all_accessions.size() << " downloads\n";
        return EXIT_SUCCESS;
    }

    // Download with threading
    if (options_.threads > 1 && all_accessions.size() > 1) {
        std::vector<DownloadResult> results;
        std::mutex results_mutex;
        std::vector<std::thread> workers;

        auto chunk_size = (all_accessions.size() + options_.threads - 1) / options_.threads;
        for (int t = 0; t < options_.threads; ++t) {
            auto start = static_cast<std::size_t>(t * chunk_size);
            auto end = std::min(start + chunk_size, all_accessions.size());
            if (start >= all_accessions.size()) break;

            workers.emplace_back([this, &all_accessions, &results, &results_mutex, start, end]() {
                for (std::size_t i = start; i < end; ++i) {
                    auto result = DownloadSingle(all_accessions[i]);
                    {
                        std::lock_guard<std::mutex> lock(results_mutex);
                        results.push_back(result);
                    }
                }
            });
        }

        for (auto& worker : workers) {
            worker.join();
        }

        for (const auto& r : results) {
            if (r.success) {
                stats_.success++;
                stats_.total_bytes += r.file_size;
            } else {
                stats_.failed++;
            }
        }
    } else {
        // Single-threaded download
        for (std::size_t i = 0; i < all_accessions.size(); ++i) {
            auto result = DownloadSingle(all_accessions[i]);
            if (result.success) {
                stats_.success++;
                stats_.total_bytes += result.file_size;
            } else {
                stats_.failed++;
            }
            PrintProgress(static_cast<int>(i + 1), stats_.total);
        }
    }

    std::cout << "\n\nDownload complete:\n";
    std::cout << "  Success: " << stats_.success << "\n";
    std::cout << "  Failed:  " << stats_.failed << "\n";
    std::cout << "  Total:   " << stats_.total << "\n";
    std::cout << "  Size:    " << FormatBytes(stats_.total_bytes) << "\n";

    return stats_.failed > 0 ? EXIT_FAILURE : EXIT_SUCCESS;
}

DownloadResult Downloader::DownloadSingle(const std::string& accession) {
    DownloadResult result;
    result.accession = accession;

    if (!IsValidAccession(accession)) {
        result.success = false;
        result.error_message = "Invalid accession format (expected GCF_xxx or GCA_xxx)";
        return result;
    }

    std::string url = BuildFTPURL(accession, options_.seq_type);
    std::string filename = accession + GetFileExtension(options_.seq_type);
    std::string output_path = options_.output_dir + "/" + filename;

    // Check if file exists
    std::ifstream check(output_path, std::ios::binary | std::ios::ate);
    if (check.is_open() && options_.resume) {
        auto size = check.tellg();
        if (size > 0) {
            std::cout << "  Skipping " << accession << " (already exists, " << FormatBytes(size) << ")\n";
            result.success = true;
            result.output_path = output_path;
            result.file_size = size;
            return result;
        }
    }

    // Download with retries
    for (int attempt = 0; attempt <= options_.retries; ++attempt) {
        if (attempt > 0) {
            std::cout << "  Retry " << attempt << "/" << options_.retries << "...\n";
            std::this_thread::sleep_for(std::chrono::seconds(attempt * 2));
            std::remove(output_path.c_str());
        }

        result = DownloadWithWget(url, output_path);

        if (result.success) {
            return result;
        }
    }

    std::cerr << "  Failed: " << result.error_message << "\n";
    std::remove(output_path.c_str());
    return result;
}

DownloadResult Downloader::DownloadWithWget(const std::string& url,
                                           const std::string& output_path) {
    DownloadResult result;
    result.accession = url;

    // Build wget command
    std::ostringstream cmd;
    cmd << "wget -q --show-progress";
    cmd << " --timeout=" << options_.timeout;
    cmd << " -O \"" << output_path << "\"";
    cmd << " \"" << url << "\"";
    cmd << " 2>&1";

    int ret = std::system(cmd.str().c_str());

    if (ret == 0) {
        std::ifstream file(output_path, std::ios::binary | std::ios::ate);
        if (file.is_open()) {
            result.file_size = file.tellg();
            result.success = (result.file_size > 0);
            result.output_path = output_path;
            if (!result.success) {
                result.error_message = "Downloaded file is empty";
            }
        } else {
            result.success = false;
            result.error_message = "Cannot open downloaded file";
        }
    } else {
        result.success = false;
        result.error_message = "wget failed with exit code " + std::to_string(ret);
    }

    return result;
}

bool Downloader::EnsureOutputDir() {
    if (options_.output_dir.empty() || options_.output_dir == ".") {
        return true;
    }

    std::string cmd = "mkdir -p \"" + options_.output_dir + "\"";
    return std::system(cmd.c_str()) == 0;
}

std::string Downloader::ResolveActualFolder(const std::string& prefix, 
                                               const std::string& middle, 
                                               const std::string& accession) {
    std::string dir_url = std::string(kNCBIFTPBase) + "/" + prefix + middle + "/";
    
    // Try exact match first (accession without version)
    std::string exact_path = dir_url + accession + "/";
    std::string check_cmd = "curl -s -I \"" + exact_path + "\" 2>/dev/null | head -1";
    FILE* pipe = popen(check_cmd.c_str(), "r");
    if (pipe) {
        char buffer[256];
        if (fgets(buffer, sizeof(buffer), pipe)) {
            std::string response(buffer);
            if (response.find("200") != std::string::npos) {
                pclose(pipe);
                return accession;  // Exact match found
            }
        }
        pclose(pipe);
    }
    
    // Try listing directory and finding folder that starts with accession
    // Build command using printf to avoid quote issues
    std::string list_cmd = "curl -s \"" + dir_url + "\" 2>/dev/null | grep href | sed 's/.*href=\"//;s/\".*//' | grep \"^" + accession + "\" | head -1";
    pipe = popen(list_cmd.c_str(), "r");
    if (pipe) {
        char buffer[512];
        if (fgets(buffer, sizeof(buffer), pipe)) {
            std::string folder(buffer);
            // Remove trailing slash, newline, carriage return
            while (!folder.empty() && (folder.back() == '/' || folder.back() == '\n' || folder.back() == '\r')) {
                folder.pop_back();
            }
            if (!folder.empty()) {
                pclose(pipe);
                return folder;
            }
        }
        pclose(pipe);
    }
    
    return accession;  // Fallback to exact match
}

std::string Downloader::BuildFTPURL(const std::string& accession, SequenceType seq_type) {
    std::string prefix, middle, suffix;
    if (!ParseAccession(accession, &prefix, &middle, &suffix)) {
        return "";
    }

    auto it = kSeqTypeMap.find(seq_type);
    if (it == kSeqTypeMap.end()) {
        return "";
    }

    // Resolve actual folder name (handles _ASM suffix variations)
    std::string actual_folder = ResolveActualFolder(prefix, middle, suffix);
    
    // prefix = "GCF", middle = "/000/001", suffix = "GCF_000001.405"
    // Result: https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/GCF_000001.405/GCF_000001.405_genomic.fna.gz
    std::string ftp_path = std::string(kNCBIFTPBase) + "/" + prefix + middle + "/" + actual_folder + "/" + actual_folder + it->second.suffix;

    return ftp_path;
}

bool Downloader::ParseAccession(const std::string& accession,
                               std::string* prefix,
                               std::string* middle,
                               std::string* suffix) {
    if (accession.length() < 10) {
        return false;
    }

    // GCF_000001.405 -> GCF, 000001, .405
    std::string prefix_part = accession.substr(0, 3);  // "GCF"
    std::string num_part = accession.substr(4);        // "000001.405"

    size_t dot_pos = num_part.find('.');
    if (dot_pos == std::string::npos || dot_pos < 6) {
        return false;
    }

    std::string num = num_part.substr(0, dot_pos);  // "000001"
    // std::string version = num_part.substr(dot_pos);  // ".405" (unused for folder)

    // NCBI path: /GCF/000/001/GCF_000001.405/  (6 digits)
    // or:        /GCF/006/152/145/GCF_006152145.1/  (9 digits)
    std::string p1 = num.substr(0, 3);   // "000" or "006"
    std::string p2 = num.substr(3, 3);   // "001" or "152"
    std::string p3;
    if (num.length() >= 9) {
        p3 = "/" + num.substr(6, 3);    // "145" for 9-digit
    }

    *prefix = prefix_part;                                    // "GCF"
    *middle = "/" + p1 + "/" + p2 + p3;                       // "/000/001" or "/006/152/145"
    *suffix = accession;                                      // "GCF_000001.405"

    return true;
}

bool Downloader::IsValidAccession(const std::string& accession) {
    if (accession.length() < 10) {
        return false;
    }

    if (accession.compare(0, 4, "GCF_") != 0 && accession.compare(0, 4, "GCA_") != 0) {
        return false;
    }

    for (std::size_t i = 4; i < accession.length(); ++i) {
        char c = accession[i];
        if (!std::isdigit(c) && c != '.') {
            return false;
        }
    }

    return true;
}

std::string Downloader::GetFileExtension(SequenceType seq_type) {
    auto it = kSeqTypeMap.find(seq_type);
    if (it != kSeqTypeMap.end()) {
        return it->second.extension;
    }
    return ".fna.gz";
}

// CLI argument parsing
bool ParseDownloadArgs(const std::vector<std::string>& args, DownloadOptions* options,
                       std::string* error) {
    for (std::size_t i = 0; i < args.size(); ++i) {
        const auto& token = args[i];

        if (token == "--help" || token == "-h") {
            PrintDownloadHelp();
            return false;
        } else if (token == "--accession" || token == "-a") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            options->accessions.push_back(value);
        } else if (token == "--accession-list" || token == "-l") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            options->accession_lists.push_back(value);
        } else if (token == "--output" || token == "-o") {
            if (!ConsumeValue(args, i, &options->output_dir, error)) return false;
        } else if (token == "--type" || token == "-t") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            if (value == "genomic" || value == "fna") {
                options->seq_type = SequenceType::Genomic;
            } else if (value == "protein" || value == "faa") {
                options->seq_type = SequenceType::Protein;
            } else if (value == "gff" || value == "annotation") {
                options->seq_type = SequenceType::GFF;
            } else if (value == "cds") {
                options->seq_type = SequenceType::CDS;
            } else if (value == "rna") {
                options->seq_type = SequenceType::RNA;
            } else {
                *error = "Unknown sequence type: " + value;
                return false;
            }
        } else if (token == "--threads" || token == "-j") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            auto maybe_threads = ParseInt(value);
            if (!maybe_threads || *maybe_threads < 1) {
                *error = "Invalid thread count: " + value;
                return false;
            }
            options->threads = *maybe_threads;
        } else if (token == "--dry-run") {
            options->dry_run = true;
        } else if (token == "--no-resume") {
            options->resume = false;
        } else if (token == "--retries") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            auto maybe_retries = ParseInt(value);
            if (!maybe_retries || *maybe_retries < 0) {
                *error = "Invalid retry count: " + value;
                return false;
            }
            options->retries = *maybe_retries;
        } else if (token == "--timeout") {
            std::string value;
            if (!ConsumeValue(args, i, &value, error)) return false;
            auto maybe_timeout = ParseInt(value);
            if (!maybe_timeout || *maybe_timeout < 10) {
                *error = "Invalid timeout: " + value + " (minimum 10 seconds)";
                return false;
            }
            options->timeout = *maybe_timeout;
        } else {
            *error = "Unknown option: " + token;
            return false;
        }
    }

    if (options->accessions.empty() && options->accession_lists.empty()) {
        *error = "Provide at least one accession via --accession or --accession-list";
        return false;
    }

    return true;
}

void PrintDownloadHelp() {
    std::cout << "Usage: OrthoPath download [options]\n"
              << "\nDownload genome sequences from NCBI using wget.\n"
              << "\nRequired options:\n"
              << "  --accession <GCF_xxx>     NCBI assembly accession (can be repeated)\n"
              << "  --accession-list <file>   File containing list of accessions (one per line)\n"
              << "\nOutput options:\n"
              << "  --output <dir>             Output directory (default: current directory)\n"
              << "\nSequence type options:\n"
              << "  --type <type>             Sequence type to download:\n"
              << "                              genomic - Genomic DNA (.fna.gz) [default]\n"
              << "                              protein - Protein sequences (.faa.gz)\n"
              << "                              gff     - Gene annotations (.gff.gz)\n"
              << "                              cds     - CDS sequences (.fna.gz)\n"
              << "                              rna     - RNA sequences (.fna.gz)\n"
              << "\nPerformance options:\n"
              << "  --threads <N>             Number of parallel downloads (default: 1)\n"
              << "  --retries <N>             Number of retry attempts (default: 3)\n"
              << "  --timeout <seconds>       Download timeout (default: 300)\n"
              << "\nOther options:\n"
              << "  --dry-run                 Show URLs without downloading\n"
              << "  --no-resume               Don't skip existing files\n"
              << "\nExamples:\n"
              << "  # Download single genome\n"
              << "  OrthoPath download --accession GCF_000001.405 --output ./genomes/\n"
              << "\n"
              << "  # Download from list file\n"
              << "  OrthoPath download --accession-list accessions.txt --output ./genomes/\n"
              << "\n"
              << "  # Parallel download\n"
              << "  OrthoPath download --accession-list accessions.txt --threads 8 -o ./genomes/\n";
}

}  // namespace kmer
