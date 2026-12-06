#pragma once

#include <cstdint>
#include <string>
#include <vector>

namespace kmer {

enum class SequenceType {
    Genomic,    // *_genomic.fna.gz
    Protein,     // *_protein.faa.gz
    GFF,        // *_genomic.gff.gz
    CDS,        // *_cds_from_genomic.fna.gz
    RNA,        // *_rna_from_genomic.fna.gz
};

struct SeqTypeInfo {
    const char* suffix;
    const char* extension;
    const char* description;
};

struct DownloadOptions {
    std::vector<std::string> accessions;
    std::vector<std::string> accession_lists;
    std::string output_dir = ".";
    SequenceType seq_type = SequenceType::Genomic;
    int threads = 1;
    bool dry_run = false;
    bool resume = true;
    int retries = 3;
    int timeout = 300;
};

struct DownloadResult {
    std::string accession;
    std::string output_path;
    bool success;
    std::string error_message;
    uint64_t file_size = 0;
};

struct DownloadStats {
    int total = 0;
    int success = 0;
    int failed = 0;
    int skipped = 0;
    uint64_t total_bytes = 0;
};

class Downloader {
public:
    explicit Downloader(DownloadOptions options);
    int Run();
    DownloadResult DownloadSingle(const std::string& accession);
    static std::string BuildFTPURL(const std::string& accession, SequenceType seq_type);
    static bool IsValidAccession(const std::string& accession);

    // Parse accession to get NCBI FTP path components
    static bool ParseAccession(const std::string& accession,
                               std::string* prefix,
                               std::string* middle,
                               std::string* suffix);

    // Resolve actual folder name (handles _ASM suffix variations)
    static std::string ResolveActualFolder(const std::string& prefix,
                                           const std::string& middle,
                                           const std::string& accession);

    // Get file extension for sequence type
    static std::string GetFileExtension(SequenceType seq_type);

    const DownloadStats& GetStats() const { return stats_; }

private:
    DownloadOptions options_;
    DownloadStats stats_;

    bool EnsureOutputDir();
    DownloadResult DownloadWithWget(const std::string& url, const std::string& output_path);
};

bool ParseDownloadArgs(const std::vector<std::string>& args, DownloadOptions* options, std::string* error);
void PrintDownloadHelp();

}  // namespace kmer
