#ifndef CBSNIFFER_SNIFFER_CORE_H
#define CBSNIFFER_SNIFFER_CORE_H

#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>

namespace cbsniffer {

// Constants matching cb_sniffer.py
constexpr int FLANK = 5;
constexpr int MIN_MARGIN = 3;
constexpr double UMI_CONSENSUS = 0.75;
constexpr int64_t MAX_PAD = 8000;
constexpr int64_t REPEAT_MARGIN = 100;
constexpr int SHORT_READ_MAX = 600;
constexpr int HOMOPOLYMER_WARN = 5;

constexpr uint16_t SKIP_FLAGS = BAM_FSECONDARY | BAM_FQCFAIL;              // 0x100 | 0x200
constexpr uint16_t ATAC_SKIP_FLAGS = SKIP_FLAGS | BAM_FDUP;                // 0x100 | 0x200 | 0x400

enum class VarKind : int {
    SNP = 0,
    MNP = 1,
    INS = 2,
    DEL = 3,
    COMPLEX = 4,
    NONE = 5
};

enum class ReadCall : int8_t {
    NONE = 0,
    REF = 1,
    ALT = 2,
    OTHER = 3,
    REALIGN = 4
};

struct VariantSpec {
    std::string chrm;
    int64_t start = 0;     // 1-based original start
    int64_t end = 0;       // 1-based original end
    std::string ref;       // original ref
    std::string alt;       // original alt
    std::string gene;
    std::string event;

    VarKind kind = VarKind::NONE;
    int64_t pos = 0;       // 1-based pileup position
    std::string var_ref;   // normalized ref uppercase ("" for ins)
    std::string var_alt;   // normalized alt uppercase ("" for del)
};

struct RefWindow {
    const faidx_t* fai = nullptr;
    std::string chrm;
    int64_t center_start = 0;
    int64_t center_end = 0;
    int64_t contig_end = 0;
    int64_t pad = 1000;
    int64_t start = 0;
    int64_t end = 0;
    std::string seq;

    RefWindow() = default;
    RefWindow(const faidx_t* fai_, const std::string& chrm_,
              int64_t start0, int64_t end0, int64_t pad_ = 1000);

    // For unit testing with an in-memory sequence
    static RefWindow from_string(int64_t start0, const std::string& seq_, int64_t contig_end_ = -1);

    void load(int64_t new_pad);
    bool widen();
    char base(int64_t i) const;
    std::string bases(int64_t i, int64_t n) const;
    bool cut_short(int64_t lo, int64_t hi, int64_t margin = 0) const;
};

// Alignment & repeat utilities (exposed for direct unit testing too)
std::pair<int64_t, std::string> left_align(int64_t p, std::string seq, const RefWindow& ref);
std::pair<int64_t, std::string> right_align(int64_t p, std::string seq, int64_t ref_len, const RefWindow& ref);
std::pair<int64_t, int64_t> complex_span(int64_t p, int64_t n, const std::string& seq, const RefWindow& ref);
bool mate_first_keeps(const std::string& name);
bool is_cram_file(const std::string& path);

struct UbRow {
    int32_t variant_idx;  // 1-based index into chunk
    std::string barcode;  // CB:UB (or CB:read_name in atac mode)
    int32_t ref_reads;
    int32_t alt_reads;
    int32_t total_reads;
};

struct ChunkResult {
    // 1-based triplet indices for Matrix::sparseMatrix (variants x barcodes)
    std::vector<int32_t> alt_i;
    std::vector<int32_t> alt_j;
    std::vector<int32_t> alt_x;

    std::vector<int32_t> ref_i;
    std::vector<int32_t> ref_j;
    std::vector<int32_t> ref_x;

    // Per-variant summary (length = n_variants in chunk)
    std::vector<int32_t> depth;
    std::vector<int32_t> alt_count;
    std::vector<double> vaf;
    std::vector<std::string> cb_barcodes;
    std::vector<std::string> ub_barcodes;

    // Optional per-UMI table
    std::vector<UbRow> ub_rows;

    // Collected warnings to emit in R
    std::vector<std::string> warnings;
};

ChunkResult count_variants_chunk(
    const std::string& bam_path,
    const std::string& ref_path,
    bool is_cram,
    const std::vector<VariantSpec>& variants,
    const std::vector<std::string>& barcodes,
    int mapq,
    int baseq,
    bool atac,
    const std::string& cell_tag,
    const std::string& umi_tag,
    bool return_ub,
    bool return_barcode_strings);

} // namespace cbsniffer

#endif // CBSNIFFER_SNIFFER_CORE_H
