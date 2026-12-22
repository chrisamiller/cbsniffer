#ifndef CBSNIFFER_SW_ALIGN_H
#define CBSNIFFER_SW_ALIGN_H

#include <string>
#include <utility>
#include <vector>

namespace cbsniffer {

// Realignment scoring parameters matching cb_sniffer.py (BWA-MEM defaults).
// A gap of k bases costs GAP_OPEN + k * GAP_EXTEND = 6 + k.
constexpr int SW_MATCH = 1;
constexpr int SW_MISMATCH = -4;
constexpr int SW_GAP_OPEN = 6;
constexpr int SW_GAP_EXTEND = 1;
constexpr int SW_OPEN_PENALTY = SW_GAP_OPEN + SW_GAP_EXTEND; // 7

struct AlignedBlock {
    int hap_start;
    int hap_end;
    int read_start;
    int read_end;
};

// Best local (Smith-Waterman, affine gap) alignment score of q and t.
// 'N' in either sequence matches any base with score 0.
int local_score(const std::string& q, const std::string& t);

// Extract gapless aligned blocks for the best local alignment of hap (target)
// and read (query).
std::vector<AlignedBlock> local_align_blocks(const std::string& hap,
                                             const std::string& read);

// Check whether a read that scored closer to `hap` is a third allele across
// [span_start, span_end] (inclusive indices in `hap`), verifying that any
// bases in [check_start, check_end) (half-open) match `hap` exactly.
bool differs_across(const std::string& read,
                    const std::string& hap,
                    int span_start,
                    int span_end,
                    int check_start,
                    int check_end);

} // namespace cbsniffer

#endif // CBSNIFFER_SW_ALIGN_H
