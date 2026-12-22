#include "sw_align.h"

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <limits>

namespace cbsniffer {

namespace {

inline int base_score(char a, char b) {
    char ua = static_cast<char>(std::toupper(static_cast<unsigned char>(a)));
    char ub = static_cast<char>(std::toupper(static_cast<unsigned char>(b)));
    if (ua == 'N' || ub == 'N') {
        return 0;
    }
    return (ua == ub) ? SW_MATCH : SW_MISMATCH;
}

constexpr int NEG_INF = -1000000000;

} // namespace

int local_score(const std::string& q, const std::string& t) {
    const int m = static_cast<int>(q.size());
    const int n = static_cast<int>(t.size());
    if (m == 0 || n == 0) {
        return 0;
    }

    // Two-row Gotoh affine-gap local alignment: O(n) space.
    // H[j]: best local alignment ending at (i, j)
    // E[j]: best local alignment ending at (i, j) with a gap in t (advancing i)
    // F:    best local alignment ending at (i, j) with a gap in q (advancing j)
    std::vector<int> H(n + 1, 0);
    std::vector<int> E(n + 1, NEG_INF);
    int best = 0;

    for (int i = 1; i <= m; ++i) {
        char qi = q[i - 1];
        int h_diag = 0; // H[i-1, j-1]
        int f_val = NEG_INF;

        for (int j = 1; j <= n; ++j) {
            int h_up = H[j]; // H[i-1, j]
            int e_val = std::max(h_up - SW_OPEN_PENALTY, E[j] - SW_GAP_EXTEND);
            E[j] = e_val;

            f_val = std::max(H[j - 1] - SW_OPEN_PENALTY, f_val - SW_GAP_EXTEND);

            int diag = h_diag + base_score(qi, t[j - 1]);
            int h_cur = std::max({0, diag, e_val, f_val});

            h_diag = h_up;
            H[j] = h_cur;
            if (h_cur > best) {
                best = h_cur;
            }
        }
    }
    return best;
}

std::vector<AlignedBlock> local_align_blocks(const std::string& hap,
                                             const std::string& read) {
    const int m = static_cast<int>(hap.size());
    const int n = static_cast<int>(read.size());
    std::vector<AlignedBlock> blocks;
    if (m == 0 || n == 0) {
        return blocks;
    }

    const int cols = n + 1;
    // Traceback flags packed per cell (i, j):
    // bits 0-1: state for H: 0 = stop (0), 1 = diag, 2 = E (gap in read / up), 3 = F (gap in hap / left)
    // bit 2:    E came from E[i-1, j] (extend) rather than H[i-1, j] (open)
    // bit 3:    F came from F[i, j-1] (extend) rather than H[i, j-1] (open)
    std::vector<uint8_t> trace(static_cast<size_t>(m + 1) * static_cast<size_t>(cols), 0);
    std::vector<int> H(cols, 0);
    std::vector<int> E(cols, NEG_INF);

    int best_score = 0;
    int best_i = 0;
    int best_j = 0;

    for (int i = 1; i <= m; ++i) {
        char hi = hap[i - 1];
        int h_diag = 0;
        int f_val = NEG_INF;
        uint8_t* trow = trace.data() + static_cast<size_t>(i) * static_cast<size_t>(cols);

        for (int j = 1; j <= n; ++j) {
            int h_up = H[j];
            int e_open = h_up - SW_OPEN_PENALTY;
            int e_ext = E[j] - SW_GAP_EXTEND;
            int e_val;
            uint8_t flags = 0;
            if (e_ext >= e_open) {
                e_val = e_ext;
                flags |= 0x04;
            } else {
                e_val = e_open;
            }
            E[j] = e_val;

            int f_open = H[j - 1] - SW_OPEN_PENALTY;
            int f_ext = f_val - SW_GAP_EXTEND;
            if (f_ext >= f_open) {
                f_val = f_ext;
                flags |= 0x08;
            } else {
                f_val = f_open;
            }

            int diag = h_diag + base_score(hi, read[j - 1]);
            int h_cur = 0;
            uint8_t h_dir = 0;
            // Prefer diagonal over gaps on ties so gapless blocks are preserved.
            if (diag > h_cur) {
                h_cur = diag;
                h_dir = 1;
            }
            if (e_val > h_cur) {
                h_cur = e_val;
                h_dir = 2;
            }
            if (f_val > h_cur) {
                h_cur = f_val;
                h_dir = 3;
            }

            h_diag = h_up;
            H[j] = h_cur;
            trow[j] = static_cast<uint8_t>(flags | h_dir);

            if (h_cur > best_score) {
                best_score = h_cur;
                best_i = i;
                best_j = j;
            }
        }
    }

    if (best_score <= 0) {
        return blocks;
    }

    // Traceback from (best_i, best_j) in state 0 (H).
    // state: 0 = H, 1 = E (moving up in hap), 2 = F (moving left in read)
    int i = best_i;
    int j = best_j;
    int state = 0;
    bool in_block = false;
    int blk_hap_end = 0;
    int blk_read_end = 0;

    while (i > 0 && j > 0) {
        uint8_t cell = trace[static_cast<size_t>(i) * static_cast<size_t>(cols) + static_cast<size_t>(j)];
        if (state == 0) {
            uint8_t dir = cell & 0x03;
            if (dir == 0) {
                break;
            } else if (dir == 1) {
                if (!in_block) {
                    in_block = true;
                    blk_hap_end = i;
                    blk_read_end = j;
                }
                --i;
                --j;
            } else if (dir == 2) {
                if (in_block) {
                    blocks.push_back({i, blk_hap_end, j, blk_read_end});
                    in_block = false;
                }
                state = 1;
            } else {
                if (in_block) {
                    blocks.push_back({i, blk_hap_end, j, blk_read_end});
                    in_block = false;
                }
                state = 2;
            }
        } else if (state == 1) {
            bool ext = (cell & 0x04) != 0;
            --i;
            if (!ext) {
                state = 0;
            }
        } else {
            bool ext = (cell & 0x08) != 0;
            --j;
            if (!ext) {
                state = 0;
            }
        }
    }

    if (in_block) {
        blocks.push_back({i, blk_hap_end, j, blk_read_end});
    }
    std::reverse(blocks.begin(), blocks.end());
    return blocks;
}

bool differs_across(const std::string& read,
                    const std::string& hap,
                    int span_start,
                    int span_end,
                    int check_start,
                    int check_end) {
    auto blocks = local_align_blocks(hap, read);
    if (blocks.empty()) {
        return false;
    }
    if (blocks.front().hap_start > span_start || blocks.back().hap_end <= span_end) {
        return false;
    }
    for (const auto& blk : blocks) {
        if (blk.hap_start <= span_start && blk.hap_end > span_end) {
            for (int idx = check_start; idx < check_end; ++idx) {
                int r_idx = blk.read_start + idx - blk.hap_start;
                if (idx < 0 || idx >= static_cast<int>(hap.size()) ||
                    r_idx < 0 || r_idx >= static_cast<int>(read.size())) {
                    return true;
                }
                if (hap[idx] != read[r_idx]) {
                    return true;
                }
            }
            return false;
        }
    }
    return true; // span is split across blocks: a gap inside it
}

} // namespace cbsniffer
