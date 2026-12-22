#include "sniffer_core.h"
#include "sw_align.h"

#include <Rcpp.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <memory>
#include <numeric>
#include <optional>
#include <sstream>
#include <unordered_map>
#include <unordered_set>

namespace cbsniffer {

namespace {

// RAII guards for HTSlib resources
struct HtsFileDeleter {
    void operator()(htsFile* fp) const { if (fp) hts_close(fp); }
};
struct SamHdrDeleter {
    void operator()(sam_hdr_t* h) const { if (h) sam_hdr_destroy(h); }
};
struct HtsIdxDeleter {
    void operator()(hts_idx_t* idx) const { if (idx) hts_idx_destroy(idx); }
};
struct HtsItrDeleter {
    void operator()(hts_itr_t* itr) const { if (itr) hts_itr_destroy(itr); }
};
struct BamDeleter {
    void operator()(bam1_t* b) const { if (b) bam_destroy1(b); }
};
struct FaiDeleter {
    void operator()(faidx_t* fai) const { if (fai) fai_destroy(fai); }
};

using HtsFilePtr = std::unique_ptr<htsFile, HtsFileDeleter>;
using SamHdrPtr = std::unique_ptr<sam_hdr_t, SamHdrDeleter>;
using HtsIdxPtr = std::unique_ptr<hts_idx_t, HtsIdxDeleter>;
using HtsItrPtr = std::unique_ptr<hts_itr_t, HtsItrDeleter>;
using BamPtr = std::unique_ptr<bam1_t, BamDeleter>;
using FaiPtr = std::unique_ptr<faidx_t, FaiDeleter>;

inline bool is_aligned_op(uint32_t op) {
    return op == BAM_CMATCH || op == BAM_CEQUAL || op == BAM_CDIFF;
}
inline bool is_query_only_op(uint32_t op) {
    return op == BAM_CINS || op == BAM_CSOFT_CLIP;
}
inline bool is_ref_only_op(uint32_t op) {
    return op == BAM_CDEL || op == BAM_CREF_SKIP;
}
inline bool is_no_step_op(uint32_t op) {
    return op == BAM_CHARD_CLIP || op == BAM_CPAD;
}

inline char bam_base_char(const uint8_t* seq, int32_t idx) {
    return seq_nt16_str[bam_seqi(seq, idx)];
}

inline bool bam_has_quals(const bam1_t* b) {
    if (b->core.l_qseq <= 0) return false;
    const uint8_t* q = bam_get_qual(b);
    return q[0] != 255;
}

inline bool has_low_qual(const bam1_t* b, int baseq) {
    if (baseq <= 0 || !bam_has_quals(b)) return false;
    const uint8_t* q = bam_get_qual(b);
    const int32_t n = b->core.l_qseq;
    for (int32_t i = 0; i < n; ++i) {
        if (q[i] < baseq) return true;
    }
    return false;
}

std::optional<std::string> get_tag_value(const bam1_t* b, const char tag[2]) {
    uint8_t* aux = bam_aux_get(b, tag);
    if (!aux) return std::nullopt;
    std::string val;
    char type = static_cast<char>(aux[0]);
    switch (type) {
        case 'Z':
        case 'H': {
            const char* s = bam_aux2Z(aux);
            if (!s) return std::nullopt;
            val = s;
            break;
        }
        case 'A': {
            char c = bam_aux2A(aux);
            val.assign(1, c);
            break;
        }
        case 'c': case 'C': case 's': case 'S': case 'i': case 'I': {
            int64_t v = bam_aux2i(aux);
            val = std::to_string(v);
            break;
        }
        case 'f': case 'd': {
            double v = bam_aux2f(aux);
            std::ostringstream oss;
            oss << v;
            val = oss.str();
            break;
        }
        default:
            return std::nullopt;
    }
    if (val.empty() || val == "-") {
        return std::nullopt;
    }
    return val;
}

// ============================================================================
// CigarCursor & MateOverlap (exact port of cb_sniffer.py / htslib sam.c)
// ============================================================================

struct CigarCursor {
    const uint32_t* cigar;
    uint32_t n_cigar;
    uint32_t ci = 0;
    int64_t icig = 0;
    int64_t iseq = 0;
    int64_t iref = 0;

    CigarCursor(const uint32_t* c, uint32_t n) : cigar(c), n_cigar(n) {}

    int set(int64_t offset) {
        if (offset < 0) return -1;
        ci = 0;
        icig = iseq = iref = 0;
        while (ci < n_cigar) {
            uint32_t op = bam_cigar_op(cigar[ci]);
            int64_t len = bam_cigar_oplen(cigar[ci]);
            if (is_aligned_op(op)) {
                offset -= len;
                if (offset < 0) {
                    icig = len + offset;
                    iseq += icig;
                    iref += icig;
                    return 0;
                }
                iseq += len;
                iref += len;
            } else if (is_query_only_op(op)) {
                iseq += len;
            } else if (is_ref_only_op(op)) {
                offset = std::max<int64_t>(offset - len, 0);
                iref += len;
            } else if (!is_no_step_op(op)) {
                return -2;
            }
            ++ci;
            icig = 0;
        }
        iseq = -1;
        return -1;
    }

    int next() {
        while (ci < n_cigar) {
            uint32_t op = bam_cigar_op(cigar[ci]);
            int64_t len = bam_cigar_oplen(cigar[ci]);
            if (is_aligned_op(op)) {
                if (icig < len - 1) {
                    ++iseq;
                    ++icig;
                    ++iref;
                    return 0;
                }
            } else if (is_ref_only_op(op)) {
                iref += len;
            } else if (is_query_only_op(op)) {
                iseq += len;
            } else if (!is_no_step_op(op)) {
                return -2;
            }
            ++ci;
            icig = -1;
        }
        iseq = iref = -1;
        return -1;
    }

    bool after_deletion() const {
        return ci > 0 && bam_cigar_op(cigar[ci - 1]) == BAM_CDEL;
    }
};

inline bool mate_pairable(const bam1_t* b) {
    uint16_t f = b->core.flag;
    if ((f & BAM_FMUNMAP) || !(f & BAM_FPROPER_PAIR)) {
        return false;
    }
    if (b->core.mtid >= 0 && b->core.tid != b->core.mtid) {
        return false;
    }
    hts_pos_t end = bam_endpos(b);
    return !(std::llabs(static_cast<long long>(b->core.isize)) >= 2LL * b->core.l_qseq &&
             b->core.mpos >= end);
}

inline bool mate_waits(const bam1_t* b) {
    hts_pos_t mpos = b->core.mpos;
    return mpos >= b->core.pos || ((b->core.flag & BAM_FPAIRED) && mpos == -1);
}

inline bool cigar_has_gap_in_range(const bam1_t* b, int64_t lo, int64_t hi) {
    const uint32_t* cigar = bam_get_cigar(b);
    const uint32_t n_cigar = b->core.n_cigar;
    int64_t ref_pos = b->core.pos;
    for (uint32_t k = 0; k < n_cigar; ++k) {
        if (ref_pos > hi) return false;
        uint32_t op = bam_cigar_op(cigar[k]);
        int64_t len = bam_cigar_oplen(cigar[k]);
        if (is_ref_only_op(op)) {
            if (ref_pos + len > lo) return true;
            ref_pos += len;
        } else if (is_aligned_op(op)) {
            ref_pos += len;
        }
    }
    return false;
}

inline std::pair<int, int> resolve_overlap_qual(bool same, int qa, int qb, bool a_wins_ties) {
    if (same) {
        int q = std::min(qa + qb, 200);
        return a_wins_ties ? std::make_pair(q, 0) : std::make_pair(0, q);
    }
    if (qa > qb) return {static_cast<int>(0.8 * qa), 0};
    if (qa < qb) return {0, static_cast<int>(0.8 * qb)};
    return a_wins_ties
        ? std::make_pair(static_cast<int>(0.8 * qa), 0)
        : std::make_pair(0, static_cast<int>(0.8 * qb));
}

inline int full_qual_at(const bam1_t* b, int64_t qi) {
    if (!bam_has_quals(b)) return 255;
    return static_cast<int>(bam_get_qual(b)[qi]);
}

void site_index(const bam1_t* b, int64_t start0, int n_bases, std::vector<int32_t>& out) {
    out.assign(n_bases, -1);
    const int64_t end0 = start0 + n_bases;
    const uint32_t* cigar = bam_get_cigar(b);
    const uint32_t n_cigar = b->core.n_cigar;
    int64_t ref_pos = b->core.pos;
    int32_t query_pos = 0;
    for (uint32_t k = 0; k < n_cigar; ++k) {
        if (ref_pos >= end0) break;
        uint32_t op = bam_cigar_op(cigar[k]);
        int64_t len = bam_cigar_oplen(cigar[k]);
        if (is_aligned_op(op)) {
            int64_t lo = std::max(ref_pos, start0);
            int64_t hi = std::min(ref_pos + len, end0);
            for (int64_t pos = lo; pos < hi; ++pos) {
                out[static_cast<size_t>(pos - start0)] = query_pos + static_cast<int32_t>(pos - ref_pos);
            }
            ref_pos += len;
            query_pos += static_cast<int32_t>(len);
        } else if (is_query_only_op(op)) {
            query_pos += static_cast<int32_t>(len);
        } else if (is_ref_only_op(op)) {
            ref_pos += len;
        }
    }
}

void site_quals(const bam1_t* b, const std::vector<int32_t>& idx, std::vector<int>& out) {
    const size_t n = idx.size();
    out.resize(n);
    bool has_q = bam_has_quals(b);
    const uint8_t* q = has_q ? bam_get_qual(b) : nullptr;
    for (size_t i = 0; i < n; ++i) {
        if (idx[i] < 0) {
            out[i] = -1;
        } else {
            out[i] = has_q ? static_cast<int>(q[idx[i]]) : 255;
        }
    }
}

struct MateRead {
    BamPtr owned_bam;           // non-null if stored in waiting map
    const bam1_t* bam = nullptr;
    bool kept = false;
    int32_t cb_idx = -1;
    std::string ub;
    std::vector<int32_t> idx;
    std::vector<int> quals;
};

void tweak_overlap_walk(MateRead& mate_a, MateRead& mate_b,
                        int64_t start0, int n_bases, bool a_wins_ties) {
    const bam1_t* a = mate_a.bam;
    const bam1_t* b = mate_b.bam;
    if (a->core.l_qseq <= 0 || b->core.l_qseq <= 0) return;

    const int64_t a_start = a->core.pos;
    const int64_t b_start = b->core.pos;
    const uint8_t* a_seq = bam_get_seq(a);
    const uint8_t* b_seq = bam_get_seq(b);
    const int64_t a_len = a->core.l_qseq;
    const int64_t b_len = b->core.l_qseq;
    const int64_t last_base = start0 + n_bases - 1;

    std::unordered_map<int64_t, int> a_quals;
    std::unordered_map<int64_t, int> b_quals;
    for (size_t i = 0; i < mate_a.idx.size(); ++i) {
        if (mate_a.idx[i] >= 0) a_quals[mate_a.idx[i]] = mate_a.quals[i];
    }
    for (size_t i = 0; i < mate_b.idx.size(); ++i) {
        if (mate_b.idx[i] >= 0) b_quals[mate_b.idx[i]] = mate_b.quals[i];
    }

    auto lowered = [](int qual, bool keeps) -> int {
        return keeps ? static_cast<int>(0.8 * qual) : 0;
    };

    CigarCursor cur_a(bam_get_cigar(a), a->core.n_cigar);
    CigarCursor cur_b(bam_get_cigar(b), b->core.n_cigar);
    int64_t next_ref = b_start;
    int a_status = cur_a.set(next_ref - a_start);
    if (a_status < 0) return;
    int b_status = cur_b.set(0);
    if (b_status < 0) return;

    while (true) {
        while (a_status >= 0 && cur_a.iref >= 0 && cur_a.iref < next_ref - a_start) {
            a_status = cur_a.next();
        }
        if (a_status < 0) break;
        while (b_status >= 0 && cur_b.iref >= 0 && cur_b.iref < next_ref - b_start) {
            b_status = cur_b.next();
        }
        if (b_status < 0) break;

        int64_t a_ref = cur_a.iref + a_start;
        int64_t b_ref = cur_b.iref + b_start;
        if (std::min(a_ref, b_ref) > last_base) break;
        next_ref = std::max({next_ref, a_ref, b_ref}) + 1;

        if (a_ref != b_ref) {
            if (a_ref < b_ref && cur_b.after_deletion()) {
                while (true) {
                    auto it = a_quals.find(cur_a.iseq);
                    if (it != a_quals.end()) {
                        it->second = lowered(it->second, a_wins_ties);
                    }
                    a_status = cur_a.next();
                    if (a_status < 0 || cur_a.iref + a_start >= b_ref) break;
                }
                if (a_status < 0) break;
            } else if (cur_a.after_deletion()) {
                while (true) {
                    auto it = b_quals.find(cur_b.iseq);
                    if (it != b_quals.end()) {
                        it->second = lowered(it->second, !a_wins_ties);
                    }
                    b_status = cur_b.next();
                    if (b_status < 0 || cur_b.iref + b_start >= a_ref) break;
                }
                if (b_status < 0) break;
            } else {
                continue;
            }
        }
        if (cur_a.iseq >= a_len || cur_b.iseq >= b_len) break;

        int64_t a_qi = cur_a.iseq;
        int64_t b_qi = cur_b.iseq;
        auto it_a = a_quals.find(a_qi);
        auto it_b = b_quals.find(b_qi);
        if (it_a != a_quals.end() || it_b != b_quals.end()) {
            int qa = (it_a != a_quals.end()) ? it_a->second : full_qual_at(a, a_qi);
            int qb = (it_b != b_quals.end()) ? it_b->second : full_qual_at(b, b_qi);
            bool same = bam_base_char(a_seq, static_cast<int32_t>(a_qi)) ==
                        bam_base_char(b_seq, static_cast<int32_t>(b_qi));
            auto [new_qa, new_qb] = resolve_overlap_qual(same, qa, qb, a_wins_ties);
            if (it_a != a_quals.end()) it_a->second = new_qa;
            if (it_b != b_quals.end()) it_b->second = new_qb;
        }
    }

    for (size_t i = 0; i < mate_a.idx.size(); ++i) {
        mate_a.quals[i] = (mate_a.idx[i] < 0) ? -1 : a_quals[mate_a.idx[i]];
    }
    for (size_t i = 0; i < mate_b.idx.size(); ++i) {
        mate_b.quals[i] = (mate_b.idx[i] < 0) ? -1 : b_quals[mate_b.idx[i]];
    }
}

void tweak_mate_overlap(MateRead& mate_a, MateRead& mate_b, int64_t start0, int n_bases) {
    bool a_counted = mate_a.kept && std::any_of(mate_a.idx.begin(), mate_a.idx.end(),
                                                [](int32_t i) { return i >= 0; });
    bool b_counted = mate_b.kept && std::any_of(mate_b.idx.begin(), mate_b.idx.end(),
                                                [](int32_t i) { return i >= 0; });
    if (!a_counted && !b_counted) return;

    const bam1_t* a = mate_a.bam;
    const bam1_t* b = mate_b.bam;
    if (a->core.l_qseq <= 0 || b->core.l_qseq <= 0) return;

    bool a_wins_ties = mate_first_keeps(bam_get_qname(a));
    int64_t overlap_start = b->core.pos;
    int64_t last_base = start0 + n_bases - 1;
    bool gapped = cigar_has_gap_in_range(a, overlap_start, last_base) ||
                  cigar_has_gap_in_range(b, overlap_start, last_base);
    if (!gapped) {
        if (b->core.pos >= bam_endpos(a)) return;
        const uint8_t* a_seq = bam_get_seq(a);
        const uint8_t* b_seq = bam_get_seq(b);
        for (int i = 0; i < n_bases; ++i) {
            int32_t a_qi = mate_a.idx[i];
            int32_t b_qi = mate_b.idx[i];
            if (a_qi >= 0 && b_qi >= 0) {
                bool same = bam_base_char(a_seq, a_qi) == bam_base_char(b_seq, b_qi);
                auto [new_qa, new_qb] = resolve_overlap_qual(same, mate_a.quals[i], mate_b.quals[i], a_wins_ties);
                mate_a.quals[i] = new_qa;
                mate_b.quals[i] = new_qb;
            }
        }
        return;
    }
    tweak_overlap_walk(mate_a, mate_b, start0, n_bases, a_wins_ties);
}

// ============================================================================
// Indel / Complex calling & Haplotypes realignment
// ============================================================================

struct CigarRun {
    int64_t start;
    int64_t end;
    bool clip_before;
    bool clip_after;
};

struct ReadIndel {
    int64_t ref_pos;
    std::string seq;
    int64_t ref_len;
};

ReadCall indel_allele(const bam1_t* b,
                      int64_t lo,
                      int64_t hi,
                      int64_t var_pos,
                      const std::string& var_seq,
                      int64_t var_ref_len,
                      const RefWindow& ref,
                      int baseq) {
    if (b->core.l_qseq <= 0) return ReadCall::NONE;
    const uint8_t* seq = bam_get_seq(b);
    bool check_q = has_low_qual(b, baseq);
    const uint8_t* quals = check_q ? bam_get_qual(b) : nullptr;

    const int64_t flank_lo = lo - FLANK;
    const int64_t flank_hi = hi + FLANK;

    std::vector<CigarRun> runs;
    bool in_run = false;
    int64_t run_start = 0;
    bool run_clip_before = false;
    bool after_clip = false;
    bool untrusted = false;
    std::vector<ReadIndel> indels;

    const uint32_t* cigar = bam_get_cigar(b);
    const uint32_t n_cigar = b->core.n_cigar;
    int64_t ref_pos = b->core.pos;
    int32_t query_pos = 0;

    for (uint32_t k = 0; k < n_cigar; ++k) {
        uint32_t op = bam_cigar_op(cigar[k]);
        int64_t len = bam_cigar_oplen(cigar[k]);

        if ((is_aligned_op(op) || op == BAM_CDEL) && !in_run) {
            in_run = true;
            run_start = ref_pos;
            run_clip_before = after_clip;
        }

        if (is_aligned_op(op)) {
            int64_t p_start = std::max(ref_pos, flank_lo);
            int64_t p_end = std::min(ref_pos + len, flank_hi + 1);
            for (int64_t pos = p_start; pos < p_end; ++pos) {
                int32_t qi = query_pos + static_cast<int32_t>(pos - ref_pos);
                char rb = ref.base(pos);
                if (rb == '\0' || bam_base_char(seq, qi) != rb ||
                    (check_q && quals[qi] < baseq)) {
                    untrusted = true;
                }
            }
            ref_pos += len;
            query_pos += static_cast<int32_t>(len);
        } else if (op == BAM_CINS) {
            if (flank_lo < ref_pos && ref_pos <= flank_hi) {
                if (check_q) {
                    for (int32_t j = 0; j < len; ++j) {
                        if (quals[query_pos + j] < baseq) {
                            untrusted = true;
                            break;
                        }
                    }
                }
                std::string ins_seq;
                ins_seq.reserve(static_cast<size_t>(len));
                for (int32_t j = 0; j < len; ++j) {
                    ins_seq.push_back(bam_base_char(seq, query_pos + j));
                }
                indels.push_back({ref_pos, std::move(ins_seq), 0});
            }
            query_pos += static_cast<int32_t>(len);
        } else if (op == BAM_CDEL) {
            if (ref_pos <= flank_hi && ref_pos + len > flank_lo) {
                indels.push_back({ref_pos, ref.bases(ref_pos, len), len});
            }
            ref_pos += len;
        } else if (op == BAM_CREF_SKIP || op == BAM_CSOFT_CLIP || op == BAM_CHARD_CLIP) {
            if (op == BAM_CREF_SKIP && ref_pos <= hi && ref_pos + len > lo) {
                return ReadCall::NONE; // spliced across the repeat
            }
            if (in_run) {
                runs.push_back({run_start, ref_pos, run_clip_before, true});
                in_run = false;
            }
            after_clip = true;
            if (op == BAM_CREF_SKIP) {
                ref_pos += len;
            } else if (op == BAM_CSOFT_CLIP) {
                query_pos += static_cast<int32_t>(len);
            }
        }
    }

    if (in_run) {
        runs.push_back({run_start, bam_endpos(b), run_clip_before, false});
    }

    bool covered = false;
    for (const auto& r : runs) {
        if (r.start <= (r.clip_before ? flank_lo : lo) &&
            r.end > (r.clip_after ? flank_hi : hi)) {
            covered = true;
            break;
        }
    }

    if (!covered || untrusted || indels.size() > 1) {
        return ReadCall::REALIGN;
    }
    if (indels.empty()) {
        return ReadCall::REF;
    }

    const auto& ind = indels[0];
    bool in_repeat = (ind.ref_len > 0)
        ? (ind.ref_pos <= hi && ind.ref_pos + ind.ref_len > lo)
        : (lo < ind.ref_pos && ind.ref_pos <= hi);
    if (!in_repeat) {
        return ReadCall::REALIGN;
    }
    if (ind.ref_len != var_ref_len || ind.seq.size() != var_seq.size()) {
        return ReadCall::NONE;
    }
    auto aligned = left_align(ind.ref_pos, ind.seq, ref);
    return (aligned.first == var_pos && aligned.second == var_seq)
        ? ReadCall::ALT
        : ReadCall::NONE;
}

class Haplotypes {
public:
    int64_t pos;
    int64_t ref_len;
    std::string ins;
    int64_t lo;
    int64_t hi;
    int64_t trim;
    int64_t band;
    int64_t start;
    int64_t end;
    std::string ref_seq;
    std::string alt_seq;

    // Exact memoization cache: avoids redundant SW on identical PCR duplicate windows
    std::unordered_map<std::string, ReadCall> cache;

    Haplotypes(const RefWindow& ref, int64_t pos_, int64_t ref_len_,
               std::string ins_, int64_t lo_, int64_t hi_)
        : pos(pos_), ref_len(ref_len_), ins(std::move(ins_)), lo(lo_), hi(hi_) {
        int64_t sz = std::max<int64_t>(ref_len, static_cast<int64_t>(ins.size()));
        trim = sz + 20;
        band = sz + 10;
        int64_t pad = trim + band + 10;
        start = std::max(ref.start, lo - pad);
        end = std::min(ref.end, hi + 1 + pad);
        ref_seq = ref.bases(start, end - start);
        alt_seq = ref.bases(start, pos - start) + ins +
                  ref.bases(pos + ref_len, end - pos - ref_len);
    }

    int64_t alt_index(int64_t ref_pos) const {
        if (ref_pos < pos) return ref_pos - start;
        if (ref_pos >= pos + ref_len) {
            return ref_pos - start - ref_len + static_cast<int64_t>(ins.size());
        }
        return pos - start;
    }

    ReadCall allele(const bam1_t* b, int baseq) {
        if (b->core.l_qseq <= 0) return ReadCall::NONE;
        const uint8_t* seq = bam_get_seq(b);
        const uint32_t* cigar = bam_get_cigar(b);
        const uint32_t n_cigar = b->core.n_cigar;

        struct SegPoint { int32_t qi; int64_t rp; };
        std::vector<std::vector<SegPoint>> segments(1);
        bool seen_aligned = false;
        int64_t ref_pos = b->core.pos;
        int32_t query_pos = 0;

        for (uint32_t k = 0; k < n_cigar; ++k) {
            uint32_t op = bam_cigar_op(cigar[k]);
            int64_t len = bam_cigar_oplen(cigar[k]);
            if (is_aligned_op(op)) {
                auto& seg = segments.back();
                seg.reserve(seg.size() + static_cast<size_t>(len));
                for (int64_t i = 0; i < len; ++i) {
                    seg.push_back({query_pos + static_cast<int32_t>(i), ref_pos + i});
                }
                seen_aligned = true;
                ref_pos += len;
                query_pos += static_cast<int32_t>(len);
            } else if (op == BAM_CINS) {
                auto& seg = segments.back();
                seg.reserve(seg.size() + static_cast<size_t>(len));
                for (int64_t i = 0; i < len; ++i) {
                    seg.push_back({query_pos + static_cast<int32_t>(i), ref_pos});
                }
                query_pos += static_cast<int32_t>(len);
            } else if (op == BAM_CREF_SKIP) {
                segments.emplace_back();
                ref_pos += len;
            } else if (op == BAM_CSOFT_CLIP) {
                int64_t clip_start = seen_aligned ? ref_pos : (ref_pos - len);
                auto& seg = segments.back();
                seg.reserve(seg.size() + static_cast<size_t>(len));
                for (int64_t i = 0; i < len; ++i) {
                    seg.push_back({query_pos + static_cast<int32_t>(i), clip_start + i});
                }
                query_pos += static_cast<int32_t>(len);
            } else if (op == BAM_CDEL) {
                ref_pos += len;
            }
        }

        int near_idx = -1;
        int near_count = 0;
        for (size_t s = 0; s < segments.size(); ++s) {
            const auto& seg = segments[s];
            if (!seg.empty() && seg.front().rp <= hi && seg.back().rp >= lo) {
                near_idx = static_cast<int>(s);
                ++near_count;
            }
        }
        if (near_count != 1) return ReadCall::NONE;

        const auto& seg = segments[near_idx];
        bool has_kept = false;
        int32_t first_qi = 0, last_qi = 0;
        int64_t first_rp = 0, last_rp = 0;
        for (const auto& pt : seg) {
            if (pt.rp >= lo - trim && pt.rp <= hi + trim) {
                if (!has_kept) {
                    has_kept = true;
                    first_qi = pt.qi;
                    first_rp = pt.rp;
                }
                last_qi = pt.qi;
                last_rp = pt.rp;
            }
        }
        if (!has_kept) return ReadCall::NONE;

        int32_t part_start = first_qi;
        int32_t part_end = last_qi + 1;
        std::string read_part;
        read_part.reserve(static_cast<size_t>(part_end - part_start));
        bool mask_q = has_low_qual(b, baseq);
        const uint8_t* quals = mask_q ? bam_get_qual(b) : nullptr;
        for (int32_t qi = part_start; qi < part_end; ++qi) {
            if (mask_q && quals[qi] < baseq) {
                read_part.push_back('N');
            } else {
                read_part.push_back(bam_base_char(seq, qi));
            }
        }

        int64_t win_start = std::max(start, std::min(first_rp, lo + 1) - band);
        int64_t win_end = std::min(end - 1, std::max(last_rp, hi) + band);

        // Cache key includes exact window bounds + masked read_part -> 100% exact
        std::string key;
        key.reserve(read_part.size() + 32);
        key.append(std::to_string(win_start));
        key.push_back(':');
        key.append(std::to_string(win_end));
        key.push_back(':');
        key.append(read_part);
        auto it = cache.find(key);
        if (it != cache.end()) {
            return it->second;
        }

        int64_t alt_s = alt_index(win_start);
        int64_t alt_e = alt_index(win_end);
        std::string alt_window = (alt_e >= alt_s && alt_s >= 0 &&
                                  alt_e < static_cast<int64_t>(alt_seq.size()))
            ? alt_seq.substr(static_cast<size_t>(alt_s), static_cast<size_t>(alt_e - alt_s + 1))
            : std::string();

        int64_t ref_s = win_start - start;
        int64_t ref_e = win_end - start;
        std::string ref_window = (ref_e >= ref_s && ref_s >= 0 &&
                                  ref_e < static_cast<int64_t>(ref_seq.size()))
            ? ref_seq.substr(static_cast<size_t>(ref_s), static_cast<size_t>(ref_e - ref_s + 1))
            : std::string();

        int margin = local_score(read_part, alt_window) - local_score(read_part, ref_window);
        ReadCall res = ReadCall::NONE;

        if (margin >= MIN_MARGIN) {
            int lo_at = static_cast<int>(alt_index(lo) - alt_s);
            int hi_at = static_cast<int>(alt_index(hi) - alt_s);
            int check_s = 0, check_e = 0;
            if (ins.empty()) {
                check_s = check_e = 0;
            } else if (ref_len > 0) {
                int ins_at = static_cast<int>(pos - start - alt_s);
                check_s = ins_at;
                check_e = ins_at + static_cast<int>(ins.size());
            } else {
                check_s = lo_at + 1;
                check_e = hi_at;
            }
            bool third = differs_across(read_part, alt_window, lo_at, hi_at, check_s, check_e);
            res = third ? ReadCall::OTHER : ReadCall::ALT;
        } else if (margin <= -MIN_MARGIN) {
            int replaced_at = static_cast<int>(pos - win_start);
            int check_s = 0, check_e = 0;
            if (ref_len > 0 && !ins.empty()) {
                check_s = replaced_at;
                check_e = replaced_at + static_cast<int>(ref_len);
            }
            bool third = differs_across(read_part, ref_window,
                                        static_cast<int>(lo - win_start),
                                        static_cast<int>(hi - win_start),
                                        check_s, check_e);
            res = third ? ReadCall::OTHER : ReadCall::REF;
        }

        if (cache.size() < 4096) {
            cache.emplace(std::move(key), res);
        }
        return res;
    }
};

// ============================================================================
// Per-variant read call collector & UMI consensus
// ============================================================================

struct RawCall {
    int rank;       // 0 = primary, 1 = supplementary
    int32_t cb_idx;
    std::string ub; // UMI string or qname in atac mode
    ReadCall allele;
};

struct ReadOnceCollector {
    // Key: (qname, flag & 0xC0) -> index in calls
    std::unordered_map<std::string, size_t> seen;
    std::vector<RawCall> calls;

    void add(const bam1_t* b, int32_t cb_idx, const std::string& ub, ReadCall allele) {
        std::string key;
        const char* qn = bam_get_qname(b);
        key.reserve(std::strlen(qn) + 2);
        key.append(qn);
        key.push_back('\x1f');
        key.push_back(static_cast<char>((b->core.flag & 0xC0) >> 6));

        int rank = (b->core.flag & BAM_FSUPPLEMENTARY) ? 1 : 0;
        auto it = seen.find(key);
        if (it == seen.end()) {
            seen.emplace(std::move(key), calls.size());
            calls.push_back({rank, cb_idx, ub, allele});
        } else if (rank < calls[it->second].rank) {
            calls[it->second] = {rank, cb_idx, ub, allele};
        }
    }
};

ReadCall call_snp_read(const VariantSpec& var,
                       const bam1_t* b,
                       int baseq,
                       const std::vector<int32_t>& idx,
                       const std::vector<int>& quals) {
    const size_t n = var.var_alt.size();
    if (idx.empty() || idx[0] < 0) return ReadCall::NONE;
    int32_t q0 = idx[0];
    for (size_t i = 1; i < n; ++i) {
        if (idx[i] != q0 + static_cast<int32_t>(i)) return ReadCall::NONE;
    }
    if (b->core.l_qseq <= 0 || q0 + static_cast<int32_t>(n) > b->core.l_qseq) {
        return ReadCall::NONE;
    }
    int min_q = quals[0];
    for (size_t i = 1; i < n; ++i) {
        if (quals[i] < min_q) min_q = quals[i];
    }
    if (min_q < baseq) return ReadCall::NONE;

    const uint8_t* seq = bam_get_seq(b);
    bool is_ref = true;
    bool is_alt = true;
    for (size_t i = 0; i < n; ++i) {
        char base = bam_base_char(seq, q0 + static_cast<int32_t>(i));
        if (base != var.var_ref[i]) is_ref = false;
        if (base != var.var_alt[i]) is_alt = false;
    }
    if (is_ref) return ReadCall::REF;
    if (is_alt) return ReadCall::ALT;
    return ReadCall::NONE;
}

struct SnpSiteState {
    size_t orig_idx;
    const VariantSpec* var;
    int64_t p0;
    int n_bases;
    std::unordered_map<std::string, MateRead> waiting;
    ReadOnceCollector collector;

    SnpSiteState(size_t oi, const VariantSpec* v)
        : orig_idx(oi), var(v), p0(v->pos - 1),
          n_bases(static_cast<int>(v->var_ref.size())) {}

    void process_read(const bam1_t* b,
                      bool kept,
                      int32_t cb_idx,
                      const std::string& ub,
                      int baseq,
                      bool ignore_overlaps) {
        bool pair = ignore_overlaps && mate_pairable(b);
        if (!kept && !pair) return;

        std::vector<int32_t> idx;
        site_index(b, p0, n_bases, idx);

        if (!pair) {
            std::vector<int> quals;
            site_quals(b, idx, quals);
            ReadCall c = call_snp_read(*var, b, baseq, idx, quals);
            if (c == ReadCall::REF || c == ReadCall::ALT) {
                collector.add(b, cb_idx, ub, c);
            }
            return;
        }

        MateRead cur;
        cur.bam = b;
        cur.kept = kept;
        cur.cb_idx = cb_idx;
        cur.ub = ub;
        cur.idx = std::move(idx);
        site_quals(b, cur.idx, cur.quals);

        std::string qname(bam_get_qname(b));
        auto it = waiting.find(qname);
        if (it != waiting.end()) {
            MateRead first = std::move(it->second);
            waiting.erase(it);
            tweak_mate_overlap(first, cur, p0, n_bases);
            if (first.kept) {
                ReadCall c = call_snp_read(*var, first.bam, baseq, first.idx, first.quals);
                if (c == ReadCall::REF || c == ReadCall::ALT) {
                    collector.add(first.bam, first.cb_idx, first.ub, c);
                }
            }
            if (cur.kept) {
                ReadCall c = call_snp_read(*var, cur.bam, baseq, cur.idx, cur.quals);
                if (c == ReadCall::REF || c == ReadCall::ALT) {
                    collector.add(cur.bam, cur.cb_idx, cur.ub, c);
                }
            }
        } else if (mate_waits(b)) {
            cur.owned_bam.reset(bam_dup1(b));
            cur.bam = cur.owned_bam.get();
            waiting.emplace(std::move(qname), std::move(cur));
        } else if (kept) {
            ReadCall c = call_snp_read(*var, b, baseq, cur.idx, cur.quals);
            if (c == ReadCall::REF || c == ReadCall::ALT) {
                collector.add(b, cb_idx, ub, c);
            }
        }
    }

    void finish(int baseq) {
        for (auto& kv : waiting) {
            auto& m = kv.second;
            if (m.kept) {
                ReadCall c = call_snp_read(*var, m.bam, baseq, m.idx, m.quals);
                if (c == ReadCall::REF || c == ReadCall::ALT) {
                    collector.add(m.bam, m.cb_idx, m.ub, c);
                }
            }
        }
        waiting.clear();
    }
};

struct VariantSummary {
    int32_t depth = 0;
    int32_t alt_count = 0;
    double vaf = 0.0;
    std::string cb_barcodes;
    std::string ub_barcodes;
    // (col_1based, ref_umis, alt_umis) sorted by col_1based
    std::vector<std::tuple<int32_t, int32_t, int32_t>> cell_counts;
    std::vector<UbRow> ub_rows;
};

VariantSummary summarize_variant(size_t orig_idx,
                                 const ReadOnceCollector& collector,
                                 const std::vector<std::string>& barcodes,
                                 bool return_ub,
                                 bool return_barcode_strings) {
    VariantSummary out;
    if (collector.calls.empty()) {
        return out;
    }

    // Group by (cb_idx, ub) -> (ref_reads, alt_reads)
    struct UmiKey {
        int32_t cb_idx;
        std::string ub;
        bool operator==(const UmiKey& o) const {
            return cb_idx == o.cb_idx && ub == o.ub;
        }
    };
    struct UmiKeyHash {
        size_t operator()(const UmiKey& k) const {
            size_t h1 = std::hash<int32_t>{}(k.cb_idx);
            size_t h2 = std::hash<std::string>{}(k.ub);
            return h1 ^ (h2 + 0x9e3779b9 + (h1 << 6) + (h1 >> 2));
        }
    };

    std::unordered_map<UmiKey, std::pair<int32_t, int32_t>, UmiKeyHash> umi_counts;
    umi_counts.reserve(collector.calls.size());
    for (const auto& c : collector.calls) {
        auto& cnt = umi_counts[{c.cb_idx, c.ub}];
        if (c.allele == ReadCall::REF) {
            ++cnt.first;
        } else if (c.allele == ReadCall::ALT) {
            ++cnt.second;
        }
    }

    // Collect passing UMIs; sort by "CB:UB" string if return_ub or return_barcode_strings
    struct PassingUmi {
        int32_t cb_idx;
        std::string ub;
        int32_t ref_reads;
        int32_t alt_reads;
        int32_t un1ref;
        int32_t un1alt;
    };
    std::vector<PassingUmi> passing;
    passing.reserve(umi_counts.size());

    std::unordered_map<int32_t, std::pair<int32_t, int32_t>> cb_totals;
    for (const auto& kv : umi_counts) {
        int32_t unref = kv.second.first;
        int32_t unalt = kv.second.second;
        int32_t utotl = unref + unalt;
        int32_t un1ref = 0, un1alt = 0;
        if (unref > 0 && unalt > 0) {
            double frac_alt = static_cast<double>(unalt) / static_cast<double>(utotl);
            if (frac_alt >= UMI_CONSENSUS) {
                un1ref = 0;
                un1alt = 1;
            } else if (frac_alt <= 1.0 - UMI_CONSENSUS) {
                un1ref = 1;
                un1alt = 0;
            } else {
                continue; // no consensus: dropped everywhere
            }
        } else {
            un1ref = (unref > 0) ? 1 : 0;
            un1alt = (unalt > 0) ? 1 : 0;
        }

        auto& cbt = cb_totals[kv.first.cb_idx];
        cbt.first += un1ref;
        cbt.second += un1alt;

        if (return_ub || (return_barcode_strings && un1alt > 0)) {
            passing.push_back({kv.first.cb_idx, kv.first.ub, unref, unalt, un1ref, un1alt});
        }
    }

    if (return_ub || return_barcode_strings) {
        std::sort(passing.begin(), passing.end(), [&](const PassingUmi& a, const PassingUmi& b) {
            if (a.cb_idx != b.cb_idx) {
                return barcodes[a.cb_idx] < barcodes[b.cb_idx];
            }
            return a.ub < b.ub;
        });
        for (const auto& p : passing) {
            std::string full_tag = barcodes[p.cb_idx] + ":" + p.ub;
            if (return_barcode_strings && p.un1alt > 0) {
                if (!out.ub_barcodes.empty()) out.ub_barcodes.push_back(',');
                out.ub_barcodes.append(full_tag);
            }
            if (return_ub) {
                out.ub_rows.push_back({
                    static_cast<int32_t>(orig_idx + 1),
                    std::move(full_tag),
                    p.ref_reads,
                    p.alt_reads,
                    p.ref_reads + p.alt_reads
                });
            }
        }
    }

    // Aggregate per-CB counts and variant totals
    std::vector<std::tuple<int32_t, int32_t, int32_t>> cb_list;
    cb_list.reserve(cb_totals.size());
    std::vector<std::string> alt_cbs;
    for (const auto& kv : cb_totals) {
        int32_t cb_idx = kv.first;
        int32_t r = kv.second.first;
        int32_t a = kv.second.second;
        out.alt_count += a;
        out.depth += (r + a);
        cb_list.emplace_back(cb_idx + 1, r, a);
        if (return_barcode_strings && a >= 1) {
            alt_cbs.push_back(barcodes[cb_idx]);
        }
    }
    std::sort(cb_list.begin(), cb_list.end(),
              [](const auto& x, const auto& y) { return std::get<0>(x) < std::get<0>(y); });
    out.cell_counts = std::move(cb_list);

    if (return_barcode_strings && !alt_cbs.empty()) {
        std::sort(alt_cbs.begin(), alt_cbs.end());
        for (size_t i = 0; i < alt_cbs.size(); ++i) {
            if (i > 0) out.cb_barcodes.push_back(',');
            out.cb_barcodes.append(alt_cbs[i]);
        }
    }

    if (out.depth > 0) {
        out.vaf = static_cast<double>(out.alt_count) / static_cast<double>(out.depth);
    } else {
        out.vaf = 0.0;
    }

    return out;
}

} // namespace

// ============================================================================
// RefWindow implementation
// ============================================================================

RefWindow::RefWindow(const faidx_t* fai_, const std::string& chrm_,
                     int64_t start0, int64_t end0, int64_t pad_)
    : fai(fai_), chrm(chrm_), center_start(start0), center_end(end0), pad(pad_) {
    contig_end = faidx_seq_len(fai, chrm.c_str());
    if (contig_end < 0) contig_end = 0;
    load(pad_);
}

RefWindow RefWindow::from_string(int64_t start0, const std::string& seq_, int64_t contig_end_) {
    RefWindow rw;
    rw.start = start0;
    rw.seq = seq_;
    for (char& c : rw.seq) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    rw.end = start0 + static_cast<int64_t>(rw.seq.size());
    rw.contig_end = (contig_end_ < 0) ? rw.end : contig_end_;
    return rw;
}

void RefWindow::load(int64_t new_pad) {
    pad = new_pad;
    start = std::max<int64_t>(0, center_start - pad);
    int64_t fetch_end = std::min(contig_end, center_end + pad);
    if (fetch_end <= start || !fai) {
        seq.clear();
        end = start;
        return;
    }
    hts_pos_t fetched_len = 0;
    // faidx_fetch_seq64 uses 0-based inclusive [beg, end]
    char* raw = faidx_fetch_seq64(fai, chrm.c_str(), start, fetch_end - 1, &fetched_len);
    if (!raw || fetched_len <= 0) {
        if (raw) std::free(raw);
        seq.clear();
        end = start;
        return;
    }
    seq.assign(raw, static_cast<size_t>(fetched_len));
    std::free(raw);
    for (char& c : seq) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    end = start + static_cast<int64_t>(seq.size());
}

bool RefWindow::widen() {
    if (pad >= MAX_PAD || !fai) return false;
    load(std::min<int64_t>(2 * pad, MAX_PAD));
    return true;
}

char RefWindow::base(int64_t i) const {
    int64_t idx = i - start;
    if (idx < 0 || idx >= static_cast<int64_t>(seq.size())) return '\0';
    return seq[static_cast<size_t>(idx)];
}

std::string RefWindow::bases(int64_t i, int64_t n) const {
    int64_t a = std::max<int64_t>(0, i - start);
    int64_t b = std::max<int64_t>(0, i - start + n);
    int64_t sz = static_cast<int64_t>(seq.size());
    if (a >= sz || b <= a) return "";
    b = std::min(b, sz);
    return seq.substr(static_cast<size_t>(a), static_cast<size_t>(b - a));
}

bool RefWindow::cut_short(int64_t lo, int64_t hi, int64_t margin) const {
    return ((lo - margin <= start && start > 0) ||
            (hi + margin >= end - 1 && end < contig_end));
}

// ============================================================================
// Public utility functions
// ============================================================================

std::pair<int64_t, std::string> left_align(int64_t p, std::string seq, const RefWindow& ref) {
    while (!seq.empty()) {
        char prev = ref.base(p - 1);
        if (prev == '\0' || prev != seq.back()) break;
        char last = seq.back();
        seq.pop_back();
        seq.insert(seq.begin(), last);
        --p;
    }
    return {p, std::move(seq)};
}

std::pair<int64_t, std::string> right_align(int64_t p, std::string seq, int64_t ref_len, const RefWindow& ref) {
    while (!seq.empty()) {
        char nxt = ref.base(p + ref_len);
        if (nxt == '\0' || nxt != seq.front()) break;
        char first = seq.front();
        seq.erase(seq.begin());
        seq.push_back(first);
        ++p;
    }
    return {p, std::move(seq)};
}

std::pair<int64_t, int64_t> complex_span(int64_t p, int64_t n, const std::string& seq, const RefWindow& ref) {
    const int64_t slack = n + static_cast<int64_t>(seq.size()) + FLANK;

    auto in_alt = [&](int64_t lo, int64_t hi) -> bool {
        int64_t lo_c = std::max(lo, ref.start);
        int64_t a = std::max(ref.start, lo_c - slack);
        int64_t b = std::min(ref.end, hi + 1 + slack);
        std::string alt = ref.bases(a, p - a) + seq + ref.bases(p + n, b - p - n);
        std::string span = ref.bases(lo_c, hi + 1 - lo_c);
        return alt.find(span) != std::string::npos;
    };

    int64_t lo = p - 1;
    int64_t hi = p + n;
    while (in_alt(lo, hi) && (lo > ref.start || hi < ref.end - 1)) {
        if (lo > ref.start) --lo;
        if (hi < ref.end - 1) ++hi;
    }
    while (lo < p - 1 && !in_alt(lo + 1, hi)) ++lo;
    while (hi > p + n && !in_alt(lo, hi - 1)) --hi;
    return {lo, hi};
}

bool mate_first_keeps(const std::string& name) {
    uint32_t h = name.empty() ? 0u : static_cast<uint8_t>(name[0]);
    if (h) {
        for (size_t i = 1; i < name.size(); ++i) {
            h = h * 31u + static_cast<uint8_t>(name[i]);
        }
    }
    h += ~(h << 15);
    h ^= (h >> 10);
    h += (h << 3);
    h ^= (h >> 6);
    h += ~(h << 11);
    h ^= (h >> 16);
    return (h & 1u) != 0;
}

bool is_cram_file(const std::string& path) {
    std::ifstream ifs(path, std::ios::binary);
    if (!ifs) return false;
    char magic[4] = {0, 0, 0, 0};
    ifs.read(magic, 4);
    return ifs.gcount() == 4 && std::memcmp(magic, "CRAM", 4) == 0;
}

// ============================================================================
// Main chunk counting engine
// ============================================================================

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
    bool return_barcode_strings) {

#ifdef _WIN32
    if (is_cram) {
        Rcpp::stop("CRAM input is not supported on Windows; convert to BAM or run on Linux/macOS.");
    }
#endif

    ChunkResult res;
    const size_t n_var = variants.size();
    res.depth.assign(n_var, 0);
    res.alt_count.assign(n_var, 0);
    res.vaf.assign(n_var, 0.0);
    if (return_barcode_strings) {
        res.cb_barcodes.resize(n_var);
        res.ub_barcodes.resize(n_var);
    }
    if (n_var == 0) return res;

    // Open BAM/CRAM + index + FASTA
    HtsFilePtr fp(hts_open(bam_path.c_str(), is_cram ? "rc" : "rb"));
    if (!fp) {
        Rcpp::stop("Failed to open alignment file: %s", bam_path.c_str());
    }
    if (is_cram) {
        if (hts_set_opt(fp.get(), CRAM_OPT_REFERENCE, ref_path.c_str()) < 0) {
            Rcpp::stop("Failed to set CRAM reference FASTA: %s", ref_path.c_str());
        }
    }
    SamHdrPtr hdr(sam_hdr_read(fp.get()));
    if (!hdr) {
        Rcpp::stop("Failed to read header from alignment file: %s", bam_path.c_str());
    }
    HtsIdxPtr idx(sam_index_load(fp.get(), bam_path.c_str()));
    if (!idx) {
        Rcpp::stop("Failed to load index (.bai/.crai) for alignment file: %s", bam_path.c_str());
    }
    FaiPtr fai(fai_load(ref_path.c_str()));
    if (!fai) {
        Rcpp::stop("Failed to load indexed reference FASTA: %s", ref_path.c_str());
    }

    // Barcode lookup: CB string -> 0-based column index
    std::unordered_map<std::string, int32_t> bar_map;
    bar_map.reserve(barcodes.size() * 2 + 1);
    for (size_t i = 0; i < barcodes.size(); ++i) {
        bar_map.emplace(barcodes[i], static_cast<int32_t>(i));
    }

    const char ctag[2] = {cell_tag[0], cell_tag[1]};
    const char utag[2] = {umi_tag[0], umi_tag[1]};
    const uint16_t skip_mask = atac ? ATAC_SKIP_FLAGS : SKIP_FLAGS;

    auto keep_read = [&](const bam1_t* b, int32_t& cb_idx, std::string& ub_out) -> bool {
        if ((b->core.flag & BAM_FUNMAP) || b->core.qual < mapq) return false;
        if (b->core.flag & skip_mask) return false;
        auto cb = get_tag_value(b, ctag);
        if (!cb) return false;
        auto it = bar_map.find(*cb);
        if (it == bar_map.end()) return false;
        if (atac) {
            cb_idx = it->second;
            ub_out.assign(bam_get_qname(b));
            return true;
        }
        auto ub = get_tag_value(b, utag);
        if (!ub) return false;
        cb_idx = it->second;
        ub_out = std::move(*ub);
        return true;
    };

    // Sort active variants by (tid, pos) for sequential disk/BGZF access
    struct SortedItem {
        size_t orig_idx;
        int tid;
        int64_t pos;
    };
    std::vector<SortedItem> order;
    order.reserve(n_var);
    for (size_t i = 0; i < n_var; ++i) {
        if (variants[i].kind == VarKind::NONE) continue;
        int tid = sam_hdr_name2tid(hdr.get(), variants[i].chrm.c_str());
        if (tid < 0) {
            Rcpp::stop("%s: chromosome '%s' not found in BAM/CRAM header",
                       bam_path.c_str(), variants[i].chrm.c_str());
        }
        order.push_back({i, tid, variants[i].pos});
    }
    std::sort(order.begin(), order.end(), [](const SortedItem& a, const SortedItem& b) {
        if (a.tid != b.tid) return a.tid < b.tid;
        if (a.pos != b.pos) return a.pos < b.pos;
        return a.orig_idx < b.orig_idx;
    });

    std::vector<VariantSummary> summaries(n_var);
    BamPtr brec(bam_init1());

    constexpr int64_t COALESCE_DIST = 500;
    constexpr size_t MAX_CLUSTER = 32;

    size_t idx_pos = 0;
    size_t processed_count = 0;

    while (idx_pos < order.size()) {
        if ((processed_count & 31) == 0) {
            Rcpp::checkUserInterrupt();
        }

        const auto& cur = order[idx_pos];
        const auto& v0 = variants[cur.orig_idx];

        if (v0.kind == VarKind::SNP || v0.kind == VarKind::MNP) {
            // Coalesce adjacent SNP/MNP sites within COALESCE_DIST on same tid
            size_t end_pos = idx_pos + 1;
            int64_t last_p0 = v0.pos - 1;
            while (end_pos < order.size() && (end_pos - idx_pos) < MAX_CLUSTER) {
                const auto& nxt = order[end_pos];
                const auto& vn = variants[nxt.orig_idx];
                if (nxt.tid != cur.tid ||
                    (vn.kind != VarKind::SNP && vn.kind != VarKind::MNP)) {
                    break;
                }
                int64_t nxt_p0 = vn.pos - 1;
                if (nxt_p0 - last_p0 > COALESCE_DIST) break;
                last_p0 = nxt_p0;
                ++end_pos;
            }

            const size_t k_sites = end_pos - idx_pos;
            std::vector<SnpSiteState> states;
            states.reserve(k_sites);
            for (size_t s = idx_pos; s < end_pos; ++s) {
                states.emplace_back(order[s].orig_idx, &variants[order[s].orig_idx]);
            }

            int64_t fetch_beg = states.front().p0;
            int64_t fetch_end = states.back().p0 + 1;
            HtsItrPtr itr(sam_itr_queryi(idx.get(), cur.tid, fetch_beg, fetch_end));
            if (itr) {
                while (sam_itr_next(fp.get(), itr.get(), brec.get()) >= 0) {
                    if (brec->core.flag & BAM_FUNMAP) continue;
                    int64_t r_start = brec->core.pos;
                    int64_t r_end = bam_endpos(brec.get());

                    int32_t cb_idx = -1;
                    std::string ub;
                    bool keep_evaluated = false;
                    bool kept = false;

                    for (auto& st : states) {
                        if (st.p0 < r_start) continue;
                        if (st.p0 >= r_end) break;
                        if (!keep_evaluated) {
                            kept = keep_read(brec.get(), cb_idx, ub);
                            keep_evaluated = true;
                        }
                        st.process_read(brec.get(), kept, cb_idx, ub, baseq, !atac);
                    }
                }
            }

            for (auto& st : states) {
                st.finish(baseq);
                summaries[st.orig_idx] = summarize_variant(
                    st.orig_idx, st.collector, barcodes, return_ub, return_barcode_strings);
            }

            processed_count += k_sites;
            idx_pos = end_pos;
        } else {
            // Indel or complex variant
            RefWindow ref(fai.get(), v0.chrm, v0.pos - 1,
                          v0.pos + static_cast<int64_t>(v0.var_ref.size()));

            auto repeat_bounds = [&](const RefWindow& rw)
                -> std::tuple<int64_t, std::string, int64_t, int64_t, int64_t> {
                if (v0.kind == VarKind::COMPLEX) {
                    int64_t p = v0.pos - 1;
                    int64_t rlen = static_cast<int64_t>(v0.var_ref.size());
                    auto [lo, hi] = complex_span(p, rlen, v0.var_alt, rw);
                    return {p, v0.var_alt, rlen, lo, hi};
                }
                int64_t p = (v0.kind == VarKind::DEL) ? (v0.pos - 1) : v0.pos;
                std::string s = (v0.kind == VarKind::DEL) ? v0.var_ref : v0.var_alt;
                int64_t rlen = (v0.kind == VarKind::DEL) ? static_cast<int64_t>(v0.var_ref.size()) : 0;
                auto left = left_align(p, s, rw);
                auto right = right_align(p, s, rlen, rw);
                return {left.first, std::move(left.second), rlen, left.first - 1, right.first + rlen};
            };

            auto [vp, vseq, vrlen, lo, hi] = repeat_bounds(ref);
            while (ref.cut_short(lo, hi, REPEAT_MARGIN) && ref.widen()) {
                std::tie(vp, vseq, vrlen, lo, hi) = repeat_bounds(ref);
            }
            if (ref.cut_short(lo, hi)) {
                std::ostringstream oss;
                oss << "the repeat this variant is in runs past the reference sequence "
                    << "loaded around it, so its reads may be missed or miscounted: "
                    << v0.chrm << "\t" << v0.start << "\t" << v0.ref << "\t" << v0.alt;
                res.warnings.push_back(oss.str());
            }

            std::string hap_ins = (v0.kind == VarKind::DEL) ? "" : vseq;
            Haplotypes haps(ref, vp, vrlen, hap_ins, lo, hi);
            int64_t reach = static_cast<int64_t>(vseq.size()) + FLANK;
            int64_t fetch_beg = std::max<int64_t>(0, lo - reach);
            int64_t fetch_end = hi + reach + 1;

            ReadOnceCollector collector;
            HtsItrPtr itr(sam_itr_queryi(idx.get(), cur.tid, fetch_beg, fetch_end));
            if (itr) {
                while (sam_itr_next(fp.get(), itr.get(), brec.get()) >= 0) {
                    int32_t cb_idx = -1;
                    std::string ub;
                    if (!keep_read(brec.get(), cb_idx, ub)) continue;
                    ReadCall call = indel_allele(brec.get(), lo, hi, vp, vseq, vrlen, ref, baseq);
                    if (v0.kind == VarKind::COMPLEX && call != ReadCall::REF) {
                        call = ReadCall::REALIGN;
                    }
                    if (call == ReadCall::REALIGN) {
                        call = haps.allele(brec.get(), baseq);
                    }
                    if (call == ReadCall::REF || call == ReadCall::ALT) {
                        collector.add(brec.get(), cb_idx, ub, call);
                    }
                }
            }

            summaries[cur.orig_idx] = summarize_variant(
                cur.orig_idx, collector, barcodes, return_ub, return_barcode_strings);
            ++processed_count;
            ++idx_pos;
        }
    }

    // Assemble outputs in original variant order
    for (size_t i = 0; i < n_var; ++i) {
        auto& s = summaries[i];
        res.depth[i] = s.depth;
        res.alt_count[i] = s.alt_count;
        res.vaf[i] = s.vaf;
        if (return_barcode_strings) {
            res.cb_barcodes[i] = std::move(s.cb_barcodes);
            res.ub_barcodes[i] = std::move(s.ub_barcodes);
        }
        int32_t row1 = static_cast<int32_t>(i + 1);
        for (const auto& cell : s.cell_counts) {
            int32_t col1 = std::get<0>(cell);
            int32_t r_cnt = std::get<1>(cell);
            int32_t a_cnt = std::get<2>(cell);
            if (r_cnt > 0) {
                res.ref_i.push_back(row1);
                res.ref_j.push_back(col1);
                res.ref_x.push_back(r_cnt);
            }
            if (a_cnt > 0) {
                res.alt_i.push_back(row1);
                res.alt_j.push_back(col1);
                res.alt_x.push_back(a_cnt);
            }
        }
        if (return_ub) {
            for (auto& ur : s.ub_rows) {
                res.ub_rows.push_back(std::move(ur));
            }
        }
    }

    return res;
}

} // namespace cbsniffer
