#include "sniffer_core.h"
#include "sw_align.h"

#include <Rcpp.h>

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <sstream>
#include <string>
#include <unordered_set>
#include <vector>

#include <htslib/faidx.h>
#include <htslib/hts.h>
#include <htslib/sam.h>
#include <htslib/vcf.h>

using namespace Rcpp;
using namespace cbsniffer;

namespace {

bool is_valid_acgtn(const std::string& s) {
    if (s.empty()) return false;
    for (char c : s) {
        char u = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
        if (u != 'A' && u != 'C' && u != 'G' && u != 'T' && u != 'N') {
            return false;
        }
    }
    return true;
}

struct HtsFileCloser { void operator()(htsFile* p) const { if (p) hts_close(p); } };
struct SamHdrCloser  { void operator()(sam_hdr_t* p) const { if (p) sam_hdr_destroy(p); } };
struct HtsIdxCloser  { void operator()(hts_idx_t* p) const { if (p) hts_idx_destroy(p); } };
struct HtsItrCloser  { void operator()(hts_itr_t* p) const { if (p) hts_itr_destroy(p); } };
struct BamCloser     { void operator()(bam1_t* p) const { if (p) bam_destroy1(p); } };
struct FaiCloser     { void operator()(faidx_t* p) const { if (p) fai_destroy(p); } };
struct BcfHdrCloser  { void operator()(bcf_hdr_t* p) const { if (p) bcf_hdr_destroy(p); } };
struct BcfRecCloser  { void operator()(bcf1_t* p) const { if (p) bcf_destroy1(p); } };

} // namespace

// [[Rcpp::export]]
bool cpp_is_cram(std::string path) {
    return is_cram_file(path);
}

// [[Rcpp::export]]
CharacterVector cpp_bam_references(std::string bam_path, std::string ref_path, bool is_cram) {
#ifdef _WIN32
    if (is_cram) {
        stop("CRAM input is not supported on Windows; convert to BAM or run on Linux/macOS.");
    }
#endif
    std::unique_ptr<htsFile, HtsFileCloser> fp(hts_open(bam_path.c_str(), is_cram ? "rc" : "rb"));
    if (!fp) stop("Failed to open alignment file: %s", bam_path.c_str());
    if (is_cram) {
        if (hts_set_opt(fp.get(), CRAM_OPT_REFERENCE, ref_path.c_str()) < 0) {
            stop("Failed to set CRAM reference FASTA: %s", ref_path.c_str());
        }
    }
    std::unique_ptr<sam_hdr_t, SamHdrCloser> hdr(sam_hdr_read(fp.get()));
    if (!hdr) stop("Failed to read header from alignment file: %s", bam_path.c_str());
    std::unique_ptr<hts_idx_t, HtsIdxCloser> idx(sam_index_load(fp.get(), bam_path.c_str()));
    if (!idx) stop("Failed to load index (.bai/.crai) for alignment file: %s", bam_path.c_str());

    int n = sam_hdr_nref(hdr.get());
    CharacterVector refs(n);
    for (int i = 0; i < n; ++i) {
        refs[i] = sam_hdr_tid2name(hdr.get(), i);
    }
    return refs;
}

// [[Rcpp::export]]
CharacterVector cpp_faidx_references(std::string ref_path) {
    std::unique_ptr<faidx_t, FaiCloser> fai(fai_load(ref_path.c_str()));
    if (!fai) stop("Failed to load indexed reference FASTA (ensure .fai exists): %s", ref_path.c_str());
    int n = faidx_nseq(fai.get());
    CharacterVector refs(n);
    for (int i = 0; i < n; ++i) {
        refs[i] = faidx_iseq(fai.get(), i);
    }
    return refs;
}

// [[Rcpp::export]]
List cpp_read_vcf_variants(std::string path, bool pass_only) {
    int prev_log = hts_get_log_level();
    hts_set_log_level(HTS_LOG_OFF);
    std::unique_ptr<htsFile, HtsFileCloser> fp(bcf_open(path.c_str(), "r"));
    hts_set_log_level(static_cast<enum htsLogLevel>(prev_log));
    if (!fp) stop("Failed to open VCF/BCF file: %s", path.c_str());

    std::unique_ptr<bcf_hdr_t, BcfHdrCloser> hdr(bcf_hdr_read(fp.get()));
    if (!hdr) stop("Failed to read VCF/BCF header: %s", path.c_str());

    std::unique_ptr<bcf1_t, BcfRecCloser> rec(bcf_init1());

    std::vector<std::string> chrs, refs, alts, genes, warnings;
    std::vector<int> starts, ends;

    int pass_id = bcf_hdr_id2int(hdr.get(), BCF_DT_ID, "PASS");

    while (bcf_read1(fp.get(), hdr.get(), rec.get()) >= 0) {
        bcf_unpack(rec.get(), BCF_UN_INFO);
        if (pass_only) {
            bool is_pass = (rec->d.n_flt == 0) ||
                           (rec->d.n_flt == 1 && rec->d.flt[0] == pass_id);
            if (!is_pass) continue;
        }
        const char* chrom = bcf_hdr_id2name(hdr.get(), rec->rid);
        int64_t pos1 = rec->pos + 1;
        int64_t stop1 = rec->pos + rec->rlen;
        std::string ref_allele = (rec->n_allele > 0 && rec->d.allele[0]) ? rec->d.allele[0] : "";
        std::string id_str = (rec->d.id && rec->d.id[0] != '\0') ? rec->d.id : ".";

        for (int a = 1; a < rec->n_allele; ++a) {
            std::string alt_allele = rec->d.allele[a] ? rec->d.allele[a] : "";
            if (!is_valid_acgtn(alt_allele)) {
                std::ostringstream oss;
                oss << "skipping symbolic/breakend allele: "
                    << chrom << "\t" << pos1 << "\t" << ref_allele << "\t" << alt_allele;
                warnings.push_back(oss.str());
                continue;
            }
            chrs.emplace_back(chrom);
            starts.push_back(static_cast<int>(pos1));
            ends.push_back(static_cast<int>(stop1));
            refs.push_back(ref_allele);
            alts.push_back(alt_allele);
            genes.push_back(id_str);
        }
    }

    return List::create(
        _["chr"] = chrs,
        _["start"] = starts,
        _["end"] = ends,
        _["ref"] = refs,
        _["alt"] = alts,
        _["gene"] = genes,
        _["warnings"] = warnings
    );
}

// [[Rcpp::export]]
CharacterVector cpp_check_ref_alleles(std::string ref_path,
                                      CharacterVector chrs,
                                      IntegerVector starts,
                                      CharacterVector refs,
                                      CharacterVector alts) {
    std::unique_ptr<faidx_t, FaiCloser> fai(fai_load(ref_path.c_str()));
    if (!fai) stop("Failed to load indexed reference FASTA: %s", ref_path.c_str());

    std::vector<std::string> warnings;
    const R_xlen_t n = chrs.size();
    for (R_xlen_t i = 0; i < n; ++i) {
        std::string r = as<std::string>(refs[i]);
        if (r == "-") continue;
        std::string c = as<std::string>(chrs[i]);
        int64_t st0 = static_cast<int64_t>(starts[i]) - 1;
        int64_t rlen = static_cast<int64_t>(r.size());
        int64_t clen = faidx_seq_len(fai.get(), c.c_str());
        std::string found;
        if (st0 >= 0 && st0 < clen && rlen > 0) {
            hts_pos_t flen = 0;
            int64_t end0 = std::min(clen, st0 + rlen) - 1;
            char* raw = faidx_fetch_seq64(fai.get(), c.c_str(), st0, end0, &flen);
            if (raw && flen > 0) {
                found.assign(raw, static_cast<size_t>(flen));
                for (char& ch : found) {
                    ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
                }
            }
            if (raw) std::free(raw);
        }
        std::string r_up = r;
        for (char& ch : r_up) ch = static_cast<char>(std::toupper(static_cast<unsigned char>(ch)));
        if (found != r_up) {
            std::ostringstream oss;
            oss << "ref allele doesn't match the reference ("
                << (found.empty() ? "past the end" : found)
                << "), counting anyway: "
                << c << "\t" << starts[i] << "\t" << r << "\t" << as<std::string>(alts[i]);
            warnings.push_back(oss.str());
        }
    }
    return wrap(warnings);
}

// [[Rcpp::export]]
List cpp_prescan_bam(std::string bam_path,
                     std::string ref_path,
                     bool is_cram,
                     CharacterVector chrs,
                     IntegerVector positions,
                     CharacterVector barcodes,
                     std::string cell_tag,
                     std::string umi_tag,
                     int sample_n = 1000) {
#ifdef _WIN32
    if (is_cram) {
        stop("CRAM input is not supported on Windows; convert to BAM or run on Linux/macOS.");
    }
#endif
    std::unique_ptr<htsFile, HtsFileCloser> fp(hts_open(bam_path.c_str(), is_cram ? "rc" : "rb"));
    if (!fp) stop("Failed to open alignment file: %s", bam_path.c_str());
    if (is_cram) {
        if (hts_set_opt(fp.get(), CRAM_OPT_REFERENCE, ref_path.c_str()) < 0) {
            stop("Failed to set CRAM reference FASTA: %s", ref_path.c_str());
        }
    }
    std::unique_ptr<sam_hdr_t, SamHdrCloser> hdr(sam_hdr_read(fp.get()));
    std::unique_ptr<hts_idx_t, HtsIdxCloser> idx(sam_index_load(fp.get(), bam_path.c_str()));
    if (!hdr || !idx) stop("Failed to read BAM/CRAM header or index: %s", bam_path.c_str());

    std::unordered_set<std::string> bar_set;
    bar_set.reserve(static_cast<size_t>(barcodes.size()) * 2 + 1);
    for (R_xlen_t i = 0; i < barcodes.size(); ++i) {
        bar_set.insert(as<std::string>(barcodes[i]));
    }

    const char ctag[2] = {cell_tag[0], cell_tag[1]};
    const char utag[2] = {umi_tag[0], umi_tag[1]};

    auto read_tag = [](const bam1_t* b, const char t[2]) -> std::string {
        uint8_t* aux = bam_aux_get(b, t);
        if (!aux) return "";
        char tp = static_cast<char>(aux[0]);
        std::string val;
        if (tp == 'Z' || tp == 'H') {
            const char* s = bam_aux2Z(aux);
            if (s) val = s;
        } else if (tp == 'A') {
            val.assign(1, bam_aux2A(aux));
        } else if (tp == 'c' || tp == 'C' || tp == 's' || tp == 'S' || tp == 'i' || tp == 'I') {
            val = std::to_string(bam_aux2i(aux));
        } else if (tp == 'f' || tp == 'd') {
            std::ostringstream oss;
            oss << bam_aux2f(aux);
            val = oss.str();
        }
        if (val == "-") return "";
        return val;
    };

    std::unique_ptr<bam1_t, BamCloser> brec(bam_init1());

    // 1. Check UMI presence
    int seen_cb = 0;
    int umi_state = -1; // -1 = none seen (NA), 0 = false, 1 = true
    for (R_xlen_t i = 0; i < chrs.size() && umi_state != 1 && seen_cb < sample_n; ++i) {
        int tid = sam_hdr_name2tid(hdr.get(), CHAR(chrs[i]));
        if (tid < 0) continue;
        int64_t p = static_cast<int64_t>(positions[i]);
        std::unique_ptr<hts_itr_t, HtsItrCloser> itr(sam_itr_queryi(idx.get(), tid, std::max<int64_t>(0, p - 1), p + 1));
        if (!itr) continue;
        while (sam_itr_next(fp.get(), itr.get(), brec.get()) >= 0) {
            std::string cb = read_tag(brec.get(), ctag);
            if (cb.empty() || bar_set.find(cb) == bar_set.end()) continue;
            std::string ub = read_tag(brec.get(), utag);
            if (!ub.empty()) {
                umi_state = 1;
                break;
            }
            ++seen_cb;
            if (seen_cb >= sample_n) {
                umi_state = 0;
                break;
            }
        }
    }
    if (umi_state == -1 && seen_cb > 0) umi_state = 0;

    // 2. Check long reads
    int seen_lr = 0;
    bool long_read = false;
    for (R_xlen_t i = 0; i < chrs.size() && !long_read && seen_lr < sample_n; ++i) {
        int tid = sam_hdr_name2tid(hdr.get(), CHAR(chrs[i]));
        if (tid < 0) continue;
        int64_t p = static_cast<int64_t>(positions[i]);
        std::unique_ptr<hts_itr_t, HtsItrCloser> itr(sam_itr_queryi(idx.get(), tid, std::max<int64_t>(0, p - 1), p + 1));
        if (!itr) continue;
        while (sam_itr_next(fp.get(), itr.get(), brec.get()) >= 0) {
            if (brec->core.l_qseq > SHORT_READ_MAX) {
                long_read = true;
                break;
            }
            ++seen_lr;
            if (seen_lr >= sample_n) break;
        }
    }

    LogicalVector has_umis_val(1);
    if (umi_state == -1) has_umis_val[0] = NA_LOGICAL;
    else has_umis_val[0] = (umi_state == 1);

    return List::create(
        _["has_umis"] = has_umis_val,
        _["is_long_read"] = long_read
    );
}

// [[Rcpp::export]]
CharacterVector cpp_check_homopolymers(std::string ref_path,
                                       CharacterVector chrs,
                                       IntegerVector starts,
                                       IntegerVector positions,
                                       CharacterVector orig_refs,
                                       CharacterVector orig_alts,
                                       CharacterVector var_refs,
                                       CharacterVector var_alts,
                                       IntegerVector kinds) {
    std::unique_ptr<faidx_t, FaiCloser> fai(fai_load(ref_path.c_str()));
    if (!fai) stop("Failed to load indexed reference FASTA: %s", ref_path.c_str());

    std::vector<std::string> warnings;
    const R_xlen_t n = chrs.size();
    for (R_xlen_t i = 0; i < n; ++i) {
        VarKind k = static_cast<VarKind>(kinds[i]);
        if (k != VarKind::INS && k != VarKind::DEL) continue;
        std::string c = as<std::string>(chrs[i]);
        int64_t pos = static_cast<int64_t>(positions[i]);
        std::string vr = as<std::string>(var_refs[i]);
        std::string va = as<std::string>(var_alts[i]);

        RefWindow rw(fai.get(), c, pos - 1, pos + static_cast<int64_t>(vr.size()));
        int64_t p = (k == VarKind::DEL) ? (pos - 1) : pos;
        std::string s = (k == VarKind::DEL) ? vr : va;
        int64_t rlen = (k == VarKind::DEL) ? static_cast<int64_t>(vr.size()) : 0;
        auto left = left_align(p, s, rw);
        auto right = right_align(p, s, rlen, rw);
        int64_t lo = left.first - 1;
        int64_t hi = right.first + rlen;
        int64_t run = hi - lo - 1;

        if (!left.second.empty() && run >= HOMOPOLYMER_WARN) {
            char b0 = static_cast<char>(std::toupper(static_cast<unsigned char>(left.second[0])));
            bool homo = true;
            for (char ch : left.second) {
                if (static_cast<char>(std::toupper(static_cast<unsigned char>(ch))) != b0) {
                    homo = false;
                    break;
                }
            }
            if (homo) {
                std::ostringstream oss;
                oss << "long reads, and this indel is in a run of "
                    << (rw.cut_short(lo, hi) ? "at least " : "")
                    << run << " " << b0 << "s. Sequencing errors "
                    << "there look like the variant, so its alt counts may be wrong: "
                    << c << "\t" << starts[i] << "\t"
                    << as<std::string>(orig_refs[i]) << "\t" << as<std::string>(orig_alts[i]);
                warnings.push_back(oss.str());
            }
        }
    }
    return wrap(warnings);
}

// [[Rcpp::export]]
List cpp_count_variants_chunk(std::string bam_path,
                              std::string ref_path,
                              bool is_cram,
                              CharacterVector chrs,
                              IntegerVector starts,
                              IntegerVector ends,
                              CharacterVector orig_refs,
                              CharacterVector orig_alts,
                              CharacterVector genes,
                              CharacterVector events,
                              IntegerVector kinds,
                              IntegerVector positions,
                              CharacterVector var_refs,
                              CharacterVector var_alts,
                              CharacterVector barcodes,
                              int mapq,
                              int baseq,
                              bool atac,
                              std::string cell_tag,
                              std::string umi_tag,
                              bool return_ub,
                              bool return_barcode_strings) {
    const R_xlen_t n = chrs.size();
    std::vector<VariantSpec> specs;
    specs.reserve(static_cast<size_t>(n));
    for (R_xlen_t i = 0; i < n; ++i) {
        VariantSpec vs;
        vs.chrm = as<std::string>(chrs[i]);
        vs.start = static_cast<int64_t>(starts[i]);
        vs.end = static_cast<int64_t>(ends[i]);
        vs.ref = as<std::string>(orig_refs[i]);
        vs.alt = as<std::string>(orig_alts[i]);
        vs.gene = as<std::string>(genes[i]);
        vs.event = as<std::string>(events[i]);
        vs.kind = static_cast<VarKind>(kinds[i]);
        vs.pos = static_cast<int64_t>(positions[i]);
        vs.var_ref = as<std::string>(var_refs[i]);
        vs.var_alt = as<std::string>(var_alts[i]);
        specs.push_back(std::move(vs));
    }

    std::vector<std::string> bars;
    bars.reserve(static_cast<size_t>(barcodes.size()));
    for (R_xlen_t i = 0; i < barcodes.size(); ++i) {
        bars.push_back(as<std::string>(barcodes[i]));
    }

    ChunkResult res = count_variants_chunk(
        bam_path, ref_path, is_cram, specs, bars,
        mapq, baseq, atac, cell_tag, umi_tag, return_ub, return_barcode_strings);

    List out = List::create(
        _["alt_i"] = res.alt_i,
        _["alt_j"] = res.alt_j,
        _["alt_x"] = res.alt_x,
        _["ref_i"] = res.ref_i,
        _["ref_j"] = res.ref_j,
        _["ref_x"] = res.ref_x,
        _["depth"] = res.depth,
        _["alt_count"] = res.alt_count,
        _["vaf"] = res.vaf,
        _["warnings"] = res.warnings
    );

    if (return_barcode_strings) {
        out["cb_barcodes"] = res.cb_barcodes;
        out["ub_barcodes"] = res.ub_barcodes;
    }

    if (return_ub) {
        const size_t nu = res.ub_rows.size();
        IntegerVector uv_idx(nu), u_ref(nu), u_alt(nu), u_tot(nu);
        CharacterVector u_bar(nu);
        for (size_t k = 0; k < nu; ++k) {
            uv_idx[k] = res.ub_rows[k].variant_idx;
            u_bar[k] = res.ub_rows[k].barcode;
            u_ref[k] = res.ub_rows[k].ref_reads;
            u_alt[k] = res.ub_rows[k].alt_reads;
            u_tot[k] = res.ub_rows[k].total_reads;
        }
        out["ub_table"] = List::create(
            _["variant_idx"] = uv_idx,
            _["barcode"] = u_bar,
            _["ref_count"] = u_ref,
            _["alt_count"] = u_alt,
            _["total_UB"] = u_tot
        );
    }

    return out;
}

// ============================================================================
// Internal C++ unit-test helpers
// ============================================================================

// [[Rcpp::export]]
int cpp_local_score(std::string q, std::string t) {
    return local_score(q, t);
}

// [[Rcpp::export]]
bool cpp_differs_across(std::string read, std::string hap,
                        int span_start, int span_end,
                        int check_start, int check_end) {
    return differs_across(read, hap, span_start, span_end, check_start, check_end);
}

// [[Rcpp::export]]
List cpp_left_align(int p, std::string seq, int ref_start, std::string ref_seq) {
    RefWindow rw = RefWindow::from_string(ref_start, ref_seq);
    auto r = left_align(p, seq, rw);
    return List::create(_["pos"] = static_cast<int>(r.first), _["seq"] = r.second);
}

// [[Rcpp::export]]
List cpp_right_align(int p, std::string seq, int ref_len, int ref_start, std::string ref_seq) {
    RefWindow rw = RefWindow::from_string(ref_start, ref_seq);
    auto r = right_align(p, seq, ref_len, rw);
    return List::create(_["pos"] = static_cast<int>(r.first), _["seq"] = r.second);
}

// [[Rcpp::export]]
IntegerVector cpp_complex_span(int p, int n, std::string seq, int ref_start, std::string ref_seq) {
    RefWindow rw = RefWindow::from_string(ref_start, ref_seq);
    auto r = complex_span(p, n, seq, rw);
    return IntegerVector::create(_["lo"] = static_cast<int>(r.first),
                                 _["hi"] = static_cast<int>(r.second));
}

// [[Rcpp::export]]
bool cpp_first_keeps(std::string name) {
    return mate_first_keeps(name);
}

// [[Rcpp::export]]
void cpp_sam_to_bam(std::string sam_path, std::string bam_path) {
    std::unique_ptr<htsFile, HtsFileCloser> in(hts_open(sam_path.c_str(), "r"));
    if (!in) stop("Failed to open SAM file: %s", sam_path.c_str());
    std::unique_ptr<sam_hdr_t, SamHdrCloser> hdr(sam_hdr_read(in.get()));
    if (!hdr) stop("Failed to read SAM header: %s", sam_path.c_str());
    std::unique_ptr<htsFile, HtsFileCloser> out(hts_open(bam_path.c_str(), "wb"));
    if (!out) stop("Failed to open BAM for writing: %s", bam_path.c_str());
    if (sam_hdr_write(out.get(), hdr.get()) < 0) stop("Failed to write BAM header");
    std::unique_ptr<bam1_t, BamCloser> rec(bam_init1());
    while (sam_read1(in.get(), hdr.get(), rec.get()) >= 0) {
        if (sam_write1(out.get(), hdr.get(), rec.get()) < 0) stop("Failed to write BAM record");
    }
    out.reset();
    if (sam_index_build(bam_path.c_str(), 0) < 0) {
        stop("Failed to index BAM file: %s", bam_path.c_str());
    }
}

// [[Rcpp::export]]
void cpp_bam_to_cram(std::string bam_path, std::string cram_path, std::string ref_path) {
#ifdef _WIN32
    stop("CRAM writing is not supported on Windows");
#else
    std::unique_ptr<htsFile, HtsFileCloser> in(hts_open(bam_path.c_str(), "rb"));
    if (!in) stop("Failed to open BAM: %s", bam_path.c_str());
    std::unique_ptr<sam_hdr_t, SamHdrCloser> hdr(sam_hdr_read(in.get()));
    if (!hdr) stop("Failed to read BAM header");
    std::unique_ptr<htsFile, HtsFileCloser> out(hts_open(cram_path.c_str(), "wc"));
    if (!out) stop("Failed to open CRAM for writing: %s", cram_path.c_str());
    if (hts_set_opt(out.get(), CRAM_OPT_REFERENCE, ref_path.c_str()) < 0) {
        stop("Failed to set CRAM reference");
    }
    if (sam_hdr_write(out.get(), hdr.get()) < 0) stop("Failed to write CRAM header");
    std::unique_ptr<bam1_t, BamCloser> rec(bam_init1());
    while (sam_read1(in.get(), hdr.get(), rec.get()) >= 0) {
        if (sam_write1(out.get(), hdr.get(), rec.get()) < 0) stop("Failed to write CRAM record");
    }
    out.reset();
    if (sam_index_build(cram_path.c_str(), 0) < 0) {
        stop("Failed to index CRAM file: %s", cram_path.c_str());
    }
#endif
}

// [[Rcpp::export]]
void cpp_build_faidx(std::string fa_path) {
    if (fai_build(fa_path.c_str()) < 0) {
        stop("Failed to build FASTA index: %s", fa_path.c_str());
    }
}

// [[Rcpp::export]]
void cpp_vcf_to_bcf(std::string vcf_path, std::string bcf_path) {
    std::unique_ptr<htsFile, HtsFileCloser> in(bcf_open(vcf_path.c_str(), "r"));
    if (!in) stop("Failed to open VCF: %s", vcf_path.c_str());
    std::unique_ptr<bcf_hdr_t, BcfHdrCloser> hdr(bcf_hdr_read(in.get()));
    if (!hdr) stop("Failed to read VCF header");
    std::unique_ptr<htsFile, HtsFileCloser> out(bcf_open(bcf_path.c_str(), "wb"));
    if (!out) stop("Failed to open BCF for writing: %s", bcf_path.c_str());
    if (bcf_hdr_write(out.get(), hdr.get()) < 0) stop("Failed to write BCF header");
    std::unique_ptr<bcf1_t, BcfRecCloser> rec(bcf_init1());
    while (bcf_read1(in.get(), hdr.get(), rec.get()) >= 0) {
        if (bcf_write1(out.get(), hdr.get(), rec.get()) < 0) stop("Failed to write BCF record");
    }
}
