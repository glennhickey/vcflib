/*
    vcflib C++ library for parsing and manipulating VCF files

    This software is published under the MIT License. See the LICENSE file.
*/

// vcfleftshift: trim and left-align variants against the reference, like bcftools norm -f, but
// never move a variant onto or across a base that another variant on one of its haplotypes
// already describes.
//
// bcftools norm -f places each record by the reference alone.  In a phased VCF, that can slide an
// insertion onto the base of a SNP the same haplotype carries, or a deletion through a tandem
// copy and across that haplotype's own SNPs: the haplotype then has two records describing one
// base, or a SNP inside its own deletion.  Here, each haplotype keeps the end of the last variant
// it carries, and an indel only moves left while it stays clear of that end for every haplotype
// that carries it.  The bases it moves across are reference on all of those haplotypes, so the
// move changes none of their sequences.

#include "vcf-fast-io.hpp"
#include "bcf-fast-io.hpp"

#include <htslib/faidx.h>

#include <getopt.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <set>
#include <string>
#include <string_view>
#include <vector>

using namespace std;
using namespace vcflib::fastio;
using namespace vcflib::bcfio;

namespace {

inline char fast_upper(char c) {
    return static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
}

inline void upper_inplace(std::string& s) {
    for (char& c : s) c = fast_upper(c);
}

inline void write_int64(BgzfOutputStream& w, int64_t v) {
    if (v < 0) {
        w.put_char('-');
        v = -v;
    }
    w.write_uint(static_cast<uint64_t>(v));
}

} // namespace

static void printSummary(char** argv) {
    cerr << "usage: " << argv[0] << " -f ref.fa [options] < in.vcf > out.vcf" << endl
         << endl
         << "Trim and left-align variants against the reference, like bcftools norm -f, but never" << endl
         << "move a variant onto or across a base that another variant on one of its haplotypes" << endl
         << "describes.  Each haplotype (one allele of a sample's GT) remembers where the last" << endl
         << "variant it carries ends, and an indel only moves left while it stays to the right of" << endl
         << "that for every haplotype that carries it.  The bases it moves across are then reference" << endl
         << "on all of them, so no haplotype's sequence changes." << endl
         << endl
         << "Records at the same position that share a haplotype are trimmed but not moved." << endl
         << "Multiallelic and symbolic records are passed through (split with bcftools norm -m -any" << endl
         << "first).  The input must be sorted by position.  Moved records can come out of order:" << endl
         << "sort the output afterwards.  Without genotypes nothing limits a move, as in bcftools norm." << endl
         << endl
         << "options:" << endl
         << "    -f, --fasta-reference FILE  reference (plain or bgzipped FASTA, with .fai)" << endl
         << "    -s, --stats                 print counts of what was trimmed and moved to stderr" << endl
         << "    -h, --help                  this message" << endl
         << endl
         << "Type: transformation" << endl;
}

// reference access, cached in windows since moves read the bases just left of each record
class RefCache {
public:
    RefCache(const string& path) {
        fai = fai_load(path.c_str());
        if (!fai) {
            cerr << "error: could not load reference " << path << endl;
            exit(1);
        }
    }
    ~RefCache() { fai_destroy(fai); }
    // 1-based inclusive range, upper case; empty if out of range or unknown sequence.
    // Returned string_view is valid until the next ensure() call.
    std::string_view getView(const string& chrom, int64_t start, int64_t end) {
        if (start < 1 || end < start) return {};
        if (!ensure(chrom, start, end)) return {};
        return std::string_view(cache.data() + (start - cacheStart), static_cast<size_t>(end - start + 1));
    }
    char getChar(const string& chrom, int64_t pos) {
        if (pos < 1) return '\0';
        if (!ensure(chrom, pos, pos)) return '\0';
        return cache[static_cast<size_t>(pos - cacheStart)];
    }
private:
    bool ensure(const string& chrom, int64_t start, int64_t end) {
        if (chrom != cacheChrom && !faidx_has_seq(fai, chrom.c_str())) {
            cerr << "error: sequence " << chrom << " is not in the reference" << endl;
            exit(1);
        }
        if (chrom != cacheChrom || start < cacheStart || end >= cacheStart + (int64_t)cache.size()) {
            int64_t fetchStart = max<int64_t>(1, start - window);
            int64_t fetchEnd = max(end, start + window);
            hts_pos_t len = 0;
            char* seq = faidx_fetch_seq64(fai, chrom.c_str(), fetchStart - 1, fetchEnd - 1, &len);
            if (!seq || len <= 0) {
                if (seq) free(seq);
                cacheChrom.clear();
                cache.clear();
                return false;
            }
            cache.assign(seq, len);
            free(seq);
            upper_inplace(cache);
            cacheChrom = chrom;
            cacheStart = fetchStart;
            if (end >= cacheStart + (int64_t)cache.size()) return false;
        }
        return true;
    }
    faidx_t* fai = nullptr;
    string cacheChrom;
    int64_t cacheStart = 0;
    string cache;
    static const int64_t window = 1 << 20;
};

struct Record {
    string line;                  // kept as is apart from POS, REF and ALT
    size_t tabs[5];               // positions of the first five tabs in line
    std::vector<uint8_t> raw_bcf; // kept verbatim if !changed in BCF2 mode
    uint32_t l_shared = 0;
    uint32_t l_indiv = 0;
    size_t alleles_off = 0;
    size_t post_alleles_off = 0;
    string chrom;
    int64_t pos = 0;
    string ref;
    vector<string> alts;
    vector<pair<int, int>> calls; // (haplotype, allele > 0) for each called non-reference allele
    bool editable = false;        // biallelic, plain bases
    bool changed = false;
};

static bool plainBases(std::string_view s) {
    if (s.empty()) return false;
    for (char c : s) {
        char u = fast_upper(c);
        if (u != 'A' && u != 'C' && u != 'G' && u != 'T' && u != 'N') return false;
    }
    return true;
}

// parse what's needed out of a data line
static bool parseRecord(string&& line, Record& rec, std::string& cached_fmt, int& cached_gt_idx) {
    rec.line = std::move(line);
    const char* base = rec.line.data();
    const char* end = base + rec.line.size();

    const char* cur = base;
    for (int i = 0; i < 5; ++i) {
        const char* t = find_byte(cur, end, '\t');
        if (t == end) return false;
        rec.tabs[i] = static_cast<size_t>(t - base);
        cur = t + 1;
    }

    rec.chrom.assign(base, rec.tabs[0]);
    // fast non-negative/signed integer parse for POS
    {
        const char* p = base + rec.tabs[0] + 1;
        int64_t v = 0;
        while (p < base + rec.tabs[1] && *p >= '0' && *p <= '9') {
            v = v * 10 + (*p - '0');
            ++p;
        }
        rec.pos = v;
    }

    std::string_view ref_sv(base + rec.tabs[2] + 1, rec.tabs[3] - rec.tabs[2] - 1);
    rec.ref.assign(ref_sv.data(), ref_sv.size());

    std::string_view alt_sv(base + rec.tabs[3] + 1, rec.tabs[4] - rec.tabs[3] - 1);
    rec.alts.clear();
    {
        const char* ap = alt_sv.data();
        const char* aend = ap + alt_sv.size();
        while (ap <= aend) {
            const char* comma = find_byte(ap, aend, ',');
            rec.alts.emplace_back(ap, static_cast<size_t>(comma - ap));
            if (comma == aend) break;
            ap = comma + 1;
        }
    }

    rec.editable = rec.alts.size() == 1 && plainBases(rec.ref) && plainBases(rec.alts[0]);
    upper_inplace(rec.ref);
    if (rec.editable) upper_inplace(rec.alts[0]);

    // genotypes: FORMAT is column 9 (tabs[7]+1 .. tabs[8]), samples follow
    rec.calls.clear();
    const char* t5 = find_byte(cur, end, '\t'); if (t5 == end) return true; // QUAL end
    const char* t6 = find_byte(t5 + 1, end, '\t'); if (t6 == end) return true; // FILTER end
    const char* t7 = find_byte(t6 + 1, end, '\t'); if (t7 == end) return true; // INFO end
    const char* t8 = find_byte(t7 + 1, end, '\t'); if (t8 == end) return true; // FORMAT end

    std::string_view fmt(t7 + 1, static_cast<size_t>(t8 - (t7 + 1)));
    int gtIndex = find_gt_index(fmt, cached_fmt, cached_gt_idx);
    if (gtIndex < 0) return true;

    if (gtIndex == 0 && fmt.size() == 2) {
        // SIMD + scalar single-pass GT-only loop (no per-sample memchr calls)
        int s_idx = 0;
        const char* p = t8 + 1;
        if (GT_BLOCK_SAMPLES > 0) {
            const size_t stride = GT_BLOCK_SAMPLES * 4;
            while (p + stride < end) {
                uint32_t ones = 0;
                if (simd_try_gt_01(p, ones)) {
                    if (ones != 0) {
                        for (size_t h = 0; h < GT_BLOCK_SAMPLES * 2; ++h) {
                            if (p[h * 2] == '1') {
                                rec.calls.emplace_back(s_idx * 2 + static_cast<int>(h), 1);
                            }
                        }
                    }
                    s_idx += static_cast<int>(GT_BLOCK_SAMPLES);
                    p += stride;
                    continue;
                }
                // Parse one sample up to '\t' (or end), then re-enter SIMD loop
                int h = 0, allele = 0;
                bool valid = true, has_digits = false, in_trailing = false;
                auto flush_one = [&]() {
                    if (h <= 1 && valid && has_digits && allele > 0) {
                        rec.calls.emplace_back(s_idx * 2 + h, allele);
                    }
                    ++h; allele = 0; valid = false; has_digits = false;
                };
                while (p < end) {
                    const unsigned char ch = static_cast<unsigned char>(*p++);
                    if (ch == '\t') break;
                    if (!in_trailing) {
                        if (ch == '|' || ch == '/') { flush_one(); valid = true; }
                        else if (ch == ':') { flush_one(); in_trailing = true; }
                        else if (ch >= '0' && ch <= '9') { allele = allele * 10 + (ch - '0'); has_digits = true; }
                        else { valid = false; }
                    }
                }
                if (!in_trailing) flush_one();
                ++s_idx;
            }
        }
        int h = 0;
        int allele = 0;
        bool valid = true;
        bool has_digits = false;
        bool in_trailing = false;
        auto flush_hap = [&]() {
            if (h <= 1 && valid && has_digits && allele > 0) {
                rec.calls.emplace_back(s_idx * 2 + h, allele);
            }
            ++h;
            allele = 0;
            valid = false;
            has_digits = false;
        };
        for (; p < end; ++p) {
            const unsigned char ch = static_cast<unsigned char>(*p);
            if (ch == '\t') {
                if (!in_trailing) flush_hap();
                ++s_idx;
                h = 0;
                allele = 0;
                has_digits = false;
                valid = true;
                in_trailing = false;
            } else if (!in_trailing) {
                if (ch == '|' || ch == '/') {
                    flush_hap();
                    valid = true;
                } else if (ch == ':') {
                    flush_hap();
                    in_trailing = true;
                } else if (ch >= '0' && ch <= '9') {
                    allele = allele * 10 + (ch - '0');
                    has_digits = true;
                } else {
                    valid = false;
                }
            }
        }
        if (!in_trailing) flush_hap();
        return true;
    }

    const char* sp = t8 + 1;
    int s_idx = 0;
    while (sp <= end) {
        const char* s_end = find_byte(sp, end, '\t');
        const char* gt_p = sp;
        bool has_gt = true;
        for (int k = 0; k < gtIndex; ++k) {
            const char* c = find_byte(gt_p, s_end, ':');
            if (c == s_end) {
                has_gt = false;
                break;
            }
            gt_p = c + 1;
        }
        if (has_gt) {
            const char* gt_end = find_byte(gt_p, s_end, ':');
            int h = 0;
            const char* p = gt_p;
            while (p <= gt_end) {
                const char* sep = p;
                while (sep < gt_end && *sep != '|' && *sep != '/') ++sep;
                if (sep > p && !(sep - p == 1 && (*p == '.' || *p == '0'))) {
                    // parse allele integer
                    int allele = 0;
                    bool valid = true;
                    for (const char* d = p; d < sep; ++d) {
                        if (*d >= '0' && *d <= '9') {
                            allele = allele * 10 + (*d - '0');
                        } else {
                            valid = false;
                            break;
                        }
                    }
                    if (valid && allele > 0) {
                        rec.calls.emplace_back(s_idx * 2 + h, allele);
                    }
                }
                ++h;
                if (sep >= gt_end || h > 1) break;
                p = sep + 1;
            }
        }
        ++s_idx;
        if (s_end == end) break;
        sp = s_end + 1;
    }
    return true;
}

// last base an allele describes: its REF minus the suffix it shares with REF
static int64_t alleleEnd(const Record& rec, int allele) {
    const string& r = rec.ref;
    if (allele < 1 || allele > (int)rec.alts.size()) return rec.pos + (int64_t)r.size() - 1;
    const string& a = rec.alts[allele - 1];
    const size_t lim = std::min(r.size(), a.size());
    const size_t i = (lim > 1) ? simd_lcs(r.data() + r.size(), a.data() + a.size(), lim - 1) : 0;
    return rec.pos + (int64_t)(r.size() - i) - 1;
}

struct Stats {
    uint64_t records = 0, trimmed = 0, indels = 0, moved = 0, limited = 0, samePos = 0, refMismatch = 0, skipped = 0;
};

// trim and left-align one biallelic record, not moving it to a position <= limit
static void normalize(Record& rec, RefCache& refs, int64_t limit, bool mayMove, Stats& stats) {
    const string& r_orig = rec.ref;
    const string& a_orig = rec.alts[0];
    int64_t pos = rec.pos;
    if (r_orig == a_orig) return;
    if (refs.getView(rec.chrom, pos, pos + (int64_t)r_orig.size() - 1) != r_orig) {
        ++stats.refMismatch;
        return;
    }
    if (r_orig.size() != a_orig.size()) ++stats.indels;

    size_t r_len = r_orig.size();
    size_t a_len = a_orig.size();
    std::string shifted; // bases fetched while shifting left, in reverse order (shifted[0] is rightmost)

    auto get_back = [&](const std::string& orig, size_t cur_len) -> char {
        if (cur_len > shifted.size()) {
            return orig[cur_len - shifted.size() - 1];
        }
        return shifted[shifted.size() - cur_len];
    };

    auto get_front = [&](const std::string& orig, size_t cur_len, size_t idx) -> char {
        if (idx < shifted.size()) {
            return shifted[shifted.size() - 1 - idx];
        }
        return orig[idx - shifted.size()];
    };

    bool wanted = false; // would have moved further without the limit
    while (r_len > 0 && a_len > 0 && get_back(r_orig, r_len) == get_back(a_orig, a_len)) {
        if (r_len > 1 && a_len > 1) {
            // drop a shared last base: no move
            --r_len;
            --a_len;
            continue;
        }
        // one allele would be empty: move left one base, taking that base as the new anchor
        if (pos - 1 < 1) break;
        if (!mayMove || pos - 1 <= limit) {
            wanted = true;
            break;
        }
        char b = refs.getChar(rec.chrom, pos - 1);
        if (b == '\0') break;
        shifted.push_back(b);
        --pos;
    }

    // drop shared first bases, keeping one
    size_t ltrim = 0;
    while (r_len - ltrim > 1 && a_len - ltrim > 1 &&
           get_front(r_orig, r_len, ltrim) == get_front(a_orig, a_len, ltrim)) {
        ++ltrim;
        ++pos;
    }

    if (wanted) ++stats.limited;
    if (pos < rec.pos) ++stats.moved;

    size_t final_r_len = r_len - ltrim;
    size_t final_a_len = a_len - ltrim;
    if (pos != rec.pos || final_r_len != r_orig.size() || final_a_len != a_orig.size() || !shifted.empty()) {
        string r_new;
        r_new.reserve(final_r_len);
        for (size_t i = ltrim; i < r_len; ++i) r_new.push_back(get_front(r_orig, r_len, i));

        string a_new;
        a_new.reserve(final_a_len);
        for (size_t i = ltrim; i < a_len; ++i) a_new.push_back(get_front(a_orig, a_len, i));

        if (r_new != rec.ref || a_new != rec.alts[0] || pos != rec.pos) {
            if (pos >= rec.pos) ++stats.trimmed;
            rec.ref = std::move(r_new);
            rec.alts[0] = std::move(a_new);
            rec.pos = pos;
            rec.changed = true;
        }
    }
}

static bool parseBcfRecord(std::vector<uint8_t>&& raw,
                           uint32_t l_shared,
                           uint32_t l_indiv,
                           const BcfHeader& hdr,
                           int32_t id_GT,
                           Record& rec) {
    rec.raw_bcf = std::move(raw);
    rec.l_shared = l_shared;
    rec.l_indiv = l_indiv;
    const uint8_t* shared = rec.raw_bcf.data() + 8;
    const uint8_t* indiv = shared + l_shared;

    int32_t chrom_id = 0, pos0 = 0;
    uint16_t n_allele = 0;
    uint32_t n_fmt_sample = 0;
    std::memcpy(&chrom_id, shared, 4);
    std::memcpy(&pos0, shared + 4, 4);
    std::memcpy(&n_allele, shared + 18, 2);
    std::memcpy(&n_fmt_sample, shared + 20, 4);
    const uint8_t n_fmt = static_cast<uint8_t>(n_fmt_sample >> 24);
    const uint32_t n_samples = n_fmt_sample & 0x00ffffffu;

    rec.chrom = hdr.contig_name(chrom_id);
    rec.pos = static_cast<int64_t>(pos0) + 1;

    size_t cur = BCF_FIXED_SHARED_LEN;
    uint8_t vt = 0;
    size_t vc = 0;
    const uint8_t* vp = nullptr;
    if (!read_typed(shared, l_shared, cur, vt, vc, vp)) return false; // skip ID
    rec.alleles_off = cur;

    std::string_view sv;
    rec.ref.clear();
    rec.alts.clear();
    if (n_allele >= 1) {
        if (!read_bcf_str(shared, l_shared, cur, sv, true)) return false;
        rec.ref.assign(sv.data(), sv.size());
    }
    if (n_allele > 1) {
        rec.alts.reserve(n_allele - 1);
        for (uint16_t a = 1; a < n_allele; ++a) {
            if (!read_bcf_str(shared, l_shared, cur, sv, true)) return false;
            rec.alts.emplace_back(sv.data(), sv.size());
        }
    }
    rec.post_alleles_off = cur;

    rec.editable = (rec.alts.size() == 1 && plainBases(rec.ref) && plainBases(rec.alts[0]));
    upper_inplace(rec.ref);
    if (rec.editable) upper_inplace(rec.alts[0]);

    rec.calls.clear();
    uint8_t gt_type = 0;
    size_t ploidy = 0;
    const uint8_t* gt_data = nullptr;
    if (!locate_format_gt(indiv, l_indiv, n_fmt, n_samples, id_GT, gt_type, ploidy, gt_data) ||
        ploidy == 0 || (gt_type != 1 && gt_type != 2 && gt_type != 3)) {
        return true;
    }

    uint32_t s = 0;
    if (gt_type == 1 && ploidy == 2) {
        // 64-bit word skip over 4 diploid samples at a time when all alleles are missing or ref (0..3).
        while (s + 4 <= n_samples) {
            uint64_t word = 0;
            std::memcpy(&word, gt_data + s * 2, 8);
            if ((word & 0xFCFCFCFCFCFCFCFCULL) == 0) {
                s += 4;
                continue;
            }
            for (int h = 0; h < 2; ++h) {
                const int8_t raw_g = static_cast<int8_t>(gt_data[s * 2 + h]);
                if (raw_g == BCF_INT8_VECTOR_END) break;
                if (raw_g >= 4) rec.calls.emplace_back(static_cast<int>(s) * 2 + h, (raw_g >> 1) - 1);
            }
            ++s;
        }
    }
    const size_t max_h = std::min<size_t>(ploidy, 2);
    for (; s < n_samples; ++s) {
        for (size_t h = 0; h < max_h; ++h) {
            int32_t v = 0;
            int32_t vend = BCF_INT8_VECTOR_END;
            if (gt_type == 1) {
                v = static_cast<int8_t>(gt_data[s * ploidy + h]);
                vend = BCF_INT8_VECTOR_END;
            } else if (gt_type == 2) {
                int16_t x = 0;
                std::memcpy(&x, gt_data + (s * ploidy + h) * 2, 2);
                v = x;
                vend = BCF_INT16_VECTOR_END;
            } else {
                std::memcpy(&v, gt_data + (s * ploidy + h) * 4, 4);
                vend = BCF_INT32_VECTOR_END;
            }
            if (v == vend) break;
            if (v >= 4) rec.calls.emplace_back(static_cast<int>(s) * 2 + static_cast<int>(h), (v >> 1) - 1);
        }
    }
    return true;
}

static void writeBcfRecord(const Record& rec, BgzfOutputStream& writer, std::vector<uint8_t>& scratch_shared) {
    if (!rec.changed) {
        writer.write(rec.raw_bcf.data(), rec.raw_bcf.size());
        return;
    }
    const uint8_t* shared = rec.raw_bcf.data() + 8;
    const uint8_t* indiv = shared + rec.l_shared;
    scratch_shared.clear();
    scratch_shared.reserve(rec.l_shared + 16);
    scratch_shared.insert(scratch_shared.end(), shared, shared + rec.alleles_off);
    const int32_t pos0 = static_cast<int32_t>(rec.pos > 0 ? rec.pos - 1 : 0);
    const int32_t rlen = static_cast<int32_t>(rec.ref.size());
    std::memcpy(scratch_shared.data() + 4, &pos0, 4);
    std::memcpy(scratch_shared.data() + 8, &rlen, 4);
    append_typed_str(scratch_shared, rec.ref);
    append_typed_str(scratch_shared, rec.alts[0]);
    scratch_shared.insert(scratch_shared.end(), shared + rec.post_alleles_off, shared + rec.l_shared);
    const uint32_t out_l_shared = static_cast<uint32_t>(scratch_shared.size());
    writer.write(&out_l_shared, 4);
    writer.write(&rec.l_indiv, 4);
    writer.write(scratch_shared.data(), scratch_shared.size());
    if (rec.l_indiv > 0) writer.write(indiv, rec.l_indiv);
}

static void writeRecord(const Record& rec, BgzfOutputStream& writer) {
    if (!rec.changed) {
        writer.write(rec.line);
        writer.put_char('\n');
        return;
    }
    const string& l = rec.line;
    // CHROM, POS, the ID with the tabs around it, REF, ALT, then the rest from the fifth tab on
    writer.write(rec.chrom);
    writer.put_char('\t');
    write_int64(writer, rec.pos);
    writer.write(l.data() + rec.tabs[1], rec.tabs[2] - rec.tabs[1] + 1);
    writer.write(rec.ref);
    writer.put_char('\t');
    writer.write(rec.alts[0]);
    writer.write(l.data() + rec.tabs[4], l.size() - rec.tabs[4]);
    writer.put_char('\n');
}

// all records at one position: limits come from earlier positions only, so their order
// within the group does not matter
static void processGroup(vector<Record>& group, vector<int64_t>& lastEnd, vector<int>& count,
                         RefCache& refs, Stats& stats, BgzfOutputStream& writer,
                         bool is_bcf, std::vector<uint8_t>& scratch_shared) {
    std::fill(count.begin(), count.end(), 0);
    for (const auto& rec : group) {
        for (const auto& call : rec.calls) {
            if (call.first >= (int)lastEnd.size()) lastEnd.resize(call.first + 1, 0);
            if (call.first >= (int)count.size()) count.resize(call.first + 1, 0);
            ++count[call.first];
        }
    }
    for (auto& rec : group) {
        ++stats.records;
        if (!rec.editable) {
            ++stats.skipped;
            continue;
        }
        int64_t limit = 0;
        bool mayMove = true;
        for (const auto& call : rec.calls) {
            limit = max(limit, lastEnd[call.first]);
            if (count[call.first] > 1) mayMove = false;
        }
        if (!mayMove) ++stats.samePos;
        normalize(rec, refs, limit, mayMove, stats);
    }
    for (const auto& rec : group) {
        for (const auto& call : rec.calls) {
            lastEnd[call.first] = max(lastEnd[call.first], alleleEnd(rec, call.second));
        }
        if (is_bcf) writeBcfRecord(rec, writer, scratch_shared);
        else writeRecord(rec, writer);
    }
    group.clear();
}

int main(int argc, char** argv) {
    string fasta;
    bool printStats = false;
    const char* output_type = nullptr;
    const char* output_file = nullptr;
    int threads = 1;
    static struct option longOptions[] = {
        {"fasta-reference", required_argument, 0, 'f'},
        {"stats", no_argument, 0, 's'},
        {"help", no_argument, 0, 'h'},
        {"output-type", required_argument, 0, 'O'},
        {"output", required_argument, 0, 'o'},
        {"threads", required_argument, 0, 't'},
        {0, 0, 0, 0}};
    int c;
    while ((c = getopt_long(argc, argv, "f:shO:o:t:", longOptions, nullptr)) != -1) {
        switch (c) {
        case 'f': fasta = optarg; break;
        case 's': printStats = true; break;
        case 'O': output_type = optarg; break;
        case 'o': output_file = optarg; break;
        case 't': threads = std::max(1, std::atoi(optarg)); break;
        case 'h': printSummary(argv); return 0;
        default: printSummary(argv); return 1;
        }
    }
    if (fasta.empty()) {
        printSummary(argv);
        return 1;
    }
    RefCache refs(fasta);
    Stats stats;
    vector<int64_t> lastEnd;
    vector<int> count;
    vector<Record> group;
    set<string> doneChroms;
    std::vector<uint8_t> scratch_shared;

    const char* in_filename = (optind < argc) ? argv[optind] : nullptr;
    const int io_threads = (threads > 1) ? std::min(threads, 4) : 1;
    std::string io_err;
    BgzfInputStream in_stream;
    if (!in_stream.open(in_filename, io_threads, io_err)) {
        cerr << "error: " << io_err << endl;
        return 1;
    }
    bool is_bcf = false;
    if (!in_stream.peek_is_bcf(is_bcf, io_err)) {
        cerr << "error: " << io_err << endl;
        return 1;
    }
    OutFormat out_fmt = OutFormat::VcfPlain;
    int out_level = 4;
    if (!parse_output_spec(output_type, output_file, is_bcf, out_fmt, out_level, io_err)) {
        cerr << "error: " << io_err << endl;
        return 1;
    }
    BgzfOutputStream writer;
    if (!writer.open(output_file, out_fmt, out_level, io_threads, io_err)) {
        cerr << "error: " << io_err << endl;
        return 1;
    }

    string chrom;
    int64_t lastPos = 0;

    if (is_bcf) {
        BcfHeader hdr;
        if (!hdr.read_from(in_stream, io_err)) {
            cerr << "error: " << io_err << endl;
            return 1;
        }
        const int32_t id_GT = hdr.find_id("GT");
        hdr.write_to(writer);

        std::vector<uint8_t> raw;
        uint32_t l_shared = 0, l_indiv = 0;
        int rc = 0;
        while ((rc = in_stream.next_bcf_record(raw, l_shared, l_indiv)) == 1) {
            Record rec;
            if (!parseBcfRecord(std::move(raw), l_shared, l_indiv, hdr, id_GT, rec)) {
                cerr << "error: corrupt BCF2 record" << endl;
                return 1;
            }
            if (rec.chrom != chrom) {
                if (!group.empty()) processGroup(group, lastEnd, count, refs, stats, writer, true, scratch_shared);
                if (!chrom.empty()) doneChroms.insert(chrom);
                if (doneChroms.count(rec.chrom)) {
                    cerr << "error: input is not sorted: " << rec.chrom << " appears again after " << chrom << endl;
                    return 1;
                }
                chrom = rec.chrom;
                lastPos = 0;
                fill(lastEnd.begin(), lastEnd.end(), 0);
            } else if (rec.pos < lastPos) {
                cerr << "error: input is not sorted: " << chrom << ":" << rec.pos << " after " << chrom << ":" << lastPos << endl;
                return 1;
            } else if (rec.pos != lastPos && !group.empty()) {
                processGroup(group, lastEnd, count, refs, stats, writer, true, scratch_shared);
            }
            lastPos = rec.pos;
            group.push_back(std::move(rec));
        }
        if (rc < 0) {
            cerr << "error: corrupt or truncated BCF2 record" << endl;
            return 1;
        }
        if (!group.empty()) processGroup(group, lastEnd, count, refs, stats, writer, true, scratch_shared);
    } else {
        string line;
        string cached_fmt;
        int cached_gt_idx = -1;
        while (in_stream.next_line(line)) {
            if (line.empty()) continue;
            if (line[0] == '#') {
                writer.write(line);
                writer.put_char('\n');
                continue;
            }
            Record rec;
            if (!parseRecord(std::move(line), rec, cached_fmt, cached_gt_idx)) {
                cerr << "error: could not parse VCF line: " << rec.line.substr(0, 200) << endl;
                return 1;
            }
            if (rec.chrom != chrom) {
                if (!group.empty()) processGroup(group, lastEnd, count, refs, stats, writer, false, scratch_shared);
                if (!chrom.empty()) doneChroms.insert(chrom);
                if (doneChroms.count(rec.chrom)) {
                    cerr << "error: input is not sorted: " << rec.chrom << " appears again after " << chrom << endl;
                    return 1;
                }
                chrom = rec.chrom;
                lastPos = 0;
                fill(lastEnd.begin(), lastEnd.end(), 0);
            } else if (rec.pos < lastPos) {
                cerr << "error: input is not sorted: " << chrom << ":" << rec.pos << " after " << chrom << ":" << lastPos << endl;
                return 1;
            } else if (rec.pos != lastPos && !group.empty()) {
                processGroup(group, lastEnd, count, refs, stats, writer, false, scratch_shared);
            }
            lastPos = rec.pos;
            group.push_back(std::move(rec));
        }
        if (!group.empty()) processGroup(group, lastEnd, count, refs, stats, writer, false, scratch_shared);
    }
    if (!writer.close(io_err)) {
        cerr << "error: " << io_err << endl;
        return 1;
    }
    in_stream.close();
    if (printStats) {
        cerr << "records\t" << stats.records << endl
             << "not biallelic or not plain bases (passed through)\t" << stats.skipped << endl
             << "REF does not match the reference (passed through)\t" << stats.refMismatch << endl
             << "indels\t" << stats.indels << endl
             << "moved left\t" << stats.moved << endl
             << "trimmed in place\t" << stats.trimmed << endl
             << "stopped short of a variant on one of their haplotypes\t" << stats.limited << endl
             << "shares its position with another record on one of its haplotypes (not moved)\t" << stats.samePos << endl;
    }
    return 0;
}
