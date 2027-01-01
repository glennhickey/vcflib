/*
    vcflib C++ library for parsing and manipulating VCF files

    This software is published under the MIT License. See the LICENSE file.
*/

// vcfmergeduplicates: fast C++17 drop-in replacement for Han-Cao/collapse-bubble's
// merge_duplicates.py with 64-bit bitvector haplotype math, native VCF/BGZF/BCF2
// streaming I/O, optional --drop-ac0, and optional --join-same-ref (matching
// Cactus's join_same_ref_records).

#include "vcf-fast-io.hpp"
#include "bcf-fast-io.hpp"

#include <getopt.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <map>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

using namespace vcflib::fastio;
using namespace vcflib::bcfio;

namespace {

enum class ConcatMethod : uint8_t { Position, Repeat, None };
enum class TrackMode : uint8_t { None, ID, AT };

struct Options {
    const char* in_path = nullptr;
    const char* out_path = nullptr;
    const char* output_type = nullptr;
    ConcatMethod concat = ConcatMethod::Position;
    bool has_max_repeat = false;
    size_t max_repeat = 0;
    TrackMode track = TrackMode::None;
    int threads = 1;
    bool merge_mis_as_ref = false;
    bool keep_order = false;
    bool drop_ac0 = false;
    bool join_same_ref = false;
    bool quiet = false;
    bool debug = false;
};

struct Counter {
    uint64_t input = 0;
    uint64_t output = 0;
    uint64_t merge = 0;
    uint64_t concat = 0;
};

struct InfoDef {
    std::string number;
    std::string type;
};

inline void upper_inplace(std::string& s) {
    for (char& c : s) {
        if (c >= 'a' && c <= 'z') c = static_cast<char>(c - ('a' - 'A'));
    }
}

inline bool is_indel(std::string_view ref, std::string_view alt) noexcept {
    if (ref.empty() || alt.empty() || ref[0] != alt[0]) return false;
    return (ref.size() != 1) != (alt.size() != 1);
}

inline std::string_view get_indel_seq(std::string_view ref, std::string_view alt) noexcept {
    return (ref.size() == 1) ? alt.substr(1) : ref.substr(1);
}

// O(n) KMP minimal repeating motif matching merge_duplicates.py:find_rep_motif
inline std::string find_rep_motif(std::string_view allele) {
    const size_t n = allele.size();
    if (n == 0) return {};
    std::vector<size_t> nxt(n, 0);
    for (size_t i = 1; i < n; ++i) {
        size_t k = nxt[i - 1];
        while (true) {
            if (allele[i] == allele[k]) {
                nxt[i] = k + 1;
                break;
            }
            if (k == 0) {
                nxt[i] = 0;
                break;
            }
            k = nxt[k - 1];
        }
    }
    const size_t rep_len = n - nxt[n - 1];
    if (n % rep_len != 0) return std::string(allele);
    return std::string(allele.substr(0, rep_len));
}

inline std::string format_af(uint64_t ac, uint64_t an) {
    if (an == 0 || ac == 0) return "0";
    const float f = static_cast<float>(static_cast<double>(ac) / static_cast<double>(an));
    char buf[32];
    const int n = std::snprintf(buf, sizeof(buf), "%.6g", static_cast<double>(f));
    return (n > 0) ? std::string(buf, static_cast<size_t>(n)) : std::string("0");
}

inline bool starts_with(std::string_view s, std::string_view pfx) noexcept {
    return s.size() >= pfx.size() && s.compare(0, pfx.size(), pfx) == 0;
}

inline bool parse_i64_strict(std::string_view sv, int64_t& out) noexcept {
    if (sv.empty()) return false;
    size_t i = 0;
    bool neg = false;
    if (sv[0] == '-') {
        neg = true;
        i = 1;
        if (i == sv.size()) return false;
    }
    uint64_t v = 0;
    for (; i < sv.size(); ++i) {
        const char ch = sv[i];
        if (ch < '0' || ch > '9') return false;
        v = v * 10 + static_cast<uint64_t>(ch - '0');
    }
    out = neg ? -static_cast<int64_t>(v) : static_cast<int64_t>(v);
    return true;
}

inline uint64_t bit_popcount(const std::vector<uint64_t>& words) noexcept {
    uint64_t total = 0;
    for (uint64_t w : words) total += static_cast<uint64_t>(__builtin_popcountll(w));
    return total;
}

inline void add_id_htslib(std::string& ids, std::string_view new_id) {
    if (new_id.empty() || new_id == ".") return;
    if (ids.empty() || ids == ".") {
        ids.assign(new_id.data(), new_id.size());
        return;
    }
    size_t start = 0;
    while (start <= ids.size()) {
        const size_t i = ids.find(new_id, start);
        if (i == std::string::npos) break;
        const size_t end = i + new_id.size();
        const bool left_ok = (i == 0 || ids[i - 1] == ';');
        const bool right_ok = (end == ids.size() || ids[end] == ';');
        if (left_ok && right_ok) return;
        start = i + 1;
    }
    ids.push_back(';');
    ids.append(new_id.data(), new_id.size());
}

inline std::vector<std::string_view> split_sv(std::string_view s, char delim) {
    std::vector<std::string_view> out;
    if (s.empty()) return out;
    const char* p = s.data();
    const char* end = p + s.size();
    while (p <= end) {
        const char* d = find_byte(p, end, delim);
        out.emplace_back(p, static_cast<size_t>(d - p));
        if (d == end) break;
        p = d + 1;
    }
    return out;
}

inline void append_joined_sv(std::string& out, const std::vector<std::string>& items, char delim) {
    for (size_t i = 0; i < items.size(); ++i) {
        if (i > 0) out.push_back(delim);
        out.append(items[i]);
    }
}

struct JoinedGtSlot {
    int32_t allele = -1; // -1 missing, >=0 allele index
    bool phased = false;
    bool present = false; // false = vector_end
};

inline void merge_gt_arrays(std::vector<std::vector<JoinedGtSlot>>& dest,
                            size_t& dest_width,
                            const std::vector<std::vector<JoinedGtSlot>>& src_in,
                            size_t src_width,
                            const std::vector<int32_t>& allele_map) {
    const bool ploidy_changed = (dest_width != src_width);
    const size_t width = std::max(dest_width, src_width);
    for (size_t s = 0; s < dest.size(); ++s) {
        if (dest[s].size() < width) dest[s].resize(width);
        auto& gt = dest[s];
        const auto& gt2 = src_in[s];
        for (size_t k2 = 0; k2 < width; ++k2) {
            if (k2 >= gt2.size() || !gt2[k2].present) {
                if (ploidy_changed && gt[k2].present && gt[k2].allele < 0) {
                    gt[k2] = JoinedGtSlot{};
                }
                break;
            }
            const int32_t allele = gt2[k2].allele;
            if (allele < 0) continue;
            if (allele == 0 && gt[k2].present && gt[k2].allele >= 0) continue;
            const int32_t joined_allele = (allele >= 0 && static_cast<size_t>(allele) < allele_map.size())
                ? allele_map[static_cast<size_t>(allele)]
                : -1;
            if (!gt[k2].present || gt[k2].allele <= 0) {
                gt[k2].allele = joined_allele;
                gt[k2].phased = gt[k2].present && gt[k2].phased;
                gt[k2].present = true;
            } else {
                for (size_t k = 0; k < width; ++k) {
                    if (!gt[k].present || gt[k].allele <= 0) {
                        gt[k].allele = joined_allele;
                        gt[k].phased = false;
                        gt[k].present = true;
                        break;
                    }
                }
            }
        }
    }
    dest_width = width;
}

inline void printSummary(const char* prog) {
    std::cerr << "usage: " << prog << " [options] [file]\n\n"
              << "Merge duplicated and overlapping variants in a sorted, phased biallelic VCF or BCF2.\n\n"
              << "options:\n"
              << "    -i, --invcf FILE              Input sorted, phased VCF/VCF.GZ/BCF/UBCF (default: stdin)\n"
              << "    -o, --outvcf, --output FILE   Output file (default: stdout)\n"
              << "    -O, --output-type TYPE        v, z[0-9], b[0-9], or u (auto-detected from -o/input)\n"
              << "    -c, --concat MODE             position (default), repeat, or none\n"
              << "    -m, --max-repeat INT          Maximum indel size to consider for -c repeat\n"
              << "    -t, --track MODE              Track merged/concatenated records by ID or AT\n"
              << "    -@, --threads INT             BGZF I/O threads (default: 1)\n"
              << "        --merge-mis-as-ref        Convert missing genotypes to ref when merging with non-missing\n"
              << "        --keep-order              Keep input record order at each position\n"
              << "        --drop-ac0                Drop records with AC=0 after merging\n"
              << "        --join-same-ref           Join records sharing CHROM, POS, and REF into multiallelics\n"
              << "    -q, --quiet                   Suppress info log messages on stderr\n"
              << "        --debug                   Enable debug log messages on stderr\n"
              << "    -h, --help                    Show this help message and exit\n";
}

// ============================================================================
// VCF Text Mode Implementation
// ============================================================================

struct VcfInfoKV {
    std::string key;
    std::string val;
    bool has_eq = false;
};

struct VcfVar {
    std::string raw_line; // populated for original records; empty for concat-created records
    std::string chrom;
    int64_t pos = 0;
    std::string id;
    std::string ref;
    std::string alt;
    std::string qual;
    std::string filter;
    std::string info_raw;
    std::string format_str;
    std::vector<std::string> sample_trailing; // empty when FORMAT == "GT"
    bool has_format = false;
    bool gt_only = true;
    std::string at_ref;
    std::string at_alt;
    bool has_at = false;
    bool has_concat = false;
    std::string concat_first_elem;
    std::string dup_out;
    std::string concat_out;
    uint64_t ac = 0;
    uint64_t an = 0;
    std::vector<uint64_t> alt_bits;
    std::vector<uint64_t> ref_bits;
};

inline bool vcf_is_unphased(const std::string& line) {
    const char* base = line.data();
    const char* end = base + line.size();
    const char* cur = base;
    const char* tabs[9];
    for (int i = 0; i < 9; ++i) {
        const char* t = find_byte(cur, end, '\t');
        tabs[i] = t;
        if (t == end) return false;
        cur = t + 1;
    }
    std::string_view fmt(tabs[7] + 1, static_cast<size_t>(tabs[8] - (tabs[7] + 1)));
    if (fmt == "GT") {
        const char* s = tabs[8] + 1;
        return std::memchr(s, '/', static_cast<size_t>(end - s)) != nullptr;
    }
    std::string dummy;
    int gt_idx = -1;
    gt_idx = find_gt_index(fmt, dummy, gt_idx);
    if (gt_idx < 0) return false;
    const char* sp = tabs[8] + 1;
    while (sp <= end) {
        const char* s_end = find_byte(sp, end, '\t');
        const char* gp = sp;
        bool ok = true;
        for (int k = 0; k < gt_idx; ++k) {
            const char* c = find_byte(gp, s_end, ':');
            if (c == s_end) { ok = false; break; }
            gp = c + 1;
        }
        if (ok) {
            const char* ge = find_byte(gp, s_end, ':');
            if (std::memchr(gp, '/', static_cast<size_t>(ge - gp)) != nullptr) return true;
        }
        if (s_end == end) break;
        sp = s_end + 1;
    }
    return false;
}

inline bool vcf_singleton_is_ac0(const std::string& line) {
    const char* base = line.data();
    const char* end = base + line.size();
    const char* cur = base;
    const char* tabs[9];
    int n_tabs = 0;
    for (int i = 0; i < 9; ++i) {
        const char* t = find_byte(cur, end, '\t');
        tabs[i] = t;
        if (t == end) { n_tabs = i; break; }
        n_tabs = i + 1;
        cur = t + 1;
    }
    if (n_tabs < 9) return false;
    std::string_view fmt(tabs[7] + 1, static_cast<size_t>(tabs[8] - (tabs[7] + 1)));
    std::string dummy;
    int gt_idx = -1;
    gt_idx = find_gt_index(fmt, dummy, gt_idx);
    if (gt_idx < 0) return false;

    const char* p = tabs[8] + 1;
    if (gt_idx == 0 && fmt.size() == 2) {
        if (GT_BLOCK_SAMPLES > 0) {
            const size_t stride = GT_BLOCK_SAMPLES * 4;
            while (p + stride < end) {
                uint32_t ones = 0;
                if (simd_try_gt_01(p, ones)) {
                    if (ones > 0) return false;
                    p += stride;
                    continue;
                }
                bool in_tr = false, is_miss = false;
                uint64_t val = 0;
                bool has_d = false;
                while (p < end) {
                    const char ch = *p++;
                    if (ch == '\t') break;
                    if (!in_tr) {
                        if (ch == '|' || ch == '/') {
                            if (!is_miss && has_d && val > 0) return false;
                            is_miss = false; has_d = false; val = 0;
                        } else if (ch == ':') {
                            if (!is_miss && has_d && val > 0) return false;
                            in_tr = true;
                        } else if (ch == '.') is_miss = true;
                        else if (ch >= '0' && ch <= '9') { val = val * 10 + (ch - '0'); has_d = true; }
                    }
                }
                if (!in_tr && !is_miss && has_d && val > 0) return false;
            }
        }
        bool in_tr = false, is_miss = false, has_d = false;
        uint64_t val = 0;
        for (; p < end; ++p) {
            const char ch = *p;
            if (ch == '\t') {
                if (!in_tr && !is_miss && has_d && val > 0) return false;
                in_tr = false; is_miss = false; has_d = false; val = 0;
            } else if (!in_tr) {
                if (ch == '|' || ch == '/') {
                    if (!is_miss && has_d && val > 0) return false;
                    is_miss = false; has_d = false; val = 0;
                } else if (ch == ':') {
                    if (!is_miss && has_d && val > 0) return false;
                    in_tr = true;
                } else if (ch == '.') is_miss = true;
                else if (ch >= '0' && ch <= '9') { val = val * 10 + (ch - '0'); has_d = true; }
            }
        }
        if (!in_tr && !is_miss && has_d && val > 0) return false;
        return true;
    }

    const char* sp = tabs[8] + 1;
    while (sp <= end) {
        const char* s_end = find_byte(sp, end, '\t');
        const char* gp = sp;
        bool ok = true;
        for (int k = 0; k < gt_idx; ++k) {
            const char* c = find_byte(gp, s_end, ':');
            if (c == s_end) { ok = false; break; }
            gp = c + 1;
        }
        if (ok) {
            const char* ge = find_byte(gp, s_end, ':');
            const char* q = gp;
            while (q <= ge) {
                const char* sep = q;
                while (sep < ge && *sep != '|' && *sep != '/') ++sep;
                if (sep > q && !(sep - q == 1 && (*q == '.' || *q == '0'))) {
                    int64_t val = 0;
                    if (parse_i64_strict(std::string_view(q, static_cast<size_t>(sep - q)), val) && val > 0) {
                        return false;
                    }
                }
                if (sep >= ge) break;
                q = sep + 1;
            }
        }
        if (s_end == end) break;
        sp = s_end + 1;
    }
    return true;
}

inline bool extract_chrom_pos_vcf(const std::string& line, std::string_view& chrom, int64_t& pos) {
    const char* base = line.data();
    const char* end = base + line.size();
    const char* t0 = find_byte(base, end, '\t');
    if (t0 == end) return false;
    const char* t1 = find_byte(t0 + 1, end, '\t');
    if (t1 == end) return false;
    chrom = std::string_view(base, static_cast<size_t>(t0 - base));
    return parse_i64_strict(std::string_view(t0 + 1, static_cast<size_t>(t1 - (t0 + 1))), pos);
}

inline bool parse_vcf_var(std::string&& raw_line,
                          TrackMode track,
                          bool is_first_in_batch,
                          std::vector<uint32_t>& sample_ploidy,
                          size_t& total_haps,
                          VcfVar& out,
                          std::string& err) {
    out = VcfVar{};
    const char* base = raw_line.data();
    const char* end = base + raw_line.size();
    const char* cur = base;
    const char* tabs[9];
    int n_tabs = 0;
    for (int i = 0; i < 9; ++i) {
        const char* t = find_byte(cur, end, '\t');
        tabs[i] = t;
        if (t == end) { n_tabs = i; break; }
        n_tabs = i + 1;
        cur = t + 1;
    }
    if (n_tabs < 7) {
        err = "broken VCF record (less than 8 fields)";
        return false;
    }
    out.chrom.assign(base, static_cast<size_t>(tabs[0] - base));
    if (!parse_i64_strict(std::string_view(tabs[0] + 1, static_cast<size_t>(tabs[1] - (tabs[0] + 1))), out.pos)) {
        err = "invalid POS field at " + out.chrom;
        return false;
    }
    out.id.assign(tabs[1] + 1, static_cast<size_t>(tabs[2] - (tabs[1] + 1)));
    out.ref.assign(tabs[2] + 1, static_cast<size_t>(tabs[3] - (tabs[2] + 1)));
    out.alt.assign(tabs[3] + 1, static_cast<size_t>(tabs[4] - (tabs[3] + 1)));
    out.qual.assign(tabs[4] + 1, static_cast<size_t>(tabs[5] - (tabs[4] + 1)));
    out.filter.assign(tabs[5] + 1, static_cast<size_t>(tabs[6] - (tabs[5] + 1)));
    out.info_raw.assign(tabs[6] + 1, static_cast<size_t>(tabs[7] - (tabs[6] + 1)));

    if (out.ref.empty() || out.ref == "." || out.alt.empty() || out.alt == ".") {
        err = "ValueError: REF and ALT alleles must be provided at " + out.chrom + ":" + std::to_string(out.pos);
        return false;
    }
    if (out.alt.find(',') != std::string::npos) {
        const size_t n_alts = static_cast<size_t>(std::count(out.alt.begin(), out.alt.end(), ',')) + 1;
        err = "ValueError: Only biallelic variants are supported, found " + std::to_string(n_alts) +
              " alts at " + out.chrom + ":" + std::to_string(out.pos);
        return false;
    }
    upper_inplace(out.ref);
    upper_inplace(out.alt);

    if (track == TrackMode::AT && out.info_raw != ".") {
        const char* ip = out.info_raw.data();
        const char* iend = ip + out.info_raw.size();
        while (ip <= iend) {
            const char* semi = find_byte(ip, iend, ';');
            std::string_view kv(ip, static_cast<size_t>(semi - ip));
            if (starts_with(kv, "AT=")) {
                std::string_view av = kv.substr(3);
                const char* comma = find_byte(av.data(), av.data() + av.size(), ',');
                if (comma < av.data() + av.size()) {
                    out.at_ref.assign(av.data(), static_cast<size_t>(comma - av.data()));
                    const char* a2 = comma + 1;
                    const char* comma2 = find_byte(a2, av.data() + av.size(), ',');
                    out.at_alt.assign(a2, static_cast<size_t>(comma2 - a2));
                    out.has_at = true;
                }
                break;
            }
            if (semi == iend) break;
            ip = semi + 1;
        }
    }

    if (n_tabs >= 9) {
        out.has_format = true;
        out.format_str.assign(tabs[7] + 1, static_cast<size_t>(tabs[8] - (tabs[7] + 1)));
        out.gt_only = (out.format_str == "GT");
        std::string dummy;
        int gt_idx = -1;
        gt_idx = find_gt_index(out.format_str, dummy, gt_idx);
        if (gt_idx < 0) {
            err = "missing GT field in FORMAT at " + out.chrom + ":" + std::to_string(out.pos);
            return false;
        }

        if (is_first_in_batch) {
            sample_ploidy.clear();
            total_haps = 0;
        }
        const size_t n_words_init = is_first_in_batch ? 0 : ((total_haps + 63) / 64);
        if (!is_first_in_batch) {
            out.alt_bits.assign(n_words_init, 0);
            out.ref_bits.assign(n_words_init, 0);
        }
        std::vector<int8_t> tmp_gt;
        if (is_first_in_batch) tmp_gt.reserve(512);

        const char* sp = tabs[8] + 1;
        size_t s_idx = 0;
        size_t h_idx = 0;
        while (sp <= end) {
            const char* s_end = find_byte(sp, end, '\t');
            if (!out.gt_only) {
                const char* colon = find_byte(sp, s_end, ':');
                if (gt_idx != 0) {
                    err = "GT must be the first FORMAT subfield for non-GT-only records at " + out.chrom + ":" + std::to_string(out.pos);
                    return false;
                }
                if (colon < s_end) {
                    if (out.sample_trailing.size() <= s_idx) out.sample_trailing.resize(s_idx + 1);
                    out.sample_trailing[s_idx].assign(colon, static_cast<size_t>(s_end - colon));
                }
            }
            const char* gt_end = out.gt_only ? s_end : find_byte(sp, s_end, ':');
            const char* p = sp;
            uint32_t pl = 0;
            while (p <= gt_end) {
                const char* sep = p;
                while (sep < gt_end && *sep != '|' && *sep != '/') ++sep;
                int8_t g = -1;
                if (sep - p == 1) {
                    if (*p == '0') g = 0;
                    else if (*p == '1') g = 1;
                    else if (*p == '.') g = -1;
                    else {
                        err = "unexpected allele in GT at " + out.chrom + ":" + std::to_string(out.pos);
                        return false;
                    }
                } else if (sep > p) {
                    int64_t val = 0;
                    if (!parse_i64_strict(std::string_view(p, static_cast<size_t>(sep - p)), val)) {
                        err = "invalid allele in GT at " + out.chrom + ":" + std::to_string(out.pos);
                        return false;
                    }
                    g = (val == 0) ? 0 : (val == 1) ? 1 : -1;
                }
                if (is_first_in_batch) {
                    tmp_gt.push_back(g);
                } else {
                    if (h_idx >= total_haps) {
                        err = "haplotype count mismatch within position " + out.chrom + ":" + std::to_string(out.pos);
                        return false;
                    }
                    if (g == 1) out.alt_bits[h_idx >> 6] |= (1ULL << (h_idx & 63));
                    else if (g == 0) out.ref_bits[h_idx >> 6] |= (1ULL << (h_idx & 63));
                }
                ++h_idx;
                ++pl;
                if (sep >= gt_end) break;
                p = sep + 1;
            }
            if (is_first_in_batch) {
                sample_ploidy.push_back(pl);
            } else if (s_idx >= sample_ploidy.size() || sample_ploidy[s_idx] != pl) {
                err = "sample ploidy mismatch within position " + out.chrom + ":" + std::to_string(out.pos);
                return false;
            }
            ++s_idx;
            if (s_end == end) break;
            sp = s_end + 1;
        }
        if (is_first_in_batch) {
            total_haps = h_idx;
            const size_t n_words = (total_haps + 63) / 64;
            out.alt_bits.assign(n_words, 0);
            out.ref_bits.assign(n_words, 0);
            for (size_t h = 0; h < total_haps; ++h) {
                if (tmp_gt[h] == 1) out.alt_bits[h >> 6] |= (1ULL << (h & 63));
                else if (tmp_gt[h] == 0) out.ref_bits[h >> 6] |= (1ULL << (h & 63));
            }
        } else if (s_idx != sample_ploidy.size() || h_idx != total_haps) {
            err = "sample count mismatch within position " + out.chrom + ":" + std::to_string(out.pos);
            return false;
        }
    } else if (is_first_in_batch) {
        sample_ploidy.clear();
        total_haps = 0;
    }

    out.raw_line = std::move(raw_line);
    return true;
}

inline std::vector<VcfInfoKV> parse_vcf_info_kvs(std::string_view info_raw) {
    std::vector<VcfInfoKV> out;
    if (info_raw.empty() || info_raw == ".") return out;
    const char* p = info_raw.data();
    const char* end = p + info_raw.size();
    while (p <= end) {
        const char* semi = find_byte(p, end, ';');
        if (semi > p) {
            const char* eq = find_byte(p, semi, '=');
            VcfInfoKV kv;
            if (eq < semi) {
                kv.key.assign(p, static_cast<size_t>(eq - p));
                kv.val.assign(eq + 1, static_cast<size_t>(semi - (eq + 1)));
                kv.has_eq = true;
            } else {
                kv.key.assign(p, static_cast<size_t>(semi - p));
                kv.has_eq = false;
            }
            out.push_back(std::move(kv));
        }
        if (semi == end) break;
        p = semi + 1;
    }
    return out;
}

inline std::string build_vcf_info_updated(const VcfVar& v) {
    auto kvs = parse_vcf_info_kvs(v.info_raw);
    bool wrote_dup = false, wrote_concat = false, wrote_ac = false, wrote_an = false, wrote_af = false;
    const std::string ac_s = std::to_string(v.ac);
    const std::string an_s = std::to_string(v.an);
    const std::string af_s = format_af(v.ac, v.an);

    std::string out;
    out.reserve(v.info_raw.size() + v.dup_out.size() + v.concat_out.size() + 48);
    auto emit_kv = [&](std::string_view k, std::string_view val, bool has_eq) {
        if (!out.empty()) out.push_back(';');
        out.append(k.data(), k.size());
        if (has_eq) {
            out.push_back('=');
            out.append(val.data(), val.size());
        }
    };
    for (const auto& kv : kvs) {
        if (kv.key == "DUP" && !v.dup_out.empty()) {
            emit_kv("DUP", v.dup_out, true);
            wrote_dup = true;
        } else if (kv.key == "CONCAT" && !v.concat_out.empty()) {
            emit_kv("CONCAT", v.concat_out, true);
            wrote_concat = true;
        } else if (kv.key == "AC") {
            emit_kv("AC", ac_s, true);
            wrote_ac = true;
        } else if (kv.key == "AN") {
            emit_kv("AN", an_s, true);
            wrote_an = true;
        } else if (kv.key == "AF") {
            emit_kv("AF", af_s, true);
            wrote_af = true;
        } else {
            emit_kv(kv.key, kv.val, kv.has_eq);
        }
    }
    if (!wrote_dup && !v.dup_out.empty()) emit_kv("DUP", v.dup_out, true);
    if (!wrote_concat && !v.concat_out.empty()) emit_kv("CONCAT", v.concat_out, true);
    if (!wrote_ac) emit_kv("AC", ac_s, true);
    if (!wrote_an) emit_kv("AN", an_s, true);
    if (!wrote_af) emit_kv("AF", af_s, true);
    return out.empty() ? std::string(".") : out;
}

inline void write_vcf_var_gts(std::string& line,
                              const VcfVar& v,
                              const std::vector<uint32_t>& sample_ploidy,
                              bool all_diploid_gt_only) {
    if (!v.has_format) return;
    line.push_back('\t');
    line.append(v.format_str);
    if (all_diploid_gt_only) {
        const size_t n_samples = sample_ploidy.size();
        for (size_t s = 0; s < n_samples; ++s) {
            const size_t h0 = s * 2;
            const size_t h1 = h0 + 1;
            const bool a0 = (v.alt_bits[h0 >> 6] >> (h0 & 63)) & 1ULL;
            const bool r0 = (v.ref_bits[h0 >> 6] >> (h0 & 63)) & 1ULL;
            const bool a1 = (v.alt_bits[h1 >> 6] >> (h1 & 63)) & 1ULL;
            const bool r1 = (v.ref_bits[h1 >> 6] >> (h1 & 63)) & 1ULL;
            char tmp[4];
            tmp[0] = '\t';
            tmp[1] = a0 ? '1' : (r0 ? '0' : '.');
            tmp[2] = '|';
            tmp[3] = a1 ? '1' : (r1 ? '0' : '.');
            line.append(tmp, 4);
        }
        return;
    }
    size_t h = 0;
    for (size_t s = 0; s < sample_ploidy.size(); ++s) {
        line.push_back('\t');
        const uint32_t pl = sample_ploidy[s];
        for (uint32_t k = 0; k < pl; ++k, ++h) {
            if (k > 0) line.push_back('|');
            const bool is_alt = (v.alt_bits[h >> 6] >> (h & 63)) & 1ULL;
            const bool is_ref = (v.ref_bits[h >> 6] >> (h & 63)) & 1ULL;
            line.push_back(is_alt ? '1' : (is_ref ? '0' : '.'));
        }
        if (!v.gt_only && s < v.sample_trailing.size() && !v.sample_trailing[s].empty()) {
            line.append(v.sample_trailing[s]);
        }
    }
}

inline void write_vcf_var(BgzfOutputStream& out,
                          const VcfVar& v,
                          const std::vector<uint32_t>& sample_ploidy,
                          bool all_diploid_gt_only,
                          std::string& line_buf) {
    line_buf.clear();
    line_buf.append(v.chrom);
    line_buf.push_back('\t');
    append_int(line_buf, v.pos);
    line_buf.push_back('\t');
    line_buf.append(v.id.empty() ? std::string(".") : v.id);
    line_buf.push_back('\t');
    line_buf.append(v.ref);
    line_buf.push_back('\t');
    line_buf.append(v.alt);
    line_buf.push_back('\t');
    line_buf.append(v.qual.empty() ? std::string(".") : v.qual);
    line_buf.push_back('\t');
    line_buf.append(v.filter.empty() ? std::string(".") : v.filter);
    line_buf.push_back('\t');
    line_buf.append(build_vcf_info_updated(v));
    write_vcf_var_gts(line_buf, v, sample_ploidy, all_diploid_gt_only);
    line_buf.push_back('\n');
    out.write(line_buf);
}

inline bool emit_joined_vcf_group(BgzfOutputStream& out,
                                  const std::vector<const VcfVar*>& group,
                                  const std::vector<uint32_t>& sample_ploidy,
                                  const std::unordered_map<std::string, InfoDef>& info_defs,
                                  std::string& line_buf) {
    // Validate join eligibility matching cactus_graphmap_join.py:join_rows()
    bool any_fmt = false, all_fmt = true, bad_fmt = false;
    for (const VcfVar* v : group) {
        if (v->has_format) {
            any_fmt = true;
            if (v->format_str != "GT") bad_fmt = true;
        } else {
            all_fmt = false;
        }
        if (v->alt == ".") return false;
    }
    if (any_fmt && (!all_fmt || bad_fmt)) return false;

    std::vector<std::string> alts = {group[0]->alt};
    std::vector<std::vector<int32_t>> maps(group.size());
    maps[0] = {0, 1};
    for (size_t r = 1; r < group.size(); ++r) {
        maps[r].push_back(0);
        auto it = std::find(alts.begin(), alts.end(), group[r]->alt);
        if (it != alts.end()) {
            maps[r].push_back(static_cast<int32_t>(it - alts.begin()) + 1);
        } else {
            alts.push_back(group[r]->alt);
            maps[r].push_back(static_cast<int32_t>(alts.size()));
        }
    }

    std::string qual = ".";
    bool has_best = false;
    double best_q = 0.0;
    for (const VcfVar* v : group) {
        if (v->qual != "." && !v->qual.empty()) {
            char* endp = nullptr;
            const double qv = std::strtod(v->qual.c_str(), &endp);
            if (!has_best || qv > best_q) {
                has_best = true;
                best_q = qv;
                qual = v->qual;
            }
        }
    }

    std::string ids = group[0]->id;
    for (size_t r = 1; r < group.size(); ++r) {
        if (group[r]->id != ".") add_id_htslib(ids, group[r]->id);
    }

    std::vector<std::string> filters;
    if (!group[0]->filter.empty() && group[0]->filter != ".") {
        for (auto f : split_sv(group[0]->filter, ';')) filters.emplace_back(f);
    }
    for (size_t r = 1; r < group.size(); ++r) {
        if (group[r]->filter.empty() || group[r]->filter == ".") continue;
        for (auto f : split_sv(group[r]->filter, ';')) {
            if (f == "PASS") continue;
            std::string fs(f);
            if (std::find(filters.begin(), filters.end(), fs) == filters.end()) {
                if (filters.size() == 1 && filters[0] == "PASS") filters[0] = std::move(fs);
                else filters.push_back(std::move(fs));
            }
        }
    }

    std::vector<std::unordered_map<std::string, VcfInfoKV>> info_maps(group.size());
    std::vector<VcfInfoKV> first_order;
    for (size_t r = 0; r < group.size(); ++r) {
        const std::string upd = build_vcf_info_updated(*group[r]);
        auto kvs = parse_vcf_info_kvs(upd);
        if (r == 0) first_order = kvs;
        for (auto& kv : kvs) info_maps[r][kv.key] = std::move(kv);
    }

    std::vector<std::string> joined_info;
    joined_info.reserve(first_order.size());
    for (const auto& kv : first_order) {
        std::string_view number = ".";
        std::string_view itype = "String";
        auto dit = info_defs.find(kv.key);
        if (dit != info_defs.end()) {
            number = dit->second.number;
            itype = dit->second.type;
        }
        if (!kv.has_eq || itype == "Flag") {
            joined_info.push_back(kv.key);
        } else if (number == "G") {
            return false;
        } else if (number == "A" || number == "R") {
            const size_t skip = (number == "A") ? 1 : 0;
            std::vector<std::string> vals(alts.size() + 1 - skip, ".");
            const bool is_num = (itype == "Integer" || itype == "Float");
            size_t start_r = 0;
            if (is_num) {
                auto first_vals = split_sv(kv.val, ',');
                if (first_vals.size() != maps[0].size() - skip) return false;
                for (size_t i = 0; i < first_vals.size(); ++i) vals[i].assign(first_vals[i]);
                start_r = 1;
            }
            for (size_t r = start_r; r < group.size(); ++r) {
                auto mit = info_maps[r].find(kv.key);
                if (mit == info_maps[r].end() || !mit->second.has_eq) continue;
                auto row_vals = split_sv(mit->second.val, ',');
                if (is_num && row_vals.size() != maps[r].size() - skip) return false;
                const size_t lim = std::min(maps[r].size(), row_vals.size() + skip);
                for (size_t j = skip; j < lim; ++j) {
                    vals[static_cast<size_t>(maps[r][j]) - skip].assign(row_vals[j - skip]);
                }
            }
            std::string item = kv.key + "=";
            append_joined_sv(item, vals, ',');
            joined_info.push_back(std::move(item));
        } else {
            joined_info.push_back(kv.key + "=" + kv.val);
        }
    }

    line_buf.clear();
    line_buf.append(group[0]->chrom);
    line_buf.push_back('\t');
    append_int(line_buf, group[0]->pos);
    line_buf.push_back('\t');
    line_buf.append(ids.empty() ? std::string(".") : ids);
    line_buf.push_back('\t');
    line_buf.append(group[0]->ref);
    line_buf.push_back('\t');
    append_joined_sv(line_buf, alts, ',');
    line_buf.push_back('\t');
    line_buf.append(qual);
    line_buf.push_back('\t');
    if (filters.empty()) line_buf.push_back('.');
    else append_joined_sv(line_buf, filters, ';');
    line_buf.push_back('\t');
    if (joined_info.empty()) line_buf.push_back('.');
    else append_joined_sv(line_buf, joined_info, ';');

    if (any_fmt) {
        size_t dest_width = 0;
        for (uint32_t pl : sample_ploidy) if (pl > dest_width) dest_width = pl;
        auto to_gt_grid = [&](const VcfVar& v) {
            std::vector<std::vector<JoinedGtSlot>> grid(sample_ploidy.size(), std::vector<JoinedGtSlot>(dest_width));
            size_t h = 0;
            for (size_t s = 0; s < sample_ploidy.size(); ++s) {
                for (uint32_t k = 0; k < sample_ploidy[s]; ++k, ++h) {
                    const bool is_alt = (v.alt_bits[h >> 6] >> (h & 63)) & 1ULL;
                    const bool is_ref = (v.ref_bits[h >> 6] >> (h & 63)) & 1ULL;
                    grid[s][k].allele = is_alt ? 1 : (is_ref ? 0 : -1);
                    grid[s][k].phased = (k > 0);
                    grid[s][k].present = true;
                }
            }
            return grid;
        };
        auto dest = to_gt_grid(*group[0]);
        for (size_t r = 1; r < group.size(); ++r) {
            auto src = to_gt_grid(*group[r]);
            size_t dw = dest_width;
            merge_gt_arrays(dest, dw, src, dest_width, maps[r]);
            dest_width = dw;
        }
        line_buf.append("\tGT");
        for (size_t s = 0; s < dest.size(); ++s) {
            line_buf.push_back('\t');
            for (size_t k = 0; k < dest[s].size(); ++k) {
                if (!dest[s][k].present) break;
                if (k > 0) line_buf.push_back(dest[s][k].phased ? '|' : '/');
                if (dest[s][k].allele < 0) line_buf.push_back('.');
                else append_int(line_buf, dest[s][k].allele);
            }
        }
    }
    line_buf.push_back('\n');
    out.write(line_buf);
    return true;
}

// ============================================================================
// Shared Bitvector Concatenation & Duplicate Merging Engine
// ============================================================================

template <typename VarT, typename MakeConcatFn>
bool run_concat_subset(std::vector<VarT>& vars,
                       const std::vector<size_t>& subset,
                       size_t total_haps,
                       const std::vector<uint64_t>& word_masks,
                       bool mis_as_ref,
                       bool quiet,
                       size_t& concat_n,
                       std::vector<VarT>& out_new_vars,
                       MakeConcatFn make_concat,
                       std::string& err) {
    const size_t n_words = word_masks.size();
    std::vector<uint64_t> non_mis_mask(n_words, 0);
    std::vector<uint32_t> alt_sum(total_haps, 0);
    for (size_t r : subset) {
        const auto& ab = vars[r].alt_bits;
        const auto& rb = vars[r].ref_bits;
        for (size_t w = 0; w < n_words; ++w) {
            if (mis_as_ref) non_mis_mask[w] |= (ab[w] | rb[w]);
            uint64_t m = ab[w];
            while (m != 0) {
                const unsigned b = static_cast<unsigned>(__builtin_ctzll(m));
                ++alt_sum[(w << 6) + b];
                m &= (m - 1);
            }
        }
    }
    const std::vector<uint32_t> alt_sum_raw = alt_sum;
    std::vector<size_t> var_idx;
    std::vector<uint64_t> is_alt(n_words), any_ref(n_words), any_non_mis(n_words);
    std::vector<uint64_t> new_alt(n_words), new_ref(n_words), extra_one(n_words);
    std::vector<uint32_t> cur_alt_sum(total_haps, 0);

    while (true) {
        uint32_t max_val = 0;
        size_t hap_idx = 0;
        for (size_t h = 0; h < total_haps; ++h) {
            if (alt_sum[h] > max_val) {
                max_val = alt_sum[h];
                hap_idx = h;
            }
        }
        if (max_val <= 1) break;

        var_idx.clear();
        const size_t hw = hap_idx >> 6;
        const uint64_t hb = 1ULL << (hap_idx & 63);
        for (size_t r : subset) {
            if ((vars[r].alt_bits[hw] & hb) != 0) var_idx.push_back(r);
        }

        for (size_t w = 0; w < n_words; ++w) {
            is_alt[w] = word_masks[w];
            any_ref[w] = 0;
            any_non_mis[w] = 0;
            extra_one[w] = 0;
        }
        std::fill(cur_alt_sum.begin(), cur_alt_sum.end(), 0);
        for (size_t r : var_idx) {
            const auto& ab = vars[r].alt_bits;
            const auto& rb = vars[r].ref_bits;
            for (size_t w = 0; w < n_words; ++w) {
                is_alt[w] &= ab[w];
                any_ref[w] |= rb[w];
                any_non_mis[w] |= (ab[w] | rb[w]);
                uint64_t m = ab[w];
                while (m != 0) {
                    const unsigned b = static_cast<unsigned>(__builtin_ctzll(m));
                    ++cur_alt_sum[(w << 6) + b];
                    m &= (m - 1);
                }
            }
        }
        for (size_t h = 0; h < total_haps; ++h) {
            if (alt_sum_raw[h] > cur_alt_sum[h]) {
                extra_one[h >> 6] |= (1ULL << (h & 63));
            }
        }
        for (size_t w = 0; w < n_words; ++w) {
            const uint64_t mw = word_masks[w];
            const uint64_t is_ref_w = mis_as_ref ? (any_non_mis[w] & ~is_alt[w]) : any_ref[w];
            new_alt[w] = (is_alt[w] & ~extra_one[w]) & mw;
            new_ref[w] = (is_ref_w | extra_one[w]) & mw;
            if (mis_as_ref) {
                const uint64_t new_mis = mw & ~(new_alt[w] | new_ref[w]);
                new_ref[w] |= (new_mis & non_mis_mask[w]);
            }
        }

        // Reset consumed haplotypes in alt_sum and in var_idx rows
        for (size_t w = 0; w < n_words; ++w) {
            uint64_t m = new_alt[w];
            while (m != 0) {
                const unsigned b = static_cast<unsigned>(__builtin_ctzll(m));
                alt_sum[(w << 6) + b] = 0;
                m &= (m - 1);
            }
        }
        for (size_t r : var_idx) {
            for (size_t w = 0; w < n_words; ++w) {
                vars[r].alt_bits[w] &= ~new_alt[w];
                vars[r].ref_bits[w] |= new_alt[w];
            }
        }

        // Concatenate alleles
        const VarT& base_v = vars[var_idx[0]];
        const char ref0 = base_v.ref[0];
        std::string ref_trim = base_v.ref.substr(1);
        std::string alt = base_v.alt;
        for (size_t k = 1; k < var_idx.size(); ++k) {
            const VarT& add_v = vars[var_idx[k]];
            if (is_indel(add_v.ref, add_v.alt)) {
                const std::string_view add_indel = get_indel_seq(add_v.ref, add_v.alt);
                for (size_t p = 0; p < ref_trim.size(); ++p) {
                    if (ref_trim[p] != add_indel[p % add_indel.size()]) {
                        err = "ValueError: Right shift error at " + add_v.chrom + ":" + std::to_string(add_v.pos) +
                              ". Please make sure the input VCF is fully normalized and stable sorted by CHR and POS. " +
                              "(Cannot right shift " + add_v.ref + "_" + add_v.alt + " to the 3' end of ref allele " + ref_trim + ".)";
                        return false;
                    }
                }
                if (add_v.ref.size() > 1) {
                    std::string next_trim;
                    next_trim.reserve(add_indel.size() + ref_trim.size());
                    next_trim.append(add_indel.data(), add_indel.size());
                    next_trim.append(ref_trim);
                    ref_trim.swap(next_trim);
                } else {
                    const size_t n_shift = ref_trim.size() % add_indel.size();
                    alt.append(add_indel.data() + n_shift, add_indel.size() - n_shift);
                    alt.append(add_indel.data(), n_shift);
                }
            } else if (!quiet) {
                const std::string cur_ref = std::string(1, ref0) + ref_trim;
                if (!starts_with(cur_ref, add_v.ref) || !starts_with(alt, add_v.alt)) {
                    std::cerr << "[WARNING]: Identify haplotype conflict between:\n"
                              << add_v.chrom << ":" << add_v.pos << ":" << cur_ref << "_" << alt << "\n"
                              << add_v.chrom << ":" << add_v.pos << ":" << add_v.ref << "_" << add_v.alt
                              << " (force this to reference)\n";
                } else {
                    std::cerr << "[WARNING]: Ignore redundant non-indel overlapping:\n"
                              << add_v.chrom << ":" << add_v.pos << ":" << cur_ref << "_" << alt << "\n"
                              << add_v.chrom << ":" << add_v.pos << ":" << add_v.ref << "_" << add_v.alt << "\n";
                }
            }
        }
        std::string ref;
        ref.reserve(1 + ref_trim.size());
        ref.push_back(ref0);
        ref.append(ref_trim);
        while (ref.size() > 1 && alt.size() > 1 && ref.back() == alt.back()) {
            ref.pop_back();
            alt.pop_back();
        }
        if (ref != alt) {
            VarT nv;
            if (!make_concat(vars, var_idx, ref, alt, new_alt, new_ref, concat_n, nv, err)) {
                return false;
            }
            out_new_vars.push_back(std::move(nv));
            ++concat_n;
        }
    }
    return true;
}

template <typename VarT, typename MakeConcatFn>
bool run_concat_and_merge(std::vector<VarT>& vars,
                          size_t total_haps,
                          const Options& opts,
                          Counter& counter,
                          std::vector<size_t>& out_indices,
                          MakeConcatFn make_concat,
                          std::string& err) {
    const size_t n_words = (total_haps + 63) / 64;
    std::vector<uint64_t> word_masks(n_words, ~0ULL);
    if (n_words > 0 && (total_haps & 63) != 0) {
        word_masks.back() = (1ULL << (total_haps & 63)) - 1ULL;
    }

    // Build initial dup groups preserving insertion order of unique keys
    std::vector<std::pair<std::string, std::string>> group_keys;
    std::vector<std::vector<size_t>> group_members;
    std::unordered_map<std::string, size_t> key_to_gid;
    auto make_key = [](const std::string& r, const std::string& a) {
        std::string k;
        k.reserve(r.size() + 1 + a.size());
        k.append(r);
        k.push_back('\0');
        k.append(a);
        return k;
    };
    auto add_to_dup = [&](size_t idx) {
        const std::string k = make_key(vars[idx].ref, vars[idx].alt);
        auto it = key_to_gid.find(k);
        if (it == key_to_gid.end()) {
            const size_t gid = group_keys.size();
            key_to_gid.emplace(k, gid);
            group_keys.emplace_back(vars[idx].ref, vars[idx].alt);
            group_members.push_back({idx});
        } else {
            group_members[it->second].push_back(idx);
        }
    };
    for (size_t i = 0; i < vars.size(); ++i) add_to_dup(i);

    // Step A: concatenate overlapping variants
    std::vector<VarT> new_vars;
    if (opts.concat == ConcatMethod::Position) {
        std::vector<size_t> all_idx(vars.size());
        for (size_t i = 0; i < vars.size(); ++i) all_idx[i] = i;
        size_t concat_n = 0;
        if (!run_concat_subset(vars, all_idx, total_haps, word_masks, opts.merge_mis_as_ref,
                               opts.quiet, concat_n, new_vars, make_concat, err)) {
            return false;
        }
    } else if (opts.concat == ConcatMethod::Repeat) {
        std::vector<std::string> motif_order;
        std::vector<std::vector<size_t>> motif_groups;
        std::unordered_map<std::string, size_t> motif_to_id;
        for (size_t i = 0; i < vars.size(); ++i) {
            if (!is_indel(vars[i].ref, vars[i].alt)) continue;
            const std::string_view iseq = get_indel_seq(vars[i].ref, vars[i].alt);
            if (opts.has_max_repeat && iseq.size() > opts.max_repeat) continue;
            const std::string motif = find_rep_motif(iseq);
            auto it = motif_to_id.find(motif);
            if (it == motif_to_id.end()) {
                const size_t mid = motif_order.size();
                motif_to_id.emplace(motif, mid);
                motif_order.push_back(motif);
                motif_groups.push_back({i});
            } else {
                motif_groups[it->second].push_back(i);
            }
        }
        size_t concat_n = 0;
        for (const auto& mg : motif_groups) {
            if (mg.size() < 2) continue;
            if (!run_concat_subset(vars, mg, total_haps, word_masks, opts.merge_mis_as_ref,
                                   opts.quiet, concat_n, new_vars, make_concat, err)) {
                return false;
            }
        }
    }
    counter.concat += new_vars.size();
    for (auto& nv : new_vars) {
        const size_t idx = vars.size();
        vars.push_back(std::move(nv));
        add_to_dup(idx);
    }

    // Step B: merge duplicate (REF, ALT) records
    for (size_t gid = 0; gid < group_members.size(); ++gid) {
        const auto& mem = group_members[gid];
        if (mem.size() <= 1) continue;
        VarT& dst = vars[mem[0]];
        std::vector<uint64_t> any_alt(n_words, 0);
        std::vector<uint64_t> all_ref(n_words, ~0ULL);
        std::vector<uint64_t> any_non_mis(n_words, 0);
        bool multi_on_hap = false;
        for (size_t idx : mem) {
            const auto& ab = vars[idx].alt_bits;
            const auto& rb = vars[idx].ref_bits;
            for (size_t w = 0; w < n_words; ++w) {
                if ((any_alt[w] & ab[w]) != 0) multi_on_hap = true;
                any_alt[w] |= ab[w];
                all_ref[w] &= rb[w];
                any_non_mis[w] |= (ab[w] | rb[w]);
            }
        }
        for (size_t w = 0; w < n_words; ++w) {
            const uint64_t mw = word_masks[w];
            dst.alt_bits[w] = any_alt[w] & mw;
            dst.ref_bits[w] = (opts.merge_mis_as_ref ? (any_non_mis[w] & ~any_alt[w]) : all_ref[w]) & mw;
        }
        std::vector<std::string> dup_lst;
        std::vector<std::string> concat_lst;
        for (size_t idx : mem) {
            const VarT& mv = vars[idx];
            if (mv.has_concat) {
                concat_lst.push_back(mv.concat_first_elem);
            } else if (opts.track == TrackMode::ID) {
                if (!mv.id.empty() && mv.id != ".") dup_lst.push_back(mv.id);
            } else if (opts.track == TrackMode::AT) {
                if (!mv.has_at) {
                    err = "missing INFO/AT for --track AT at " + mv.chrom + ":" + std::to_string(mv.pos);
                    return false;
                }
                dup_lst.push_back(mv.at_ref + "," + mv.at_alt);
            }
        }
        if (dup_lst.size() > 1) {
            dst.dup_out.clear();
            for (size_t i = 1; i < dup_lst.size(); ++i) {
                if (i > 1) dst.dup_out.push_back(',');
                dst.dup_out.append(dup_lst[i]);
            }
        }
        if (!concat_lst.empty()) {
            dst.concat_out.clear();
            append_joined_sv(dst.concat_out, concat_lst, ',');
        }
        if (multi_on_hap && !opts.quiet) {
            std::cerr << "[WARNING]: More than 1 alleles on the same haplotype for variant: "
                      << dst.chrom << ":" << dst.pos << ":" << dst.ref << "_" << dst.alt << "\n";
        }
        counter.merge += mem.size() - 1;
    }

    // Step C: order surviving unique alleles and compute AC/AN
    out_indices.clear();
    out_indices.reserve(group_members.size());
    if (opts.keep_order) {
        for (const auto& mem : group_members) out_indices.push_back(mem[0]);
        std::sort(out_indices.begin(), out_indices.end());
    } else {
        std::vector<size_t> gids(group_keys.size());
        for (size_t i = 0; i < group_keys.size(); ++i) gids[i] = i;
        std::sort(gids.begin(), gids.end(), [&](size_t a, size_t b) {
            return group_keys[a] < group_keys[b];
        });
        for (size_t gid : gids) out_indices.push_back(group_members[gid][0]);
    }
    for (size_t idx : out_indices) {
        vars[idx].ac = bit_popcount(vars[idx].alt_bits);
        vars[idx].an = vars[idx].ac + bit_popcount(vars[idx].ref_bits);
    }
    return true;
}

// ============================================================================
// BCF2 Binary Mode Implementation
// ============================================================================

struct BcfInfoEntry {
    int32_t key_id = -1;
    std::vector<uint8_t> raw_kv; // encoded key + typed value
};

struct BcfVar {
    std::vector<uint8_t> raw_rec; // populated for original records
    std::string chrom;
    int32_t chrom_id = 0;
    int64_t pos = 0; // 1-based
    int32_t pos0 = 0;
    uint32_t qual_bits = BCF_FLOAT_MISSING_BITS;
    std::string id;
    std::string ref;
    std::string alt;
    std::vector<uint8_t> filter_raw; // raw encoded BCF2 FILTER field
    std::vector<BcfInfoEntry> infos;
    std::vector<uint8_t> non_gt_indiv_raw; // raw trailing FORMAT fields (if n_fmt > 1)
    uint8_t n_extra_fmt = 0;
    bool has_gt = false;
    std::string at_ref;
    std::string at_alt;
    bool has_at = false;
    bool has_concat = false;
    std::string concat_first_elem;
    std::string dup_out;
    std::string concat_out;
    uint64_t ac = 0;
    uint64_t an = 0;
    std::vector<uint64_t> alt_bits;
    std::vector<uint64_t> ref_bits;
};

inline bool bcf_is_unphased(const std::vector<uint8_t>& raw, int32_t id_GT) {
    uint32_t l_shared = 0, l_indiv = 0;
    std::memcpy(&l_shared, raw.data(), 4);
    std::memcpy(&l_indiv, raw.data() + 4, 4);
    const uint8_t* shared = raw.data() + 8;
    const uint8_t* indiv = shared + l_shared;
    uint32_t n_fmt_sample = 0;
    std::memcpy(&n_fmt_sample, shared + 20, 4);
    const uint8_t n_fmt = static_cast<uint8_t>(n_fmt_sample >> 24);
    const uint32_t n_samples = n_fmt_sample & 0x00ffffffu;
    uint8_t gt_type = 0;
    size_t ploidy = 0;
    const uint8_t* gt_data = nullptr;
    if (!locate_format_gt(indiv, l_indiv, n_fmt, n_samples, id_GT, gt_type, ploidy, gt_data)) return false;
    if (ploidy < 2) return false;
    for (uint32_t s = 0; s < n_samples; ++s) {
        for (size_t h = 1; h < ploidy; ++h) {
            int32_t v = 0, vend = BCF_INT8_VECTOR_END;
            if (gt_type == 1) {
                v = static_cast<int8_t>(gt_data[s * ploidy + h]);
                vend = BCF_INT8_VECTOR_END;
            } else if (gt_type == 2) {
                int16_t x = 0;
                std::memcpy(&x, gt_data + (s * ploidy + h) * 2, 2);
                v = x;
                vend = BCF_INT16_VECTOR_END;
            } else if (gt_type == 3) {
                std::memcpy(&v, gt_data + (s * ploidy + h) * 4, 4);
                vend = BCF_INT32_VECTOR_END;
            } else {
                continue;
            }
            if (v == vend) break;
            if ((v & 1) == 0) return true;
        }
    }
    return false;
}

inline bool bcf_singleton_is_ac0(const std::vector<uint8_t>& raw, int32_t id_GT) {
    uint32_t l_shared = 0, l_indiv = 0;
    std::memcpy(&l_shared, raw.data(), 4);
    std::memcpy(&l_indiv, raw.data() + 4, 4);
    const uint8_t* shared = raw.data() + 8;
    const uint8_t* indiv = shared + l_shared;
    uint16_t n_allele = 0;
    uint32_t n_fmt_sample = 0;
    std::memcpy(&n_allele, shared + 18, 2);
    std::memcpy(&n_fmt_sample, shared + 20, 4);
    const uint8_t n_fmt = static_cast<uint8_t>(n_fmt_sample >> 24);
    const uint32_t n_samples = n_fmt_sample & 0x00ffffffu;
    if (n_allele <= 1 || n_samples == 0) return false;
    uint8_t gt_type = 0;
    size_t ploidy = 0;
    const uint8_t* gt_data = nullptr;
    if (!locate_format_gt(indiv, l_indiv, n_fmt, n_samples, id_GT, gt_type, ploidy, gt_data)) return false;
    if (n_allele == 2 && ploidy == 2 && gt_type == 1) {
        uint64_t ac0 = 0, an = 0, ns = 0;
        count_bcf_gt_diploid_biallelic_i8(gt_data, n_samples, ac0, an, ns);
        return ac0 == 0;
    }
    for (uint32_t s = 0; s < n_samples; ++s) {
        for (size_t h = 0; h < ploidy; ++h) {
            int32_t v = 0, vend = BCF_INT8_VECTOR_END;
            if (gt_type == 1) { v = static_cast<int8_t>(gt_data[s * ploidy + h]); vend = BCF_INT8_VECTOR_END; }
            else if (gt_type == 2) { int16_t x = 0; std::memcpy(&x, gt_data + (s * ploidy + h) * 2, 2); v = x; vend = BCF_INT16_VECTOR_END; }
            else if (gt_type == 3) { std::memcpy(&v, gt_data + (s * ploidy + h) * 4, 4); vend = BCF_INT32_VECTOR_END; }
            else return false;
            if (v == vend) break;
            if (v >= 2 && ((v >> 1) - 1) >= 1) return false;
        }
    }
    return true;
}

inline void bcf_decode_pos(const std::vector<uint8_t>& raw, int32_t& chrom_id, int32_t& pos0) {
    std::memcpy(&chrom_id, raw.data() + 8, 4);
    std::memcpy(&pos0, raw.data() + 12, 4);
}

inline bool parse_bcf_var(std::vector<uint8_t>&& raw_rec,
                          const BcfHeader& hdr,
                          int32_t id_AT,
                          int32_t id_GT,
                          TrackMode track,
                          bool is_first_in_batch,
                          std::vector<uint32_t>& sample_ploidy,
                          size_t& total_haps,
                          BcfVar& out,
                          std::string& err) {
    out = BcfVar{};
    uint32_t l_shared = 0, l_indiv = 0;
    std::memcpy(&l_shared, raw_rec.data(), 4);
    std::memcpy(&l_indiv, raw_rec.data() + 4, 4);
    const uint8_t* shared = raw_rec.data() + 8;
    const uint8_t* indiv = shared + l_shared;

    uint16_t n_info = 0, n_allele = 0;
    uint32_t n_fmt_sample = 0;
    std::memcpy(&out.chrom_id, shared, 4);
    std::memcpy(&out.pos0, shared + 4, 4);
    std::memcpy(&out.qual_bits, shared + 12, 4);
    std::memcpy(&n_info, shared + 16, 2);
    std::memcpy(&n_allele, shared + 18, 2);
    std::memcpy(&n_fmt_sample, shared + 20, 4);
    const uint8_t n_fmt = static_cast<uint8_t>(n_fmt_sample >> 24);
    const uint32_t n_samples = n_fmt_sample & 0x00ffffffu;

    out.chrom = hdr.contig_name(out.chrom_id);
    out.pos = static_cast<int64_t>(out.pos0) + 1;

    size_t cur = BCF_FIXED_SHARED_LEN;
    std::string_view sv;
    if (!read_bcf_str(shared, l_shared, cur, sv, true)) { err = "corrupt BCF ID"; return false; }
    out.id.assign(sv.data(), sv.size());
    if (n_allele < 2) {
        err = "ValueError: REF and ALT alleles must be provided at " + out.chrom + ":" + std::to_string(out.pos);
        return false;
    }
    if (n_allele > 2) {
        err = "ValueError: Only biallelic variants are supported, found " + std::to_string(n_allele - 1) +
              " alts at " + out.chrom + ":" + std::to_string(out.pos);
        return false;
    }
    if (!read_bcf_str(shared, l_shared, cur, sv, true)) { err = "corrupt BCF REF"; return false; }
    out.ref.assign(sv.data(), sv.size());
    if (!read_bcf_str(shared, l_shared, cur, sv, true)) { err = "corrupt BCF ALT"; return false; }
    out.alt.assign(sv.data(), sv.size());
    if (out.ref.empty() || out.ref == "." || out.alt.empty() || out.alt == ".") {
        err = "ValueError: REF and ALT alleles must be provided at " + out.chrom + ":" + std::to_string(out.pos);
        return false;
    }
    upper_inplace(out.ref);
    upper_inplace(out.alt);

    const size_t filt_start = cur;
    uint8_t vt = 0;
    size_t vc = 0;
    const uint8_t* vp = nullptr;
    if (!read_typed(shared, l_shared, cur, vt, vc, vp)) { err = "corrupt BCF FILTER"; return false; }
    out.filter_raw.assign(shared + filt_start, shared + cur);

    out.infos.reserve(n_info);
    for (uint16_t ii = 0; ii < n_info; ++ii) {
        const size_t kv_start = cur;
        int64_t key = -1;
        if (!read_scalar_int(shared, l_shared, cur, key)) { err = "corrupt BCF INFO key"; return false; }
        if (!read_typed(shared, l_shared, cur, vt, vc, vp)) { err = "corrupt BCF INFO val"; return false; }
        BcfInfoEntry ie;
        ie.key_id = static_cast<int32_t>(key);
        ie.raw_kv.assign(shared + kv_start, shared + cur);
        out.infos.push_back(std::move(ie));
        if (track == TrackMode::AT && static_cast<int32_t>(key) == id_AT && vt == 7) {
            std::string_view av = trim_bcf_str(vp, vc);
            const char* comma = find_byte(av.data(), av.data() + av.size(), ',');
            if (comma < av.data() + av.size()) {
                out.at_ref.assign(av.data(), static_cast<size_t>(comma - av.data()));
                const char* a2 = comma + 1;
                const char* comma2 = find_byte(a2, av.data() + av.size(), ',');
                out.at_alt.assign(a2, static_cast<size_t>(comma2 - a2));
                out.has_at = true;
            }
        }
    }

    if (n_samples > 0 && n_fmt > 0) {
        uint8_t gt_type = 0;
        size_t ploidy = 0;
        const uint8_t* gt_data = nullptr;
        if (!locate_format_gt(indiv, l_indiv, n_fmt, n_samples, id_GT, gt_type, ploidy, gt_data) ||
            (gt_type != 1 && gt_type != 2 && gt_type != 3)) {
            err = "missing or unsupported GT field in BCF2 at " + out.chrom + ":" + std::to_string(out.pos);
            return false;
        }
        out.has_gt = true;
        // Preserve any non-GT FORMAT blocks verbatim
        if (n_fmt > 1) {
            size_t fcur = 0;
            for (uint8_t fi = 0; fi < n_fmt; ++fi) {
                const size_t fstart = fcur;
                int64_t fkey = -1;
                if (!read_scalar_int(indiv, l_indiv, fcur, fkey)) { err = "corrupt BCF FORMAT key"; return false; }
                const uint8_t desc = indiv[fcur++];
                const uint8_t tid = desc & 0x0f;
                const int w = type_width(tid);
                size_t cnt = static_cast<size_t>(desc >> 4);
                if (cnt == 15) {
                    int64_t n = 0;
                    if (!read_scalar_int(indiv, l_indiv, fcur, n) || n < 0) return false;
                    cnt = static_cast<size_t>(n);
                }
                fcur += cnt * static_cast<size_t>(w) * static_cast<size_t>(n_samples);
                if (static_cast<int32_t>(fkey) != id_GT) {
                    out.non_gt_indiv_raw.insert(out.non_gt_indiv_raw.end(), indiv + fstart, indiv + fcur);
                    ++out.n_extra_fmt;
                }
            }
        }

        if (is_first_in_batch) {
            sample_ploidy.clear();
            sample_ploidy.reserve(n_samples);
            total_haps = 0;
        }
        std::vector<int8_t> tmp_gt;
        if (is_first_in_batch) tmp_gt.reserve(n_samples * ploidy);
        else {
            const size_t nw = (total_haps + 63) / 64;
            out.alt_bits.assign(nw, 0);
            out.ref_bits.assign(nw, 0);
        }
        size_t h_idx = 0;
        for (uint32_t s = 0; s < n_samples; ++s) {
            uint32_t sp = 0;
            for (size_t h = 0; h < ploidy; ++h) {
                int32_t v = 0, vend = BCF_INT8_VECTOR_END;
                if (gt_type == 1) { v = static_cast<int8_t>(gt_data[s * ploidy + h]); vend = BCF_INT8_VECTOR_END; }
                else if (gt_type == 2) { int16_t x = 0; std::memcpy(&x, gt_data + (s * ploidy + h) * 2, 2); v = x; vend = BCF_INT16_VECTOR_END; }
                else { std::memcpy(&v, gt_data + (s * ploidy + h) * 4, 4); vend = BCF_INT32_VECTOR_END; }
                if (v == vend) break;
                int8_t g = -1;
                if (v >= 2) {
                    const int al = (v >> 1) - 1;
                    g = (al == 0) ? 0 : (al == 1) ? 1 : -1;
                }
                if (is_first_in_batch) tmp_gt.push_back(g);
                else {
                    if (h_idx >= total_haps) {
                        err = "haplotype count mismatch within BCF2 position " + out.chrom + ":" + std::to_string(out.pos);
                        return false;
                    }
                    if (g == 1) out.alt_bits[h_idx >> 6] |= (1ULL << (h_idx & 63));
                    else if (g == 0) out.ref_bits[h_idx >> 6] |= (1ULL << (h_idx & 63));
                }
                ++h_idx;
                ++sp;
            }
            if (is_first_in_batch) sample_ploidy.push_back(sp);
            else if (s >= sample_ploidy.size() || sample_ploidy[s] != sp) {
                err = "sample ploidy mismatch within BCF2 position " + out.chrom + ":" + std::to_string(out.pos);
                return false;
            }
        }
        if (is_first_in_batch) {
            total_haps = h_idx;
            const size_t nw = (total_haps + 63) / 64;
            out.alt_bits.assign(nw, 0);
            out.ref_bits.assign(nw, 0);
            for (size_t h = 0; h < total_haps; ++h) {
                if (tmp_gt[h] == 1) out.alt_bits[h >> 6] |= (1ULL << (h & 63));
                else if (tmp_gt[h] == 0) out.ref_bits[h >> 6] |= (1ULL << (h & 63));
            }
        } else if (n_samples != sample_ploidy.size() || h_idx != total_haps) {
            err = "sample count mismatch within BCF2 position " + out.chrom + ":" + std::to_string(out.pos);
            return false;
        }
    } else if (is_first_in_batch) {
        sample_ploidy.clear();
        total_haps = 0;
    }

    out.raw_rec = std::move(raw_rec);
    return true;
}

inline void build_bcf_indiv_biallelic(const BcfVar& v,
                                      const std::vector<uint32_t>& sample_ploidy,
                                      size_t max_ploidy,
                                      bool all_diploid,
                                      int32_t id_GT,
                                      std::vector<uint8_t>& indiv_buf) {
    indiv_buf.clear();
    if (!v.has_gt || sample_ploidy.empty() || max_ploidy == 0) return;
    append_typed_int_scalar(indiv_buf, id_GT);
    if (max_ploidy < 15) {
        indiv_buf.push_back(static_cast<uint8_t>((max_ploidy << 4) | 1u));
    } else {
        indiv_buf.push_back((15u << 4) | 1u);
        append_typed_int_scalar(indiv_buf, static_cast<int64_t>(max_ploidy));
    }
    const size_t n_samples = sample_ploidy.size();
    const size_t gt_off = indiv_buf.size();
    indiv_buf.resize(gt_off + n_samples * max_ploidy, static_cast<uint8_t>(BCF_INT8_VECTOR_END));
    if (all_diploid) {
        uint8_t* dst = indiv_buf.data() + gt_off;
        for (size_t s = 0; s < n_samples; ++s) {
            const size_t h0 = s * 2;
            const size_t h1 = h0 + 1;
            const bool a0 = (v.alt_bits[h0 >> 6] >> (h0 & 63)) & 1ULL;
            const bool r0 = (v.ref_bits[h0 >> 6] >> (h0 & 63)) & 1ULL;
            const bool a1 = (v.alt_bits[h1 >> 6] >> (h1 & 63)) & 1ULL;
            const bool r1 = (v.ref_bits[h1 >> 6] >> (h1 & 63)) & 1ULL;
            dst[h0] = a0 ? 4u : (r0 ? 2u : 0u);
            dst[h1] = a1 ? 5u : (r1 ? 3u : 1u);
        }
    } else {
        size_t h = 0;
        for (size_t s = 0; s < n_samples; ++s) {
            uint8_t* row = indiv_buf.data() + gt_off + s * max_ploidy;
            const uint32_t pl = sample_ploidy[s];
            for (uint32_t k = 0; k < pl; ++k, ++h) {
                const uint8_t ph = (k > 0) ? 1u : 0u;
                const bool is_alt = (v.alt_bits[h >> 6] >> (h & 63)) & 1ULL;
                const bool is_ref = (v.ref_bits[h >> 6] >> (h & 63)) & 1ULL;
                row[k] = is_alt ? static_cast<uint8_t>(4u | ph)
                                : (is_ref ? static_cast<uint8_t>(2u | ph) : ph);
            }
        }
    }
    if (!v.non_gt_indiv_raw.empty()) {
        indiv_buf.insert(indiv_buf.end(), v.non_gt_indiv_raw.begin(), v.non_gt_indiv_raw.end());
    }
}

inline void build_bcf_infos_updated(const BcfVar& v,
                                    int32_t id_DUP,
                                    int32_t id_CONCAT,
                                    int32_t id_AC,
                                    int32_t id_AN,
                                    int32_t id_AF,
                                    std::vector<BcfInfoEntry>& out_entries) {
    out_entries.clear();
    out_entries.reserve(v.infos.size() + 5);
    bool wrote_dup = false, wrote_concat = false, wrote_ac = false, wrote_an = false, wrote_af = false;
    auto mk_str = [](int32_t kid, std::string_view s) {
        BcfInfoEntry e;
        e.key_id = kid;
        append_typed_int_scalar(e.raw_kv, kid);
        append_typed_str(e.raw_kv, s);
        return e;
    };
    auto mk_int = [](int32_t kid, uint64_t val) {
        BcfInfoEntry e;
        e.key_id = kid;
        append_typed_int_scalar(e.raw_kv, kid);
        append_typed_int_scalar(e.raw_kv, static_cast<int64_t>(val));
        return e;
    };
    auto mk_af = [](int32_t kid, uint64_t ac, uint64_t an) {
        BcfInfoEntry e;
        e.key_id = kid;
        append_typed_int_scalar(e.raw_kv, kid);
        const float af = (an == 0 || ac == 0) ? 0.0f
            : static_cast<float>(static_cast<double>(ac) / static_cast<double>(an));
        append_typed_float_vec(e.raw_kv, &af, 1);
        return e;
    };
    for (const auto& ie : v.infos) {
        if (ie.key_id == id_DUP && !v.dup_out.empty()) {
            out_entries.push_back(mk_str(id_DUP, v.dup_out));
            wrote_dup = true;
        } else if (ie.key_id == id_CONCAT && !v.concat_out.empty()) {
            out_entries.push_back(mk_str(id_CONCAT, v.concat_out));
            wrote_concat = true;
        } else if (ie.key_id == id_AC) {
            out_entries.push_back(mk_int(id_AC, v.ac));
            wrote_ac = true;
        } else if (ie.key_id == id_AN) {
            out_entries.push_back(mk_int(id_AN, v.an));
            wrote_an = true;
        } else if (ie.key_id == id_AF) {
            out_entries.push_back(mk_af(id_AF, v.ac, v.an));
            wrote_af = true;
        } else {
            out_entries.push_back(ie);
        }
    }
    if (!wrote_dup && !v.dup_out.empty()) out_entries.push_back(mk_str(id_DUP, v.dup_out));
    if (!wrote_concat && !v.concat_out.empty()) out_entries.push_back(mk_str(id_CONCAT, v.concat_out));
    if (!wrote_ac) out_entries.push_back(mk_int(id_AC, v.ac));
    if (!wrote_an) out_entries.push_back(mk_int(id_AN, v.an));
    if (!wrote_af) out_entries.push_back(mk_af(id_AF, v.ac, v.an));
}

inline void write_bcf_var(BgzfOutputStream& out,
                          const BcfVar& v,
                          const std::vector<uint32_t>& sample_ploidy,
                          size_t max_ploidy,
                          bool all_diploid,
                          int32_t id_DUP,
                          int32_t id_CONCAT,
                          int32_t id_AC,
                          int32_t id_AN,
                          int32_t id_AF,
                          int32_t id_GT,
                          std::vector<uint8_t>& rec_buf,
                          std::vector<uint8_t>& indiv_buf) {
    std::vector<BcfInfoEntry> entries;
    build_bcf_infos_updated(v, id_DUP, id_CONCAT, id_AC, id_AN, id_AF, entries);
    build_bcf_indiv_biallelic(v, sample_ploidy, max_ploidy, all_diploid, id_GT, indiv_buf);

    rec_buf.clear();
    append_u32_le(rec_buf, 0);
    append_u32_le(rec_buf, static_cast<uint32_t>(indiv_buf.size()));
    append_i32_le(rec_buf, v.chrom_id);
    append_i32_le(rec_buf, v.pos0);
    append_i32_le(rec_buf, static_cast<int32_t>(v.ref.size()));
    rec_buf.resize(rec_buf.size() + 4);
    std::memcpy(rec_buf.data() + rec_buf.size() - 4, &v.qual_bits, 4);
    append_u16_le(rec_buf, static_cast<uint16_t>(entries.size()));
    append_u16_le(rec_buf, 2);
    const uint32_t n_fmt_sample = v.has_gt
        ? ((static_cast<uint32_t>(1 + v.n_extra_fmt) << 24) | static_cast<uint32_t>(sample_ploidy.size()))
        : 0u;
    append_u32_le(rec_buf, n_fmt_sample);
    append_typed_str(rec_buf, (v.id == ".") ? std::string_view() : std::string_view(v.id));
    append_typed_str(rec_buf, v.ref);
    append_typed_str(rec_buf, v.alt);
    rec_buf.insert(rec_buf.end(), v.filter_raw.begin(), v.filter_raw.end());
    for (const auto& e : entries) rec_buf.insert(rec_buf.end(), e.raw_kv.begin(), e.raw_kv.end());
    const uint32_t l_shared = static_cast<uint32_t>(rec_buf.size() - 8);
    std::memcpy(rec_buf.data(), &l_shared, 4);
    if (!indiv_buf.empty()) rec_buf.insert(rec_buf.end(), indiv_buf.begin(), indiv_buf.end());
    out.write(rec_buf.data(), rec_buf.size());
}

inline bool decode_bcf_filter_ids(const std::vector<uint8_t>& filter_raw, std::vector<int32_t>& out) {
    out.clear();
    size_t cur = 0;
    uint8_t vt = 0;
    size_t vc = 0;
    const uint8_t* vp = nullptr;
    if (!read_typed(filter_raw.data(), filter_raw.size(), cur, vt, vc, vp)) return false;
    if (vt == 0 || vc == 0) return true;
    if (vt < 1 || vt > 4) return false;
    for (size_t i = 0; i < vc; ++i) {
        int64_t val = 0;
        bool miss = false;
        if (!read_info_int_element(vt, vp, i, val, miss)) return false;
        if (!miss) out.push_back(static_cast<int32_t>(val));
    }
    return true;
}

inline void append_bcf_info_header_vec(std::vector<uint8_t>& buf, uint8_t type_id, size_t n) {
    if (n < 15) {
        buf.push_back(static_cast<uint8_t>((n << 4) | type_id));
    } else {
        buf.push_back(static_cast<uint8_t>((15u << 4) | type_id));
        append_typed_int_scalar(buf, static_cast<int64_t>(n));
    }
}

inline bool emit_joined_bcf_group(BgzfOutputStream& out,
                                  const std::vector<const BcfVar*>& group,
                                  const BcfHeader& hdr,
                                  const std::vector<uint32_t>& sample_ploidy,
                                  int32_t id_DUP,
                                  int32_t id_CONCAT,
                                  int32_t id_AC,
                                  int32_t id_AN,
                                  int32_t id_AF,
                                  int32_t id_GT,
                                  std::vector<uint8_t>& rec_buf,
                                  std::vector<uint8_t>& indiv_buf) {
    bool any_gt = false, all_gt = true, bad_fmt = false;
    for (const BcfVar* v : group) {
        if (v->has_gt) {
            any_gt = true;
            if (v->n_extra_fmt > 0) bad_fmt = true;
        } else {
            all_gt = false;
        }
        if (v->alt == ".") return false;
    }
    if (any_gt && (!all_gt || bad_fmt)) return false;

    std::vector<std::string> alts = {group[0]->alt};
    std::vector<std::vector<int32_t>> maps(group.size());
    maps[0] = {0, 1};
    for (size_t r = 1; r < group.size(); ++r) {
        maps[r].push_back(0);
        auto it = std::find(alts.begin(), alts.end(), group[r]->alt);
        if (it != alts.end()) {
            maps[r].push_back(static_cast<int32_t>(it - alts.begin()) + 1);
        } else {
            alts.push_back(group[r]->alt);
            maps[r].push_back(static_cast<int32_t>(alts.size()));
        }
    }

    uint32_t best_qual_bits = BCF_FLOAT_MISSING_BITS;
    bool has_best = false;
    float best_q = 0.0f;
    for (const BcfVar* v : group) {
        if (v->qual_bits != BCF_FLOAT_MISSING_BITS) {
            float qf = 0.0f;
            std::memcpy(&qf, &v->qual_bits, 4);
            if (!has_best || qf > best_q) {
                has_best = true;
                best_q = qf;
                best_qual_bits = v->qual_bits;
            }
        }
    }

    std::string ids = group[0]->id;
    for (size_t r = 1; r < group.size(); ++r) {
        if (group[r]->id != ".") add_id_htslib(ids, group[r]->id);
    }

    std::vector<int32_t> filters;
    if (!decode_bcf_filter_ids(group[0]->filter_raw, filters)) return false;
    for (size_t r = 1; r < group.size(); ++r) {
        std::vector<int32_t> rf;
        if (!decode_bcf_filter_ids(group[r]->filter_raw, rf)) return false;
        for (int32_t fid : rf) {
            if (fid == 0) continue; // PASS
            if (std::find(filters.begin(), filters.end(), fid) == filters.end()) {
                if (filters.size() == 1 && filters[0] == 0) filters[0] = fid;
                else filters.push_back(fid);
            }
        }
    }

    std::vector<std::vector<BcfInfoEntry>> all_infos(group.size());
    std::vector<std::unordered_map<int32_t, const BcfInfoEntry*>> info_maps(group.size());
    for (size_t r = 0; r < group.size(); ++r) {
        build_bcf_infos_updated(*group[r], id_DUP, id_CONCAT, id_AC, id_AN, id_AF, all_infos[r]);
        for (const auto& e : all_infos[r]) info_maps[r][e.key_id] = &e;
    }

    std::vector<std::vector<uint8_t>> joined_infos;
    for (const auto& e0 : all_infos[0]) {
        const BcfInfoMeta* meta = hdr.info_meta(e0.key_id);
        std::string_view number = meta ? std::string_view(meta->number) : std::string_view(".");
        std::string_view itype = meta ? std::string_view(meta->type) : std::string_view("String");
        if (number == "G") return false;

        size_t cur0 = 0;
        int64_t dummy_k = 0;
        uint8_t vt0 = 0;
        size_t vc0 = 0;
        const uint8_t* vp0 = nullptr;
        if (!read_scalar_int(e0.raw_kv.data(), e0.raw_kv.size(), cur0, dummy_k) ||
            !read_typed(e0.raw_kv.data(), e0.raw_kv.size(), cur0, vt0, vc0, vp0)) {
            return false;
        }
        if (vt0 == 0 || itype == "Flag") {
            joined_infos.push_back(e0.raw_kv);
        } else if (number == "A" || number == "R") {
            const size_t skip = (number == "A") ? 1 : 0;
            const size_t out_len = alts.size() + 1 - skip;
            std::vector<uint8_t> encoded;
            append_typed_int_scalar(encoded, e0.key_id);
            if (itype == "Integer") {
                std::vector<int64_t> vals(out_len, 0);
                std::vector<bool> miss(out_len, true);
                if (vc0 != maps[0].size() - skip || vt0 < 1 || vt0 > 4) return false;
                for (size_t i = 0; i < vc0; ++i) {
                    int64_t val = 0; bool m = false;
                    if (!read_info_int_element(vt0, vp0, i, val, m)) return false;
                    vals[i] = val; miss[i] = m;
                }
                for (size_t r = 1; r < group.size(); ++r) {
                    auto mit = info_maps[r].find(e0.key_id);
                    if (mit == info_maps[r].end()) continue;
                    size_t cr = 0; int64_t dk = 0; uint8_t vtr = 0; size_t vcr = 0; const uint8_t* vpr = nullptr;
                    if (!read_scalar_int(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, dk) ||
                        !read_typed(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, vtr, vcr, vpr)) return false;
                    if (vcr != maps[r].size() - skip || vtr < 1 || vtr > 4) return false;
                    for (size_t j = skip; j < maps[r].size(); ++j) {
                        int64_t val = 0; bool m = false;
                        if (!read_info_int_element(vtr, vpr, j - skip, val, m)) return false;
                        const size_t dst = static_cast<size_t>(maps[r][j]) - skip;
                        vals[dst] = val; miss[dst] = m;
                    }
                }
                int64_t mn = 0, mx = 0;
                for (size_t i = 0; i < out_len; ++i) {
                    if (!miss[i]) {
                        if (vals[i] < mn) mn = vals[i];
                        if (vals[i] > mx) mx = vals[i];
                    }
                }
                const uint8_t ot = (mn >= -126 && mx <= 127) ? 1u : ((mn >= -32766 && mx <= 32767) ? 2u : 3u);
                append_bcf_info_header_vec(encoded, ot, out_len);
                for (size_t i = 0; i < out_len; ++i) {
                    if (ot == 1u) encoded.push_back(static_cast<uint8_t>(miss[i] ? BCF_INT8_MISSING : static_cast<int8_t>(vals[i])));
                    else if (ot == 2u) {
                        const int16_t x = miss[i] ? BCF_INT16_MISSING : static_cast<int16_t>(vals[i]);
                        const size_t off = encoded.size(); encoded.resize(off + 2); std::memcpy(encoded.data() + off, &x, 2);
                    } else append_i32_le(encoded, miss[i] ? BCF_INT32_MISSING : static_cast<int32_t>(vals[i]));
                }
                joined_infos.push_back(std::move(encoded));
            } else if (itype == "Float") {
                std::vector<uint32_t> bits(out_len, BCF_FLOAT_MISSING_BITS);
                if (vc0 != maps[0].size() - skip || vt0 != 5) return false;
                for (size_t i = 0; i < vc0; ++i) std::memcpy(&bits[i], vp0 + i * 4, 4);
                for (size_t r = 1; r < group.size(); ++r) {
                    auto mit = info_maps[r].find(e0.key_id);
                    if (mit == info_maps[r].end()) continue;
                    size_t cr = 0; int64_t dk = 0; uint8_t vtr = 0; size_t vcr = 0; const uint8_t* vpr = nullptr;
                    if (!read_scalar_int(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, dk) ||
                        !read_typed(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, vtr, vcr, vpr)) return false;
                    if (vcr != maps[r].size() - skip || vtr != 5) return false;
                    for (size_t j = skip; j < maps[r].size(); ++j) {
                        const size_t dst = static_cast<size_t>(maps[r][j]) - skip;
                        std::memcpy(&bits[dst], vpr + (j - skip) * 4, 4);
                    }
                }
                append_bcf_info_header_vec(encoded, 5u, out_len);
                for (size_t i = 0; i < out_len; ++i) {
                    const size_t off = encoded.size(); encoded.resize(off + 4); std::memcpy(encoded.data() + off, &bits[i], 4);
                }
                joined_infos.push_back(std::move(encoded));
            } else {
                std::vector<std::string> vals(out_len, ".");
                for (size_t r = 0; r < group.size(); ++r) {
                    auto mit = info_maps[r].find(e0.key_id);
                    if (mit == info_maps[r].end()) continue;
                    size_t cr = 0; int64_t dk = 0; uint8_t vtr = 0; size_t vcr = 0; const uint8_t* vpr = nullptr;
                    if (!read_scalar_int(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, dk) ||
                        !read_typed(mit->second->raw_kv.data(), mit->second->raw_kv.size(), cr, vtr, vcr, vpr)) return false;
                    if (vtr != 7) continue;
                    auto row_vals = split_sv(trim_bcf_str(vpr, vcr), ',');
                    const size_t lim = std::min(maps[r].size(), row_vals.size() + skip);
                    for (size_t j = skip; j < lim; ++j) {
                        vals[static_cast<size_t>(maps[r][j]) - skip].assign(row_vals[j - skip]);
                    }
                }
                std::string s;
                append_joined_sv(s, vals, ',');
                append_typed_str(encoded, s);
                joined_infos.push_back(std::move(encoded));
            }
        } else {
            joined_infos.push_back(e0.raw_kv);
        }
    }

    indiv_buf.clear();
    if (any_gt) {
        size_t dest_width = 0;
        for (uint32_t pl : sample_ploidy) if (pl > dest_width) dest_width = pl;
        auto to_gt_grid = [&](const BcfVar& v) {
            std::vector<std::vector<JoinedGtSlot>> grid(sample_ploidy.size(), std::vector<JoinedGtSlot>(dest_width));
            size_t h = 0;
            for (size_t s = 0; s < sample_ploidy.size(); ++s) {
                for (uint32_t k = 0; k < sample_ploidy[s]; ++k, ++h) {
                    const bool is_alt = (v.alt_bits[h >> 6] >> (h & 63)) & 1ULL;
                    const bool is_ref = (v.ref_bits[h >> 6] >> (h & 63)) & 1ULL;
                    grid[s][k].allele = is_alt ? 1 : (is_ref ? 0 : -1);
                    grid[s][k].phased = (k > 0);
                    grid[s][k].present = true;
                }
            }
            return grid;
        };
        auto dest = to_gt_grid(*group[0]);
        for (size_t r = 1; r < group.size(); ++r) {
            auto src = to_gt_grid(*group[r]);
            size_t dw = dest_width;
            merge_gt_arrays(dest, dw, src, dest_width, maps[r]);
            dest_width = dw;
        }
        const int32_t max_al = static_cast<int32_t>(alts.size());
        const uint8_t gt_t = (max_al <= 62) ? 1u : ((max_al <= 16382) ? 2u : 3u);
        append_typed_int_scalar(indiv_buf, id_GT);
        append_bcf_info_header_vec(indiv_buf, gt_t, dest_width);
        for (size_t s = 0; s < dest.size(); ++s) {
            for (size_t k = 0; k < dest_width; ++k) {
                int32_t enc = 0;
                if (k >= dest[s].size() || !dest[s][k].present) {
                    enc = (gt_t == 1u) ? BCF_INT8_VECTOR_END : ((gt_t == 2u) ? BCF_INT16_VECTOR_END : BCF_INT32_VECTOR_END);
                } else {
                    const int32_t ph = (k > 0 && dest[s][k].phased) ? 1 : 0;
                    enc = (dest[s][k].allele < 0) ? ph : (((dest[s][k].allele + 1) << 1) | ph);
                }
                if (gt_t == 1u) indiv_buf.push_back(static_cast<uint8_t>(static_cast<int8_t>(enc)));
                else if (gt_t == 2u) {
                    const int16_t x = static_cast<int16_t>(enc);
                    const size_t off = indiv_buf.size(); indiv_buf.resize(off + 2); std::memcpy(indiv_buf.data() + off, &x, 2);
                } else append_i32_le(indiv_buf, enc);
            }
        }
    }

    rec_buf.clear();
    append_u32_le(rec_buf, 0);
    append_u32_le(rec_buf, static_cast<uint32_t>(indiv_buf.size()));
    append_i32_le(rec_buf, group[0]->chrom_id);
    append_i32_le(rec_buf, group[0]->pos0);
    append_i32_le(rec_buf, static_cast<int32_t>(group[0]->ref.size()));
    rec_buf.resize(rec_buf.size() + 4);
    std::memcpy(rec_buf.data() + rec_buf.size() - 4, &best_qual_bits, 4);
    append_u16_le(rec_buf, static_cast<uint16_t>(joined_infos.size()));
    append_u16_le(rec_buf, static_cast<uint16_t>(1 + alts.size()));
    const uint32_t n_fmt_sample = any_gt
        ? ((1u << 24) | static_cast<uint32_t>(sample_ploidy.size()))
        : 0u;
    append_u32_le(rec_buf, n_fmt_sample);
    append_typed_str(rec_buf, (ids == ".") ? std::string_view() : std::string_view(ids));
    append_typed_str(rec_buf, group[0]->ref);
    for (const auto& a : alts) append_typed_str(rec_buf, a);
    if (filters.empty()) {
        rec_buf.push_back(0x01); // empty INT8 vector = missing FILTER '.'
    } else {
        std::vector<uint64_t> uf(filters.size());
        for (size_t i = 0; i < filters.size(); ++i) uf[i] = static_cast<uint64_t>(filters[i]);
        append_typed_int_vec(rec_buf, uf.data(), uf.size());
    }
    for (const auto& je : joined_infos) rec_buf.insert(rec_buf.end(), je.begin(), je.end());
    const uint32_t l_shared = static_cast<uint32_t>(rec_buf.size() - 8);
    std::memcpy(rec_buf.data(), &l_shared, 4);
    if (!indiv_buf.empty()) rec_buf.insert(rec_buf.end(), indiv_buf.begin(), indiv_buf.end());
    out.write(rec_buf.data(), rec_buf.size());
    return true;
}

} // namespace

int main(int argc, char** argv) {
    Options opts;
    static struct option long_options[] = {
        {"invcf", required_argument, nullptr, 'i'},
        {"outvcf", required_argument, nullptr, 'o'},
        {"output", required_argument, nullptr, 'o'},
        {"output-type", required_argument, nullptr, 'O'},
        {"concat", required_argument, nullptr, 'c'},
        {"max-repeat", required_argument, nullptr, 'm'},
        {"track", required_argument, nullptr, 't'},
        {"threads", required_argument, nullptr, '@'},
        {"merge-mis-as-ref", no_argument, nullptr, 1001},
        {"keep-order", no_argument, nullptr, 1002},
        {"drop-ac0", no_argument, nullptr, 1003},
        {"join-same-ref", no_argument, nullptr, 1004},
        {"quiet", no_argument, nullptr, 'q'},
        {"debug", no_argument, nullptr, 1005},
        {"help", no_argument, nullptr, 'h'},
        {nullptr, 0, nullptr, 0}
    };

    int c = 0;
    while ((c = getopt_long(argc, argv, "i:o:O:c:m:t:@:qh", long_options, nullptr)) != -1) {
        switch (c) {
            case 'i': opts.in_path = optarg; break;
            case 'o': opts.out_path = optarg; break;
            case 'O': opts.output_type = optarg; break;
            case 'c': {
                std::string_view m(optarg);
                if (m == "position") opts.concat = ConcatMethod::Position;
                else if (m == "repeat") opts.concat = ConcatMethod::Repeat;
                else if (m == "none") opts.concat = ConcatMethod::None;
                else {
                    std::cerr << "vcfmergeduplicates: unknown concatenation method '" << m
                              << "' (expected position, repeat, or none)\n";
                    return 1;
                }
                break;
            }
            case 'm': {
                int64_t v = 0;
                if (!parse_i64_strict(optarg, v) || v < 0) {
                    std::cerr << "vcfmergeduplicates: invalid --max-repeat value '" << optarg << "'\n";
                    return 1;
                }
                opts.has_max_repeat = true;
                opts.max_repeat = static_cast<size_t>(v);
                break;
            }
            case 't': {
                std::string_view t(optarg);
                if (t == "ID") opts.track = TrackMode::ID;
                else if (t == "AT") opts.track = TrackMode::AT;
                else {
                    std::cerr << "vcfmergeduplicates: invalid --track value '" << t << "' (expected ID or AT)\n";
                    return 1;
                }
                break;
            }
            case '@': opts.threads = std::max(1, std::atoi(optarg)); break;
            case 1001: opts.merge_mis_as_ref = true; break;
            case 1002: opts.keep_order = true; break;
            case 1003: opts.drop_ac0 = true; break;
            case 1004: opts.join_same_ref = true; break;
            case 'q': opts.quiet = true; break;
            case 1005: opts.debug = true; break;
            case 'h': printSummary(argv[0]); return 0;
            default: printSummary(argv[0]); return 1;
        }
    }
    if (opts.in_path == nullptr && optind < argc) opts.in_path = argv[optind];

    const int io_threads = (opts.threads > 1) ? std::min(opts.threads, 4) : 1;
    std::string io_err;
    BgzfInputStream in_stream;
    if (!in_stream.open(opts.in_path, io_threads, io_err)) {
        std::cerr << "vcfmergeduplicates: " << io_err << "\n";
        return 1;
    }
    bool input_is_bcf = false;
    if (!in_stream.peek_is_bcf(input_is_bcf, io_err)) {
        std::cerr << "vcfmergeduplicates: " << io_err << "\n";
        return 1;
    }
    OutFormat out_fmt = OutFormat::VcfPlain;
    int out_level = 4;
    if (!parse_output_spec(opts.output_type, opts.out_path, input_is_bcf, out_fmt, out_level, io_err)) {
        std::cerr << "vcfmergeduplicates: " << io_err << "\n";
        return 1;
    }
    BgzfOutputStream out_stream;
    if (!out_stream.open(opts.out_path, out_fmt, out_level, io_threads, io_err)) {
        std::cerr << "vcfmergeduplicates: " << io_err << "\n";
        return 1;
    }

    if (!opts.quiet) {
        std::cerr << "[INFO]: Merge duplicated variants from: " << (opts.in_path ? opts.in_path : "-") << "\n";
        if (opts.concat == ConcatMethod::None) std::cerr << "[INFO]: Skip variant concatenation\n";
        const char* cname = (opts.concat == ConcatMethod::Position) ? "position"
                          : (opts.concat == ConcatMethod::Repeat) ? "repeat" : "none";
        std::cerr << "[INFO]: Concatenate variants with same " << cname << "\n";
    }

    Counter counter;
    std::string err;

    if (input_is_bcf) {
        BcfHeader hdr;
        if (!hdr.read_from(in_stream, io_err)) {
            std::cerr << "vcfmergeduplicates: " << io_err << "\n";
            return 1;
        }
        int32_t id_DUP = -1, id_CONCAT = -1;
        if (opts.track != TrackMode::None) {
            id_DUP = hdr.ensure_info(
                "DUP", ".", "String", "List of variant ID or allele traversal merged into this variant", false);
            id_CONCAT = hdr.ensure_info(
                "CONCAT", ".", "String", "List of variant ID or allele traversal concatenated into this variant", false);
        } else {
            id_DUP = hdr.find_id("DUP");
            id_CONCAT = hdr.find_id("CONCAT");
        }
        const int32_t id_AC = hdr.ensure_info("AC", "A", "Integer", "Allele count in genotypes", false);
        const int32_t id_AN = hdr.ensure_info("AN", "1", "Integer", "Total number of alleles in called genotypes", false);
        const int32_t id_AF = hdr.ensure_info("AF", "A", "Float", "Allele Frequency estimate for each alternate allele", false);
        const int32_t id_AT = hdr.find_id("AT");
        const int32_t id_GT = (hdr.n_samples() > 0) ? hdr.find_id("GT") : -1;
        hdr.write_to(out_stream);

        std::vector<uint8_t> rec_buf, indiv_buf;
        std::vector<std::vector<uint8_t>> batch_raw;
        int32_t batch_cid = -1, batch_pos0 = -1;

        auto flush_bcf_batch = [&]() -> bool {
            if (batch_raw.empty()) return true;
            if (batch_raw.size() == 1) {
                if (!opts.drop_ac0 || !bcf_singleton_is_ac0(batch_raw[0], id_GT)) {
                    out_stream.write(batch_raw[0].data(), batch_raw[0].size());
                    ++counter.output;
                }
                batch_raw.clear();
                return true;
            }
            std::vector<BcfVar> vars(batch_raw.size());
            std::vector<uint32_t> sample_ploidy;
            size_t total_haps = 0;
            for (size_t i = 0; i < batch_raw.size(); ++i) {
                if (!parse_bcf_var(std::move(batch_raw[i]), hdr, id_AT, id_GT, opts.track,
                                   i == 0, sample_ploidy, total_haps, vars[i], err)) {
                    return false;
                }
            }
            batch_raw.clear();
            size_t max_ploidy = 0;
            bool all_diploid = !sample_ploidy.empty();
            for (uint32_t pl : sample_ploidy) {
                if (pl > max_ploidy) max_ploidy = pl;
                if (pl != 2) all_diploid = false;
            }

            auto make_concat_bcf = [&](const std::vector<BcfVar>& all_v,
                                       const std::vector<size_t>& vidx,
                                       const std::string& ref,
                                       const std::string& alt,
                                       const std::vector<uint64_t>& n_alt,
                                       const std::vector<uint64_t>& n_ref,
                                       size_t concat_n,
                                       BcfVar& nv,
                                       std::string& e) -> bool {
                const BcfVar& tmpl = all_v[vidx.back()];
                nv.chrom = tmpl.chrom;
                nv.chrom_id = tmpl.chrom_id;
                nv.pos = tmpl.pos;
                nv.pos0 = tmpl.pos0;
                nv.qual_bits = tmpl.qual_bits;
                nv.id = tmpl.chrom + "_" + std::to_string(tmpl.pos) + "_" + std::to_string(concat_n);
                nv.ref = ref;
                nv.alt = alt;
                nv.filter_raw = tmpl.filter_raw;
                nv.non_gt_indiv_raw = tmpl.non_gt_indiv_raw;
                nv.n_extra_fmt = tmpl.n_extra_fmt;
                nv.has_gt = tmpl.has_gt;
                nv.alt_bits = n_alt;
                nv.ref_bits = n_ref;
                if (opts.track == TrackMode::ID) {
                    std::string s;
                    for (size_t idx : vidx) {
                        if (!all_v[idx].id.empty() && all_v[idx].id != ".") {
                            if (!s.empty()) s.push_back(':');
                            s.append(all_v[idx].id);
                        }
                    }
                    nv.has_concat = true;
                    nv.concat_first_elem = s;
                    nv.concat_out = std::move(s);
                } else if (opts.track == TrackMode::AT) {
                    std::string r_at, a_at;
                    for (size_t idx : vidx) {
                        if (!all_v[idx].has_at) {
                            e = "missing INFO/AT for --track AT at " + all_v[idx].chrom + ":" + std::to_string(all_v[idx].pos);
                            return false;
                        }
                        if (!r_at.empty()) { r_at.push_back(':'); a_at.push_back(':'); }
                        r_at.append(all_v[idx].at_ref);
                        a_at.append(all_v[idx].at_alt);
                    }
                    nv.has_concat = true;
                    nv.concat_first_elem = r_at;
                    nv.concat_out = r_at + "," + a_at;
                }
                return true;
            };

            std::vector<size_t> out_idx;
            if (!run_concat_and_merge(vars, total_haps, opts, counter, out_idx, make_concat_bcf, err)) {
                return false;
            }
            if (opts.debug) {
                std::cerr << "[DEBUG]: " << vars[0].chrom << ":" << vars[0].pos << ": batch done, out=" << out_idx.size() << "\n";
            }
            std::vector<const BcfVar*> surviving;
            surviving.reserve(out_idx.size());
            for (size_t idx : out_idx) {
                if (opts.drop_ac0 && vars[idx].ac == 0) continue;
                surviving.push_back(&vars[idx]);
            }
            if (surviving.empty()) return true;
            if (opts.join_same_ref && surviving.size() > 1) {
                std::vector<std::string> ref_order;
                std::vector<std::vector<const BcfVar*>> groups;
                std::unordered_map<std::string, size_t> ref_to_g;
                for (const BcfVar* vp : surviving) {
                    auto it = ref_to_g.find(vp->ref);
                    if (it == ref_to_g.end()) {
                        const size_t gid = ref_order.size();
                        ref_to_g.emplace(vp->ref, gid);
                        ref_order.push_back(vp->ref);
                        groups.push_back({vp});
                    } else {
                        groups[it->second].push_back(vp);
                    }
                }
                for (const auto& g : groups) {
                    if (g.size() > 1 && emit_joined_bcf_group(out_stream, g, hdr, sample_ploidy,
                                                              id_DUP, id_CONCAT, id_AC, id_AN, id_AF, id_GT,
                                                              rec_buf, indiv_buf)) {
                        ++counter.output;
                    } else {
                        for (const BcfVar* vp : g) {
                            write_bcf_var(out_stream, *vp, sample_ploidy, max_ploidy, all_diploid,
                                          id_DUP, id_CONCAT, id_AC, id_AN, id_AF, id_GT, rec_buf, indiv_buf);
                            ++counter.output;
                        }
                    }
                }
            } else {
                for (const BcfVar* vp : surviving) {
                    write_bcf_var(out_stream, *vp, sample_ploidy, max_ploidy, all_diploid,
                                  id_DUP, id_CONCAT, id_AC, id_AN, id_AF, id_GT, rec_buf, indiv_buf);
                    ++counter.output;
                }
            }
            return true;
        };

        std::vector<uint8_t> raw;
        uint32_t ls = 0, li = 0;
        int rc = 0;
        while ((rc = in_stream.next_bcf_record(raw, ls, li)) == 1) {
            if (counter.input <= 1000 && bcf_is_unphased(raw, id_GT)) {
                std::cerr << "ValueError: Unphased sample is not supported\n";
                return 1;
            }
            ++counter.input;
            int32_t cid = 0, pos0 = 0;
            bcf_decode_pos(raw, cid, pos0);
            if (!batch_raw.empty()) {
                if (cid == batch_cid) {
                    if (pos0 < batch_pos0) {
                        std::cerr << "ValueError: Input VCF is not sorted\n";
                        return 1;
                    }
                    if (pos0 > batch_pos0) {
                        if (!flush_bcf_batch()) {
                            std::cerr << "vcfmergeduplicates: " << err << "\n";
                            return 1;
                        }
                    }
                } else {
                    if (!flush_bcf_batch()) {
                        std::cerr << "vcfmergeduplicates: " << err << "\n";
                        return 1;
                    }
                }
            }
            batch_cid = cid;
            batch_pos0 = pos0;
            batch_raw.push_back(std::move(raw));
            raw.clear();
        }
        if (rc < 0) {
            std::cerr << "vcfmergeduplicates: corrupt or truncated BCF2 record\n";
            return 1;
        }
        if (!flush_bcf_batch()) {
            std::cerr << "vcfmergeduplicates: " << err << "\n";
            return 1;
        }
    } else {
        // VCF text mode
        std::string line;
        std::unordered_map<std::string, InfoDef> info_defs;
        std::unordered_set<std::string> seen_info_hdr;
        bool header_done = false;
        std::string first_data_line;
        bool has_first_data = false;

        auto emit_missing_headers = [&]() {
            if (opts.track != TrackMode::None) {
                if (!seen_info_hdr.count("DUP")) {
                    out_stream.write("##INFO=<ID=DUP,Number=.,Type=String,Description=\"List of variant ID or allele traversal merged into this variant\">\n");
                    info_defs["DUP"] = {".", "String"};
                }
                if (!seen_info_hdr.count("CONCAT")) {
                    out_stream.write("##INFO=<ID=CONCAT,Number=.,Type=String,Description=\"List of variant ID or allele traversal concatenated into this variant\">\n");
                    info_defs["CONCAT"] = {".", "String"};
                }
            }
            if (!seen_info_hdr.count("AC")) {
                out_stream.write("##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count in genotypes\">\n");
                info_defs["AC"] = {"A", "Integer"};
            }
            if (!seen_info_hdr.count("AN")) {
                out_stream.write("##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n");
                info_defs["AN"] = {"1", "Integer"};
            }
            if (!seen_info_hdr.count("AF")) {
                out_stream.write("##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele Frequency estimate for each alternate allele\">\n");
                info_defs["AF"] = {"A", "Float"};
            }
        };

        while (in_stream.next_line(line)) {
            if (line.empty()) continue;
            if (line[0] == '#') {
                if (starts_with(line, "##INFO=<")) {
                    std::string_view body(line.data() + 8, line.size() - 8);
                    std::string_view id_sv, num_sv, typ_sv;
                    if (find_structured_field(body, "ID", id_sv)) {
                        std::string id_s(id_sv);
                        seen_info_hdr.insert(id_s);
                        find_structured_field(body, "Number", num_sv);
                        find_structured_field(body, "Type", typ_sv);
                        info_defs[id_s] = {std::string(num_sv), std::string(typ_sv)};
                    }
                }
                if (starts_with(line, "#CHROM")) {
                    emit_missing_headers();
                    out_stream.write(line);
                    out_stream.put_char('\n');
                    header_done = true;
                    break;
                }
                out_stream.write(line);
                out_stream.put_char('\n');
            } else {
                emit_missing_headers();
                header_done = true;
                first_data_line = std::move(line);
                has_first_data = true;
                break;
            }
        }
        if (!header_done) emit_missing_headers();

        std::string line_buf;
        std::vector<std::string> batch_lines;
        std::string batch_chrom;
        int64_t batch_pos = -1;

        auto flush_vcf_batch = [&]() -> bool {
            if (batch_lines.empty()) return true;
            if (batch_lines.size() == 1) {
                if (!opts.drop_ac0 || !vcf_singleton_is_ac0(batch_lines[0])) {
                    out_stream.write(batch_lines[0]);
                    out_stream.put_char('\n');
                    ++counter.output;
                }
                batch_lines.clear();
                return true;
            }
            std::vector<VcfVar> vars(batch_lines.size());
            std::vector<uint32_t> sample_ploidy;
            size_t total_haps = 0;
            for (size_t i = 0; i < batch_lines.size(); ++i) {
                if (!parse_vcf_var(std::move(batch_lines[i]), opts.track,
                                   i == 0, sample_ploidy, total_haps, vars[i], err)) {
                    return false;
                }
            }
            batch_lines.clear();
            bool all_diploid_gt_only = !sample_ploidy.empty() && vars[0].gt_only;
            for (uint32_t pl : sample_ploidy) if (pl != 2) all_diploid_gt_only = false;
            for (const auto& vv : vars) if (!vv.gt_only) all_diploid_gt_only = false;

            auto make_concat_vcf = [&](const std::vector<VcfVar>& all_v,
                                       const std::vector<size_t>& vidx,
                                       const std::string& ref,
                                       const std::string& alt,
                                       const std::vector<uint64_t>& n_alt,
                                       const std::vector<uint64_t>& n_ref,
                                       size_t concat_n,
                                       VcfVar& nv,
                                       std::string& e) -> bool {
                const VcfVar& tmpl = all_v[vidx.back()];
                nv.chrom = tmpl.chrom;
                nv.pos = tmpl.pos;
                nv.id = tmpl.chrom + "_" + std::to_string(tmpl.pos) + "_" + std::to_string(concat_n);
                nv.ref = ref;
                nv.alt = alt;
                nv.qual = tmpl.qual;
                nv.filter = tmpl.filter;
                nv.info_raw = ".";
                nv.format_str = tmpl.format_str;
                nv.sample_trailing = tmpl.sample_trailing;
                nv.has_format = tmpl.has_format;
                nv.gt_only = tmpl.gt_only;
                nv.alt_bits = n_alt;
                nv.ref_bits = n_ref;
                if (opts.track == TrackMode::ID) {
                    std::string s;
                    for (size_t idx : vidx) {
                        if (!all_v[idx].id.empty() && all_v[idx].id != ".") {
                            if (!s.empty()) s.push_back(':');
                            s.append(all_v[idx].id);
                        }
                    }
                    nv.has_concat = true;
                    nv.concat_first_elem = s;
                    nv.concat_out = std::move(s);
                } else if (opts.track == TrackMode::AT) {
                    std::string r_at, a_at;
                    for (size_t idx : vidx) {
                        if (!all_v[idx].has_at) {
                            e = "missing INFO/AT for --track AT at " + all_v[idx].chrom + ":" + std::to_string(all_v[idx].pos);
                            return false;
                        }
                        if (!r_at.empty()) { r_at.push_back(':'); a_at.push_back(':'); }
                        r_at.append(all_v[idx].at_ref);
                        a_at.append(all_v[idx].at_alt);
                    }
                    nv.has_concat = true;
                    nv.concat_first_elem = r_at;
                    nv.concat_out = r_at + "," + a_at;
                }
                return true;
            };

            std::vector<size_t> out_idx;
            if (!run_concat_and_merge(vars, total_haps, opts, counter, out_idx, make_concat_vcf, err)) {
                return false;
            }
            if (opts.debug) {
                std::cerr << "[DEBUG]: " << vars[0].chrom << ":" << vars[0].pos << ": batch done, out=" << out_idx.size() << "\n";
            }
            std::vector<const VcfVar*> surviving;
            surviving.reserve(out_idx.size());
            for (size_t idx : out_idx) {
                if (opts.drop_ac0 && vars[idx].ac == 0) continue;
                surviving.push_back(&vars[idx]);
            }
            if (surviving.empty()) return true;
            if (opts.join_same_ref && surviving.size() > 1) {
                std::vector<std::string> ref_order;
                std::vector<std::vector<const VcfVar*>> groups;
                std::unordered_map<std::string, size_t> ref_to_g;
                for (const VcfVar* vp : surviving) {
                    auto it = ref_to_g.find(vp->ref);
                    if (it == ref_to_g.end()) {
                        const size_t gid = ref_order.size();
                        ref_to_g.emplace(vp->ref, gid);
                        ref_order.push_back(vp->ref);
                        groups.push_back({vp});
                    } else {
                        groups[it->second].push_back(vp);
                    }
                }
                for (const auto& g : groups) {
                    if (g.size() > 1 && emit_joined_vcf_group(out_stream, g, sample_ploidy, info_defs, line_buf)) {
                        ++counter.output;
                    } else {
                        for (const VcfVar* vp : g) {
                            write_vcf_var(out_stream, *vp, sample_ploidy, all_diploid_gt_only, line_buf);
                            ++counter.output;
                        }
                    }
                }
            } else {
                for (const VcfVar* vp : surviving) {
                    write_vcf_var(out_stream, *vp, sample_ploidy, all_diploid_gt_only, line_buf);
                    ++counter.output;
                }
            }
            return true;
        };

        auto feed_line = [&](std::string&& ln) -> bool {
            if (ln.empty()) return true;
            if (counter.input <= 1000 && vcf_is_unphased(ln)) {
                err = "ValueError: Unphased sample is not supported";
                return false;
            }
            ++counter.input;
            std::string_view chrom_sv;
            int64_t pos = 0;
            if (!extract_chrom_pos_vcf(ln, chrom_sv, pos)) {
                err = "malformed VCF line (missing CHROM/POS)";
                return false;
            }
            if (!batch_lines.empty()) {
                if (chrom_sv == batch_chrom) {
                    if (pos < batch_pos) {
                        err = "ValueError: Input VCF is not sorted";
                        return false;
                    }
                    if (pos > batch_pos) {
                        if (!flush_vcf_batch()) return false;
                    }
                } else {
                    if (!flush_vcf_batch()) return false;
                }
            }
            if (batch_lines.empty()) batch_chrom.assign(chrom_sv.data(), chrom_sv.size());
            batch_pos = pos;
            batch_lines.push_back(std::move(ln));
            return true;
        };

        if (has_first_data) {
            if (!feed_line(std::move(first_data_line))) {
                std::cerr << err << "\n";
                return 1;
            }
        }
        while (in_stream.next_line(line)) {
            if (!feed_line(std::move(line))) {
                std::cerr << err << "\n";
                return 1;
            }
        }
        if (!flush_vcf_batch()) {
            std::cerr << err << "\n";
            return 1;
        }
    }

    if (!out_stream.close(io_err)) {
        std::cerr << "vcfmergeduplicates: " << io_err << "\n";
        return 1;
    }
    in_stream.close();

    if (!opts.quiet) {
        std::cerr << "[INFO]: Read " << counter.input << " variants\n"
                  << "[INFO]: " << counter.merge << " variants are merged\n"
                  << "[INFO]: " << counter.concat << " variants are concatenated\n"
                  << "[INFO]: Write " << counter.output << " variants to "
                  << (opts.out_path ? opts.out_path : "-") << "\n";
    }
    return 0;
}
