/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2024 Erik Garrison
    Copyright © 2020-2024 Pjotr Prins
    Copyright © 2024 Andrea Guarracino

    This software is published under the MIT License. See the LICENSE file.
*/

#include "Variant.h"
#include "vcf-wfa.h"
#include "vcf-fast-io.hpp"
#include "bcf-fast-io.hpp"
#include "convert.h"
#include "split.h"
#include "progress.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <cmath>
#include <getopt.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;
using namespace vcflib;
using namespace vcflib::fastio;
using namespace vcflib::bcfio;

#define ALLELE_NULL -1
#define ALLELE_NULL2 -200 // large number brings out issues

namespace {

// Parse cols 0..7 directly into WfaVariant (skipping redundant Variant::alleles and altAlleleIndexes copies)
// and extract flat GT calls directly from cols 8+ with SIMD diploid 0/1 fast path.
bool parse_decomposed_record(const std::string& line,
                             WfaVariant& var,
                             size_t expected_samples,
                             std::vector<int>& flat_gts,
                             std::vector<uint32_t>& sample_gt_offsets) {
    const char* base = line.data();
    const char* end = base + line.size();
    const char* cur = base;
    const char* tabs[9];
    for (int i = 0; i < 9; ++i) tabs[i] = end;
    int n_tabs = 0;
    for (int i = 0; i < 9; ++i) {
        const char* t = find_byte(cur, end, '\t');
        tabs[i] = t;
        if (t == end) {
            n_tabs = i;
            break;
        }
        n_tabs = i + 1;
        cur = t + 1;
    }

    if (n_tabs < 6) {
        cerr << "broken VCF record (less than 7 fields)" << endl
             << "Input line: " << line << endl;
        exit(1);
    }

    var.infoOrderedKeys.clear();
    var.info.clear();
    var.infoFlags.clear();
    var.format.clear();
    var.alt.clear();
    var.alleles.clear();
    var.altAlleleIndexes.clear();

    var.sequenceName.assign(base, static_cast<size_t>(tabs[0] - base));
    {
        const char* p = tabs[0] + 1;
        const char* pe = tabs[1];
        long long v = 0;
        bool ok = (p < pe);
        for (const char* d = p; d < pe; ++d) {
            if (*d < '0' || *d > '9') { ok = false; break; }
            v = v * 10 + (*d - '0');
        }
        if (!ok) {
            std::string ptmp(p, static_cast<size_t>(pe - p));
            char* pend = nullptr;
            v = std::strtoll(ptmp.c_str(), &pend, 10);
        }
        var.position = v;
    }
    var.id.assign(tabs[1] + 1, static_cast<size_t>(tabs[2] - (tabs[1] + 1)));
    var.ref.assign(tabs[2] + 1, static_cast<size_t>(tabs[3] - (tabs[2] + 1)));
    {
        const char* ap = tabs[3] + 1;
        const char* aend = tabs[4];
        while (ap < aend) {
            const char* comma = find_byte(ap, aend, ',');
            if (comma > ap) var.alt.emplace_back(ap, static_cast<size_t>(comma - ap));
            if (comma == aend) break;
            ap = comma + 1;
        }
    }
    {
        const char* qp = tabs[4] + 1;
        const size_t qlen = static_cast<size_t>(tabs[5] - qp);
        var.quality = 0;
        if (qlen > 0 && !(qlen == 1 && qp[0] == '.')) {
            std::string qtmp(qp, qlen);
            char* qend = nullptr;
            double qv = std::strtod(qtmp.c_str(), &qend);
            if (qend != qtmp.c_str() && *qend == '\0') var.quality = qv;
            else convert(qtmp, var.quality);
        }
    }
    var.filter.assign(tabs[5] + 1, static_cast<size_t>(tabs[6] - (tabs[5] + 1)));

    if (n_tabs >= 7) {
        const char* ip = tabs[6] + 1;
        const char* iend = tabs[7];
        while (ip < iend) {
            const char* semi = find_byte(ip, iend, ';');
            if (semi > ip) {
                std::string_view tok(ip, static_cast<size_t>(semi - ip));
                if (tok != ".") {
                    const char* eq = find_byte(ip, semi, '=');
                    if (eq == semi || (eq > ip && eq + 1 == semi)) {
                        std::string key(ip, static_cast<size_t>(eq - ip));
                        var.infoFlags[key] = true;
                        var.infoOrderedKeys.push_back(std::move(key));
                    } else if (eq > ip) {
                        const char* eq2 = find_byte(eq + 1, semi, '=');
                        if (eq2 == semi) {
                            std::string key(ip, static_cast<size_t>(eq - ip));
                            auto& vec = var.info[key];
                            const char* vp = eq + 1;
                            while (vp < semi) {
                                const char* comma = find_byte(vp, semi, ',');
                                if (comma > vp) vec.emplace_back(vp, static_cast<size_t>(comma - vp));
                                if (comma == semi) break;
                                vp = comma + 1;
                            }
                            var.infoOrderedKeys.push_back(std::move(key));
                        }
                    }
                }
            }
            if (semi == iend) break;
            ip = semi + 1;
        }
    }

    flat_gts.clear();
    sample_gt_offsets.clear();
    if (n_tabs >= 9 && expected_samples > 0) {
        std::string_view fmt(tabs[7] + 1, static_cast<size_t>(tabs[8] - (tabs[7] + 1)));
        std::string dummy_fmt;
        int gt_idx = -1;
        gt_idx = find_gt_index(fmt, dummy_fmt, gt_idx);
        sample_gt_offsets.reserve(expected_samples + 1);
        flat_gts.reserve(expected_samples * 2);

        const char* sp = tabs[8] + 1;
        size_t s_count = 0;
        const bool gt_only = (gt_idx == 0 && fmt.size() == 2);
        while (sp <= end) {
            if (gt_only && sp + 4 < end &&
                ((static_cast<unsigned char>(sp[0]) & 0xFEu) == '0') && sp[1] == '|' &&
                ((static_cast<unsigned char>(sp[2]) & 0xFEu) == '0') && sp[3] == '\t') {
                sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
                flat_gts.push_back(sp[0] - '0');
                flat_gts.push_back(sp[2] - '0');
                ++s_count;
                sp += 4;
                continue;
            }
            const char* s_end = find_byte(sp, end, '\t');
            sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
            const char* gt_p = sp;
            bool has_gt = (gt_idx >= 0);
            for (int k = 0; k < gt_idx && has_gt; ++k) {
                const char* c = find_byte(gt_p, s_end, ':');
                if (c == s_end) has_gt = false;
                else gt_p = c + 1;
            }
            if (has_gt) {
                const char* gt_end = find_byte(gt_p, s_end, ':');
                const char* p = gt_p;
                while (p <= gt_end) {
                    const char* sep = p;
                    while (sep < gt_end && *sep != '|' && *sep != '/') ++sep;
                    if (sep - p == 1 && *p == '.') {
                        flat_gts.push_back(ALLELE_NULL2);
                    } else if (sep > p) {
                        int val = 0;
                        bool neg = (*p == '-');
                        for (const char* d = p + (neg ? 1 : 0); d < sep && *d >= '0' && *d <= '9'; ++d) {
                            val = val * 10 + (*d - '0');
                        }
                        flat_gts.push_back(neg ? -val : val);
                    }
                    if (sep >= gt_end) break;
                    p = sep + 1;
                }
            } else {
                flat_gts.push_back(ALLELE_NULL2);
            }
            ++s_count;
            if (s_end == end) break;
            sp = s_end + 1;
        }
        sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
        if (s_count < expected_samples) {
            cerr << "error: more sample names in header than sample fields" << endl << "line: " << line << endl;
            exit(1);
        }
        if (s_count > expected_samples) {
            cerr << "error: more sample fields than samples listed in header" << endl << "line: " << line << endl;
            exit(1);
        }
    }
    return true;
}

enum class InfoSlotKind : uint8_t {
    STATIC_KV, DYN_AC, DYN_AF, DYN_AN, DYN_AT, DYN_PARSE, DYN_TYPE, DYN_LEN, DYN_INV
};
struct InfoSlot {
    InfoSlotKind kind = InfoSlotKind::STATIC_KV;
    std::string static_rendered;
};

void build_info_plan(const WfaVariant& var, const std::string& parseFlag, std::vector<InfoSlot>& plan) {
    std::vector<std::string> ordered_keys_base = var.infoOrderedKeys;
    ordered_keys_base.push_back("ORIGIN");
    ordered_keys_base.push_back("LEN");
    ordered_keys_base.push_back("INV");
    ordered_keys_base.push_back("TYPE");

    std::unordered_set<std::string> lookup_keys;
    lookup_keys.reserve(ordered_keys_base.size() * 2 + 8);
    std::vector<std::string> all_keys;
    all_keys.reserve(ordered_keys_base.size() + var.info.size() + var.infoFlags.size() + 2);

    for (const auto& name : ordered_keys_base) {
        lookup_keys.insert(name);
        if (name == "TYPE" || name == "LEN" || name == "INV" || name == parseFlag) {
            all_keys.push_back(name);
        } else {
            auto iit = var.info.find(name);
            if ((iit != var.info.end() && !iit->second.empty()) ||
                (var.infoFlags.count(name) && var.infoFlags.at(name))) {
                all_keys.push_back(name);
            }
        }
    }
    std::vector<std::string> missing_keys;
    for (const auto& [name1, _] : var.info) {
        if (!lookup_keys.count(name1)) missing_keys.push_back(name1);
    }
    for (const auto& [name2, _] : var.infoFlags) {
        if (!lookup_keys.count(name2)) missing_keys.push_back(name2);
    }
    if (!lookup_keys.count(parseFlag) && !var.info.count(parseFlag) && !var.infoFlags.count(parseFlag)) {
        missing_keys.push_back(parseFlag);
    }
    std::sort(missing_keys.begin(), missing_keys.end());
    all_keys.insert(all_keys.end(), missing_keys.begin(), missing_keys.end());

    plan.clear();
    plan.reserve(all_keys.size());
    for (const auto& name : all_keys) {
        InfoSlot slot;
        if (name == "AC") slot.kind = InfoSlotKind::DYN_AC;
        else if (name == "AF") slot.kind = InfoSlotKind::DYN_AF;
        else if (name == "AN") slot.kind = InfoSlotKind::DYN_AN;
        else if (name == "AT") slot.kind = InfoSlotKind::DYN_AT;
        else if (name == parseFlag) slot.kind = InfoSlotKind::DYN_PARSE;
        else if (name == "TYPE") slot.kind = InfoSlotKind::DYN_TYPE;
        else if (name == "LEN") slot.kind = InfoSlotKind::DYN_LEN;
        else if (name == "INV") slot.kind = InfoSlotKind::DYN_INV;

        auto iit = var.info.find(name);
        if (iit != var.info.end() && !iit->second.empty()) {
            if (slot.kind != InfoSlotKind::DYN_TYPE && slot.kind != InfoSlotKind::DYN_LEN) {
                slot.static_rendered.append(name);
                slot.static_rendered.push_back('=');
                for (size_t k = 0; k < iit->second.size(); ++k) {
                    if (k > 0) slot.static_rendered.push_back(',');
                    slot.static_rendered.append(iit->second[k]);
                }
            }
        } else {
            auto fit = var.infoFlags.find(name);
            if (fit != var.infoFlags.end() && fit->second) slot.static_rendered = name;
        }
        plan.push_back(std::move(slot));
    }
}

void build_base_gt_template(const std::vector<int>& flat_gts,
                            const std::vector<uint32_t>& sample_offsets,
                            std::string& base_gt,
                            std::vector<uint32_t>& hap_char_off) {
    base_gt.clear();
    base_gt.reserve(4 + sample_offsets.size() * 4);
    base_gt.append("\tGT");
    hap_char_off.clear();
    hap_char_off.reserve(flat_gts.size());
    for (size_t s = 0; s + 1 < sample_offsets.size(); ++s) {
        base_gt.push_back('\t');
        const uint32_t b = sample_offsets[s];
        const uint32_t e = sample_offsets[s + 1];
        for (uint32_t h = b; h < e; ++h) {
            if (h > b) base_gt.push_back('|');
            hap_char_off.push_back(static_cast<uint32_t>(base_gt.size()));
            base_gt.push_back(flat_gts[h] == ALLELE_NULL2 ? '.' : '0');
        }
    }
    base_gt.push_back('\n');
}

struct TrackKey {
    std::string prefix;
    const std::string* at_alt = nullptr;
};
struct TrackKeyLess {
    bool operator()(const TrackKey& a, const TrackKey& b) const noexcept {
        std::string_view a1 = a.prefix;
        std::string_view a2 = a.at_alt ? std::string_view(*a.at_alt) : std::string_view();
        std::string_view b1 = b.prefix;
        std::string_view b2 = b.at_alt ? std::string_view(*b.at_alt) : std::string_view();
        size_t ia = 0, ib = 0;
        const size_t total_a = a1.size() + a2.size();
        const size_t total_b = b1.size() + b2.size();
        while (ia < total_a && ib < total_b) {
            std::string_view sa = (ia < a1.size()) ? a1.substr(ia) : a2.substr(ia - a1.size());
            std::string_view sb = (ib < b1.size()) ? b1.substr(ib) : b2.substr(ib - b1.size());
            size_t n = std::min(sa.size(), sb.size());
            int cmp = std::memcmp(sa.data(), sb.data(), n);
            if (cmp != 0) return cmp < 0;
            ia += n;
            ib += n;
        }
        return total_a < total_b;
    }
};

enum TrackType : uint8_t { TT_SNP = 0, TT_MNP = 1, TT_INS = 2, TT_DEL = 3 };
struct TrackInfo {
    string ref1, algn;
    size_t pos1 = 0;
    size_t altidx = 0;
    int AC = -1, AN = -1;
    double AF = -1;
    const std::string* at_alt = nullptr;
    int size = -99;
    bool is_inv = false;
    TrackType type_code = TT_SNP;
    std::vector<uint32_t> nullified_haps; // empty unless overlapped by a deletion
};

struct RawBcfInfoEntry {
    int32_t key_id = -1;
    size_t kv_start = 0;
    size_t kv_len = 0;
};

struct ParsedBcfMeta {
    int32_t chrom_id = 0;
    size_t filter_off = 0;
    size_t filter_len = 0;
    std::vector<RawBcfInfoEntry> orig_infos;
    std::vector<int64_t> ac_vals;
    std::vector<double> af_vals;
    std::vector<int64_t> an_vals;
    std::vector<std::string> at_vals;
};

bool parse_bcf_for_wfa(const std::vector<uint8_t>& raw,
                       const BcfHeader& hdr,
                       int32_t id_AC,
                       int32_t id_AF,
                       int32_t id_AN,
                       int32_t id_AT,
                       int32_t id_SVTYPE,
                       int32_t id_GT,
                       WfaVariant& var,
                       ParsedBcfMeta& meta,
                       std::vector<int>& flat_gts,
                       std::vector<uint32_t>& sample_gt_offsets,
                       size_t& max_ploidy_out) {
    uint32_t l_shared = 0, l_indiv = 0;
    std::memcpy(&l_shared, raw.data(), 4);
    std::memcpy(&l_indiv, raw.data() + 4, 4);
    const uint8_t* shared = raw.data() + 8;
    const uint8_t* indiv = shared + l_shared;

    int32_t pos0 = 0;
    uint32_t qual_bits = 0;
    uint16_t n_info = 0, n_allele = 0;
    uint32_t n_fmt_sample = 0;
    std::memcpy(&meta.chrom_id, shared, 4);
    std::memcpy(&pos0, shared + 4, 4);
    std::memcpy(&qual_bits, shared + 12, 4);
    std::memcpy(&n_info, shared + 16, 2);
    std::memcpy(&n_allele, shared + 18, 2);
    std::memcpy(&n_fmt_sample, shared + 20, 4);
    const uint8_t n_fmt = static_cast<uint8_t>(n_fmt_sample >> 24);
    const uint32_t n_samples = n_fmt_sample & 0x00ffffffu;

    var.infoOrderedKeys.clear();
    var.info.clear();
    var.infoFlags.clear();
    var.format.clear();
    var.alt.clear();
    var.alleles.clear();
    var.altAlleleIndexes.clear();

    var.sequenceName = hdr.contig_name(meta.chrom_id);
    var.position = static_cast<long long>(pos0) + 1;
    if (qual_bits == BCF_FLOAT_MISSING_BITS) {
        var.quality = 0.0;
    } else {
        float qf = 0.0f;
        std::memcpy(&qf, &qual_bits, 4);
        var.quality = std::isnan(qf) ? 0.0 : static_cast<double>(qf);
    }

    size_t cur = BCF_FIXED_SHARED_LEN;
    std::string_view sv;
    if (!read_bcf_str(shared, l_shared, cur, sv, true)) return false;
    var.id.assign(sv.data(), sv.size());

    if (n_allele >= 1) {
        if (!read_bcf_str(shared, l_shared, cur, sv, true)) return false;
        var.ref.assign(sv.data(), sv.size());
    }
    var.alt.reserve(n_allele > 1 ? n_allele - 1 : 0);
    for (uint16_t a = 1; a < n_allele; ++a) {
        if (!read_bcf_str(shared, l_shared, cur, sv, true)) return false;
        var.alt.emplace_back(sv.data(), sv.size());
    }

    // Preserve raw FILTER slice verbatim.
    meta.filter_off = cur;
    uint8_t ftype = 0;
    size_t fcount = 0;
    const uint8_t* fpayload = nullptr;
    if (!read_typed(shared, l_shared, cur, ftype, fcount, fpayload)) return false;
    meta.filter_len = cur - meta.filter_off;

    meta.orig_infos.clear();
    meta.orig_infos.reserve(n_info);
    meta.ac_vals.clear();
    meta.af_vals.clear();
    meta.an_vals.clear();
    meta.at_vals.clear();

    for (uint16_t ii = 0; ii < n_info; ++ii) {
        const size_t kv_start = cur;
        int64_t key = -1;
        if (!read_scalar_int(shared, l_shared, cur, key)) return false;
        uint8_t vtype = 0;
        size_t vcount = 0;
        const uint8_t* vpayload = nullptr;
        if (!read_typed(shared, l_shared, cur, vtype, vcount, vpayload)) return false;
        const int32_t key_id = static_cast<int32_t>(key);
        meta.orig_infos.push_back(RawBcfInfoEntry{key_id, kv_start, cur - kv_start});

        if (key_id == id_AC && vtype >= 1 && vtype <= 4) {
            meta.ac_vals.reserve(vcount);
            for (size_t k = 0; k < vcount; ++k) {
                int64_t val = 0;
                bool miss = false;
                if (!read_info_int_element(vtype, vpayload, k, val, miss)) return false;
                meta.ac_vals.push_back(miss ? -1 : val);
            }
        } else if (key_id == id_AF && vtype == 5) {
            meta.af_vals.reserve(vcount);
            for (size_t k = 0; k < vcount; ++k) {
                uint32_t bits = 0;
                std::memcpy(&bits, vpayload + k * 4, 4);
                if (bits == BCF_FLOAT_MISSING_BITS) {
                    meta.af_vals.push_back(-1.0);
                } else {
                    float fv = 0.0f;
                    std::memcpy(&fv, &bits, 4);
                    meta.af_vals.push_back(std::isnan(fv) ? -1.0 : static_cast<double>(fv));
                }
            }
        } else if (key_id == id_AN && vtype >= 1 && vtype <= 4) {
            meta.an_vals.reserve(vcount);
            for (size_t k = 0; k < vcount; ++k) {
                int64_t val = 0;
                bool miss = false;
                if (!read_info_int_element(vtype, vpayload, k, val, miss)) return false;
                meta.an_vals.push_back(miss ? -1 : val);
            }
        } else if (key_id == id_AT && vtype == 7) {
            std::string_view at_sv = trim_bcf_str(vpayload, vcount);
            const char* ap = at_sv.data();
            const char* aend = ap + at_sv.size();
            while (ap <= aend) {
                const char* comma = find_byte(ap, aend, ',');
                if (comma > ap) meta.at_vals.emplace_back(ap, static_cast<size_t>(comma - ap));
                if (comma == aend) break;
                ap = comma + 1;
            }
        } else if (key_id == id_SVTYPE && vtype == 7) {
            std::string_view svt = trim_bcf_str(vpayload, vcount);
            if (!svt.empty()) {
                var.info["SVTYPE"].emplace_back(svt.data(), svt.size());
            }
        }
    }

    flat_gts.clear();
    sample_gt_offsets.clear();
    max_ploidy_out = 0;
    const size_t expected_samples = hdr.n_samples();
    if (expected_samples > 0) {
        sample_gt_offsets.reserve(expected_samples + 1);
        uint8_t gt_type = 0;
        size_t ploidy = 0;
        const uint8_t* gt_data = nullptr;
        if (locate_format_gt(indiv, l_indiv, n_fmt, n_samples, id_GT, gt_type, ploidy, gt_data) &&
            ploidy > 0 && (gt_type == 1 || gt_type == 2 || gt_type == 3)) {
            flat_gts.reserve(expected_samples * ploidy);
            for (uint32_t s = 0; s < n_samples; ++s) {
                sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
                size_t sp = 0;
                for (size_t h = 0; h < ploidy; ++h) {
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
                    if (v < 2) flat_gts.push_back(ALLELE_NULL2);
                    else flat_gts.push_back((v >> 1) - 1);
                    ++sp;
                }
                if (sp > max_ploidy_out) max_ploidy_out = sp;
            }
            for (uint32_t s = n_samples; s < expected_samples; ++s) {
                sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
                flat_gts.push_back(ALLELE_NULL2);
                if (max_ploidy_out < 1) max_ploidy_out = 1;
            }
        } else {
            flat_gts.assign(expected_samples, ALLELE_NULL2);
            for (size_t s = 0; s < expected_samples; ++s) {
                sample_gt_offsets.push_back(static_cast<uint32_t>(s));
            }
            max_ploidy_out = 1;
        }
        sample_gt_offsets.push_back(static_cast<uint32_t>(flat_gts.size()));
    }
    return true;
}

void build_base_bcf_indiv(const std::vector<int>& flat_gts,
                          const std::vector<uint32_t>& sample_offsets,
                          size_t max_ploidy,
                          int32_t id_GT,
                          std::vector<uint8_t>& base_indiv,
                          std::vector<uint32_t>& hap_byte_off) {
    base_indiv.clear();
    hap_byte_off.clear();
    if (sample_offsets.size() <= 1 || max_ploidy == 0) return;
    const size_t n_samples = sample_offsets.size() - 1;
    append_typed_int_scalar(base_indiv, id_GT);
    if (max_ploidy < 15) {
        base_indiv.push_back(static_cast<uint8_t>((max_ploidy << 4) | 1u));
    } else {
        base_indiv.push_back((15u << 4) | 1u);
        append_typed_int_scalar(base_indiv, static_cast<int64_t>(max_ploidy));
    }
    const size_t gt_data_start = base_indiv.size();
    base_indiv.resize(gt_data_start + n_samples * max_ploidy, static_cast<uint8_t>(BCF_INT8_VECTOR_END));
    hap_byte_off.reserve(flat_gts.size());
    for (size_t s = 0; s < n_samples; ++s) {
        const uint32_t b = sample_offsets[s];
        const uint32_t e = sample_offsets[s + 1];
        const size_t row = gt_data_start + s * max_ploidy;
        for (uint32_t h = b; h < e; ++h) {
            const size_t slot = static_cast<size_t>(h - b);
            const uint8_t phased = (slot > 0) ? 1u : 0u;
            hap_byte_off.push_back(static_cast<uint32_t>(row + slot));
            base_indiv[row + slot] = (flat_gts[h] == ALLELE_NULL2) ? phased : static_cast<uint8_t>(2u | phased);
        }
    }
}

void reduce_var_alleles_to_tracks(
    const WfaVariant& var,
    map<string, pair<vector<VariantAllele>, bool>>& varAlleles,
    const std::vector<int>& flat_gts,
    const std::vector<int64_t>* bcf_ac,
    const std::vector<double>* bcf_af,
    const std::vector<int64_t>* bcf_an,
    const std::vector<std::string>* bcf_at,
    std::map<TrackKey, TrackInfo, TrackKeyLess>& track_variants,
    std::vector<std::vector<uint32_t>>& haps_for_alt,
    const std::string*& at_ref_ptr) {

    auto ac_it = var.info.find("AC");
    auto af_it = var.info.find("AF");
    auto at_it = var.info.find("AT");
    auto an_it = var.info.find("AN");
    if (bcf_at != nullptr) {
        at_ref_ptr = !bcf_at->empty() ? &(*bcf_at)[0] : nullptr;
    } else {
        at_ref_ptr = (at_it != var.info.end() && !at_it->second.empty()) ? &at_it->second.at(0) : nullptr;
    }

    std::unordered_map<std::string_view, size_t> alt_to_idx;
    alt_to_idx.reserve(var.alt.size() * 2 + 1);
    for (size_t i = 0; i < var.alt.size(); ++i) {
        alt_to_idx.emplace(std::string_view(var.alt[i]), i);
    }

    struct LocalEntry {
        string wfkey;
        string ref1, algn;
        size_t pos1 = 0;
    };
    std::vector<LocalEntry> local_entries;
    track_variants.clear();

    for (auto& [alt0, wfvalue] : varAlleles) {
        bool is_inv = wfvalue.second;
        int alt_index = -1, AC = -1, AN = -1;
        double AF = -1;
        const std::string* at_alt_ptr = nullptr;
        bool alt_meta_resolved = false;

        local_entries.clear();
        for (const auto& wfmatch : wfvalue.first) {
            if (wfmatch.ref == wfmatch.alt) continue;
            if (!alt_meta_resolved) {
                auto ait = alt_to_idx.find(std::string_view(alt0));
                if (ait == alt_to_idx.end()) {
                    throw std::runtime_error("Unexpected value error for allele (inv=" + to_string(is_inv) + " " + alt0 + ")");
                }
                alt_index = static_cast<int>(ait->second);
                const size_t ai = static_cast<size_t>(alt_index);
                if (bcf_ac != nullptr) {
                    if (bcf_ac->size() > ai) AC = static_cast<int>((*bcf_ac)[ai]);
                } else if (ac_it != var.info.end() && ac_it->second.size() > ai) {
                    AC = stoi(ac_it->second.at(ai));
                }
                if (bcf_af != nullptr) {
                    if (bcf_af->size() > ai) AF = (*bcf_af)[ai];
                } else if (af_it != var.info.end() && af_it->second.size() > ai) {
                    AF = stod(af_it->second.at(ai));
                }
                if (bcf_at != nullptr) {
                    if (bcf_at->size() > ai + 1) at_alt_ptr = &(*bcf_at)[ai + 1];
                } else if (at_it != var.info.end() && at_it->second.size() > ai + 1) {
                    at_alt_ptr = &at_it->second.at(ai + 1);
                }
                if (bcf_an != nullptr) {
                    if (bcf_an->size() > ai) AN = static_cast<int>((*bcf_an)[ai]);
                } else if (an_it != var.info.end() && an_it->second.size() > ai) {
                    AN = stoi(an_it->second.at(ai));
                }
                alt_meta_resolved = true;
            }
            LocalEntry le;
            le.pos1 = static_cast<size_t>(wfmatch.position);
            le.wfkey.reserve(32 + wfmatch.ref.size() + wfmatch.alt.size());
            append_uint(le.wfkey, le.pos1);
            le.wfkey.push_back(':');
            le.wfkey.append(wfmatch.ref);
            le.wfkey.push_back('/');
            le.wfkey.append(wfmatch.alt);
            le.ref1 = wfmatch.ref;
            le.algn = wfmatch.alt;
            local_entries.push_back(std::move(le));
        }
        if (local_entries.empty()) continue;
        if (local_entries.size() > 1) {
            std::sort(local_entries.begin(), local_entries.end(), [](const LocalEntry& a, const LocalEntry& b) {
                return a.wfkey < b.wfkey;
            });
        }
        for (size_t li = 0; li < local_entries.size(); ++li) {
            if (li + 1 < local_entries.size() && local_entries[li].wfkey == local_entries[li + 1].wfkey) {
                continue;
            }
            auto& le = local_entries[li];
            TrackKey key;
            key.prefix.swap(le.wfkey);
            key.prefix.push_back('_');
            key.prefix.push_back(is_inv ? '1' : '0');
            key.prefix.push_back('_');
            key.at_alt = at_alt_ptr;

            auto it = track_variants.find(key);
            if (it != track_variants.end() && it->second.AN == AN) {
                it->second.AC += AC;
                it->second.AF += AF;
            } else {
                TrackInfo ti;
                ti.ref1 = std::move(le.ref1);
                ti.algn = std::move(le.algn);
                ti.pos1 = le.pos1;
                ti.altidx = static_cast<size_t>(alt_index);
                ti.AC = AC;
                ti.AF = AF;
                ti.AN = AN;
                ti.at_alt = at_alt_ptr;
                ti.is_inv = is_inv;
                track_variants.emplace(std::move(key), std::move(ti));
            }
        }
    }
    varAlleles.clear();

    std::vector<std::pair<uint32_t, TrackInfo*>> snps_by_pos;
    std::vector<TrackInfo*> dels;
    uint32_t max_mnp_len = 0;
    for (auto& [_, v] : track_variants) {
        auto ref_len = v.ref1.length();
        auto aln_len = v.algn.length();
        if (aln_len < ref_len) {
            v.type_code = TT_DEL;
            v.size = static_cast<int>(ref_len - aln_len);
            dels.push_back(&v);
        } else if (aln_len > ref_len) {
            v.type_code = TT_INS;
            v.size = static_cast<int>(aln_len - ref_len);
        } else {
            v.type_code = (ref_len == 1) ? TT_SNP : TT_MNP;
            v.size = static_cast<int>(aln_len);
            snps_by_pos.emplace_back(static_cast<uint32_t>(v.pos1), &v);
            if (static_cast<uint32_t>(v.size) > max_mnp_len) {
                max_mnp_len = static_cast<uint32_t>(v.size);
            }
        }
    }

    haps_for_alt.clear();
    const bool need_haps = !track_variants.empty() &&
                           (var.alt.size() > 1 || (!dels.empty() && !snps_by_pos.empty()));
    if (need_haps) {
        haps_for_alt.resize(var.alt.size() + 1);
        for (size_t h = 0; h < flat_gts.size(); ++h) {
            int g = flat_gts[h];
            if (g > 0 && static_cast<size_t>(g) < haps_for_alt.size()) {
                haps_for_alt[static_cast<size_t>(g)].push_back(static_cast<uint32_t>(h));
            }
        }
    }
    if (!dels.empty() && !snps_by_pos.empty()) {
        std::sort(snps_by_pos.begin(), snps_by_pos.end(),
                  [](const auto& a, const auto& b) { return a.first < b.first; });
        for (TrackInfo* dv : dels) {
            const auto& del_haps = haps_for_alt[dv->altidx + 1];
            if (del_haps.empty()) continue;
            const uint32_t del_start_pos = static_cast<uint32_t>(dv->pos1 + dv->algn.length());
            const uint32_t del_end_pos = del_start_pos + static_cast<uint32_t>(dv->size);
            const uint32_t search_start = (del_start_pos > max_mnp_len) ? (del_start_pos - max_mnp_len) : 0;
            auto it = std::lower_bound(
                snps_by_pos.begin(), snps_by_pos.end(), search_start,
                [](const std::pair<uint32_t, TrackInfo*>& p, uint32_t val) { return p.first < val; });
            for (; it != snps_by_pos.end() && it->first < del_end_pos; ++it) {
                TrackInfo* var2 = it->second;
                const uint32_t pos1 = it->first;
                const uint32_t pos2 = pos1 + static_cast<uint32_t>(var2->size);
                const bool ov = (pos1 >= del_start_pos && pos1 < del_end_pos) ||
                                (pos2 >= del_start_pos && pos2 < del_end_pos);
                if (ov) {
                    var2->nullified_haps.insert(var2->nullified_haps.end(), del_haps.begin(), del_haps.end());
                }
            }
        }
    }
}

void build_track_variants_and_nullify(
    WfaVariant& var,
    const std::vector<int>& flat_gts,
    const std::vector<int64_t>* bcf_ac,
    const std::vector<double>* bcf_af,
    const std::vector<int64_t>* bcf_an,
    const std::vector<std::string>* bcf_at,
    wavefront_aligner_attr_t* wfa_params,
    int inv_sketch_kmer,
    int min_inv_len,
    int wfa_thread_count,
    bool debug,
    WfaThreadCache* cache,
    std::map<TrackKey, TrackInfo, TrackKeyLess>& track_variants,
    std::vector<std::vector<uint32_t>>& haps_for_alt,
    const std::string*& at_ref_ptr) {
    map<string, pair<vector<VariantAllele>, bool>> varAlleles =
        var.wfa_parsedAlternates(true, true, false, "", "",
                                 wfa_params, inv_sketch_kmer, min_inv_len,
                                 wfa_thread_count, debug, cache);
    reduce_var_alleles_to_tracks(
        var, varAlleles, flat_gts, bcf_ac, bcf_af, bcf_an, bcf_at,
        track_variants, haps_for_alt, at_ref_ptr);
}

struct AltAlignOut {
    std::vector<VariantAllele> variants;
    bool is_inv = false;
    bool checked_inv = false;
};

struct ExecTask {
    bool is_multi = false;
    size_t idx_a = 0; // single: rec task idx; multi: mrec idx
    size_t idx_b = 0; // multi: alt idx
    size_t work_est = 0;
};

inline bool should_split_multi(bool pass_through, size_t n_alts, size_t ref_len, size_t sum_alt_len) noexcept {
    if (pass_through || n_alts < 2) return false;
    if (n_alts >= 4) return true;
    return ref_len > 0 && (sum_alt_len >= 4096 ||
                           (sum_alt_len > 0 && ref_len >= (4096 + sum_alt_len - 1) / sum_alt_len));
}

static constexpr const char* kWaveTypeNames[4] = {"snp", "mnp", "ins", "del"};

void emit_bcf_tracks(
    const std::vector<uint8_t>& raw,
    size_t n_samples,
    int32_t id_AC,
    int32_t id_AF,
    int32_t id_AN,
    int32_t id_AT,
    int32_t id_PARSE,
    int32_t id_LEN,
    int32_t id_INV,
    int32_t id_TYPE,
    int32_t id_GT,
    const WfaVariant& var,
    const ParsedBcfMeta& meta,
    const std::vector<int>& flat_gts,
    const std::vector<uint32_t>& sample_offsets,
    size_t max_ploidy,
    const std::map<TrackKey, TrackInfo, TrackKeyLess>& track_variants,
    const std::vector<std::vector<uint32_t>>& haps_for_alt,
    const std::string* at_ref_ptr,
    std::vector<uint8_t>& out_buf,
    BgzfOutputStream* direct_out) {
    if (track_variants.empty()) return;

    const uint8_t* raw_shared = raw.data() + 8;
    const std::string seq_out = var.sequenceName.empty() ? std::string(".") : var.sequenceName;
    const std::string origin_str = seq_out + ":" + to_string(var.position);
    const float qual_f32 = static_cast<float>(var.quality);

    std::vector<uint8_t> base_indiv;
    std::vector<uint32_t> hap_byte_off;
    std::vector<uint8_t> cached_indiv_alt1;
    if (n_samples > 0 && max_ploidy > 0) {
        build_base_bcf_indiv(flat_gts, sample_offsets, max_ploidy, id_GT, base_indiv, hap_byte_off);
        if (var.alt.size() == 1) {
            cached_indiv_alt1 = base_indiv;
            for (size_t h = 0; h < flat_gts.size(); ++h) {
                if (flat_gts[h] == 1) {
                    const uint32_t off = hap_byte_off[h];
                    cached_indiv_alt1[off] = static_cast<uint8_t>((cached_indiv_alt1[off] & 1u) | 4u);
                }
            }
        }
    }
    const uint32_t n_fmt_sample = (!base_indiv.empty())
        ? ((1u << 24) | static_cast<uint32_t>(n_samples))
        : 0u;
    std::vector<uint8_t> tmp_indiv;
    std::string id_buf;
    std::string at_buf;

    int ct = 0;
    for (const auto& [_, v] : track_variants) {
        ++ct;
        const size_t rec_start = out_buf.size();
        append_u32_le(out_buf, 0); // placeholder l_shared
        append_u32_le(out_buf, static_cast<uint32_t>(base_indiv.size()));
        // Fixed 24-byte shared header
        append_i32_le(out_buf, meta.chrom_id);
        append_i32_le(out_buf, static_cast<int32_t>(v.pos1 > 0 ? v.pos1 - 1 : 0));
        append_i32_le(out_buf, static_cast<int32_t>(v.ref1.size()));
        append_f32_le(out_buf, qual_f32);
        const size_t n_info_off = out_buf.size();
        append_u16_le(out_buf, 0); // placeholder n_info
        append_u16_le(out_buf, 2); // REF + ALT
        append_u32_le(out_buf, n_fmt_sample);

        // ID
        if (v.is_inv) {
            append_typed_str(out_buf, var.id == "." ? std::string_view() : std::string_view(var.id));
        } else {
            id_buf.clear();
            id_buf.append(var.id);
            id_buf.push_back('_');
            append_int(id_buf, ct);
            append_typed_str(out_buf, id_buf);
        }
        // Alleles (REF, ALT)
        append_typed_str(out_buf, v.ref1);
        append_typed_str(out_buf, v.algn);
        // FILTER copied verbatim
        out_buf.insert(out_buf.end(),
                       raw_shared + meta.filter_off,
                       raw_shared + meta.filter_off + meta.filter_len);

        // INFO entries
        uint16_t out_n_info = 0;
        bool saw_parse = false, saw_len = false, saw_inv = false, saw_type = false;
        const bool has_at = (v.at_alt != nullptr && v.at_alt->find_first_not_of(' ') != std::string::npos);

        for (const auto& entry : meta.orig_infos) {
            if (entry.key_id == id_AC) {
                if (v.AC > -1) {
                    append_typed_int_scalar(out_buf, id_AC);
                    append_typed_int_scalar(out_buf, v.AC);
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_AF) {
                if (v.AF > -1) {
                    const float af_f = static_cast<float>(v.AF);
                    append_typed_int_scalar(out_buf, id_AF);
                    append_typed_float_vec(out_buf, &af_f, 1);
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_AN) {
                if (v.AN > -1) {
                    append_typed_int_scalar(out_buf, id_AN);
                    append_typed_int_scalar(out_buf, v.AN);
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_AT) {
                if (has_at && at_ref_ptr) {
                    at_buf.clear();
                    at_buf.append(*at_ref_ptr);
                    at_buf.push_back(',');
                    at_buf.append(*v.at_alt);
                    append_typed_int_scalar(out_buf, id_AT);
                    append_typed_str(out_buf, at_buf);
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_PARSE) {
                saw_parse = true;
                if (!v.is_inv) {
                    append_typed_int_scalar(out_buf, id_PARSE);
                    append_typed_str(out_buf, origin_str);
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_LEN) {
                saw_len = true;
                append_typed_int_scalar(out_buf, id_LEN);
                append_typed_int_scalar(out_buf, v.size);
                ++out_n_info;
            } else if (entry.key_id == id_INV) {
                saw_inv = true;
                if (v.is_inv) {
                    append_typed_int_scalar(out_buf, id_INV);
                    append_typed_str(out_buf, "YES");
                } else {
                    out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                                   raw_shared + entry.kv_start + entry.kv_len);
                }
                ++out_n_info;
            } else if (entry.key_id == id_TYPE) {
                saw_type = true;
                append_typed_int_scalar(out_buf, id_TYPE);
                append_typed_str(out_buf, kWaveTypeNames[v.type_code]);
                ++out_n_info;
            } else {
                out_buf.insert(out_buf.end(), raw_shared + entry.kv_start,
                               raw_shared + entry.kv_start + entry.kv_len);
                ++out_n_info;
            }
        }
        if (!saw_parse && !v.is_inv) {
            append_typed_int_scalar(out_buf, id_PARSE);
            append_typed_str(out_buf, origin_str);
            ++out_n_info;
        }
        if (!saw_len) {
            append_typed_int_scalar(out_buf, id_LEN);
            append_typed_int_scalar(out_buf, v.size);
            ++out_n_info;
        }
        if (!saw_inv && v.is_inv) {
            append_typed_int_scalar(out_buf, id_INV);
            append_typed_str(out_buf, "YES");
            ++out_n_info;
        }
        if (!saw_type) {
            append_typed_int_scalar(out_buf, id_TYPE);
            append_typed_str(out_buf, kWaveTypeNames[v.type_code]);
            ++out_n_info;
        }

        const uint32_t l_shared_out = static_cast<uint32_t>(out_buf.size() - (rec_start + 8));
        std::memcpy(out_buf.data() + rec_start, &l_shared_out, 4);
        std::memcpy(out_buf.data() + n_info_off, &out_n_info, 2);

        if (!base_indiv.empty()) {
            if (!cached_indiv_alt1.empty() && v.nullified_haps.empty()) {
                out_buf.insert(out_buf.end(), cached_indiv_alt1.begin(), cached_indiv_alt1.end());
            } else {
                tmp_indiv = base_indiv;
                const size_t altidx1 = v.altidx + 1;
                if (altidx1 < haps_for_alt.size()) {
                    for (uint32_t h : haps_for_alt[altidx1]) {
                        const uint32_t off = hap_byte_off[h];
                        tmp_indiv[off] = static_cast<uint8_t>((tmp_indiv[off] & 1u) | 4u);
                    }
                }
                for (uint32_t h : v.nullified_haps) {
                    const uint32_t off = hap_byte_off[h];
                    tmp_indiv[off] &= 1u;
                }
                out_buf.insert(out_buf.end(), tmp_indiv.begin(), tmp_indiv.end());
            }
        }

        if (direct_out && out_buf.size() >= (1ULL << 20)) {
            direct_out->write(out_buf.data(), out_buf.size());
            out_buf.clear();
        }
    }
    if (direct_out && !out_buf.empty()) {
        direct_out->write(out_buf.data(), out_buf.size());
        out_buf.clear();
    }
}

void emit_vcf_tracks(
    const WfaVariant& var,
    const std::string& parseFlag,
    const std::vector<int>& flat_gts,
    const std::vector<uint32_t>& sample_offsets,
    const std::map<TrackKey, TrackInfo, TrackKeyLess>& track_variants,
    const std::vector<std::vector<uint32_t>>& haps_for_alt,
    const std::string* at_ref_ptr,
    std::string& out,
    BgzfOutputStream* direct_stream) {
    if (track_variants.empty()) return;

    // Format QUAL once per input record matching out.precision(2)
    std::string qual_str;
    {
        std::ostringstream qoss;
        qoss.precision(2);
        qoss << var.quality;
        qual_str = qoss.str();
    }

    const std::string seq_out = var.sequenceName.empty() ? std::string(".") : var.sequenceName;
    const std::string filt_out = var.filter.empty() ? std::string(".") : var.filter;
    const std::string origin_str = seq_out + ":" + to_string(var.position);

    std::vector<InfoSlot> info_plan;
    build_info_plan(var, parseFlag, info_plan);
    std::string base_gt;
    std::vector<uint32_t> hap_char_off;
    build_base_gt_template(flat_gts, sample_offsets, base_gt, hap_char_off);
    std::string cached_gt_alt1;
    if (var.alt.size() == 1) {
        cached_gt_alt1 = base_gt;
        for (size_t h = 0; h < flat_gts.size(); ++h) {
            if (flat_gts[h] == 1) cached_gt_alt1[hap_char_off[h]] = '1';
        }
    }

    int ct = 0;
    for (const auto& [_, v] : track_variants) {
        ++ct;
        out.append(seq_out);
        out.push_back('\t');
        append_uint(out, v.pos1);
        out.push_back('\t');
        if (v.is_inv) {
            out.append(var.id.empty() ? std::string(".") : var.id);
        } else {
            out.append(var.id);
            out.push_back('_');
            append_int(out, ct);
        }
        out.push_back('\t');
        out.append(v.ref1.empty() ? std::string(".") : v.ref1);
        out.push_back('\t');
        out.append(v.algn.empty() ? std::string(".") : v.algn);
        out.push_back('\t');
        out.append(qual_str);
        out.push_back('\t');
        out.append(filt_out);
        out.push_back('\t');

        bool first_info = true;
        auto emit_sep = [&]() {
            if (!first_info) out.push_back(';');
            first_info = false;
        };
        const bool has_at = (v.at_alt != nullptr && v.at_alt->find_first_not_of(' ') != std::string::npos);
        for (const auto& slot : info_plan) {
            switch (slot.kind) {
                case InfoSlotKind::STATIC_KV:
                    if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_AC:
                    if (v.AC > -1) { emit_sep(); out.append("AC="); append_int(out, v.AC); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_AF:
                    if (v.AF > -1) { emit_sep(); out.append("AF="); out.append(to_string(v.AF)); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_AN:
                    if (v.AN > -1) { emit_sep(); out.append("AN="); append_int(out, v.AN); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_AT:
                    if (has_at && at_ref_ptr) { emit_sep(); out.append("AT="); out.append(*at_ref_ptr); out.push_back(','); out.append(*v.at_alt); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_PARSE:
                    if (!v.is_inv) { emit_sep(); out.append(parseFlag); out.push_back('='); out.append(origin_str); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
                case InfoSlotKind::DYN_TYPE:
                    emit_sep(); out.append("TYPE="); out.append(kWaveTypeNames[v.type_code]);
                    break;
                case InfoSlotKind::DYN_LEN:
                    emit_sep(); out.append("LEN="); append_int(out, v.size);
                    break;
                case InfoSlotKind::DYN_INV:
                    if (v.is_inv) { emit_sep(); out.append("INV=YES"); }
                    else if (!slot.static_rendered.empty()) { emit_sep(); out.append(slot.static_rendered); }
                    break;
            }
        }
        if (first_info) out.push_back('.');

        if (!cached_gt_alt1.empty() && v.nullified_haps.empty()) {
            out.append(cached_gt_alt1);
        } else {
            const size_t gt_start = out.size();
            out.append(base_gt);
            const size_t altidx1 = v.altidx + 1;
            if (altidx1 < haps_for_alt.size()) {
                for (uint32_t h : haps_for_alt[altidx1]) {
                    out[gt_start + hap_char_off[h]] = '1';
                }
            }
            for (uint32_t h : v.nullified_haps) {
                out[gt_start + hap_char_off[h]] = '.';
            }
        }

        if (direct_stream && out.size() >= (1ULL << 20)) {
            direct_stream->write(out.data(), out.size());
            out.clear();
        }
    }
    if (direct_stream && !out.empty()) {
        direct_stream->write(out.data(), out.size());
        out.clear();
    }
}

} // namespace

double convertStrDbl(const string& s) {
    double r;
    convert(s, r);
    return r;
}

void printSummary(char** argv) {
    const std::string text = R"(
usage: vcfwave [options] [file]

Realign reference and alternate alleles with WFA, parsing out the
'primitive' alleles into multiple VCF records. New records have IDs that
reference the source record ID.  Genotypes/samples are handled
correctly. Deletions generate haploid/missing genotypes at overlapping
sites.

options:
    -p, --wf-params PARAMS  use the given BiWFA params (default: 0,19,39,3,81,1)
                            format=match,mismatch,gap1-open,gap1-ext,gap2-open,gap2-ext
    -f, --tag-parsed FLAG   Annotate decomposed records with the source record position
                            (default: ORIGIN).
    -L, --max-length LEN    Do not manipulate records in which either the ALT or
                            REF is longer than LEN (default: unlimited).
    -K, --inv-kmer K        Length of k-mer to use for inversion detection sketching (default: 17).
    -I, --inv-min LEN       Minimum allele length to consider for inverted alignment (default: 64).
    -t, --threads N         Decompose up to N records in parallel (default 1); output order
                            is preserved. Peak memory grows ~0.7GB per concurrent big site.
    -w, --wfa-threads M     Legacy: M cores inside each WFA alignment, one record at a time
                            (default 1). Mutually exclusive with -t.
    --quiet                 Do not display progress bar.
    -d, --debug             Debug mode.

Note the -k,--keep-info switch is no longer in use and ignored.

Type: transformation
)";

    cerr << text;

    exit(0);
}

int main(int argc, char** argv) {

    bool includePreviousBaseForIndels = true;
    bool useMNPs = true;
    string parseFlag = "ORIGIN";
    string algorithm = "WF";
    string paramString = "0,19,39,3,81,1";
    const char* output_type = nullptr;
    const char* output_file = nullptr;
    int maxLength = 0;
    bool keepInfo = false;
    bool keepGeno = false;
    bool useWaveFront = true;
    bool nextGen  = true; // postprocessing is the default now
    bool quiet    = false;
    bool debug    = false;

    int thread_count = 1;
    int wfa_thread_count = 1;
    int inv_sketch_kmer = 17;
    int min_inv_len = 64;

    VariantCallFile variantFile;

    // int y = MIN(2,3);
    // auto a = DNA_CHAR_A;
    int c;
    while (true) {
        static struct option long_options[] =
            {
                /* These options set a flag. */
                //{"verbose", no_argument,       &verbose_flag, 1},
                {"help", no_argument, nullptr, 'h'},
                {"wf-params", required_argument, nullptr, 'p'},
                {"max-length", required_argument, nullptr, 'L'},
                {"inv-kmer", required_argument, nullptr, 'K'},
                {"inv-min", required_argument, nullptr, 'I'},
                {"tag-parsed", required_argument, nullptr, 'f'},
                {"keep-info", no_argument, nullptr, 'k'},
                {"keep-geno", no_argument, nullptr, 'g'},
                {"threads", required_argument, nullptr, 't'},
                {"wfa-threads", required_argument, nullptr, 'w'},
                {"nextgen", no_argument, nullptr, 'n'},
                {"quiet", no_argument, nullptr, 'q'},
                {"debug", no_argument, nullptr, 'd'},
                {"output-type", required_argument, nullptr, 'O'},
                {"output", required_argument, nullptr, 'o'},
                {nullptr, 0, nullptr, 0}
            };
        /* getopt_long stores the option index here. */
        int option_index = 0;

        c = getopt_long (argc, argv, "nqdhkt:w:L:p:K:I:f:O:o:",
                         long_options, &option_index);

        if (c == -1)
            break;

        switch (c) {

	    case 'k':
            keepInfo = true;
            break;

	    case 'g':
            keepGeno = true;
            break;

        case 'p':
            paramString = optarg;
            break;

        case 't':
            thread_count = atoi(optarg);
            break;

        case 'w':
            wfa_thread_count = atoi(optarg);
            break;

        case 'n':
            nextGen = true;
            break;

        case 'q':
            quiet = true;
            break;

        case 'd':
            debug = true;
            break;

        case 'h':
            printSummary(argv);
            break;

	    case 'f':
            parseFlag = optarg;
            break;

        case 'L':
            maxLength = atoi(optarg);
            break;

        case 'K':
            inv_sketch_kmer = atoi(optarg);
            break;

        case 'I':
            min_inv_len = atoi(optarg);
            break;

        case 'O':
            output_type = optarg;
            break;

        case 'o':
            output_file = optarg;
            break;

        case '?':
            printSummary(argv);
            exit(1);
            break;

        default:
            abort ();
        }
    }

    // -t (parallel records, WFA single-threaded) and -w (one record at a time,
    // WFA multi-threaded) are mutually exclusive: combining them would require
    // nested OpenMP, and the WFA-threaded path never outperforms record-level
    // parallelism anyway. Keeping them exclusive means the -w path runs the
    // record loop single-threaded, so WFA's threads are not nested.
    if (thread_count > 1 && wfa_thread_count > 1) {
        cerr << "vcfwave: -t/--threads and -w/--wfa-threads are mutually exclusive "
             << "(use -t to parallelise across records, or -w for the legacy "
             << "per-alignment threading)." << endl;
        exit(1);
    }

    #ifdef _OPENMP
    omp_set_num_threads(thread_count);
    #endif

    off_t file_size = -1;
    const char* in_filename = (optind < argc) ? argv[optind] : nullptr;
    if (in_filename && std::strcmp(in_filename, "-") != 0) {
        struct stat st;
        if (stat(in_filename, &st) == 0) file_size = st.st_size;
    }

    const int io_threads = (thread_count > 1) ? std::min(thread_count, 4) : 1;
    std::string io_err;
    BgzfInputStream in_stream;
    if (!in_stream.open(in_filename, io_threads, io_err)) {
        cerr << "vcfwave: " << io_err << endl;
        return 1;
    }
    bool input_is_bcf = false;
    if (!in_stream.peek_is_bcf(input_is_bcf, io_err)) {
        cerr << "vcfwave: " << io_err << endl;
        return 1;
    }
    OutFormat out_fmt = OutFormat::VcfPlain;
    int out_level = 4;
    if (!parse_output_spec(output_type, output_file, input_is_bcf, out_fmt, out_level, io_err)) {
        cerr << "vcfwave: " << io_err << endl;
        return 1;
    }
    BgzfOutputStream out_stream;
    if (!out_stream.open(output_file, out_fmt, out_level, io_threads, io_err)) {
        cerr << "vcfwave: " << io_err << endl;
        return 1;
    }

    // parse the alignment parameters
    vector<string> p_str = split(paramString, ',');
    vector<int> p;
    p.reserve(p_str.size());
    for (const auto& s : p_str) { p.push_back(atoi(s.c_str())); }

    auto wfa_params = wavefront_aligner_attr_default;
    wfa_params.memory_mode = wavefront_memory_ultralow; // note this is overridden in vcf-wfa.cpp
    wfa_params.distance_metric = gap_affine_2p;
    wfa_params.affine2p_penalties.match = p[0];
    wfa_params.affine2p_penalties.mismatch = p[1];
    wfa_params.affine2p_penalties.gap_opening1 = p[2];
    wfa_params.affine2p_penalties.gap_extension1 = p[3];
    wfa_params.affine2p_penalties.gap_opening2 = p[4];
    wfa_params.affine2p_penalties.gap_extension2 = p[5];
    wfa_params.alignment_scope = compute_alignment;

    double amount = 0.0, prev_amount = 0.0;
    uint64_t start = get_timestamp();
    const int nthreads = max(1, thread_count);
    std::vector<WfaThreadCache> thread_caches(static_cast<size_t>(nthreads));

    if (input_is_bcf) {
        BcfHeader hdr;
        if (!hdr.read_from(in_stream, io_err)) {
            cerr << "vcfwave: " << io_err << endl;
            return 1;
        }
        const int32_t id_TYPE = hdr.ensure_info(
            "TYPE", "A", "String", "The type of allele, either snp, mnp, ins, del, or complex.", false);
        const int32_t id_LEN = hdr.ensure_info(
            "LEN", "A", "Integer", "allele length", false);
        const int32_t id_PARSE = hdr.ensure_info(
            parseFlag, "1", "String",
            "Decomposed from a complex record using vcflib vcfwave and alignment with WFA2-lib.", false);
        const int32_t id_INV = hdr.ensure_info(
            "INV", "0", "Flag", "Inversion detected", false);
        const int32_t id_AC = hdr.find_id("AC");
        const int32_t id_AF = hdr.find_id("AF");
        const int32_t id_AN = hdr.find_id("AN");
        const int32_t id_AT = hdr.find_id("AT");
        const int32_t id_SVTYPE = hdr.find_id("SVTYPE");
        const int32_t id_GT = (hdr.n_samples() > 0) ? hdr.ensure_format_gt() : -1;
        hdr.write_to(out_stream);
        out_stream.flush();

        if (!quiet)
            cerr << "vcfwave " << VCFLIB_VERSION << " processing..." << endl;

        auto process_bcf_record = [&](const std::vector<uint8_t>& raw,
                                      std::vector<uint8_t>& out_buf,
                                      WfaThreadCache* cache,
                                      BgzfOutputStream* direct_out) {
            out_buf.clear();
            WfaVariant var(variantFile);
            ParsedBcfMeta meta;
            std::vector<int> flat_gts;
            std::vector<uint32_t> sample_offsets;
            size_t max_ploidy = 0;
            if (!parse_bcf_for_wfa(raw, hdr, id_AC, id_AF, id_AN, id_AT, id_SVTYPE, id_GT,
                                   var, meta, flat_gts, sample_offsets, max_ploidy)) {
                throw std::runtime_error("corrupt BCF2 record");
            }

            std::map<TrackKey, TrackInfo, TrackKeyLess> track_variants;
            std::vector<std::vector<uint32_t>> haps_for_alt;
            const std::string* at_ref_ptr = nullptr;
            build_track_variants_and_nullify(
                var, flat_gts, &meta.ac_vals, &meta.af_vals, &meta.an_vals, &meta.at_vals,
                &wfa_params, inv_sketch_kmer, min_inv_len, wfa_thread_count, debug, cache,
                track_variants, haps_for_alt, at_ref_ptr);

            emit_bcf_tracks(
                raw, hdr.n_samples(),
                id_AC, id_AF, id_AN, id_AT, id_PARSE, id_LEN, id_INV, id_TYPE, id_GT,
                var, meta, flat_gts, sample_offsets, max_ploidy,
                track_variants, haps_for_alt, at_ref_ptr, out_buf, direct_out);
        };

        const size_t target_alt_tasks = static_cast<size_t>(max(128, nthreads * 32));
        const size_t max_window_recs = 4096;
        const size_t max_window_bytes = 16ULL * 1024ULL * 1024ULL;
        struct WindowBcf {
            std::vector<uint8_t> raw;
            int task_idx = -1;
            bool split_multi = false;
            size_t n_alts = 0;
            size_t work_est = 0;
        };
        struct BcfTask {
            size_t idx = 0;
            size_t work_est = 0;
            bool split_multi = false;
        };
        struct BcfMultiRecState {
            size_t rec_idx = 0;
            size_t rec_task_idx = 0;
            WfaVariant var;
            ParsedBcfMeta meta;
            std::vector<int> flat_gts;
            std::vector<uint32_t> sample_offsets;
            size_t max_ploidy = 0;
            WfaSharedRefContext shared_ctx;
            std::vector<size_t> canon_alt_idx;
            std::vector<AltAlignOut> alt_outs;
            std::vector<std::string> alt_errors;
            bool is_symbolic_sv = false;
            bool failed = false;
            explicit BcfMultiRecState(VariantCallFile& vf) : var(vf) {}
        };

        auto classify_bcf = [](const std::vector<uint8_t>& raw, int max_len_lim,
                               bool& pass_through, bool& split_multi,
                               size_t& n_alts_out, size_t& work_est) -> bool {
            uint32_t l_shared = 0;
            std::memcpy(&l_shared, raw.data(), 4);
            const uint8_t* shared = raw.data() + 8;
            uint16_t n_allele = 0;
            std::memcpy(&n_allele, shared + 18, 2);
            if (n_allele <= 1) {
                pass_through = true;
                split_multi = false;
                n_alts_out = 0;
                work_est = 0;
                return true;
            }
            size_t cur = BCF_FIXED_SHARED_LEN;
            uint8_t t = 0;
            size_t c = 0;
            const uint8_t* pl = nullptr;
            // Skip ID
            if (!read_typed(shared, l_shared, cur, t, c, pl)) return false;
            // REF
            if (!read_typed(shared, l_shared, cur, t, c, pl)) return false;
            const size_t ref_len = trim_bcf_str(pl, c).size();
            size_t max_alt_len = 0;
            size_t sum_alt_len = 0;
            for (uint16_t a = 1; a < n_allele; ++a) {
                if (!read_typed(shared, l_shared, cur, t, c, pl)) return false;
                const size_t alen = trim_bcf_str(pl, c).size();
                if (alen > max_alt_len) max_alt_len = alen;
                sum_alt_len += alen;
            }
            const size_t n_alts = n_allele - 1;
            n_alts_out = n_alts;
            pass_through =
                (max_len_lim && max_alt_len > static_cast<size_t>(max_len_lim)) ||
                max_alt_len == 1 ||
                (n_alts == 1 && (ref_len == 1 || (max_len_lim && ref_len > static_cast<size_t>(max_len_lim))));
            split_multi = should_split_multi(pass_through, n_alts, ref_len, sum_alt_len);
            work_est = ref_len * max_alt_len;
            return true;
        };

        bool eof_bcf = false;
        while (!eof_bcf) {
            std::vector<WindowBcf> window;
            std::vector<BcfTask> tasks;
            window.reserve(256);
            size_t window_bytes = 0;
            size_t window_alt_tasks = 0;

            if (nthreads == 1) {
                WindowBcf wb;
                uint32_t ls = 0, li = 0;
                const int rc = in_stream.next_bcf_record(wb.raw, ls, li);
                if (rc == 0) break;
                if (rc < 0) {
                    cerr << "vcfwave: corrupt or truncated BCF2 record" << endl;
                    return 1;
                }
                bool pt = true;
                bool sm = false;
                size_t na = 0;
                size_t we = 0;
                if (!classify_bcf(wb.raw, maxLength, pt, sm, na, we)) {
                    cerr << "vcfwave: corrupt BCF2 allele fields" << endl;
                    return 1;
                }
                if (!pt) {
                    std::vector<uint8_t> single_out;
                    try {
                        process_bcf_record(wb.raw, single_out, &thread_caches[0], &out_stream);
                    } catch (const std::exception& e) {
                        cerr << "vcfwave: error decomposing record: " << e.what() << endl;
                        return 1;
                    }
                } else {
                    out_stream.write(wb.raw.data(), wb.raw.size());
                }
            } else {
                while (window.empty() ||
                       (window_alt_tasks < target_alt_tasks &&
                        window.size() < max_window_recs &&
                        window_bytes < max_window_bytes)) {
                    WindowBcf wb;
                    uint32_t ls = 0, li = 0;
                    const int rc = in_stream.next_bcf_record(wb.raw, ls, li);
                    if (rc == 0) {
                        eof_bcf = true;
                        break;
                    }
                    if (rc < 0) {
                        cerr << "vcfwave: corrupt or truncated BCF2 record" << endl;
                        return 1;
                    }
                    bool pt = true;
                    bool sm = false;
                    size_t na = 0;
                    size_t we = 0;
                    if (!classify_bcf(wb.raw, maxLength, pt, sm, na, we)) {
                        cerr << "vcfwave: corrupt BCF2 allele fields" << endl;
                        return 1;
                    }
                    window_bytes += wb.raw.size();
                    const size_t idx = window.size();
                    if (!pt) {
                        wb.task_idx = static_cast<int>(tasks.size());
                        wb.split_multi = sm;
                        wb.n_alts = na;
                        wb.work_est = we;
                        tasks.push_back(BcfTask{idx, we, sm});
                        window_alt_tasks += sm ? na : 1;
                    }
                    window.push_back(std::move(wb));
                }
                if (window.empty()) break;

                std::vector<std::vector<uint8_t>> task_outputs(tasks.size());
                std::vector<std::string> task_errors(tasks.size());
                if (!tasks.empty()) {
                    std::vector<std::unique_ptr<BcfMultiRecState>> multi_recs;
                    for (size_t ti = 0; ti < tasks.size(); ++ti) {
                        if (tasks[ti].split_multi) {
                            auto ms = std::make_unique<BcfMultiRecState>(variantFile);
                            ms->rec_idx = tasks[ti].idx;
                            ms->rec_task_idx = ti;
                            multi_recs.push_back(std::move(ms));
                        }
                    }

                    if (multi_recs.empty()) {
                        // Fast path: no split-multi records (zero extra OpenMP barriers)
                        std::vector<size_t> order(tasks.size());
                        for (size_t i = 0; i < tasks.size(); ++i) order[i] = i;
                        std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
                            return tasks[a].work_est > tasks[b].work_est;
                        });
                        #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
                        for (size_t oi = 0; oi < order.size(); ++oi) {
                            size_t ti = order[oi];
                            int tid = 0;
                            #ifdef _OPENMP
                            tid = omp_get_thread_num();
                            #endif
                            WfaThreadCache* cache = (tid >= 0 && tid < nthreads) ? &thread_caches[tid] : nullptr;
                            try {
                                process_bcf_record(window[tasks[ti].idx].raw, task_outputs[ti], cache, nullptr);
                            } catch (const std::exception& e) {
                                task_errors[ti] = e.what();
                            }
                        }
                    } else {
                        // Phase 1: parse multi-ALT records and build read-only shared ref contexts
                        const int p1_threads = std::min(nthreads, static_cast<int>(multi_recs.size()));
                        #pragma omp parallel for schedule(dynamic, 1) num_threads(p1_threads)
                        for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                            BcfMultiRecState& ms = *multi_recs[mi];
                            try {
                                if (!parse_bcf_for_wfa(window[ms.rec_idx].raw, hdr,
                                                       id_AC, id_AF, id_AN, id_AT, id_SVTYPE, id_GT,
                                                       ms.var, ms.meta, ms.flat_gts, ms.sample_offsets, ms.max_ploidy)) {
                                    ms.failed = true;
                                    task_errors[ms.rec_task_idx] = "corrupt BCF2 record";
                                    continue;
                                }
                                ms.is_symbolic_sv = (!ms.var.info.empty() &&
                                                     ms.var.info.find("SVTYPE") != ms.var.info.end() &&
                                                     ms.var.isSymbolicSV());
                                if (!ms.is_symbolic_sv) {
                                    ms.var.prepare_wfa_ref_context(
                                        &wfa_params, inv_sketch_kmer, min_inv_len, nullptr, ms.shared_ctx);
                                    const size_t n_alts = ms.var.alt.size();
                                    ms.canon_alt_idx.resize(n_alts);
                                    ms.alt_outs.resize(n_alts);
                                    ms.alt_errors.resize(n_alts);
                                    std::unordered_map<std::string_view, size_t> seen;
                                    seen.reserve(n_alts * 2 + 1);
                                    for (size_t ai = 0; ai < n_alts; ++ai) {
                                        auto [it, inserted] = seen.emplace(std::string_view(ms.var.alt[ai]), ai);
                                        ms.canon_alt_idx[ai] = inserted ? ai : it->second;
                                    }
                                }
                            } catch (const std::exception& e) {
                                ms.failed = true;
                                task_errors[ms.rec_task_idx] = e.what();
                            }
                        }

                        // Phase 2: unified LPT dynamic scheduling across biallelic records and unique multi-ALT alleles
                        std::vector<ExecTask> exec_tasks;
                        exec_tasks.reserve(tasks.size() + window_alt_tasks);
                        for (size_t ti = 0; ti < tasks.size(); ++ti) {
                            if (!tasks[ti].split_multi) {
                                exec_tasks.push_back(ExecTask{false, ti, 0, tasks[ti].work_est});
                            }
                        }
                        for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                            const BcfMultiRecState& ms = *multi_recs[mi];
                            if (ms.failed || ms.is_symbolic_sv) continue;
                            const size_t rlen = ms.var.ref.size();
                            for (size_t ai = 0; ai < ms.var.alt.size(); ++ai) {
                                if (ms.canon_alt_idx[ai] == ai) {
                                    exec_tasks.push_back(ExecTask{true, mi, ai, rlen * ms.var.alt[ai].size()});
                                }
                            }
                        }
                        std::stable_sort(exec_tasks.begin(), exec_tasks.end(), [](const ExecTask& a, const ExecTask& b) {
                            return a.work_est > b.work_est;
                        });

                        #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
                        for (size_t ei = 0; ei < exec_tasks.size(); ++ei) {
                            const ExecTask& et = exec_tasks[ei];
                            int tid = 0;
                            #ifdef _OPENMP
                            tid = omp_get_thread_num();
                            #endif
                            WfaThreadCache* cache = (tid >= 0 && tid < nthreads) ? &thread_caches[tid] : nullptr;
                            if (!et.is_multi) {
                                const size_t ti = et.idx_a;
                                try {
                                    process_bcf_record(window[tasks[ti].idx].raw, task_outputs[ti], cache, nullptr);
                                } catch (const std::exception& e) {
                                    task_errors[ti] = e.what();
                                }
                            } else {
                                BcfMultiRecState& ms = *multi_recs[et.idx_a];
                                const size_t ai = et.idx_b;
                                try {
                                    AltAlignOut& ao = ms.alt_outs[ai];
                                    ao.checked_inv = ms.var.wfa_align_single_alt(
                                        ms.var.alt[ai], ms.shared_ctx, true,
                                        &wfa_params, inv_sketch_kmer, min_inv_len,
                                        wfa_thread_count, debug, cache,
                                        ao.variants, ao.is_inv);
                                } catch (const std::exception& e) {
                                    ms.alt_errors[ai] = e.what();
                                }
                            }
                        }

                        // Phase 3: reduce aligned alleles deterministically and emit BCF2 records
                        const int p3_threads = std::min(nthreads, static_cast<int>(multi_recs.size()));
                        #pragma omp parallel for schedule(dynamic, 1) num_threads(p3_threads)
                        for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                            BcfMultiRecState& ms = *multi_recs[mi];
                            if (ms.failed) continue;
                            for (const auto& e : ms.alt_errors) {
                                if (!e.empty()) {
                                    ms.failed = true;
                                    task_errors[ms.rec_task_idx] = e;
                                    break;
                                }
                            }
                            if (ms.failed) continue;
                            try {
                                map<string, pair<vector<VariantAllele>, bool>> varAlleles;
                                if (ms.is_symbolic_sv) {
                                    varAlleles = ms.var.wfa_parsedAlternates(
                                        true, true, false, "", "",
                                        &wfa_params, inv_sketch_kmer, min_inv_len,
                                        wfa_thread_count, debug, nullptr);
                                } else {
                                    varAlleles[ms.var.ref].first.push_back(
                                        VariantAllele(ms.var.ref, ms.var.ref, ms.var.position));
                                    for (size_t ai = 0; ai < ms.var.alt.size(); ++ai) {
                                        const AltAlignOut& ao = ms.alt_outs[ms.canon_alt_idx[ai]];
                                        auto& slot = varAlleles[ms.var.alt[ai]];
                                        slot.first.insert(slot.first.end(), ao.variants.begin(), ao.variants.end());
                                        if (ao.checked_inv) {
                                            slot.second = ao.is_inv;
                                        }
                                    }
                                    ms.alt_outs.clear();
                                    ms.alt_outs.shrink_to_fit();
                                    ms.alt_errors.clear();
                                    ms.alt_errors.shrink_to_fit();
                                    ms.shared_ctx.clear();
                                }
                                std::map<TrackKey, TrackInfo, TrackKeyLess> track_variants;
                                std::vector<std::vector<uint32_t>> haps_for_alt;
                                const std::string* at_ref_ptr = nullptr;
                                reduce_var_alleles_to_tracks(
                                    ms.var, varAlleles, ms.flat_gts,
                                    &ms.meta.ac_vals, &ms.meta.af_vals, &ms.meta.an_vals, &ms.meta.at_vals,
                                    track_variants, haps_for_alt, at_ref_ptr);
                                emit_bcf_tracks(
                                    window[ms.rec_idx].raw, hdr.n_samples(),
                                    id_AC, id_AF, id_AN, id_AT, id_PARSE, id_LEN, id_INV, id_TYPE, id_GT,
                                    ms.var, ms.meta, ms.flat_gts, ms.sample_offsets, ms.max_ploidy,
                                    track_variants, haps_for_alt, at_ref_ptr,
                                    task_outputs[ms.rec_task_idx], nullptr);
                            } catch (const std::exception& e) {
                                task_errors[ms.rec_task_idx] = e.what();
                            }
                        }
                    }
                }
                for (size_t i = 0; i < window.size(); ++i) {
                    const int ti = window[i].task_idx;
                    if (ti >= 0) {
                        if (!task_errors[ti].empty()) {
                            cerr << "vcfwave: error decomposing record: " << task_errors[ti] << endl;
                            return 1;
                        }
                        out_stream.write(task_outputs[ti].data(), task_outputs[ti].size());
                    } else {
                        out_stream.write(window[i].raw.data(), window[i].raw.size());
                    }
                }
            }

            if (!quiet && file_size > 0) {
                off_t pos = in_stream.approx_pos();
                if (pos >= 0) {
                    amount = static_cast<double>(pos) / static_cast<double>(file_size);
                    if (amount > prev_amount + 0.003) {
                        prev_amount = amount;
                        print_progress(amount * 100, start);
                    }
                }
            }
        }
        if (!out_stream.close(io_err)) {
            cerr << "vcfwave: " << io_err << endl;
            return 1;
        }
        in_stream.close();
        if (!quiet) cerr << endl;
        return 0;
    }

    auto emit_wave_headers = [&]() {
        out_stream.write("##INFO=<ID=TYPE,Number=A,Type=String,Description=\"The type of allele, either snp, mnp, ins, del, or complex.\">\n");
        out_stream.write("##INFO=<ID=LEN,Number=A,Type=Integer,Description=\"allele length\">\n");
        out_stream.write("##INFO=<ID=");
        out_stream.write(parseFlag);
        out_stream.write(",Number=1,Type=String,Description=\"Decomposed from a complex record using vcflib vcfwave and alignment with WFA2-lib.\">\n");
        out_stream.write("##INFO=<ID=INV,Number=0,Type=Flag,Description=\"Inversion detected\">\n");
    };

    std::string line;
    std::vector<std::string> sampleNames;
    bool header_done = false;
    bool has_first_data_line = false;

    while (in_stream.next_line(line)) {
        if (line.empty()) continue;
        if (line[0] == '#') {
            if (line.rfind("#CHROM", 0) == 0) {
                // Extract sample names from columns 9..end
                const char* base = line.data();
                const char* end = base + line.size();
                const char* cur = base;
                int col = 0;
                while (cur <= end) {
                    const char* t = find_byte(cur, end, '\t');
                    if (col >= 9) {
                        sampleNames.emplace_back(cur, static_cast<size_t>(t - cur));
                    }
                    if (t == end) break;
                    cur = t + 1;
                    ++col;
                }
                emit_wave_headers();
                out_stream.write(line);
                out_stream.put_char('\n');
                header_done = true;
                break;
            }
            out_stream.write(line);
            out_stream.put_char('\n');
        } else {
            emit_wave_headers();
            header_done = true;
            has_first_data_line = true;
            break;
        }
    }
    if (!header_done) {
        emit_wave_headers();
    }
    out_stream.flush();

    if (!quiet)
        cerr << "vcfwave " << VCFLIB_VERSION << " processing..." << endl;

    auto process_line = [&](const std::string& raw_line, std::string& out, WfaThreadCache* cache, BgzfOutputStream* direct_stream) {
        out.clear();
        WfaVariant var(variantFile);
        std::vector<int> flat_gts;
        std::vector<uint32_t> sample_offsets;
        parse_decomposed_record(raw_line, var, sampleNames.size(), flat_gts, sample_offsets);

        std::map<TrackKey, TrackInfo, TrackKeyLess> track_variants;
        std::vector<std::vector<uint32_t>> haps_for_alt;
        const std::string* at_ref_ptr = nullptr;
        build_track_variants_and_nullify(
            var, flat_gts, nullptr, nullptr, nullptr, nullptr,
            &wfa_params, inv_sketch_kmer, min_inv_len, wfa_thread_count, debug, cache,
            track_variants, haps_for_alt, at_ref_ptr);

        emit_vcf_tracks(
            var, parseFlag, flat_gts, sample_offsets,
            track_variants, haps_for_alt, at_ref_ptr, out, direct_stream);
    };

    // ---- Record- and allele-level sliding-window parallel driver ----
    // Pass-through records skip Variant::parse/operator<< completely. Non-trivial records
    // are collected into a sliding window; large multiallelic records are split into shared-ref
    // per-ALT alignment tasks and scheduled longest-first (LPT) alongside biallelic records.
    const size_t target_alt_tasks = static_cast<size_t>(max(128, nthreads * 32));
    const size_t max_window_lines = 4096;
    const size_t max_window_bytes = 16ULL * 1024ULL * 1024ULL;

    struct WindowLine {
        std::string raw;
        int task_idx = -1; // -1 = pass-through
    };
    struct WorkTask {
        size_t line_idx = 0;
        size_t work_est = 0;
        bool split_multi = false;
    };
    struct VcfMultiRecState {
        size_t line_idx = 0;
        size_t rec_task_idx = 0;
        WfaVariant var;
        std::vector<int> flat_gts;
        std::vector<uint32_t> sample_offsets;
        WfaSharedRefContext shared_ctx;
        std::vector<size_t> canon_alt_idx;
        std::vector<AltAlignOut> alt_outs;
        std::vector<std::string> alt_errors;
        bool is_symbolic_sv = false;
        bool failed = false;
        explicit VcfMultiRecState(VariantCallFile& vf) : var(vf) {}
    };

    bool eof = false;
    while (!eof) {
        std::vector<WindowLine> window;
        std::vector<WorkTask> tasks;
        window.reserve(256);
        size_t window_bytes = 0;
        size_t window_alt_tasks = 0;

        if (has_first_data_line) {
            window_bytes += line.size();
            WindowLine wl;
            wl.raw = std::move(line);
            has_first_data_line = false;
            window.push_back(std::move(wl));
        }

        auto classify_line = [&](size_t idx) {
            const std::string& raw = window[idx].raw;
            const char* base = raw.data();
            const char* end = base + raw.size();
            const char* t0 = find_byte(base, end, '\t');
            const char* t1 = (t0 < end) ? find_byte(t0 + 1, end, '\t') : end;
            const char* t2 = (t1 < end) ? find_byte(t1 + 1, end, '\t') : end;
            const char* t3 = (t2 < end) ? find_byte(t2 + 1, end, '\t') : end;
            const char* t4 = (t3 < end) ? find_byte(t3 + 1, end, '\t') : end;
            if (t3 >= end) {
                cerr << "broken VCF record (less than 7 fields)" << endl
                     << "Input line: " << raw << endl;
                exit(1);
            }
            size_t ref_len = static_cast<size_t>(t3 - (t2 + 1));
            size_t max_alt_len = 0;
            size_t sum_alt_len = 0;
            size_t n_alts = 0;
            const char* ap = t3 + 1;
            while (ap <= t4) {
                const char* comma = find_byte(ap, t4, ',');
                size_t alen = static_cast<size_t>(comma - ap);
                if (alen > max_alt_len) max_alt_len = alen;
                sum_alt_len += alen;
                ++n_alts;
                if (comma == t4) break;
                ap = comma + 1;
            }
            bool pass_through =
                (maxLength && max_alt_len > static_cast<size_t>(maxLength)) ||
                max_alt_len == 1 ||
                (n_alts == 1 && (ref_len == 1 || (maxLength && ref_len > static_cast<size_t>(maxLength))));
            if (!pass_through) {
                const bool sm = should_split_multi(pass_through, n_alts, ref_len, sum_alt_len);
                window[idx].task_idx = static_cast<int>(tasks.size());
                tasks.push_back(WorkTask{idx, ref_len * max_alt_len, sm});
                window_alt_tasks += sm ? n_alts : 1;
            }
        };

        if (nthreads == 1) {
            while (window.empty()) {
                std::string next;
                if (!in_stream.next_line(next)) {
                    eof = true;
                    break;
                }
                if (!next.empty()) {
                    window.push_back(WindowLine{std::move(next), -1});
                    break;
                }
            }
            if (window.empty()) break;
            classify_line(0);
            if (window[0].task_idx >= 0) {
                out_stream.flush();
                std::string single_out;
                try {
                    process_line(window[0].raw, single_out, &thread_caches[0], &out_stream);
                } catch (const std::exception& e) {
                    cerr << "vcfwave: error decomposing record: " << e.what() << endl;
                    return 1;
                }
            } else {
                out_stream.write(window[0].raw);
                out_stream.put_char('\n');
            }
        } else {
            if (!window.empty()) classify_line(0);

            while (window.empty() ||
                   (window_alt_tasks < target_alt_tasks &&
                    window.size() < max_window_lines &&
                    window_bytes < max_window_bytes)) {
                std::string next;
                if (!in_stream.next_line(next)) {
                    eof = true;
                    break;
                }
                if (next.empty()) continue;
                window_bytes += next.size();
                size_t idx = window.size();
                window.push_back(WindowLine{std::move(next), -1});
                classify_line(idx);
            }

            if (window.empty()) break;

            std::vector<std::string> task_outputs(tasks.size());
            std::vector<std::string> task_errors(tasks.size());

            if (!tasks.empty()) {
                std::vector<std::unique_ptr<VcfMultiRecState>> multi_recs;
                for (size_t ti = 0; ti < tasks.size(); ++ti) {
                    if (tasks[ti].split_multi) {
                        auto ms = std::make_unique<VcfMultiRecState>(variantFile);
                        ms->line_idx = tasks[ti].line_idx;
                        ms->rec_task_idx = ti;
                        multi_recs.push_back(std::move(ms));
                    }
                }

                if (multi_recs.empty()) {
                    // Fast path: no split-multi records (zero extra OpenMP barriers)
                    std::vector<size_t> order(tasks.size());
                    for (size_t i = 0; i < tasks.size(); ++i) order[i] = i;
                    std::stable_sort(order.begin(), order.end(), [&](size_t a, size_t b) {
                        return tasks[a].work_est > tasks[b].work_est;
                    });

                    #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
                    for (size_t oi = 0; oi < order.size(); ++oi) {
                        size_t ti = order[oi];
                        int tid = 0;
                        #ifdef _OPENMP
                        tid = omp_get_thread_num();
                        #endif
                        WfaThreadCache* cache = (tid >= 0 && tid < nthreads) ? &thread_caches[tid] : nullptr;
                        try {
                            process_line(window[tasks[ti].line_idx].raw, task_outputs[ti], cache, nullptr);
                        } catch (const std::exception& e) {
                            task_errors[ti] = e.what();
                        }
                    }
                } else {
                    // Phase 1: parse multi-ALT records and build read-only shared ref contexts
                    const int p1_threads = std::min(nthreads, static_cast<int>(multi_recs.size()));
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(p1_threads)
                    for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                        VcfMultiRecState& ms = *multi_recs[mi];
                        try {
                            parse_decomposed_record(
                                window[ms.line_idx].raw, ms.var, sampleNames.size(),
                                ms.flat_gts, ms.sample_offsets);
                            ms.is_symbolic_sv = (!ms.var.info.empty() &&
                                                 ms.var.info.find("SVTYPE") != ms.var.info.end() &&
                                                 ms.var.isSymbolicSV());
                            if (!ms.is_symbolic_sv) {
                                ms.var.prepare_wfa_ref_context(
                                    &wfa_params, inv_sketch_kmer, min_inv_len, nullptr, ms.shared_ctx);
                                const size_t n_alts = ms.var.alt.size();
                                ms.canon_alt_idx.resize(n_alts);
                                ms.alt_outs.resize(n_alts);
                                ms.alt_errors.resize(n_alts);
                                std::unordered_map<std::string_view, size_t> seen;
                                seen.reserve(n_alts * 2 + 1);
                                for (size_t ai = 0; ai < n_alts; ++ai) {
                                    auto [it, inserted] = seen.emplace(std::string_view(ms.var.alt[ai]), ai);
                                    ms.canon_alt_idx[ai] = inserted ? ai : it->second;
                                }
                            }
                        } catch (const std::exception& e) {
                            ms.failed = true;
                            task_errors[ms.rec_task_idx] = e.what();
                        }
                    }

                    // Phase 2: unified LPT dynamic scheduling across biallelic records and unique multi-ALT alleles
                    std::vector<ExecTask> exec_tasks;
                    exec_tasks.reserve(tasks.size() + window_alt_tasks);
                    for (size_t ti = 0; ti < tasks.size(); ++ti) {
                        if (!tasks[ti].split_multi) {
                            exec_tasks.push_back(ExecTask{false, ti, 0, tasks[ti].work_est});
                        }
                    }
                    for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                        const VcfMultiRecState& ms = *multi_recs[mi];
                        if (ms.failed || ms.is_symbolic_sv) continue;
                        const size_t rlen = ms.var.ref.size();
                        for (size_t ai = 0; ai < ms.var.alt.size(); ++ai) {
                            if (ms.canon_alt_idx[ai] == ai) {
                                exec_tasks.push_back(ExecTask{true, mi, ai, rlen * ms.var.alt[ai].size()});
                            }
                        }
                    }
                    std::stable_sort(exec_tasks.begin(), exec_tasks.end(), [](const ExecTask& a, const ExecTask& b) {
                        return a.work_est > b.work_est;
                    });

                    #pragma omp parallel for schedule(dynamic, 1) num_threads(nthreads)
                    for (size_t ei = 0; ei < exec_tasks.size(); ++ei) {
                        const ExecTask& et = exec_tasks[ei];
                        int tid = 0;
                        #ifdef _OPENMP
                        tid = omp_get_thread_num();
                        #endif
                        WfaThreadCache* cache = (tid >= 0 && tid < nthreads) ? &thread_caches[tid] : nullptr;
                        if (!et.is_multi) {
                            const size_t ti = et.idx_a;
                            try {
                                process_line(window[tasks[ti].line_idx].raw, task_outputs[ti], cache, nullptr);
                            } catch (const std::exception& e) {
                                task_errors[ti] = e.what();
                            }
                        } else {
                            VcfMultiRecState& ms = *multi_recs[et.idx_a];
                            const size_t ai = et.idx_b;
                            try {
                                AltAlignOut& ao = ms.alt_outs[ai];
                                ao.checked_inv = ms.var.wfa_align_single_alt(
                                    ms.var.alt[ai], ms.shared_ctx, true,
                                    &wfa_params, inv_sketch_kmer, min_inv_len,
                                    wfa_thread_count, debug, cache,
                                    ao.variants, ao.is_inv);
                            } catch (const std::exception& e) {
                                ms.alt_errors[ai] = e.what();
                            }
                        }
                    }

                    // Phase 3: reduce aligned alleles deterministically and emit VCF records
                    const int p3_threads = std::min(nthreads, static_cast<int>(multi_recs.size()));
                    #pragma omp parallel for schedule(dynamic, 1) num_threads(p3_threads)
                    for (size_t mi = 0; mi < multi_recs.size(); ++mi) {
                        VcfMultiRecState& ms = *multi_recs[mi];
                        if (ms.failed) continue;
                        for (const auto& e : ms.alt_errors) {
                            if (!e.empty()) {
                                ms.failed = true;
                                task_errors[ms.rec_task_idx] = e;
                                break;
                            }
                        }
                        if (ms.failed) continue;
                        try {
                            map<string, pair<vector<VariantAllele>, bool>> varAlleles;
                            if (ms.is_symbolic_sv) {
                                varAlleles = ms.var.wfa_parsedAlternates(
                                    true, true, false, "", "",
                                    &wfa_params, inv_sketch_kmer, min_inv_len,
                                    wfa_thread_count, debug, nullptr);
                            } else {
                                varAlleles[ms.var.ref].first.push_back(
                                    VariantAllele(ms.var.ref, ms.var.ref, ms.var.position));
                                for (size_t ai = 0; ai < ms.var.alt.size(); ++ai) {
                                    const AltAlignOut& ao = ms.alt_outs[ms.canon_alt_idx[ai]];
                                    auto& slot = varAlleles[ms.var.alt[ai]];
                                    slot.first.insert(slot.first.end(), ao.variants.begin(), ao.variants.end());
                                    if (ao.checked_inv) {
                                        slot.second = ao.is_inv;
                                    }
                                }
                                ms.alt_outs.clear();
                                ms.alt_outs.shrink_to_fit();
                                ms.alt_errors.clear();
                                ms.alt_errors.shrink_to_fit();
                                ms.shared_ctx.clear();
                            }
                            std::map<TrackKey, TrackInfo, TrackKeyLess> track_variants;
                            std::vector<std::vector<uint32_t>> haps_for_alt;
                            const std::string* at_ref_ptr = nullptr;
                            reduce_var_alleles_to_tracks(
                                ms.var, varAlleles, ms.flat_gts,
                                nullptr, nullptr, nullptr, nullptr,
                                track_variants, haps_for_alt, at_ref_ptr);
                            emit_vcf_tracks(
                                ms.var, parseFlag, ms.flat_gts, ms.sample_offsets,
                                track_variants, haps_for_alt, at_ref_ptr,
                                task_outputs[ms.rec_task_idx], nullptr);
                        } catch (const std::exception& e) {
                            task_errors[ms.rec_task_idx] = e.what();
                        }
                    }
                }
            }

            for (size_t i = 0; i < window.size(); ++i) {
                int ti = window[i].task_idx;
                if (ti >= 0) {
                    if (!task_errors[ti].empty()) {
                        cerr << "vcfwave: error decomposing record: " << task_errors[ti] << endl;
                        return 1;
                    }
                    out_stream.write(task_outputs[ti]);
                } else {
                    out_stream.write(window[i].raw);
                    out_stream.put_char('\n');
                }
            }
        }

        if (!quiet && file_size > 0) {
            off_t pos = in_stream.approx_pos();
            if (pos >= 0) {
                amount = static_cast<double>(pos) / static_cast<double>(file_size);
                if (amount > prev_amount + 0.003) {
                    prev_amount = amount;
                    print_progress(amount * 100, start);
                }
            }
        }
    }

    if (!out_stream.close(io_err)) {
        cerr << "vcfwave: " << io_err << endl;
        return 1;
    }
    in_stream.close();

    if (!quiet) cerr << endl;

    return 0;
}
