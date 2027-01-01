/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2024= Erik Garrison
    Copyright © 2020-2024 Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#include "Variant.h"
#include "vcf-wfa.h"

#include "convert.h"

#include "cigar.hpp"
#include "join.h"
#include "rkmh.hpp"

#include <algorithm>
#include <climits>
#include <cmath>
#include <cstring>


namespace vcflib {

namespace {

constexpr int ANCHOR_K = 31;
constexpr size_t ANCHOR_MIN_MEM = 150;
constexpr uint64_t ANCHOR_KEY_MASK = (1ULL << 62) - 1;
constexpr uint64_t ANCHOR_SAMPLE_MASK = 7ULL; // 1/8 shift-invariant FracMinHash sampling

constexpr int8_t kBase2Bit[256] = {
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1, 0,-1, 1,-1,-1,-1, 2,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1, 3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1, 0,-1, 1,-1,-1,-1, 2,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1, 3,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,
    -1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1,-1
};

inline int base2bit(char c) noexcept {
    return kBase2Bit[static_cast<unsigned char>(c)];
}

inline size_t simd_lcp(const char* a, const char* b, size_t max_len) noexcept {
    size_t i = 0;
#if defined(__AVX2__)
    for (; i + 32 <= max_len; i += 32) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + i));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b + i));
        const uint32_t diff = ~static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        if (diff != 0) return i + static_cast<size_t>(__builtin_ctz(diff));
    }
#elif defined(__ARM_NEON)
    for (; i + 16 <= max_len; i += 16) {
        const uint8x16_t va = vld1q_u8(reinterpret_cast<const uint8_t*>(a + i));
        const uint8x16_t vb = vld1q_u8(reinterpret_cast<const uint8_t*>(b + i));
        const uint8x16_t eq = vceqq_u8(va, vb);
        if (vminvq_u8(eq) == 0) {
            const uint8x8_t nib = vshrn_n_u16(vreinterpretq_u16_u8(vmvnq_u8(eq)), 4);
            const uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(nib), 0);
            return i + static_cast<size_t>(__builtin_ctzll(mask) >> 2);
        }
    }
#endif
#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    for (; i + 8 <= max_len; i += 8) {
        uint64_t wa, wb;
        std::memcpy(&wa, a + i, 8);
        std::memcpy(&wb, b + i, 8);
        const uint64_t diff = wa ^ wb;
        if (diff != 0) return i + static_cast<size_t>(__builtin_ctzll(diff) >> 3);
    }
#endif
    while (i < max_len && a[i] == b[i]) ++i;
    return i;
}

inline size_t simd_lcs(const char* a_end, const char* b_end, size_t max_len) noexcept {
    size_t i = 0;
#if defined(__AVX2__)
    for (; i + 32 <= max_len; i += 32) {
        const __m256i va = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a_end - i - 32));
        const __m256i vb = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(b_end - i - 32));
        const uint32_t diff = ~static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(va, vb)));
        if (diff != 0) return i + static_cast<size_t>(__builtin_clz(diff));
    }
#elif defined(__ARM_NEON)
    for (; i + 16 <= max_len; i += 16) {
        const uint8x16_t va = vld1q_u8(reinterpret_cast<const uint8_t*>(a_end - i - 16));
        const uint8x16_t vb = vld1q_u8(reinterpret_cast<const uint8_t*>(b_end - i - 16));
        const uint8x16_t eq = vceqq_u8(va, vb);
        if (vminvq_u8(eq) == 0) {
            const uint8x8_t nib = vshrn_n_u16(vreinterpretq_u16_u8(vmvnq_u8(eq)), 4);
            const uint64_t mask = vget_lane_u64(vreinterpret_u64_u8(nib), 0);
            return i + static_cast<size_t>(__builtin_clzll(mask) >> 2);
        }
    }
#endif
#if !defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__
    for (; i + 8 <= max_len; i += 8) {
        uint64_t wa, wb;
        std::memcpy(&wa, a_end - i - 8, 8);
        std::memcpy(&wb, b_end - i - 8, 8);
        const uint64_t diff = wa ^ wb;
        if (diff != 0) return i + static_cast<size_t>(__builtin_clzll(diff) >> 3);
    }
#endif
    while (i < max_len && a_end[-1 - static_cast<ptrdiff_t>(i)] == b_end[-1 - static_cast<ptrdiff_t>(i)]) ++i;
    return i;
}

inline uint64_t mix64(uint64_t x) {
    x *= 0x9e3779b97f4a7c15ULL;
    x ^= x >> 30;
    return x;
}

void build_ref_anchor_index(const std::string& ref, RefAnchorIndex& idx) {
    if (idx.ref_key == ref && !idx.table.empty()) return;
    idx.ref_key = ref;
    const size_t rlen = ref.size();
    const size_t approx_items = std::max<size_t>(16, (rlen / 8) + 1);
    size_t cap = 64;
    while (cap < approx_items * 2) cap <<= 1;
    idx.table.assign(cap, RefAnchorEntry{0, -1});
    idx.mask = static_cast<uint64_t>(cap - 1);

    uint64_t key = 0;
    int valid = 0;
    for (size_t i = 0; i < rlen; ++i) {
        int b = base2bit(ref[i]);
        if (b < 0) {
            valid = 0;
            key = 0;
            continue;
        }
        key = ((key << 2) | static_cast<uint64_t>(b)) & ANCHOR_KEY_MASK;
        if (++valid >= ANCHOR_K) {
            const uint64_t h = mix64(key);
            if ((h & ANCHOR_SAMPLE_MASK) != 0) continue;
            const size_t pos = i + 1 - ANCHOR_K;
            size_t slot = static_cast<size_t>((h >> 3) & idx.mask);
            while (true) {
                RefAnchorEntry& e = idx.table[slot];
                if (e.pos == -1) {
                    e.key = key;
                    e.pos = static_cast<int32_t>(pos);
                    break;
                }
                if (e.key == key) {
                    e.pos = -2; // duplicate in REF
                    break;
                }
                slot = (slot + 1) & static_cast<size_t>(idx.mask);
            }
        }
    }
}

inline int32_t lookup_ref_anchor(const RefAnchorIndex& idx, uint64_t key, uint64_t h) {
    size_t slot = static_cast<size_t>((h >> 3) & idx.mask);
    while (true) {
        const RefAnchorEntry& e = idx.table[slot];
        if (e.pos == -1) return -1;
        if (e.key == key) return e.pos; // >= 0 if unique, -2 if duplicate
        slot = (slot + 1) & static_cast<size_t>(idx.mask);
    }
}

struct AnchorSplit {
    size_t r_split;
    size_t a_split;
};

void find_unique_mem_splits(
    const std::string& ref,
    const std::string& alt,
    const RefAnchorIndex& table_idx,
    RefAnchorIndex& scratch_idx,
    std::vector<AnchorSplit>& splits)
{
    splits.clear();
    if (table_idx.table.empty() || alt.size() < ANCHOR_MIN_MEM || ref.size() < ANCHOR_MIN_MEM) return;

    auto& hits = scratch_idx.hits;
    hits.clear();
    hits.reserve(std::min(ref.size(), alt.size()) / 16);

    uint64_t key = 0;
    int valid = 0;
    for (size_t j = 0; j < alt.size(); ++j) {
        int b = base2bit(alt[j]);
        if (b < 0) {
            valid = 0;
            key = 0;
            continue;
        }
        key = ((key << 2) | static_cast<uint64_t>(b)) & ANCHOR_KEY_MASK;
        if (++valid >= ANCHOR_K) {
            const uint64_t h = mix64(key);
            if ((h & ANCHOR_SAMPLE_MASK) == 0) {
                int32_t rpos = lookup_ref_anchor(table_idx, key, h);
                if (rpos >= 0) {
                    hits.push_back(AnchorHit{key, static_cast<uint32_t>(rpos), static_cast<uint32_t>(j + 1 - ANCHOR_K)});
                }
            }
        }
    }
    if (hits.empty()) return;

    // Filter out k-mers that occur >= 2 times in ALT
    std::sort(hits.begin(), hits.end(), [](const AnchorHit& a, const AnchorHit& b) {
        return a.key < b.key;
    });
    size_t write_idx = 0;
    for (size_t i = 0; i < hits.size(); ) {
        size_t j = i + 1;
        while (j < hits.size() && hits[j].key == hits[i].key) ++j;
        if (j - i == 1) {
            hits[write_idx++] = hits[i];
        }
        i = j;
    }
    hits.resize(write_idx);
    if (hits.empty()) return;

    // Sort by ref pos ascending, then compute LIS on alt pos
    std::sort(hits.begin(), hits.end(), [](const AnchorHit& a, const AnchorHit& b) {
        return (a.rpos != b.rpos) ? (a.rpos < b.rpos) : (a.apos < b.apos);
    });

    const size_t nh = hits.size();
    auto& tails = scratch_idx.tails;
    auto& tail_idx = scratch_idx.tail_idx;
    auto& prev = scratch_idx.prev;
    tails.clear();
    tail_idx.clear();
    prev.assign(nh, -1);
    tails.reserve(nh);
    tail_idx.reserve(nh);

    for (size_t i = 0; i < nh; ++i) {
        uint32_t ap = hits[i].apos;
        auto it = std::lower_bound(tails.begin(), tails.end(), ap);
        size_t pos = static_cast<size_t>(it - tails.begin());
        if (pos == tails.size()) {
            tails.push_back(ap);
            tail_idx.push_back(i);
        } else {
            *it = ap;
            tail_idx[pos] = i;
        }
        if (pos > 0) prev[i] = static_cast<ssize_t>(tail_idx[pos - 1]);
    }

    auto& chain = scratch_idx.chain;
    chain.clear();
    for (ssize_t cur = static_cast<ssize_t>(tail_idx.back()); cur != -1; cur = prev[cur]) {
        chain.push_back(static_cast<size_t>(cur));
    }
    std::reverse(chain.begin(), chain.end());

    // Extend non-overlapping MEMs >= ANCHOR_MIN_MEM and split at midpoints
    size_t last_r = 0;
    size_t last_a = 0;
    for (size_t ci : chain) {
        const size_t rp = hits[ci].rpos;
        const size_t ap = hits[ci].apos;
        if (rp < last_r || ap < last_a) continue;

        const size_t l = simd_lcs(ref.data() + rp, alt.data() + ap, std::min(rp - last_r, ap - last_a));
        const size_t r = ANCHOR_K + simd_lcp(
            ref.data() + rp + ANCHOR_K, alt.data() + ap + ANCHOR_K,
            std::min(ref.size() - (rp + ANCHOR_K), alt.size() - (ap + ANCHOR_K)));
        const size_t len = l + r;
        if (len >= ANCHOR_MIN_MEM) {
            const size_t rs = rp - l;
            const size_t as = ap - l;
            const size_t mid = len / 2;
            splits.push_back(AnchorSplit{rs + mid, as + mid});
            last_r = rs + len;
            last_a = as + len;
        }
    }
}

inline void append_cigar_run(std::vector<std::pair<int, char>>& cigarData, int len, char op) {
    if (len <= 0) return;
    if (!cigarData.empty() && cigarData.back().second == op) {
        cigarData.back().first += len;
    } else {
        cigarData.emplace_back(len, op);
    }
}

inline void append_unpacked_cigar(std::vector<std::pair<int, char>>& cigarData, const char* ops, size_t n) {
    size_t i = 0;
    while (i < n) {
        char op = ops[i];
        size_t j = i + 1;
        while (j < n && ops[j] == op) ++j;
        append_cigar_run(cigarData, static_cast<int>(j - i), op);
        i = j;
    }
}

inline wavefront_aligner_t* init_wfa_aligner(const wavefront_aligner_attr_t* wfaParams,
                                             bool use_ultralow,
                                             int threads) {
    auto wfp = *wfaParams;
    wfp.memory_mode = use_ultralow ? wavefront_memory_ultralow : wavefront_memory_high;
    wavefront_aligner_t* wf_aligner = wavefront_aligner_new(&wfp);
    wavefront_aligner_set_max_num_threads(wf_aligner, threads);
    wavefront_aligner_set_heuristic_none(wf_aligner);
    wavefront_aligner_set_alignment_end_to_end(wf_aligner);
    wavefront_aligner_set_max_memory(wf_aligner, 8ULL << 20, 128ULL << 20);
    return wf_aligner;
}

void align_interval_exact(
    const char* pat, size_t pat_len,
    const char* qry, size_t qry_len,
    bool trim_suffix,
    wavefront_aligner_attr_t* wfaParams,
    const HirschbergPenalties& hb_pen,
    int threads,
    WfaThreadCache* cache,
    std::vector<std::pair<int, char>>& cigarData,
    std::vector<char>& hb_buf)
{
    if (pat_len == 0 && qry_len == 0) return;
    if (pat_len == 0) {
        append_cigar_run(cigarData, static_cast<int>(qry_len), 'I');
        return;
    }
    if (qry_len == 0) {
        append_cigar_run(cigarData, static_cast<int>(pat_len), 'D');
        return;
    }

    // Trim shared prefix keeping 1 anchor base (algebraically preserves exact WFA front extension)
    const size_t prefix_match = simd_lcp(pat, qry, std::min(pat_len, qry_len));
    const size_t trim_front = (prefix_match > 1) ? (prefix_match - 1) : 0;
    pat += trim_front;
    pat_len -= trim_front;
    qry += trim_front;
    qry_len -= trim_front;

    // Inside anchored intervals, trim shared suffix keeping 1 base.
    // On unanchored/tail intervals, keep a provably safe gap_affine_2p cushion.
    size_t keep_back = 0;
    if (trim_suffix) {
        keep_back = 1;
    } else if (wfaParams && wfaParams->distance_metric == gap_affine_2p &&
               hb_pen.match_orig == 0 && hb_pen.E1 > 0 && hb_pen.E2 > 0 &&
               hb_pen.O1 >= 0 && hb_pen.O2 >= 0) {
        keep_back = std::max<size_t>(
            128,
            static_cast<size_t>(std::max(hb_pen.O1, hb_pen.O2) / std::min(hb_pen.E1, hb_pen.E2)) + 32);
    }
    size_t trim_back = 0;
    const size_t min_rem = std::min(pat_len, qry_len);
    if (keep_back > 0 && min_rem > keep_back) {
        const size_t suffix_match = simd_lcs(pat + pat_len, qry + qry_len, min_rem - 1);
        if (suffix_match > keep_back) {
            trim_back = suffix_match - keep_back;
            pat_len -= trim_back;
            qry_len -= trim_back;
        }
    }

    if (trim_front > 0) {
        append_cigar_run(cigarData, static_cast<int>(trim_front), 'M');
    }

    const size_t n_min = std::min(pat_len, qry_len);
    const size_t m_max = std::max(pat_len, qry_len);
    const size_t diff  = m_max - n_min;

    auto run_hirschberg = [&]() {
        hb_buf.clear();
        HirschbergWorkspace local_ws;
        HirschbergWorkspace& ws = cache ? cache->hb_ws : local_ws;
        hirschberg_affine2p(pat, pat_len, qry, qry_len, hb_pen, ws, hb_buf);
        append_unpacked_cigar(cigarData, hb_buf.data(), hb_buf.size());
    };

    if (n_min == 0) {
        if (pat_len > 0) append_cigar_run(cigarData, static_cast<int>(pat_len), 'D');
        if (qry_len > 0) append_cigar_run(cigarData, static_cast<int>(qry_len), 'I');
    } else {
        const uint64_t min_gap_score = (diff == 0) ? 0ULL : std::min<uint64_t>(
            static_cast<uint64_t>(hb_pen.O1) + static_cast<uint64_t>(diff) * static_cast<uint64_t>(hb_pen.E1),
            static_cast<uint64_t>(hb_pen.O2) + static_cast<uint64_t>(diff) * static_cast<uint64_t>(hb_pen.E2));
        const bool is_affine2p_long = (m_max > 2048 && wfaParams && wfaParams->distance_metric == gap_affine_2p);
        if (is_affine2p_long &&
            16ULL * min_gap_score * min_gap_score >= static_cast<uint64_t>(n_min) * static_cast<uint64_t>(m_max)) {
            // Asymmetric long interval where WFA2 O(s^2) >= SIMD Hirschberg O(n*m)
            run_hirschberg();
        } else {
            const bool use_ultralow = (m_max > 4000);
            wavefront_aligner_t* wf_aligner = nullptr;
            bool owns_aligner = true;
            if (cache) {
                wavefront_aligner_t*& slot = use_ultralow ? cache->aligner_ultralow : cache->aligner_high;
                if (slot == nullptr || cache->cached_threads != threads) {
                    if (slot) wavefront_aligner_delete(slot);
                    slot = init_wfa_aligner(wfaParams, use_ultralow, threads);
                    cache->cached_threads = threads;
                }
                wf_aligner = slot;
                owns_aligner = false;
            } else {
                wf_aligner = init_wfa_aligner(wfaParams, use_ultralow, threads);
            }

            if (is_affine2p_long) {
                const double prod = static_cast<double>(n_min) * static_cast<double>(m_max);
                const int min_steps = use_ultralow ? 600 : 1800;
                const double coef = use_ultralow ? 0.16 : 0.35;
                const int step_cap = std::max(min_steps, static_cast<int>(std::min<double>(1e8, coef * std::sqrt(prod))));
                wavefront_aligner_set_max_alignment_steps(wf_aligner, step_cap);
            } else {
                wavefront_aligner_set_max_alignment_steps(wf_aligner, INT_MAX);
            }

            const int status = wavefront_align(wf_aligner, pat, static_cast<int>(pat_len), qry, static_cast<int>(qry_len));
            if (status == WF_STATUS_ALG_COMPLETED) {
                const char* buffer = wf_aligner->cigar->operations + wf_aligner->cigar->begin_offset;
                const size_t buf_len = static_cast<size_t>(wf_aligner->cigar->end_offset - wf_aligner->cigar->begin_offset);
                if (buf_len == 0) {
                    if (owns_aligner) wavefront_aligner_delete(wf_aligner);
                    run_hirschberg();
                } else {
                    append_unpacked_cigar(cigarData, buffer, buf_len);
                    if (owns_aligner) {
                        wavefront_aligner_delete(wf_aligner);
                    } else if (wf_aligner->align_status.memory_used > (8ULL << 20)) {
                        wavefront_aligner_t*& slot = use_ultralow ? cache->aligner_ultralow : cache->aligner_high;
                        wavefront_aligner_delete(slot);
                        slot = nullptr;
                    }
                }
            } else {
                // Keep cached slot on WF_STATUS_MAX_STEPS_REACHED when within 8 MiB; reclaim immediately on OOM/other error
                const bool keep_slot = (!owns_aligner &&
                                        status == WF_STATUS_MAX_STEPS_REACHED &&
                                        wf_aligner->align_status.memory_used <= (8ULL << 20));
                if (owns_aligner) {
                    wavefront_aligner_delete(wf_aligner);
                } else if (!keep_slot) {
                    wavefront_aligner_t*& slot = use_ultralow ? cache->aligner_ultralow : cache->aligner_high;
                    wavefront_aligner_delete(slot);
                    slot = nullptr;
                }
                if (wfaParams && wfaParams->distance_metric == gap_affine_2p) {
                    run_hirschberg();
                } else {
                    std::cerr << "vcfwave: WFA alignment failed with status " << status << "\n";
                    std::exit(1);
                }
            }
        }
    }

    if (trim_back > 0) {
        append_cigar_run(cigarData, static_cast<int>(trim_back), 'M');
    }
}

} // namespace

// Give the pure indel v an anchor base from its neighbour q, which comes before it
// (take_anchor_from_prev) or after it (take_anchor_from_next).  Whatever v takes from q
// must leave q, or it is reported twice: a mismatched base would come out both on its
// own and inside v.  The exception is a matched base: it can anchor more than one record,
// and leaving it in q lets the next indel use it too.
static bool is_empty_allele(const VariantAllele& a) {
    return a.ref.empty() && a.alt.empty();
}

static void clear_allele(VariantAllele& a) {
    a.ref.clear();
    a.alt.clear();
    a.position = 0;
}

static void take_anchor_from_prev(VariantAllele& q, VariantAllele& v) {
    if (is_empty_allele(q)) {
        // already merged into another allele: keep looking further back
        return;
    }
    if (q.ref == q.alt) {
        v.ref.insert(v.ref.begin(), q.ref.back());
        v.alt.insert(v.alt.begin(), q.alt.back());
        --v.position;
    } else if (q.is_pure_indel() || q.ref.size() == q.alt.size()) {
        // merge an indel whole, take one base of a mismatch
        shift_mid_right(q, v);
    } else {
        // q is an indel that already took an anchor base: taking that base back would
        // leave q unanchored, so take all of it
        v.ref = q.ref + v.ref;
        v.alt = q.alt + v.alt;
        v.position = q.position;
        clear_allele(q);
    }
}

static void take_anchor_from_next(VariantAllele& v, VariantAllele& q) {
    if (is_empty_allele(q)) {
        return;
    }
    if (q.ref == q.alt) {
        v.ref.push_back(q.ref.front());
        v.alt.push_back(q.alt.front());
    } else if (q.is_pure_indel() || q.ref.size() == q.alt.size()) {
        shift_mid_left(v, q);
    } else {
        v.ref += q.ref;
        v.alt += q.alt;
        clear_allele(q);
    }
}

// WFA's scoring charges a mismatch (19) more than the gap extensions (1 on each side) that
// moving a long insertion+deletion pair one column over saves, so the block that the pair
// becomes can start (or end) with a mismatched base even when the bases after it match.
// That base is then reported only inside the block: a SNP that the same site reports on its
// own for other haplotypes is hidden in a large allele.  When a block's first base mismatches
// and the next one matches, split it into the mismatch, the matched bases that follow it,
// and the rest of the block; the same at the block's end.  The pieces are adjacent, so the
// haplotype they spell is unchanged.  A rest that is a pure indel gets its anchor from the
// matched bases before it.
static void peel_block_edges(vector<VariantAllele>& variants) {
    vector<VariantAllele> out;
    out.reserve(variants.size());
    for (const auto& v : variants) {
        string ref = v.ref;
        string alt = v.alt;
        long pos = v.position;
        if (ref.size() < 2 || alt.size() < 2 || ref == alt) {
            out.push_back(v);
            continue;
        }
        // leading mismatch, then matches
        if (ref[0] != alt[0] && ref[1] == alt[1]) {
            const size_t m = simd_lcp(ref.data() + 1, alt.data() + 1, std::min(ref.size(), alt.size()) - 1);
            out.push_back(VariantAllele(ref.substr(0, 1), alt.substr(0, 1), pos));
            out.push_back(VariantAllele(ref.substr(1, m), alt.substr(1, m), pos + 1));
            ref = ref.substr(1 + m);
            alt = alt.substr(1 + m);
            pos += 1 + m;
        }
        // matches, then a trailing mismatch
        vector<VariantAllele> tail;
        size_t rl = ref.size();
        size_t al = alt.size();
        if (rl >= 2 && al >= 2 && ref[rl - 1] != alt[al - 1] && ref[rl - 2] == alt[al - 2]) {
            const size_t m = simd_lcs(ref.data() + rl - 1, alt.data() + al - 1, std::min(rl, al) - 1);
            tail.push_back(VariantAllele(ref.substr(rl - 1 - m, m), alt.substr(al - 1 - m, m),
                                         pos + rl - 1 - m));
            tail.push_back(VariantAllele(ref.substr(rl - 1), alt.substr(al - 1), pos + rl - 1));
            ref = ref.substr(0, rl - 1 - m);
            alt = alt.substr(0, al - 1 - m);
        }
        if (!ref.empty() || !alt.empty()) {
            out.push_back(VariantAllele(ref, alt, pos));
        }
        out.insert(out.end(), tail.begin(), tail.end());
    }
    variants.swap(out);
}

// An insertion right after a one-base mismatch would take the mismatch as its anchor and
// hide that SNP in the insertion's allele.  If the insertion ends with the mismatch's
// alternate base, the same haplotype is spelled by putting the insertion, rotated by one
// base, before the mismatch instead: there it takes its anchor from the base before, and the
// SNP stays on its own.  Repeat while the insertion keeps meeting such mismatches.
static void rotate_insertions_before_mismatches(vector<VariantAllele>& variants) {
    for (size_t i = 1; i < variants.size(); ++i) {
        for (size_t j = i; j >= 1; --j) {
            VariantAllele& q = variants[j - 1];
            VariantAllele& v = variants[j];
            if (!(v.ref.empty() && !v.alt.empty()
                  && q.ref.size() == 1 && q.alt.size() == 1 && q.ref != q.alt
                  && v.alt.back() == q.alt[0])) {
                break;
            }
            VariantAllele ins("", q.alt + v.alt.substr(0, v.alt.size() - 1), q.position);
            VariantAllele snp = q;
            variants[j - 1] = ins;
            variants[j] = snp;
        }
    }
}

// parsedAlternates returns a hash of 'ref' and a vector of alts. A
// single record may be split into multiple records with new
// 'refs'. In this function Smith-Waterman is used with padding on
// both sides of a ref and each alt. The SW method quadratic in nature
// and painful with long sequences. Recently WFA is introduced with
// runs in linear time.
//
// Returns map of [REF,ALTs] with attached VariantAllele records


void WfaVariant::prepare_wfa_ref_context(
    wavefront_aligner_attr_t* wfaParams,
    int invKmerLen,
    int invMinLen,
    WfaThreadCache* cache_for_reuse,
    WfaSharedRefContext& ctx) const {
    ctx.local_sketch_fwd.clear();
    ctx.local_sketch_rev.clear();
    ctx.ref_sketch_fwd_ptr = &ctx.local_sketch_fwd;
    ctx.ref_sketch_rev_ptr = &ctx.local_sketch_rev;

    if (invKmerLen && ref.size() >= (size_t)invKmerLen
        && ref.size() >= (size_t)invMinLen) {
        if (cache_for_reuse && cache_for_reuse->last_inv_kmer == invKmerLen
            && cache_for_reuse->last_inv_min == invMinLen
            && cache_for_reuse->last_ref == ref) {
            ctx.ref_sketch_fwd_ptr = &cache_for_reuse->ref_sketch_fwd;
            ctx.ref_sketch_rev_ptr = &cache_for_reuse->ref_sketch_rev;
        } else {
            std::vector<rkmh::hash_t> fwd = rkmh::hash_sequence(
                ref.c_str(), ref.size(), invKmerLen, ref.size() - invKmerLen + 1);
            string fer = reverse_complement(ref);
            std::vector<rkmh::hash_t> rev = rkmh::hash_sequence(
                fer.c_str(), fer.size(), invKmerLen, fer.size() - invKmerLen + 1);
            if (cache_for_reuse) {
                cache_for_reuse->last_ref = ref;
                cache_for_reuse->last_inv_kmer = invKmerLen;
                cache_for_reuse->last_inv_min = invMinLen;
                cache_for_reuse->ref_sketch_fwd = std::move(fwd);
                cache_for_reuse->ref_sketch_rev = std::move(rev);
                ctx.ref_sketch_fwd_ptr = &cache_for_reuse->ref_sketch_fwd;
                ctx.ref_sketch_rev_ptr = &cache_for_reuse->ref_sketch_rev;
            } else {
                ctx.local_sketch_fwd = std::move(fwd);
                ctx.local_sketch_rev = std::move(rev);
                ctx.ref_sketch_fwd_ptr = &ctx.local_sketch_fwd;
                ctx.ref_sketch_rev_ptr = &ctx.local_sketch_rev;
            }
        }
    }

    if (wfaParams && wfaParams->distance_metric == gap_affine_2p) {
        ctx.hb_pen.init(
            wfaParams->affine2p_penalties.match,
            wfaParams->affine2p_penalties.mismatch,
            wfaParams->affine2p_penalties.gap_opening1,
            wfaParams->affine2p_penalties.gap_extension1,
            wfaParams->affine2p_penalties.gap_opening2,
            wfaParams->affine2p_penalties.gap_extension2);
    }

    ctx.need_anchor_index = false;
    if (ref.size() >= 1024) {
        const size_t min_alt = (ref.size() >= 4096) ? 512 : 4096;
        for (const auto& a : alt) {
            if (a.size() >= min_alt) {
                ctx.need_anchor_index = true;
                break;
            }
        }
    }
    if (ctx.need_anchor_index) {
        RefAnchorIndex& aidx = cache_for_reuse ? cache_for_reuse->anchor_index : ctx.local_anchor_table;
        build_ref_anchor_index(ref, aidx);
        ctx.anchor_table_ptr = &aidx;
    } else {
        ctx.anchor_table_ptr = nullptr;
    }
}

bool WfaVariant::wfa_align_single_alt(
    const std::string& alternate,
    const WfaSharedRefContext& ctx,
    bool includePreviousBaseForIndels,
    wavefront_aligner_attr_t* wfaParams,
    int invKmerLen,
    int invMinLen,
    int threads,
    bool debug,
    WfaThreadCache* cache,
    std::vector<VariantAllele>& out_variants,
    bool& out_is_inv) const {

    const string& reference_M = ref;
    const std::vector<rkmh::hash_t>& ref_sketch_fwd = *ctx.ref_sketch_fwd_ptr;
    const std::vector<rkmh::hash_t>& ref_sketch_rev = *ctx.ref_sketch_rev_ptr;

    bool checked_inv = false;
    bool is_inv = false;
    // get the alt/ref mapping in inversion space
    if (invKmerLen && alternate.size() >= invKmerLen
        && alternate.size() >= invMinLen
        && ref.size() >= invKmerLen
        && ref.size() >= invMinLen
        && max((int)ref.size(), (int)alt.size()) > invMinLen) {
        checked_inv = true;
        // check if it's more likely for us to align as an inversion
        auto alt_sketch = rkmh::hash_sequence(
            alternate.c_str(), alternate.size(), invKmerLen, alternate.size()-invKmerLen+1);
        if (rkmh::compare(alt_sketch, ref_sketch_fwd, invKmerLen)
            > rkmh::compare(alt_sketch, ref_sketch_rev, invKmerLen)) {
            is_inv = true;
        }
    }
    out_is_inv = is_inv;

    if (is_inv) {
        // Do not realign and just annotate that there is an inversion
        out_variants.push_back(VariantAllele(ref, alternate, position));
    } else {
        const string& alternateQuery_M = alternate;

        string cigar;
        vector<pair<int, char> > cigarData;
        std::vector<AnchorSplit> anchor_splits;
        std::vector<char> hb_buf;
        RefAnchorIndex local_scratch;
        RefAnchorIndex& scratch_idx = cache ? cache->anchor_index : local_scratch;

        if (ctx.need_anchor_index && ctx.anchor_table_ptr != nullptr &&
            ((reference_M.size() >= 4096 && alternateQuery_M.size() >= 512) ||
             (reference_M.size() >= 1024 && alternateQuery_M.size() >= 4096))) {
            find_unique_mem_splits(reference_M, alternateQuery_M, *ctx.anchor_table_ptr, scratch_idx, anchor_splits);
        }

        if (anchor_splits.empty()) {
            align_interval_exact(
                reference_M.c_str(), reference_M.size(),
                alternateQuery_M.c_str(), alternateQuery_M.size(),
                false, wfaParams, ctx.hb_pen, threads, cache, cigarData, hb_buf);
        } else {
            size_t prev_r = 0;
            size_t prev_a = 0;
            for (const auto& sp : anchor_splits) {
                align_interval_exact(
                    reference_M.c_str() + prev_r, sp.r_split - prev_r,
                    alternateQuery_M.c_str() + prev_a, sp.a_split - prev_a,
                    true, wfaParams, ctx.hb_pen, threads, cache, cigarData, hb_buf);
                prev_r = sp.r_split;
                prev_a = sp.a_split;
            }
            align_interval_exact(
                reference_M.c_str() + prev_r, reference_M.size() - prev_r,
                alternateQuery_M.c_str() + prev_a, alternateQuery_M.size() - prev_a,
                false, wfaParams, ctx.hb_pen, threads, cache, cigarData, hb_buf);
        }

        if (debug) {
            cigar = joinCigar(cigarData);
            cerr << "biWF= " << position << ":" << cigar << ":" << reference_M << "," << alternateQuery_M << endl;
        }

        if (cigarData.size() == 0) {
            cerr << "Algorithm error: CIGAR is empty for "
                << "ref " << reference_M << ","
                << "allele " << alternateQuery_M << endl;

            exit(1);
        }

        // now left align!
        //
        // TODO: currently broken! it seems to mess up our indel alleles (they become length 0 on ref or alt)
        //stablyLeftAlign(alternateQuery_M, reference_M, cigarData, 5, true);

        if (debug) {
            cigar = joinCigar(cigarData);
            cerr << position << ":" << cigar << ":" << reference_M << "," << alternateQuery_M << endl;
        }

        // Walk the CIGAR for one alternate and build up variantAlleles
        vector<VariantAllele> &variants = out_variants;
        int altpos = 0;
        int refpos = 0;

        for (auto e: cigarData) {
            int  mlen  = e.first;  // CIGAR matchlen
            char mtype = e.second; // CIGAR matchtype

            switch (mtype) {
            case 'I': // CIGAR INSERT
            {
                auto allele = VariantAllele("",
                                            alternate.substr(altpos, mlen),
                                            refpos + position);
                // inject insertion from allele
                if (variants.size() && variants.back().is_pure_indel()) {
                    variants.back() = variants.back() + allele;
                } else {
                    variants.push_back(allele);
                }
                altpos += mlen;
            }
            break;
            case 'D': // CIGAR DELETE
            {
                auto allele = VariantAllele(ref.substr(refpos, mlen),
                                            "", refpos + position);
                // inject deletion from ref
                if (variants.size() && variants.back().is_pure_indel()) {
                    variants.back() = variants.back() + allele;
                } else {
                    variants.push_back(allele);
                }
                refpos += mlen;
            }
            break;
            case 'M': // CIGAR match and variant
            case 'X':
                variants.push_back(VariantAllele(ref.substr(refpos, mlen),
                                                alternate.substr(altpos, mlen),
                                                refpos + position));
                refpos += mlen;
                altpos += mlen;
                break;
            case 'S': // S operations specify segments at the start
                    // and/or end of the query that do not appear in
                    // a local alignment
                refpos += mlen;
                altpos += mlen;
                break;

            default: // Ignore N, H
                cerr << "Hit unexpected CIGAR " << mtype << " in " << endl;
                cerr << "pos: " << position << endl;
                cerr << "cigar: " << cigar << endl;
                cerr << "ref:   " << reference_M << endl;
                cerr << "allele:" << alternateQuery_M << endl;
                if (debug) exit(1);
                break;
            } // switch mtype
        }
        peel_block_edges(variants);
        rotate_insertions_before_mismatches(variants);
        if (includePreviousBaseForIndels) {
            for (uint64_t i = 0; i < variants.size(); ++i) {
                auto& v = variants[i];
                if (v.is_pure_indel()) {
                    if (i == 0) { // special case, we're at the beginning
                        // do we have a next allele?
                        if (i == variants.size()-1) {
                            // if not-- panic
                            cerr << "allele base fail: no subsequent alleles to indel" << endl;
                            cerr << v << endl;
                            cerr << "variant at " << position << endl;
                            exit(1);
                        }
                        // else
                        // while the next allele is an indel
                        auto j = i+1;
                        while (j < variants.size()
                            // stop when we have sequence in both ref or alt
                            && v.is_pure_indel()) {
                            auto& q = variants[j++];
                            // merge with us
                            take_anchor_from_next(v, q);
                        }
                        // panic if we reach the end of the variants
                        if (j == variants.size() && v.is_pure_indel()) {
                            cerr << "allele base fail: can't get an additional base next" << endl;
                            cerr << v << endl;
                            cerr << "variant at " << position << endl;
                            exit(1);
                        }
                    } else {
                        // while the next allele is an indel
                        int j = i-1; // i is guaranteed >=1
                        while (j >= 0
                            // stop when we have sequence in both ref or alt
                            && v.is_pure_indel()) {
                            auto& q = variants[j--];
                            // move the middle base between the alleles
                            // to be at the start of v
                            // or merge if both are pure indels
                            take_anchor_from_prev(q, v);
                        }
                        // panic if we reach the end of the variants
                        if (j <= 0 && v.is_pure_indel()) {
                            cerr << "allele base fail: can't get an additional base prev" << endl;
                            cerr << v << endl;
                            cerr << "variant at " << position << endl;
                            exit(1);
                        }
                        // while the previous allele is an indel
                        // merge with us
                        // stop when we have sequence in both ref or alt
                        // if allele we reach is a positional match
                        // panic if we reach the start of the variants

                    }
                    // try to get the previous reference or alternate base
                    // continue until the
                    // we first check if we have an indel just before us
                    // if so, we need to merge this into the same allele and go further back
                }
            }
        }
    }
    return checked_inv;
}

map<string, pair<vector<VariantAllele>,bool> > WfaVariant::wfa_parsedAlternates(
    bool includePreviousBaseForIndels,
    bool useMNPs,
    bool useEntropy,
    string flankingRefLeft,
    string flankingRefRight,
    wavefront_aligner_attr_t* wfaParams,
    int invKmerLen,
    int invMinLen,
    int threads,
    bool debug,
    WfaThreadCache* cache) {

    // return type is a hash of allele containing a list of variants and a
    // boolean value signifying an inversion of the variant
    map<string, pair<vector<VariantAllele>,bool> > variantAlleles;

    if (!info.empty() && info.find("SVTYPE") != info.end() && isSymbolicSV()){
        // Don't ever align symbolic SVs. It just wrecks things.
        for (auto& f : this->flatAlternates()) {
            variantAlleles[f.first] = make_pair(f.second, false);
        }
        return variantAlleles;
    }
    // add the reference allele
    variantAlleles[ref].first.push_back(VariantAllele(ref, ref, position));

    // single SNP case, no ambiguity possible, no need to spend a lot of
    // compute aligning ref and alt fields
    if (alt.size() == 1 && ref.size() == 1 && alt.front().size() == 1) {
        variantAlleles[alt.front()].first.push_back(VariantAllele(ref, alt.front(), position));
        return variantAlleles;
    }

    WfaSharedRefContext ctx;
    prepare_wfa_ref_context(wfaParams, invKmerLen, invMinLen, cache, ctx);

    for (const auto& alternate: alt) { // iterate ALT strings
        pair<vector<VariantAllele>, bool>& slot = variantAlleles[alternate];
        bool is_inv = false;
        const bool checked_inv = wfa_align_single_alt(
            alternate, ctx, includePreviousBaseForIndels,
            wfaParams, invKmerLen, invMinLen, threads, debug, cache,
            slot.first, is_inv);
        if (checked_inv) {
            slot.second = is_inv;
        }
    }

    return variantAlleles;
}

/*
@@ Post-process alleles to reduce the set and normalise counts.
 */

#define ALLELE_NULL -1

void Variant::reduceAlleles(
    map<string, pair<vector<VariantAllele>, bool> > varAlleles,
    VariantCallFile &variantFile,
    Variant var,
    const string& parseFlag,
    bool keepInfo,
    bool keepGeno,
    bool debug)
{
    set<VariantAllele> alleles;
    // collect unique alleles
    for (const auto& a: varAlleles) {
        for (const auto& va: a.second.first) {
            if (debug) cerr << a.first << " " << va << endl;
            alleles.insert(va); // only inserts first unique allele and ignores next ones
        }
    }

    int altcount = 0;
    for (const auto& a: alleles) {
        if (a.ref != a.alt) {
            ++altcount;
            if (debug) cerr << altcount << "$" << a << endl;
        }
    }

    if (altcount == 1 && var.alt.size() == 1 && var.alt.front().size() == 1) { // if biallelic SNP
        cout << var << endl;
        return;
    }

    // collect variant allele indexed membership
    map<VariantAllele, vector<int> > variantAlleleIndexes; // from serialized VariantAllele to indexes
    for (const auto& a: varAlleles) {
        int index = var.altAlleleIndexes[a.first] + 1; // make non-relative
        for (const auto& va: a.second.first) {
            variantAlleleIndexes[va].push_back(index);
        }
    }

    // VariantAllele tracks pos,ref,alt. We add these counters in alleleStuff:
    struct var_info_t {
        double freq = 0;
        int count = 0;
        int in_inv = 0;
        map<string, string> info;
    };
    map<VariantAllele, var_info_t> alleleStuff;

    for (const auto& a: var.alt) {
        const auto& varalleles = varAlleles[a].first;
        bool is_inv = varAlleles[a].second;
        for (const auto& va: varalleles) {
            alleleStuff[va].in_inv += is_inv;
        }
    }

    bool hasAf = false;
    if (var.info.find("AF") != var.info.end()) {
        hasAf = true;
        for (const auto& a : var.alt) {
            const vector<VariantAllele>& vars = varAlleles[a].first;
            for (const auto& va : vars) {
                double freq;
                try {
                    convert(var.info["AF"].at(var.altAlleleIndexes[a]), freq);
                    alleleStuff[va].freq += freq;
                } catch (...) {
                    cerr << "vcfallelicprimitives WARNING: AF does not have count == alts @ "
                         << var.sequenceName << ":" << var.position << endl;
                }
            }
        }
    }

    bool hasAc = false;
    if (var.info.find("AC") != var.info.end()) {
        hasAc = true;
        for (const auto& a: var.alt) {
            const auto& vars = varAlleles[a].first;
            for (const auto& va: vars) {
                int count;
                try {
                    convert(var.info["AC"].at(var.altAlleleIndexes[a]), count);
                    alleleStuff[va].count += count;
                } catch (...) {
                    cerr << "vcfallelicprimitives WARNING: AC does not have count == alts @ "
                         << var.sequenceName << ":" << var.position << endl;
                }
            }
        }
    }

    if (keepInfo) {
        for (const auto& infoit : var.info) {
            const string& key = infoit.first;
            for (const auto& alternate : var.alt) {
                const vector<VariantAllele>& vars = varAlleles[alternate].first;
                for (const auto& va : vars) {
                    string val;
                    vector<string>& vals = var.info[key];
                    if (vals.size() == var.alt.size()) { // allele count for info
                        val = vals.at(var.altAlleleIndexes[alternate]);
                    } else if (vals.size() == 1) { // site-wise count
                        val = vals.front();
                    } // don't handle other multiples... how would we do this without going crazy?
                    if (!val.empty()) {
                        alleleStuff[va].info[key] = val;
                    }
                }
            }
        }
    }

    /*
      if (keepGeno) {
      for (map<string, map<string, vector<string> > >::iterator sampleit = var.samples.begin();
      sampleit != var.samples.end(); ++sampleit) {
      string& sampleName = sampleit->first;
      map<string, vector<string> >& sampleValues = var.samples[sampleName];

      }
      }
    */

    // from old allele index to a new series across the unpacked positions
    map<int, map<long unsigned int, int> > unpackedAlleleIndexes;
    map<int, bool> unpackedAlleleInversions;

    map<long unsigned int, Variant> variants;
    int varidx = 0;
    for (set<VariantAllele>::iterator a = alleles.begin(); a != alleles.end(); ++a) {
        if (a->ref == a->alt) {
            // ref allele
            continue;
        }
        vector<int>& originalIndexes = variantAlleleIndexes[*a];
        string type;
        int len = 0;
        if (!a->ref.empty() && !a->alt.empty()
	        && a->ref.at(0) == a->alt.at(0)) { // well-behaved indels
            if (a->ref.size() > a->alt.size()) {
                type = "del";
                len = a->ref.size() - a->alt.size();
                // special case
                // a deletion implies we should be ALLELE_NULL on this haplotype
                // until the end of the deletion
                // save the range in a new map which we'll iterate over
                for (auto i : originalIndexes) {
                    // TODO check if it should be len
                    //auto d = (*deletions)[i];
                    //d.push_back(make_pair(0, 0));
                }
            } else if (a->ref.size() < a->alt.size()) {
                len = a->alt.size() - a->ref.size();
                type = "ins";
            }
        } else {
            if (a->ref.size() == a->alt.size()) {
                len = a->ref.size();
                if (a->ref.size() == 1) {
                    type = "snp";
                } else {
                    type = "mnp";
                }
            } else {
                len = abs((int) a->ref.size() - (int) a->alt.size());
                type = "complex";
            }
        }

        if (variants.find(a->position) == variants.end()) {
            Variant newvar(variantFile);
            variants[a->position] = newvar;
        }

        Variant& v = variants[a->position]; // guaranteed to exist

        if (!parseFlag.empty()) {
            v.info[parseFlag].push_back(var.sequenceName + ":" + std::to_string(var.position));
        }
        v.quality = var.quality;
        v.filter = var.filter;
        v.infoOrderedKeys = var.infoOrderedKeys;
        if (v.id.empty()) {
            v.id = var.id + "_" + std::to_string(++varidx);
        }
        //v.format = var.format;
        vector<string> gtonlyformat;
        gtonlyformat.push_back("GT");
        v.format = gtonlyformat;
        v.info["TYPE"].push_back(type);
        v.info["LEN"].push_back(convert(len));
        v.info["INV"].push_back(convert(alleleStuff[*a].in_inv));
        if (hasAf) {
            v.info["AF"].push_back(convert(alleleStuff[*a].freq));
        }
        if (hasAc) {
            v.info["AC"].push_back(convert(alleleStuff[*a].count));
        }
        if (keepInfo) {
            for (const auto&[key, _] : var.info) {
                if (key != "AF" && key != "AC" && key != "TYPE" && key != "LEN") { // don't clobber previous
                    v.info[key].push_back(alleleStuff[*a].info[key]);
                }
            }
        }

        // now, keep all the other infos if we are asked to

        v.sequenceName = var.sequenceName;
        v.position = a->position; // ... by definition, this should be == if the variant was found
        if (v.ref.size() < a->ref.size()) {
            for (auto& va : v.alt) {
                va += a->ref.substr(v.ref.size());
            }
            v.ref = a->ref;
        }
        v.alt.push_back(a->alt);

        int alleleIndex = v.alt.size();
        for (const auto& originalIndex : originalIndexes) {
            unpackedAlleleIndexes[originalIndex][v.position] = alleleIndex;
            //unpackedAlleleInversions[*i] = v.inv
        }
        // add null allele
        unpackedAlleleIndexes[ALLELE_NULL][v.position] = ALLELE_NULL;

    }

    // handle deletions. If ref length is larger than the WF matched
    // allele length make this a missing genotype for all individual
    // SNP/MNP calls that match the allele index and fall inside the
    // deletion.
    //
    // The idea is that when a deletion exists for a sample there is
    // no way a SNP/MNP gets called in that sample.
    for (auto a: alleles) {
        int len = 0;
        if (a.ref.size() && a.alt.size() && a.ref.at(0) == a.alt.at(0)
            && a.ref.size() > a.alt.size()) {
            len = a.ref.size() - a.alt.size();
        } else {
            continue;
        }
        assert(len > 0); // make sure we have a deletion
        // nullify all the variants inside of the deletion range by
        // walking all variants and checking the allele index
        // number. Note that this version relies on a sorted map of
        // variants[pos]. By default, a Map in C++ is sorted in
        // increasing order based on its key.
        vector<int>& originalIndexes = variantAlleleIndexes[a];
        auto begin = variants.upper_bound(a.position);
        auto end = variants.upper_bound(a.position + a.ref.size());
        for (auto i : originalIndexes) {
            for (auto x = begin; x != end; ++x) {
                unpackedAlleleIndexes[i][x->second.position] = ALLELE_NULL;
            }
        }
    }

    // genotypes
    for (auto& sampleName : var.sampleNames) {
        auto samplesIt = var.samples.find(sampleName);
        if (samplesIt == var.samples.end()) {
            continue;
        }
        map<string, vector<string> >& sample = samplesIt->second;
        if (sample.find("GT") == sample.end()) {
            continue;
        }
        string& genotype = sample["GT"].front();
        vector<string> genotypeStrs = split(genotype, "|/");
        vector<int> genotypeIndexes;
        for (const auto& genotypeStr : genotypeStrs) {
            int i;
            if (!convert(genotypeStr, i)) {
                genotypeIndexes.push_back(ALLELE_NULL);
            } else {
                genotypeIndexes.push_back(i);
            }
        }
        map<long unsigned int, vector<int> > positionIndexes;
        for (const auto oldIndex : genotypeIndexes) {
            for (const auto& v : variants) {
                const long unsigned int& p = v.first;
                if (oldIndex == 0) { // reference
                    positionIndexes[p].push_back(0);
                } else {
                    positionIndexes[p].push_back(unpackedAlleleIndexes[oldIndex][p]);
                }
            }
        }
        for (auto& v : variants) {
            Variant& variant = v.second;
            vector<int>& gtints = positionIndexes[v.first];
            vector<string> gtstrs;
            for (const auto i : gtints) {
                if (i != ALLELE_NULL) {
                    gtstrs.push_back(convert(i));
                } else {
                    gtstrs.push_back(".");
                }
            }
            string genotype = join(gtstrs, "|");
            // if we are keeping the geno info, pull it over here
            if (keepGeno) {
                variant.format = var.format;
                variant.samples[sampleName] = var.samples[sampleName];
            }
            // note that this will replace the old geno, but otherwise it is the same
            variant.samples[sampleName]["GT"].clear();
            variant.samples[sampleName]["GT"].push_back(genotype);
        }
    }
    for (auto v: variants) {
        cout << v.second << endl;
    }
}


} // namespace
