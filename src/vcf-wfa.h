/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2023 Erik Garrison
    Copyright © 2020-2023 Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#pragma once

#include <string>
#include <vector>
#include <cstdint>
#include <sys/types.h>
#include <wavefront/wfa.hpp>
#include "hirschberg-affine2p.hpp"

namespace vcflib {

struct RefAnchorEntry {
    uint64_t key = 0;
    int32_t pos = -1; // -1 = empty, -2 = duplicate, >= 0 = unique 0-based position in REF
};

struct AnchorHit {
    uint64_t key;
    uint32_t rpos;
    uint32_t apos;
};

struct RefAnchorIndex {
    std::string ref_key;
    std::vector<RefAnchorEntry> table;
    uint64_t mask = 0;
    std::vector<AnchorHit> hits;
    std::vector<uint32_t> tails;
    std::vector<size_t> tail_idx;
    std::vector<ssize_t> prev;
    std::vector<size_t> chain;

    void clear() {
        ref_key.clear();
        table.clear();
        table.shrink_to_fit();
        mask = 0;
        hits.clear();
        hits.shrink_to_fit();
        tails.clear();
        tails.shrink_to_fit();
        tail_idx.clear();
        tail_idx.shrink_to_fit();
        prev.clear();
        prev.shrink_to_fit();
        chain.clear();
        chain.shrink_to_fit();
    }
};

struct WfaThreadCache {
    wavefront_aligner_t* aligner_high = nullptr;
    wavefront_aligner_t* aligner_ultralow = nullptr;
    int cached_threads = -1;

    std::string last_ref;
    int last_inv_kmer = -1;
    int last_inv_min = -1;
    std::vector<uint32_t> ref_sketch_fwd;
    std::vector<uint32_t> ref_sketch_rev;

    RefAnchorIndex anchor_index;
    HirschbergWorkspace hb_ws;

    ~WfaThreadCache() {
        if (aligner_high) wavefront_aligner_delete(aligner_high);
        if (aligner_ultralow) wavefront_aligner_delete(aligner_ultralow);
    }
};

struct WfaSharedRefContext {
    std::vector<uint32_t> local_sketch_fwd;
    std::vector<uint32_t> local_sketch_rev;
    const std::vector<uint32_t>* ref_sketch_fwd_ptr = nullptr;
    const std::vector<uint32_t>* ref_sketch_rev_ptr = nullptr;
    HirschbergPenalties hb_pen;
    bool need_anchor_index = false;
    RefAnchorIndex local_anchor_table;
    const RefAnchorIndex* anchor_table_ptr = nullptr;

    void clear() {
        local_sketch_fwd.clear();
        local_sketch_fwd.shrink_to_fit();
        local_sketch_rev.clear();
        local_sketch_rev.shrink_to_fit();
        ref_sketch_fwd_ptr = nullptr;
        ref_sketch_rev_ptr = nullptr;
        need_anchor_index = false;
        local_anchor_table.clear();
        anchor_table_ptr = nullptr;
    }
};

class WfaVariant : public Variant
{

public:
    WfaVariant(VariantCallFile& v) : Variant(v)
      { };

    void prepare_wfa_ref_context(
           wavefront_aligner_attr_t* wfaParams,
           int invKmerLen,
           int invMinLen,
           WfaThreadCache* cache_for_reuse,
           WfaSharedRefContext& ctx) const;

    bool wfa_align_single_alt(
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
           bool& out_is_inv) const;

    map<string, pair<vector<VariantAllele>,bool> > wfa_parsedAlternates(
           bool includePreviousBaseForIndels = false,
           bool useMNPs = false,
           bool useEntropy = false,
           string flankingRefLeft = "",
           string flankingRefRight = "",
           wavefront_aligner_attr_t* wfaParams = NULL,
           int invKmerLen = 17,
           int invMinLen = 1000,
           int threads = 1,
           bool debug = false,
           WfaThreadCache* cache = nullptr);
};

}
