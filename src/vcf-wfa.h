/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2023 Erik Garrison
    Copyright © 2020-2023 Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#pragma once

#include <string>
#include <vector>
#include <wavefront/wfa.hpp>
#include "rkmh.hpp"

namespace vcflib {

struct WfaThreadCache {
    wavefront_aligner_t* aligner_high = nullptr;
    wavefront_aligner_t* aligner_ultralow = nullptr;
    int cached_threads = 0;

    std::string last_ref;
    int last_inv_kmer = -1;
    int last_inv_min = -1;
    std::vector<rkmh::hash_t> ref_sketch_fwd;
    std::vector<rkmh::hash_t> ref_sketch_rev;

    ~WfaThreadCache() {
        if (aligner_high) wavefront_aligner_delete(aligner_high);
        if (aligner_ultralow) wavefront_aligner_delete(aligner_ultralow);
    }
};

class WfaVariant : public Variant
{

public:
    WfaVariant(VariantCallFile& v) : Variant(v)
      { };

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
