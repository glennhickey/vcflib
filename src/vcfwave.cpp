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
#include "convert.h"
#include "split.h"
#include "progress.h"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <sstream>
#include <string>
#include <string_view>
#include <sys/stat.h>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <getopt.h>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace std;
using namespace vcflib;
using namespace vcflib::fastio;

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
                {nullptr, 0, nullptr, 0}
            };
        /* getopt_long stores the option index here. */
        int option_index = 0;

        c = getopt_long (argc, argv, "nqdhkt:w:L:p:K:I:f:",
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
    FILE* raw_fp = nullptr;
    gzFile gz_fp = nullptr;
    bool close_raw = false;

    if (optind < argc) {
        const char* filename = argv[optind];
        struct stat st;
        if (stat(filename, &st) == 0) file_size = st.st_size;
        if (is_gzip_file(filename)) {
            gz_fp = gzopen(filename, "rb");
            if (!gz_fp) return 1;
            gzbuffer(gz_fp, IO_BUF_SIZE);
        } else {
            raw_fp = std::fopen(filename, "rb");
            if (!raw_fp) return 1;
            close_raw = true;
        }
    } else {
        raw_fp = stdin;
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

    LineReader reader(raw_fp, gz_fp);
    BufferedWriter writer(stdout);

    auto emit_wave_headers = [&]() {
        writer.write("##INFO=<ID=TYPE,Number=A,Type=String,Description=\"The type of allele, either snp, mnp, ins, del, or complex.\">\n");
        writer.write("##INFO=<ID=LEN,Number=A,Type=Integer,Description=\"allele length\">\n");
        writer.write("##INFO=<ID=");
        writer.write(parseFlag);
        writer.write(",Number=1,Type=String,Description=\"Decomposed from a complex record using vcflib vcfwave and alignment with WFA2-lib.\">\n");
        writer.write("##INFO=<ID=INV,Number=0,Type=Flag,Description=\"Inversion detected\">\n");
    };

    std::string line;
    std::vector<std::string> sampleNames;
    bool header_done = false;
    bool has_first_data_line = false;

    while (reader.next_line(line)) {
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
                writer.write(line);
                writer.put_char('\n');
                header_done = true;
                break;
            }
            writer.write(line);
            writer.put_char('\n');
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
    writer.flush();

    double amount = 0.0, prev_amount = 0.0;
    uint64_t start = get_timestamp();

    if (!quiet)
        cerr << "vcfwave " << VCFLIB_VERSION << " processing..." << endl;

    const int nthreads = max(1, thread_count);
    std::vector<WfaThreadCache> thread_caches(static_cast<size_t>(nthreads));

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

    auto process_line = [&](const std::string& raw_line, std::string& out, WfaThreadCache* cache, FILE* direct_stream) {
        out.clear();
        WfaVariant var(variantFile);
        std::vector<int> flat_gts;
        std::vector<uint32_t> sample_offsets;
        parse_decomposed_record(raw_line, var, sampleNames.size(), flat_gts, sample_offsets);

        map<string, pair<vector<VariantAllele>, bool> > varAlleles =
           var.wfa_parsedAlternates(includePreviousBaseForIndels, useMNPs,
                                false, // bool useEntropy = false,
                                "",    // string flankingRefLeft = "",
                                "",    // string flankingRefRight = "",
                                &wfa_params,
                                inv_sketch_kmer,
                                min_inv_len,
                                wfa_thread_count, // cores per WFA alignment (-w); parallelism is mainly across records
                                debug,
                                cache);

        enum TrackType : uint8_t { TT_SNP = 0, TT_MNP = 1, TT_INS = 2, TT_DEL = 3 };
        struct trackinfo {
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

        auto ac_it = var.info.find("AC");
        auto af_it = var.info.find("AF");
        auto at_it = var.info.find("AT");
        auto an_it = var.info.find("AN");
        const std::string* at_ref_ptr = (at_it != var.info.end() && !at_it->second.empty()) ? &at_it->second.at(0) : nullptr;

        // O(1) lookup of alt0 -> first index in var.alt
        std::unordered_map<std::string_view, size_t> alt_to_idx;
        alt_to_idx.reserve(var.alt.size() * 2 + 1);
        for (size_t i = 0; i < var.alt.size(); ++i) {
            alt_to_idx.emplace(std::string_view(var.alt[i]), i);
        }

        // Preserve exact unique iteration order: varAlleles is sorted by alt0,
        // and within each alt0 sort & deduplicate by (to_string(wfpos) + ":" + ref + "/" + aligned)
        struct LocalEntry {
            string wfkey;
            string ref1, algn;
            size_t pos1 = 0;
        };
        std::vector<LocalEntry> local_entries;
        std::map<TrackKey, trackinfo, TrackKeyLess> track_variants;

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
                    if (ac_it != var.info.end() && ac_it->second.size() > static_cast<size_t>(alt_index)) {
                        AC = stoi(ac_it->second.at(alt_index));
                    }
                    if (af_it != var.info.end() && af_it->second.size() > static_cast<size_t>(alt_index)) {
                        AF = stod(af_it->second.at(alt_index));
                    }
                    if (at_it != var.info.end() && at_it->second.size() > static_cast<size_t>(alt_index + 1)) {
                        at_alt_ptr = &at_it->second.at(alt_index + 1);
                    }
                    if (an_it != var.info.end() && an_it->second.size() > static_cast<size_t>(alt_index)) {
                        AN = stoi(an_it->second.at(alt_index));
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
                    continue; // duplicate within the same alt0: all fields are identical, keep last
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
                    trackinfo ti;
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

        // Classify surviving variants and collect SNPs/MNPs + DELs for O(V log V) deletion nullification
        std::vector<std::pair<uint32_t, trackinfo*>> snps_by_pos;
        std::vector<trackinfo*> dels;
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

        std::vector<std::vector<uint32_t>> haps_for_alt;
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

            for (trackinfo* dv : dels) {
                const auto& del_haps = haps_for_alt[dv->altidx + 1];
                if (del_haps.empty()) continue;
                const uint32_t del_start_pos = static_cast<uint32_t>(dv->pos1 + dv->algn.length());
                const uint32_t del_end_pos = del_start_pos + static_cast<uint32_t>(dv->size);
                const uint32_t search_start = (del_start_pos > max_mnp_len) ? (del_start_pos - max_mnp_len) : 0;
                auto it = std::lower_bound(
                    snps_by_pos.begin(), snps_by_pos.end(), search_start,
                    [](const std::pair<uint32_t, trackinfo*>& p, uint32_t val) { return p.first < val; });
                for (; it != snps_by_pos.end() && it->first < del_end_pos; ++it) {
                    trackinfo* var2 = it->second;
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

        // Format QUAL once per input record matching out.precision(2)
        std::string qual_str;
        {
            std::ostringstream qoss;
            qoss.precision(2);
            qoss << var.quality;
            qual_str = qoss.str();
        }

        const std::string& seq_out = var.sequenceName.empty() ? std::string(".") : var.sequenceName;
        const std::string& filt_out = var.filter.empty() ? std::string(".") : var.filter;
        const std::string origin_str = seq_out + ":" + to_string(var.position);

        std::vector<InfoSlot> info_plan;
        build_info_plan(var, parseFlag, info_plan);
        std::string base_gt;
        std::vector<uint32_t> hap_char_off;
        if (!track_variants.empty()) {
            build_base_gt_template(flat_gts, sample_offsets, base_gt, hap_char_off);
        }
        std::string cached_gt_alt1;
        if (var.alt.size() == 1 && !track_variants.empty()) {
            cached_gt_alt1 = base_gt;
            for (size_t h = 0; h < flat_gts.size(); ++h) {
                if (flat_gts[h] == 1) cached_gt_alt1[hap_char_off[h]] = '1';
            }
        }

        static constexpr const char* TYPE_NAMES[4] = {"snp", "mnp", "ins", "del"};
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
                        emit_sep(); out.append("TYPE="); out.append(TYPE_NAMES[v.type_code]);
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
                std::fwrite(out.data(), 1, out.size(), direct_stream);
                out.clear();
            }
        }
        if (direct_stream && !out.empty()) {
            std::fwrite(out.data(), 1, out.size(), direct_stream);
            out.clear();
        }
    };

    // ---- Record-level sliding-window parallel driver ----
    // Pass-through records skip Variant::parse/operator<< completely. Non-trivial records
    // are collected into a sliding window, sorted longest-first (LPT) so tail alleles
    // start immediately without stalling on small 8*N barriers, decomposed using per-thread
    // cached WfaThreadCache aligners/sketches, and emitted in exact input order.
    const size_t target_decomposed = static_cast<size_t>(max(64, nthreads * 16));
    const size_t max_window_lines = 4096;
    const size_t max_window_bytes = 16ULL * 1024ULL * 1024ULL;

    struct WindowLine {
        std::string raw;
        int task_idx = -1; // -1 = pass-through
    };
    struct WorkTask {
        size_t line_idx;
        size_t work_est;
    };

    bool eof = false;
    while (!eof) {
        std::vector<WindowLine> window;
        std::vector<WorkTask> tasks;
        window.reserve(256);
        size_t window_bytes = 0;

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
            size_t n_alts = 0;
            const char* ap = t3 + 1;
            while (ap <= t4) {
                const char* comma = find_byte(ap, t4, ',');
                size_t alen = static_cast<size_t>(comma - ap);
                if (alen > max_alt_len) max_alt_len = alen;
                ++n_alts;
                if (comma == t4) break;
                ap = comma + 1;
            }
            bool pass_through =
                (maxLength && max_alt_len > static_cast<size_t>(maxLength)) ||
                max_alt_len == 1 ||
                (n_alts == 1 && (ref_len == 1 || (maxLength && ref_len > static_cast<size_t>(maxLength))));
            if (!pass_through) {
                window[idx].task_idx = static_cast<int>(tasks.size());
                tasks.push_back(WorkTask{idx, ref_len * max_alt_len});
            }
        };

        if (nthreads == 1) {
            while (window.empty()) {
                std::string next;
                if (!reader.next_line(next)) {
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
                writer.flush();
                std::string single_out;
                try {
                    process_line(window[0].raw, single_out, &thread_caches[0], stdout);
                } catch (const std::exception& e) {
                    cerr << "vcfwave: error decomposing record: " << e.what() << endl;
                    return 1;
                }
            } else {
                writer.write(window[0].raw);
                writer.put_char('\n');
            }
        } else {
            if (!window.empty()) classify_line(0);

            while (tasks.size() < target_decomposed && window.size() < max_window_lines && window_bytes < max_window_bytes) {
                std::string next;
                if (!reader.next_line(next)) {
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
                // Longest-processing-time-first order for dynamic scheduling
                std::vector<size_t> order(tasks.size());
                for (size_t i = 0; i < tasks.size(); ++i) order[i] = i;
                std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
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
            }

            for (size_t i = 0; i < window.size(); ++i) {
                int ti = window[i].task_idx;
                if (ti >= 0) {
                    if (!task_errors[ti].empty()) {
                        cerr << "vcfwave: error decomposing record: " << task_errors[ti] << endl;
                        return 1;
                    }
                    writer.write(task_outputs[ti]);
                } else {
                    writer.write(window[i].raw);
                    writer.put_char('\n');
                }
            }
        }

        if (!quiet && file_size > 0) {
            off_t pos = reader.approx_pos();
            if (pos >= 0) {
                amount = static_cast<double>(pos) / static_cast<double>(file_size);
                if (amount > prev_amount + 0.003) {
                    prev_amount = amount;
                    print_progress(amount * 100, start);
                }
            }
        }
    }

    writer.flush();
    if (gz_fp) gzclose(gz_fp);
    if (close_raw && raw_fp) std::fclose(raw_fp);

    if (!quiet) cerr << endl;

    return 0;
}
