/*
    vcflib C++ library for parsing and manipulating VCF files

    Copyright © 2010-2020 Erik Garrison
    Copyright © 2020      Pjotr Prins

    This software is published under the MIT License. See the LICENSE file.
*/

#include "vcf-fast-io.hpp"

#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <string>
#include <string_view>
#include <vector>

using namespace std;
using namespace vcflib::fastio;

namespace {

inline bool is_target_info_header(std::string_view line) {
    return line.rfind("##INFO=<ID=AC,", 0) == 0 ||
           line.rfind("##INFO=<ID=AF,", 0) == 0 ||
           line.rfind("##INFO=<ID=NS,", 0) == 0 ||
           line.rfind("##INFO=<ID=AN,", 0) == 0;
}

inline void emit_fixup_info_headers(BufferedWriter& w) {
    static constexpr std::string_view kInfoHeaders =
        "##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Total number of alternate alleles in called genotypes\">\n"
        "##INFO=<ID=AF,Number=A,Type=Float,Description=\"Estimated allele frequency in the range (0,1]\">\n"
        "##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">\n"
        "##INFO=<ID=AN,Number=1,Type=Integer,Description=\"Total number of alleles in called genotypes\">\n";
    w.write(kInfoHeaders);
}


inline void write_ac_value(BufferedWriter& w, const std::vector<uint64_t>& ac, int n_alts) {
    w.write("AC=");
    for (int i = 0; i < n_alts; ++i) {
        if (i > 0) w.put_char(',');
        w.write_uint(ac[i]);
    }
}

inline void write_af_value(BufferedWriter& w, const std::vector<uint64_t>& ac, int n_alts, uint64_t an) {
    w.write("AF=");
    char fbuf[32];
    for (int i = 0; i < n_alts; ++i) {
        if (i > 0) w.put_char(',');
        if (an == 0 || ac[i] == 0) {
            w.put_char('0');
        } else {
            double faf = static_cast<double>(ac[i]) / static_cast<double>(an);
            int n = std::snprintf(fbuf, sizeof(fbuf), "%.6g", faf);
            if (n > 0) w.write(fbuf, static_cast<size_t>(n));
        }
    }
}

inline void write_an_value(BufferedWriter& w, uint64_t an) {
    w.write("AN=");
    w.write_uint(an);
}

inline void write_ns_value(BufferedWriter& w, uint64_t ns) {
    w.write("NS=");
    w.write_uint(ns);
}

} // namespace

int main(int argc, char** argv) {

  if (argc == 1 || ((argc > 1) && std::strcmp(argv[1], "-h") == 0) ||
      ((argc > 1) && std::strcmp(argv[1], "--help") == 0)) {
    cerr << "usage: " << argv[0] << " <vcf file>" << endl << endl
         << "Generates a VCF stream where AC and NS have been generated for each record using sample genotypes" << endl << endl;
      cerr << R"(

Count the allele frequencies across alleles present in each record in the VCF file. (Similar to vcftools --freq.)

Uses genotypes from the VCF file to correct AC (alternate allele count), AF
(alternate allele frequency), NS (number of called), in the VCF records.  For
example:

    % vcfkeepsamples file.vcf NA12878 | vcffixup - | vcffilter -f "AC > 0"

Would downsample file.vcf to only NA12878, removing sites for which the sample
was not called as polymorphic.
)";

    cerr << endl << "Type: transformation" << endl << endl;
        return 1;
    }

    FILE* raw_fp = nullptr;
    gzFile gz_fp = nullptr;
    bool close_raw = false;

    if (std::strcmp(argv[1], "-") == 0) {
        raw_fp = stdin;
    } else {
        const char* filename = argv[1];
        if (is_gzip_file(filename)) {
            gz_fp = gzopen(filename, "rb");
            if (!gz_fp) {
                cerr << "vcffixup: could not open " << filename << endl;
                return 1;
            }
            gzbuffer(gz_fp, IO_BUF_SIZE);
        } else {
            raw_fp = std::fopen(filename, "rb");
            if (!raw_fp) {
                cerr << "vcffixup: could not open " << filename << endl;
                return 1;
            }
            close_raw = true;
        }
    }

    LineReader reader(raw_fp, gz_fp);
    BufferedWriter writer(stdout);

    std::string line;
    bool header_emitted = false;
    bool saw_chrom_header = false;

    std::string cached_fmt;
    int cached_gt_idx = -1;
    std::vector<uint64_t> ac;

    while (reader.next_line(line)) {
        if (line.empty()) continue;

        if (!header_emitted) {
            if (line[0] == '#') {
                if (line.rfind("#CHROM", 0) == 0) {
                    emit_fixup_info_headers(writer);
                    writer.write(line);
                    writer.put_char('\n');
                    header_emitted = true;
                    saw_chrom_header = true;
                    continue;
                }
                if (!is_target_info_header(line)) {
                    writer.write(line);
                    writer.put_char('\n');
                }
                continue;
            } else {
                // Header ended without #CHROM (malformed/headerless fallback)
                emit_fixup_info_headers(writer);
                header_emitted = true;
            }
        }

        const char* base = line.data();
        const char* end = base + line.size();

        // Locate the first 9 tabs (columns 0..7 are CHROM..INFO, column 8 is FORMAT)
        const char* tabs[9];
        for (int i = 0; i < 9; ++i) tabs[i] = end;
        const char* cur = base;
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
            return 1;
        }

        // Count ALT alleles from column 4 ([tabs[3]+1, tabs[4]))
        const char* alt_start = tabs[3] + 1;
        const char* alt_end = tabs[4];
        int n_alts = 0;
        if (!(alt_end - alt_start == 1 && alt_start[0] == '.')) {
            n_alts = 1;
            const char* ap = alt_start;
            while (ap < alt_end) {
                const char* comma = find_byte(ap, alt_end, ',');
                if (comma == alt_end) break;
                ++n_alts;
                ap = comma + 1;
            }
        }

        ac.assign(static_cast<size_t>(n_alts), 0);
        uint64_t an = 0;
        uint64_t ns = 0;

        // Parse FORMAT and samples if columns >= 10 (n_tabs >= 9 means at least 1 sample after FORMAT)
        if (n_tabs >= 9) {
            std::string_view fmt(tabs[7] + 1, static_cast<size_t>(tabs[8] - (tabs[7] + 1)));
            int gt_idx = find_gt_index(fmt, cached_fmt, cached_gt_idx);
            if (gt_idx == 0 && fmt.size() == 2) {
                // SIMD + scalar single-pass GT-only loop (no per-sample memchr calls)
                const char* p = tabs[8] + 1;
                if (n_alts >= 1 && GT_BLOCK_SAMPLES > 0) {
                    const size_t stride = GT_BLOCK_SAMPLES * 4;
                    while (p + stride < end) {
                        uint32_t ones = 0;
                        if (!simd_try_gt_01(p, ones)) {
                            // Parse one sample up to '\t' (or end), then re-enter SIMD loop
                            bool is_missing = false, has_digits = false, sample_has_data = false, in_trailing = false;
                            uint64_t val = 0;
                            auto flush_one = [&]() {
                                if (!is_missing && has_digits) {
                                    sample_has_data = true;
                                    ++an;
                                    if (val >= 1 && val <= static_cast<uint64_t>(n_alts)) ++ac[val - 1];
                                }
                                is_missing = false; has_digits = false; val = 0;
                            };
                            while (p < end) {
                                const unsigned char ch = static_cast<unsigned char>(*p++);
                                if (ch == '\t') break;
                                if (!in_trailing) {
                                    if (ch == '|' || ch == '/') flush_one();
                                    else if (ch == ':') { flush_one(); in_trailing = true; }
                                    else if (ch == '.') is_missing = true;
                                    else if (ch >= '0' && ch <= '9') { val = val * 10 + (ch - '0'); has_digits = true; }
                                }
                            }
                            if (!in_trailing) flush_one();
                            if (sample_has_data) ++ns;
                            continue;
                        }
                        an += GT_BLOCK_SAMPLES * 2;
                        ns += GT_BLOCK_SAMPLES;
                        ac[0] += ones;
                        p += stride;
                    }
                }
                bool is_missing = false;
                bool has_digits = false;
                bool sample_has_data = false;
                bool in_trailing = false;
                uint64_t val = 0;
                auto flush_allele = [&]() {
                    if (!is_missing && has_digits) {
                        sample_has_data = true;
                        ++an;
                        if (val >= 1 && val <= static_cast<uint64_t>(n_alts)) {
                            ++ac[val - 1];
                        }
                    }
                    is_missing = false;
                    has_digits = false;
                    val = 0;
                };
                for (; p < end; ++p) {
                    const unsigned char ch = static_cast<unsigned char>(*p);
                    if (ch == '\t') {
                        if (!in_trailing) flush_allele();
                        if (sample_has_data) ++ns;
                        sample_has_data = false;
                        in_trailing = false;
                        is_missing = false;
                        has_digits = false;
                        val = 0;
                    } else if (!in_trailing) {
                        if (ch == '|' || ch == '/') {
                            flush_allele();
                        } else if (ch == ':') {
                            flush_allele();
                            in_trailing = true;
                        } else if (ch == '.') {
                            is_missing = true;
                        } else if (ch >= '0' && ch <= '9') {
                            val = val * 10 + (ch - '0');
                            has_digits = true;
                        }
                    }
                }
                if (!in_trailing) flush_allele();
                if (sample_has_data) ++ns;
            } else if (gt_idx >= 0) {
                const char* sp = tabs[8] + 1;
                while (sp <= end) {
                    const char* s_end = find_byte(sp, end, '\t');

                    // Advance to gt_idx colon-delimited subfield
                    const char* gt_p = sp;
                    bool has_gt = true;
                    for (int k = 0; k < gt_idx; ++k) {
                        const char* c = find_byte(gt_p, s_end, ':');
                        if (c == s_end) {
                            has_gt = false;
                            break;
                        }
                        gt_p = c + 1;
                    }
                    if (has_gt) {
                        const char* gt_end = find_byte(gt_p, s_end, ':');
                        bool sample_has_data = false;
                        const char* p = gt_p;
                        while (p <= gt_end) {
                            // Parse single allele up to '|' or '/' or gt_end
                            bool is_missing = false;
                            bool has_digits = false;
                            uint64_t val = 0;
                            while (p < gt_end && *p != '|' && *p != '/') {
                                unsigned char ch = static_cast<unsigned char>(*p);
                                if (ch == '.') {
                                    is_missing = true;
                                } else if (ch >= '0' && ch <= '9') {
                                    val = val * 10 + (ch - '0');
                                    has_digits = true;
                                }
                                ++p;
                            }
                            if (!is_missing && has_digits) {
                                sample_has_data = true;
                                ++an;
                                if (val >= 1 && val <= static_cast<uint64_t>(n_alts)) {
                                    ++ac[val - 1];
                                }
                            }
                            if (p >= gt_end) break;
                            ++p; // skip '|' or '/'
                        }
                        if (sample_has_data) ++ns;
                    }

                    if (s_end == end) break;
                    sp = s_end + 1;
                }
            }
        }

        // Emit CHROM..FILTER (up to tabs[6])
        writer.write(base, static_cast<size_t>(tabs[6] - base));
        writer.put_char('\t');

        // Emit updated INFO ([tabs[6]+1, tabs[7]))
        const char* info_start = (n_tabs >= 7) ? (tabs[6] + 1) : end;
        const char* info_end = tabs[7];
        bool wrote_ac = false, wrote_af = false, wrote_an = false, wrote_ns = false;
        bool need_semi = false;

        if (!(info_end - info_start == 1 && info_start[0] == '.')) {
            const char* ip = info_start;
            while (ip < info_end) {
                const char* semi = find_byte(ip, info_end, ';');
                std::string_view tok(ip, static_cast<size_t>(semi - ip));
                if (!tok.empty() && tok != ".") {
                    if (tok.rfind("AC=", 0) == 0 || tok == "AC") {
                        if (!wrote_ac) {
                            if (need_semi) writer.put_char(';');
                            if (n_alts > 0) {
                                write_ac_value(writer, ac, n_alts);
                                need_semi = true;
                            }
                            wrote_ac = true;
                        }
                    } else if (tok.rfind("AF=", 0) == 0 || tok == "AF") {
                        if (!wrote_af) {
                            if (need_semi) writer.put_char(';');
                            if (n_alts > 0) {
                                write_af_value(writer, ac, n_alts, an);
                                need_semi = true;
                            }
                            wrote_af = true;
                        }
                    } else if (tok.rfind("AN=", 0) == 0 || tok == "AN") {
                        if (!wrote_an) {
                            if (need_semi) writer.put_char(';');
                            write_an_value(writer, an);
                            need_semi = true;
                            wrote_an = true;
                        }
                    } else if (tok.rfind("NS=", 0) == 0 || tok == "NS") {
                        if (!wrote_ns) {
                            if (need_semi) writer.put_char(';');
                            write_ns_value(writer, ns);
                            need_semi = true;
                            wrote_ns = true;
                        }
                    } else {
                        if (need_semi) writer.put_char(';');
                        writer.write(tok);
                        need_semi = true;
                    }
                }
                if (semi == info_end) break;
                ip = semi + 1;
            }
        }

        // Append any missing target tags in alphabetical order: AC, AF, AN, NS
        if (!wrote_ac && n_alts > 0) {
            if (need_semi) writer.put_char(';');
            write_ac_value(writer, ac, n_alts);
            need_semi = true;
        }
        if (!wrote_af && n_alts > 0) {
            if (need_semi) writer.put_char(';');
            write_af_value(writer, ac, n_alts, an);
            need_semi = true;
        }
        if (!wrote_an) {
            if (need_semi) writer.put_char(';');
            write_an_value(writer, an);
            need_semi = true;
        }
        if (!wrote_ns) {
            if (need_semi) writer.put_char(';');
            write_ns_value(writer, ns);
            need_semi = true;
        }

        // Emit FORMAT + SAMPLES ([tabs[7], end)) verbatim
        if (tabs[7] < end) {
            writer.write(tabs[7], static_cast<size_t>(end - tabs[7]));
        }
        writer.put_char('\n');
    }

    if (!header_emitted && !saw_chrom_header) {
        emit_fixup_info_headers(writer);
    }
    writer.flush();

    if (gz_fp) gzclose(gz_fp);
    if (close_raw && raw_fp) std::fclose(raw_fp);

    return 0;
}
