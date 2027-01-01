#pragma once

#include <htslib/bgzf.h>

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <string_view>
#include <sys/types.h>
#include <unistd.h>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace vcflib::bcfio {

inline constexpr size_t BCF_IO_BUF_SIZE = 256 * 1024;
inline constexpr size_t BCF_FIXED_SHARED_LEN = 24;
inline constexpr uint8_t BCF_STR_MISSING = 0x07;
inline constexpr uint32_t BCF_FLOAT_MISSING_BITS = 0x7f800001u;

inline constexpr int8_t BCF_INT8_MISSING = -128;
inline constexpr int8_t BCF_INT8_VECTOR_END = -127;
inline constexpr int16_t BCF_INT16_MISSING = -32768;
inline constexpr int16_t BCF_INT16_VECTOR_END = -32767;
inline constexpr int32_t BCF_INT32_MISSING = std::numeric_limits<int32_t>::min();
inline constexpr int32_t BCF_INT32_VECTOR_END = std::numeric_limits<int32_t>::min() + 1;

enum class OutFormat : uint8_t {
    VcfPlain,
    VcfBgzf,
    BcfBgzf,
    BcfUncompressed,
};

inline bool ends_with(std::string_view s, std::string_view suffix) noexcept {
    return s.size() >= suffix.size() &&
           s.compare(s.size() - suffix.size(), suffix.size(), suffix) == 0;
}

inline bool parse_output_spec(const char* opt_O,
                              const char* out_path,
                              bool input_is_bcf,
                              OutFormat& fmt,
                              int& level,
                              std::string& err) {
    level = 4;
    if (opt_O != nullptr && opt_O[0] != '\0') {
        std::string_view spec(opt_O);
        if (spec == "v") {
            fmt = OutFormat::VcfPlain;
        } else if (spec == "u") {
            fmt = OutFormat::BcfUncompressed;
            level = 0;
        } else if (spec[0] == 'z' && (spec.size() == 1 || (spec.size() == 2 && spec[1] >= '0' && spec[1] <= '9'))) {
            fmt = OutFormat::VcfBgzf;
            if (spec.size() == 2) level = spec[1] - '0';
        } else if (spec[0] == 'b' && (spec.size() == 1 || (spec.size() == 2 && spec[1] >= '0' && spec[1] <= '9'))) {
            fmt = OutFormat::BcfBgzf;
            if (spec.size() == 2) level = spec[1] - '0';
        } else {
            err = "invalid output type '" + std::string(spec) + "': expected v, z[0-9], b[0-9], or u";
            return false;
        }
    } else if (out_path != nullptr && std::strcmp(out_path, "-") != 0) {
        std::string_view path_sv(out_path);
        if (ends_with(path_sv, ".bcf")) {
            fmt = OutFormat::BcfBgzf;
        } else if (ends_with(path_sv, ".gz") || ends_with(path_sv, ".bgz")) {
            fmt = OutFormat::VcfBgzf;
        } else if (ends_with(path_sv, ".vcf")) {
            fmt = OutFormat::VcfPlain;
        } else {
            fmt = input_is_bcf ? OutFormat::BcfBgzf : OutFormat::VcfPlain;
        }
    } else {
        fmt = input_is_bcf ? OutFormat::BcfBgzf : OutFormat::VcfPlain;
    }

    const bool out_is_bcf = (fmt == OutFormat::BcfBgzf || fmt == OutFormat::BcfUncompressed);
    if (!input_is_bcf && out_is_bcf) {
        err = "cannot write BCF output from VCF input; convert input to BCF or use -Ov/-Oz";
        return false;
    }
    if (input_is_bcf && !out_is_bcf) {
        err = "cannot write VCF output from BCF input; convert input to VCF or use -Ob/-Ou";
        return false;
    }
    return true;
}

// Unified auto-detecting buffered reader over htslib BGZF (handles plain VCF, .vcf.gz,
// .bcf -Ob, level-0 BGZF -Ou, and raw un-framed BCFv2).
class BgzfInputStream {
public:
    BgzfInputStream() = default;
    ~BgzfInputStream() { close(); }

    BgzfInputStream(const BgzfInputStream&) = delete;
    BgzfInputStream& operator=(const BgzfInputStream&) = delete;

    bool open(const char* path, int io_threads, std::string& err) {
        close();
        if (path == nullptr || std::strcmp(path, "-") == 0) {
            fp_ = bgzf_dopen(STDIN_FILENO, "r");
        } else {
            fp_ = bgzf_open(path, "r");
        }
        if (!fp_) {
            err = std::string("failed to open input ") + (path ? path : "stdin") + ": " + std::strerror(errno);
            return false;
        }
        if (io_threads > 1) {
            bgzf_mt(fp_, io_threads, 256);
        }
        buf_.resize(BCF_IO_BUF_SIZE);
        pos_ = 0;
        len_ = 0;
        eof_ = false;
        err_flag_ = false;
        raw_bytes_read_ = 0;
        return true;
    }

    void close() {
        if (fp_) {
            bgzf_close(fp_);
            fp_ = nullptr;
        }
    }

    bool peek_is_bcf(bool& is_bcf, std::string& err) {
        while (len_ - pos_ < 5 && !eof_) {
            if (pos_ > 0) {
                const size_t rem = len_ - pos_;
                if (rem > 0) std::memmove(buf_.data(), buf_.data() + pos_, rem);
                pos_ = 0;
                len_ = rem;
            }
            if (len_ == buf_.size()) break;
            const ssize_t n = bgzf_read(fp_, buf_.data() + len_, buf_.size() - len_);
            if (n < 0) {
                err_flag_ = true;
                eof_ = true;
                err = "failed reading input stream header";
                return false;
            }
            if (n == 0) {
                eof_ = true;
                break;
            }
            len_ += static_cast<size_t>(n);
            raw_bytes_read_ += static_cast<off_t>(n);
        }
        const size_t avail = len_ - pos_;
        if (avail >= 3 && std::memcmp(buf_.data() + pos_, "BCF", 3) == 0) {
            if (avail < 5) {
                err = "truncated BCF header";
                return false;
            }
            const uint8_t major = buf_[pos_ + 3];
            const uint8_t minor = buf_[pos_ + 4];
            if (major != 2 || (minor != 1 && minor != 2)) {
                err = "unsupported BCF version " + std::to_string(major) + "." + std::to_string(minor) +
                      "; only BCF 2.1 and 2.2 are supported";
                return false;
            }
            is_bcf = true;
            return true;
        }
        is_bcf = false;
        return true;
    }

    bool next_line(std::string& line) {
        line.clear();
        while (true) {
            if (pos_ < len_) {
                const uint8_t* cur = buf_.data() + pos_;
                const size_t avail = len_ - pos_;
                const void* nl_ptr = std::memchr(cur, '\n', avail);
                if (nl_ptr != nullptr) {
                    const size_t chunk_len = static_cast<size_t>(static_cast<const uint8_t*>(nl_ptr) - cur);
                    line.append(reinterpret_cast<const char*>(cur), chunk_len);
                    pos_ += chunk_len + 1;
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    return true;
                }
                line.append(reinterpret_cast<const char*>(cur), avail);
                pos_ = len_;
            }
            if (eof_) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
            fill();
        }
    }

    bool read_exact(void* dst, size_t n) {
        uint8_t* out = static_cast<uint8_t*>(dst);
        size_t rem = n;
        while (rem > 0) {
            const size_t avail = len_ - pos_;
            if (avail > 0) {
                const size_t take = std::min(avail, rem);
                std::memcpy(out, buf_.data() + pos_, take);
                pos_ += take;
                out += take;
                rem -= take;
                continue;
            }
            if (eof_) return false;
            if (rem >= buf_.size() / 2) {
                const ssize_t got = bgzf_read(fp_, out, rem);
                if (got <= 0) {
                    if (got < 0) err_flag_ = true;
                    eof_ = true;
                    return false;
                }
                out += static_cast<size_t>(got);
                rem -= static_cast<size_t>(got);
                raw_bytes_read_ += static_cast<off_t>(got);
            } else {
                if (!fill()) return false;
            }
        }
        return true;
    }

    // Returns 1 on record read, 0 on clean EOF, -1 on error/truncation.
    int next_bcf_record(std::vector<uint8_t>& raw_rec, uint32_t& l_shared, uint32_t& l_indiv) {
        if (pos_ == len_) {
            if (eof_) return err_flag_ ? -1 : 0;
            if (!fill()) return err_flag_ ? -1 : 0;
        }
        uint8_t hdr8[8];
        if (!read_exact(hdr8, 8)) return -1;
        std::memcpy(&l_shared, hdr8, 4);
        std::memcpy(&l_indiv, hdr8 + 4, 4);
        if (l_shared < BCF_FIXED_SHARED_LEN) return -1;
        const size_t payload_len = static_cast<size_t>(l_shared) + static_cast<size_t>(l_indiv);
        if (payload_len < l_shared || payload_len > std::numeric_limits<size_t>::max() - 8) return -1;
        raw_rec.resize(8 + payload_len);
        std::memcpy(raw_rec.data(), hdr8, 8);
        if (payload_len > 0 && !read_exact(raw_rec.data() + 8, payload_len)) return -1;
        return 1;
    }

    bool had_error() const noexcept { return err_flag_; }

    off_t approx_pos() const noexcept {
        if (!fp_) return 0;
        if (fp_->is_compressed) return static_cast<off_t>(fp_->block_address);
        return raw_bytes_read_ - static_cast<off_t>(len_ - pos_);
    }

private:
    bool fill() {
        const ssize_t n = bgzf_read(fp_, buf_.data(), buf_.size());
        if (n < 0) {
            err_flag_ = true;
            eof_ = true;
            pos_ = len_ = 0;
            return false;
        }
        if (n == 0) {
            eof_ = true;
            pos_ = len_ = 0;
            return false;
        }
        pos_ = 0;
        len_ = static_cast<size_t>(n);
        raw_bytes_read_ += static_cast<off_t>(n);
        return true;
    }

    BGZF* fp_ = nullptr;
    std::vector<uint8_t> buf_;
    size_t pos_ = 0;
    size_t len_ = 0;
    bool eof_ = false;
    bool err_flag_ = false;
    off_t raw_bytes_read_ = 0;
};

// Buffered output writer supporting plain VCF, BGZF VCF (-Oz), BGZF BCF2 (-Ob),
// and level-0 BGZF BCF2 (-Ou, matching bcftools view -Ou).
class BgzfOutputStream {
public:
    BgzfOutputStream() = default;
    ~BgzfOutputStream() {
        std::string ignored;
        close(ignored);
    }

    BgzfOutputStream(const BgzfOutputStream&) = delete;
    BgzfOutputStream& operator=(const BgzfOutputStream&) = delete;

    bool open(const char* path, OutFormat fmt, int level, int io_threads, std::string& err) {
        std::string ignored;
        close(ignored);
        fmt_ = fmt;
        write_err_ = false;
        buf_.resize(BCF_IO_BUF_SIZE);
        pos_ = 0;
        const bool is_stdout = (path == nullptr || std::strcmp(path, "-") == 0);
        if (fmt == OutFormat::VcfPlain) {
            if (is_stdout) {
                plain_fp_ = stdout;
                close_plain_ = false;
            } else {
                plain_fp_ = std::fopen(path, "wb");
                if (!plain_fp_) {
                    err = std::string("failed to open output ") + path + ": " + std::strerror(errno);
                    return false;
                }
                close_plain_ = true;
            }
            return true;
        }
        char mode[4] = {'w', '4', '\0', '\0'};
        if (fmt == OutFormat::BcfUncompressed) {
            mode[1] = '0'; // level-0 stored-deflate BGZF matching bcftools -Ou
        } else {
            const int clamped = std::max(0, std::min(9, level));
            mode[1] = static_cast<char>('0' + clamped);
        }
        if (is_stdout) {
            bgzf_fp_ = bgzf_dopen(STDOUT_FILENO, mode);
        } else {
            bgzf_fp_ = bgzf_open(path, mode);
        }
        if (!bgzf_fp_) {
            err = std::string("failed to open BGZF output ") + (path ? path : "stdout") + ": " + std::strerror(errno);
            return false;
        }
        if (io_threads > 1 && mode[1] != '0') {
            bgzf_mt(bgzf_fp_, io_threads, 256);
        }
        return true;
    }

    inline void write(const void* data, size_t len) {
        if (len == 0 || write_err_) return;
        if (len >= buf_.size()) {
            flush();
            write_raw(data, len);
            return;
        }
        if (pos_ + len > buf_.size()) flush();
        std::memcpy(buf_.data() + pos_, data, len);
        pos_ += len;
    }

    inline void write(std::string_view sv) { write(sv.data(), sv.size()); }

    inline void put_char(char c) {
        if (write_err_) return;
        if (pos_ == buf_.size()) flush();
        buf_[pos_++] = c;
    }

    inline void write_uint(uint64_t v) {
        char tmp[24];
        char* p = tmp + sizeof(tmp);
        do {
            *--p = static_cast<char>('0' + (v % 10));
            v /= 10;
        } while (v != 0);
        write(p, static_cast<size_t>((tmp + sizeof(tmp)) - p));
    }

    void flush() {
        if (pos_ > 0 && !write_err_) {
            write_raw(buf_.data(), pos_);
        }
        pos_ = 0;
    }

    bool close(std::string& err) {
        flush();
        bool ok = !write_err_;
        if (bgzf_fp_) {
            if (bgzf_close(bgzf_fp_) != 0) ok = false;
            bgzf_fp_ = nullptr;
        }
        if (plain_fp_) {
            if (std::fflush(plain_fp_) != 0) ok = false;
            if (close_plain_) {
                if (std::fclose(plain_fp_) != 0) ok = false;
            }
            plain_fp_ = nullptr;
            close_plain_ = false;
        }
        if (!ok && err.empty()) {
            err = "failed writing/closing output stream";
        }
        return ok;
    }

    bool had_error() const noexcept { return write_err_; }

private:
    void write_raw(const void* data, size_t len) {
        if (write_err_) return;
        if (bgzf_fp_) {
            const uint8_t* p = static_cast<const uint8_t*>(data);
            size_t rem = len;
            while (rem > 0) {
                const ssize_t n = bgzf_write(bgzf_fp_, p, rem);
                if (n <= 0) {
                    write_err_ = true;
                    return;
                }
                p += static_cast<size_t>(n);
                rem -= static_cast<size_t>(n);
            }
        } else if (plain_fp_) {
            if (std::fwrite(data, 1, len, plain_fp_) != len) {
                write_err_ = true;
            }
        }
    }

    OutFormat fmt_ = OutFormat::VcfPlain;
    BGZF* bgzf_fp_ = nullptr;
    FILE* plain_fp_ = nullptr;
    bool close_plain_ = false;
    std::vector<uint8_t> buf_;
    size_t pos_ = 0;
    bool write_err_ = false;
};

// Quote-aware lookup for `key=<value>` inside a structured VCF meta body (between `<` and `>`).
inline bool find_structured_field(std::string_view body, std::string_view key, std::string_view& val_out) noexcept {
    bool quoted = false;
    bool escaped = false;
    for (size_t i = 0; i < body.size(); ++i) {
        const char b = body[i];
        if (quoted) {
            if (escaped) escaped = false;
            else if (b == '\\') escaped = true;
            else if (b == '"') quoted = false;
            continue;
        }
        if (b == '"') {
            quoted = true;
            continue;
        }
        const bool at_boundary = (i == 0 || body[i - 1] == ',');
        if (at_boundary && body.size() - i > key.size() &&
            body.compare(i, key.size(), key) == 0 && body[i + key.size()] == '=') {
            const size_t vstart = i + key.size() + 1;
            bool vq = false;
            bool ve = false;
            size_t vend = body.size();
            for (size_t j = vstart; j < body.size(); ++j) {
                const char vb = body[j];
                if (vq) {
                    if (ve) ve = false;
                    else if (vb == '\\') ve = true;
                    else if (vb == '"') vq = false;
                } else if (vb == '"') {
                    vq = true;
                } else if (vb == ',' || vb == '>') {
                    vend = j;
                    break;
                }
            }
            val_out = body.substr(vstart, vend - vstart);
            return true;
        }
    }
    return false;
}

inline bool parse_u32_ascii(std::string_view sv, uint32_t& out) noexcept {
    if (sv.empty()) return false;
    uint64_t v = 0;
    for (char c : sv) {
        if (c < '0' || c > '9') return false;
        v = v * 10 + static_cast<uint64_t>(c - '0');
        if (v > std::numeric_limits<uint32_t>::max()) return false;
    }
    out = static_cast<uint32_t>(v);
    return true;
}

struct BcfInfoMeta {
    std::string id;
    std::string number;
    std::string type;
};

// BCF2 header dictionary manager (preserves existing IDX assignments verbatim).
class BcfHeader {
public:
    bool read_from(BgzfInputStream& in, std::string& err) {
        uint8_t fixed[9];
        if (!in.read_exact(fixed, 9)) {
            err = "truncated BCF header";
            return false;
        }
        if (std::memcmp(fixed, "BCF", 3) != 0 || fixed[3] != 2 || (fixed[4] != 1 && fixed[4] != 2)) {
            err = "invalid or unsupported BCF header magic";
            return false;
        }
        uint32_t l_text = 0;
        std::memcpy(&l_text, fixed + 5, 4);
        text_.clear();
        text_.reserve(std::min<size_t>(l_text, 1024 * 1024));
        char chunk[65536];
        size_t rem = l_text;
        while (rem > 0) {
            const size_t take = std::min(rem, sizeof(chunk));
            if (!in.read_exact(chunk, take)) {
                err = "truncated BCF header text";
                return false;
            }
            text_.append(chunk, take);
            rem -= take;
        }
        while (!text_.empty() && text_.back() == '\0') text_.pop_back();
        parse_dictionaries();
        return true;
    }

    int32_t find_id(std::string_view name) const {
        auto it = id_map_.find(std::string(name));
        return (it == id_map_.end()) ? -1 : it->second;
    }

    std::string_view id_name(int32_t idx) const noexcept {
        if (idx >= 0 && static_cast<size_t>(idx) < id_names_.size()) {
            return id_names_[static_cast<size_t>(idx)];
        }
        return {};
    }

    const BcfInfoMeta* info_meta(int32_t idx) const noexcept {
        if (idx >= 0 && static_cast<size_t>(idx) < info_meta_.size() && !info_meta_[static_cast<size_t>(idx)].id.empty()) {
            return &info_meta_[static_cast<size_t>(idx)];
        }
        return nullptr;
    }

    const std::string& contig_name(int32_t cid) const {
        if (cid >= 0 && static_cast<size_t>(cid) < contig_names_.size()) {
            return contig_names_[static_cast<size_t>(cid)];
        }
        static const std::string kUnknown = ".";
        return kUnknown;
    }

    size_t n_samples() const noexcept { return sample_names_.size(); }
    const std::vector<std::string>& sample_names() const noexcept { return sample_names_; }

    int32_t ensure_info(const std::string& id,
                        const char* number,
                        const char* type,
                        const char* desc_unquoted,
                        bool replace_existing) {
        int32_t idx = -1;
        auto it = id_map_.find(id);
        if (it != id_map_.end()) {
            idx = it->second;
        } else {
            idx = next_id_++;
            id_map_.emplace(id, idx);
            set_id_name(idx, id);
        }
        if (replace_existing) {
            remove_meta_lines("##INFO=<", id);
            info_defs_.erase(id);
        }
        if (info_defs_.count(id) == 0) {
            std::string line = "##INFO=<ID=" + id + ",Number=" + number + ",Type=" + type +
                               ",Description=\"" + desc_unquoted + "\",IDX=" + std::to_string(idx) + ">\n";
            insert_before_chrom(line);
            info_defs_.insert(id);
            set_info_meta(idx, id, number, type);
        }
        return idx;
    }

    int32_t ensure_format_gt() {
        const std::string id = "GT";
        int32_t idx = -1;
        auto it = id_map_.find(id);
        if (it != id_map_.end()) {
            idx = it->second;
        } else {
            idx = next_id_++;
            id_map_.emplace(id, idx);
            set_id_name(idx, id);
        }
        if (format_defs_.count(id) == 0) {
            std::string line = "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=" +
                               std::to_string(idx) + ">\n";
            insert_before_chrom(line);
            format_defs_.insert(id);
        }
        return idx;
    }

    void write_to(BgzfOutputStream& out) const {
        uint8_t fixed[9] = {'B', 'C', 'F', 2, 2, 0, 0, 0, 0};
        const uint32_t l_text = static_cast<uint32_t>(text_.size() + 1);
        std::memcpy(fixed + 5, &l_text, 4);
        out.write(fixed, 9);
        out.write(text_.data(), text_.size());
        out.put_char('\0');
    }

private:
    void parse_dictionaries() {
        id_map_.clear();
        id_names_.clear();
        info_meta_.clear();
        info_defs_.clear();
        format_defs_.clear();
        contig_names_.clear();
        sample_names_.clear();
        id_map_.emplace("PASS", 0);
        set_id_name(0, "PASS");
        next_id_ = 1;
        int32_t next_ctg = 0;

        size_t pos = 0;
        while (pos < text_.size()) {
            const size_t nl = text_.find('\n', pos);
            const size_t end = (nl == std::string::npos) ? text_.size() : nl;
            std::string_view line(text_.data() + pos, end - pos);
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            pos = (nl == std::string::npos) ? text_.size() : nl + 1;

            if (line.rfind("##contig=<", 0) == 0) {
                std::string_view body = line.substr(10);
                std::string_view id_sv, idx_sv;
                if (!find_structured_field(body, "ID", id_sv)) continue;
                uint32_t u_idx = 0;
                int32_t cidx = -1;
                if (find_structured_field(body, "IDX", idx_sv) && parse_u32_ascii(idx_sv, u_idx)) {
                    cidx = static_cast<int32_t>(u_idx);
                    if (cidx >= next_ctg) next_ctg = cidx + 1;
                } else {
                    cidx = next_ctg++;
                }
                if (cidx >= 0) {
                    if (static_cast<size_t>(cidx) >= contig_names_.size()) {
                        contig_names_.resize(static_cast<size_t>(cidx) + 1);
                    }
                    contig_names_[static_cast<size_t>(cidx)].assign(id_sv.data(), id_sv.size());
                }
                continue;
            }

            bool is_info = false;
            bool is_fmt = false;
            size_t pfx = 0;
            if (line.rfind("##INFO=<", 0) == 0) {
                is_info = true;
                pfx = 8;
            } else if (line.rfind("##FILTER=<", 0) == 0) {
                pfx = 10;
            } else if (line.rfind("##FORMAT=<", 0) == 0) {
                is_fmt = true;
                pfx = 10;
            } else if (line.rfind("#CHROM", 0) == 0) {
                size_t sp = 0;
                int col = 0;
                while (sp <= line.size()) {
                    const size_t t = line.find('\t', sp);
                    const size_t te = (t == std::string_view::npos) ? line.size() : t;
                    if (col >= 9) {
                        sample_names_.emplace_back(line.data() + sp, te - sp);
                    }
                    if (t == std::string_view::npos) break;
                    sp = t + 1;
                    ++col;
                }
                continue;
            } else {
                continue;
            }

            std::string_view body = line.substr(pfx);
            std::string_view id_sv, idx_sv;
            if (!find_structured_field(body, "ID", id_sv)) continue;
            std::string id_str(id_sv.data(), id_sv.size());
            uint32_t u_idx = 0;
            int32_t assigned_idx = -1;
            if (find_structured_field(body, "IDX", idx_sv) && parse_u32_ascii(idx_sv, u_idx)) {
                assigned_idx = static_cast<int32_t>(u_idx);
                id_map_[id_str] = assigned_idx;
                set_id_name(assigned_idx, id_str);
                if (assigned_idx >= next_id_) next_id_ = assigned_idx + 1;
            } else {
                auto existing = id_map_.find(id_str);
                if (existing == id_map_.end()) {
                    assigned_idx = next_id_++;
                    id_map_.emplace(id_str, assigned_idx);
                    set_id_name(assigned_idx, id_str);
                } else {
                    assigned_idx = existing->second;
                }
            }
            if (is_info) {
                info_defs_.insert(id_str);
                std::string_view num_sv, typ_sv;
                find_structured_field(body, "Number", num_sv);
                find_structured_field(body, "Type", typ_sv);
                set_info_meta(assigned_idx, id_str, num_sv, typ_sv);
            }
            if (is_fmt) format_defs_.insert(id_str);
        }
    }

    void remove_meta_lines(std::string_view prefix, std::string_view target_id) {
        std::string out;
        out.reserve(text_.size());
        size_t pos = 0;
        while (pos < text_.size()) {
            const size_t nl = text_.find('\n', pos);
            const size_t end = (nl == std::string::npos) ? text_.size() : nl;
            const size_t line_end = (nl == std::string::npos) ? text_.size() : nl + 1;
            std::string_view line(text_.data() + pos, end - pos);
            if (!line.empty() && line.back() == '\r') line.remove_suffix(1);
            bool drop = false;
            if (line.size() >= prefix.size() && line.compare(0, prefix.size(), prefix) == 0) {
                std::string_view id_sv;
                if (find_structured_field(line.substr(prefix.size()), "ID", id_sv) && id_sv == target_id) {
                    drop = true;
                }
            }
            if (!drop) out.append(text_.data() + pos, line_end - pos);
            pos = line_end;
        }
        text_.swap(out);
    }

    void insert_before_chrom(const std::string& line) {
        size_t pos = 0;
        while (pos < text_.size()) {
            if (text_.compare(pos, 6, "#CHROM") == 0) {
                text_.insert(pos, line);
                return;
            }
            const size_t nl = text_.find('\n', pos);
            if (nl == std::string::npos) break;
            pos = nl + 1;
        }
        if (!text_.empty() && text_.back() != '\n') text_.push_back('\n');
        text_.append(line);
    }

    void set_id_name(int32_t idx, std::string_view name) {
        if (idx < 0) return;
        const size_t u = static_cast<size_t>(idx);
        if (u >= id_names_.size()) id_names_.resize(u + 1);
        id_names_[u].assign(name.data(), name.size());
    }

    void set_info_meta(int32_t idx, std::string_view id, std::string_view number, std::string_view type) {
        if (idx < 0) return;
        const size_t u = static_cast<size_t>(idx);
        if (u >= info_meta_.size()) info_meta_.resize(u + 1);
        info_meta_[u].id.assign(id.data(), id.size());
        info_meta_[u].number.assign(number.data(), number.size());
        info_meta_[u].type.assign(type.data(), type.size());
    }

    std::string text_;
    std::unordered_map<std::string, int32_t> id_map_;
    std::vector<std::string> id_names_;
    std::vector<BcfInfoMeta> info_meta_;
    std::unordered_set<std::string> info_defs_;
    std::unordered_set<std::string> format_defs_;
    std::vector<std::string> contig_names_;
    std::vector<std::string> sample_names_;
    int32_t next_id_ = 1;
};

// ---- BCF2 typed value readers ----

inline int type_width(uint8_t type_id) noexcept {
    switch (type_id) {
        case 0: return 0;
        case 1: case 7: return 1;
        case 2: return 2;
        case 3: case 5: return 4;
        case 4: return 8;
        default: return -1;
    }
}

inline bool read_scalar_int(const uint8_t* buf, size_t len, size_t& cur, int64_t& val) noexcept {
    if (cur >= len) return false;
    const uint8_t desc = buf[cur++];
    const uint8_t type_id = desc & 0x0f;
    const uint8_t count = desc >> 4;
    if (count != 1) return false;
    switch (type_id) {
        case 1:
            if (len - cur < 1) return false;
            val = static_cast<int8_t>(buf[cur++]);
            return true;
        case 2: {
            if (len - cur < 2) return false;
            int16_t v = 0;
            std::memcpy(&v, buf + cur, 2);
            cur += 2;
            val = v;
            return true;
        }
        case 3: {
            if (len - cur < 4) return false;
            int32_t v = 0;
            std::memcpy(&v, buf + cur, 4);
            cur += 4;
            val = v;
            return true;
        }
        case 4: {
            if (len - cur < 8) return false;
            int64_t v = 0;
            std::memcpy(&v, buf + cur, 8);
            cur += 8;
            val = v;
            return true;
        }
        default:
            return false;
    }
}

inline bool read_typed(const uint8_t* buf,
                       size_t len,
                       size_t& cur,
                       uint8_t& type_id,
                       size_t& count,
                       const uint8_t*& payload) noexcept {
    if (cur >= len) return false;
    const uint8_t desc = buf[cur++];
    type_id = desc & 0x0f;
    const int width = type_width(type_id);
    if (width < 0) return false;
    count = static_cast<size_t>(desc >> 4);
    if (count == 15) {
        int64_t n = 0;
        if (!read_scalar_int(buf, len, cur, n) || n < 0) return false;
        count = static_cast<size_t>(n);
    }
    const size_t w = static_cast<size_t>(width);
    if (w > 0 && count > (len - cur) / w) return false;
    const size_t byte_len = count * w;
    payload = buf + cur;
    cur += byte_len;
    return true;
}

inline std::string_view trim_bcf_str(const uint8_t* data, size_t n) noexcept {
    while (n > 0 && data[n - 1] == 0) --n;
    return std::string_view(reinterpret_cast<const char*>(data), n);
}

inline bool read_bcf_str(const uint8_t* buf, size_t len, size_t& cur, std::string_view& out, bool missing_as_dot) noexcept {
    uint8_t type_id = 0;
    size_t count = 0;
    const uint8_t* payload = nullptr;
    if (!read_typed(buf, len, cur, type_id, count, payload)) return false;
    if (type_id != 7 && type_id != 0) return false;
    std::string_view s = trim_bcf_str(payload, count);
    if (missing_as_dot && (s.empty() || (s.size() == 1 && static_cast<uint8_t>(s[0]) == BCF_STR_MISSING))) {
        out = ".";
    } else if (s.size() == 1 && static_cast<uint8_t>(s[0]) == BCF_STR_MISSING) {
        out = "";
    } else {
        out = s;
    }
    return true;
}

inline bool read_info_int_element(uint8_t type_id, const uint8_t* payload, size_t idx, int64_t& val, bool& missing) noexcept {
    missing = false;
    switch (type_id) {
        case 1: {
            const int8_t v = static_cast<int8_t>(payload[idx]);
            if (v == BCF_INT8_MISSING || v == BCF_INT8_VECTOR_END) { missing = true; return true; }
            val = v;
            return true;
        }
        case 2: {
            int16_t v = 0;
            std::memcpy(&v, payload + idx * 2, 2);
            if (v == BCF_INT16_MISSING || v == BCF_INT16_VECTOR_END) { missing = true; return true; }
            val = v;
            return true;
        }
        case 3: {
            int32_t v = 0;
            std::memcpy(&v, payload + idx * 4, 4);
            if (v == BCF_INT32_MISSING || v == BCF_INT32_VECTOR_END) { missing = true; return true; }
            val = v;
            return true;
        }
        case 4: {
            int64_t v = 0;
            std::memcpy(&v, payload + idx * 8, 8);
            if (v == std::numeric_limits<int64_t>::min() || v == std::numeric_limits<int64_t>::min() + 1) {
                missing = true;
                return true;
            }
            val = v;
            return true;
        }
        default:
            return false;
    }
}

inline bool locate_format_gt(const uint8_t* indiv,
                             size_t l_indiv,
                             uint8_t n_fmt,
                             uint32_t n_samples,
                             int32_t gt_id,
                             uint8_t& gt_type,
                             size_t& ploidy,
                             const uint8_t*& gt_data) noexcept {
    if (gt_id < 0 || n_fmt == 0 || n_samples == 0) return false;
    size_t cur = 0;
    for (uint8_t fi = 0; fi < n_fmt; ++fi) {
        int64_t key = -1;
        if (!read_scalar_int(indiv, l_indiv, cur, key)) return false;
        if (cur >= l_indiv) return false;
        const uint8_t desc = indiv[cur++];
        const uint8_t type_id = desc & 0x0f;
        const int w = type_width(type_id);
        if (w < 0) return false;
        size_t count = static_cast<size_t>(desc >> 4);
        if (count == 15) {
            int64_t n = 0;
            if (!read_scalar_int(indiv, l_indiv, cur, n) || n < 0) return false;
            count = static_cast<size_t>(n);
        }
        const size_t uw = static_cast<size_t>(w);
        const size_t rem = l_indiv - cur;
        if (uw > 0 && static_cast<size_t>(n_samples) > rem / uw) return false;
        const size_t per_sample_max = (uw > 0) ? (rem / (uw * static_cast<size_t>(n_samples))) : 0;
        if (count > per_sample_max) return false;
        const size_t total_bytes = count * uw * static_cast<size_t>(n_samples);
        if (key == gt_id) {
            gt_type = type_id;
            ploidy = count;
            gt_data = indiv + cur;
            return true;
        }
        cur += total_bytes;
    }
    return false;
}

// ---- BCF2 typed value writers ----

inline void append_u16_le(std::vector<uint8_t>& buf, uint16_t v) {
    const uint8_t b[2] = {static_cast<uint8_t>(v & 0xff), static_cast<uint8_t>(v >> 8)};
    buf.insert(buf.end(), b, b + 2);
}

inline void append_u32_le(std::vector<uint8_t>& buf, uint32_t v) {
    const size_t off = buf.size();
    buf.resize(off + 4);
    std::memcpy(buf.data() + off, &v, 4);
}

inline void append_i32_le(std::vector<uint8_t>& buf, int32_t v) {
    const size_t off = buf.size();
    buf.resize(off + 4);
    std::memcpy(buf.data() + off, &v, 4);
}

inline void append_f32_le(std::vector<uint8_t>& buf, float v) {
    const size_t off = buf.size();
    buf.resize(off + 4);
    std::memcpy(buf.data() + off, &v, 4);
}

inline void append_typed_int_scalar(std::vector<uint8_t>& buf, int64_t v) {
    if (v >= -126 && v <= 127) {
        buf.push_back((1u << 4) | 1u);
        buf.push_back(static_cast<uint8_t>(static_cast<int8_t>(v)));
    } else if (v >= -32766 && v <= 32767) {
        buf.push_back((1u << 4) | 2u);
        const int16_t x = static_cast<int16_t>(v);
        const size_t off = buf.size();
        buf.resize(off + 2);
        std::memcpy(buf.data() + off, &x, 2);
    } else {
        buf.push_back((1u << 4) | 3u);
        append_i32_le(buf, static_cast<int32_t>(v));
    }
}

inline void append_typed_str(std::vector<uint8_t>& buf, std::string_view s) {
    if (s.empty()) {
        buf.push_back(BCF_STR_MISSING);
        return;
    }
    if (s.size() < 15) {
        buf.push_back(static_cast<uint8_t>((s.size() << 4) | 7u));
    } else {
        buf.push_back((15u << 4) | 7u);
        append_typed_int_scalar(buf, static_cast<int64_t>(s.size()));
    }
    buf.insert(buf.end(), reinterpret_cast<const uint8_t*>(s.data()),
               reinterpret_cast<const uint8_t*>(s.data() + s.size()));
}

inline void append_typed_int_vec(std::vector<uint8_t>& buf, const uint64_t* vals, size_t n) {
    if (n == 0) {
        buf.push_back(0x01);
        return;
    }
    uint64_t max_v = 0;
    for (size_t i = 0; i < n; ++i) {
        if (vals[i] > max_v) max_v = vals[i];
    }
    const uint8_t type_id = (max_v <= 127) ? 1u : (max_v <= 32767) ? 2u : 3u;
    if (n < 15) {
        buf.push_back(static_cast<uint8_t>((n << 4) | type_id));
    } else {
        buf.push_back(static_cast<uint8_t>((15u << 4) | type_id));
        append_typed_int_scalar(buf, static_cast<int64_t>(n));
    }
    if (type_id == 1u) {
        for (size_t i = 0; i < n; ++i) buf.push_back(static_cast<uint8_t>(vals[i]));
    } else if (type_id == 2u) {
        for (size_t i = 0; i < n; ++i) {
            const int16_t x = static_cast<int16_t>(vals[i]);
            const size_t off = buf.size();
            buf.resize(off + 2);
            std::memcpy(buf.data() + off, &x, 2);
        }
    } else {
        for (size_t i = 0; i < n; ++i) append_i32_le(buf, static_cast<int32_t>(vals[i]));
    }
}

inline void append_typed_float_vec(std::vector<uint8_t>& buf, const float* vals, size_t n) {
    if (n == 0) {
        buf.push_back(0x05);
        return;
    }
    if (n < 15) {
        buf.push_back(static_cast<uint8_t>((n << 4) | 5u));
    } else {
        buf.push_back((15u << 4) | 5u);
        append_typed_int_scalar(buf, static_cast<int64_t>(n));
    }
    for (size_t i = 0; i < n; ++i) append_f32_le(buf, vals[i]);
}

// ---- Portable SIMD diploid biallelic INT8 GT counter ----

inline void count_bcf_gt_diploid_biallelic_i8(const uint8_t* gt,
                                              size_t n_samples,
                                              uint64_t& ac0,
                                              uint64_t& an,
                                              uint64_t& ns) noexcept {
    size_t s = 0;
#if defined(__AVX2__)
    const __m256i v_two = _mm256_set1_epi8(2);
    const __m256i v_mask = _mm256_set1_epi8(static_cast<char>(0xFC));
    while (s + 16 <= n_samples) {
        const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(gt + s * 2));
        const __m256i u = _mm256_sub_epi8(v, v_two);
        const __m256i bad = _mm256_and_si256(u, v_mask);
        if (_mm256_testz_si256(bad, bad)) {
            const uint32_t alt_mask = static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_slli_epi16(u, 6)));
            an += 32;
            ns += 16;
            ac0 += static_cast<uint64_t>(__builtin_popcount(alt_mask));
            s += 16;
            continue;
        }
        bool has_data = false;
        for (size_t h = 0; h < 2; ++h) {
            const int8_t raw = static_cast<int8_t>(gt[s * 2 + h]);
            if (raw == BCF_INT8_VECTOR_END) break;
            if (raw >= 2) {
                has_data = true;
                ++an;
                if ((raw >> 1) == 2) ++ac0;
            }
        }
        if (has_data) ++ns;
        ++s;
    }
#elif defined(__ARM_NEON)
    const uint8x16_t v_two = vdupq_n_u8(2);
    while (s + 8 <= n_samples) {
        const uint8x16_t v = vld1q_u8(gt + s * 2);
        const uint8x16_t u = vsubq_u8(v, v_two);
        if (vmaxvq_u8(u) <= 3) {
            an += 16;
            ns += 8;
            ac0 += static_cast<uint64_t>(vaddvq_u8(vshrq_n_u8(u, 1)));
            s += 8;
            continue;
        }
        bool has_data = false;
        for (size_t h = 0; h < 2; ++h) {
            const int8_t raw = static_cast<int8_t>(gt[s * 2 + h]);
            if (raw == BCF_INT8_VECTOR_END) break;
            if (raw >= 2) {
                has_data = true;
                ++an;
                if ((raw >> 1) == 2) ++ac0;
            }
        }
        if (has_data) ++ns;
        ++s;
    }
#endif
    for (; s < n_samples; ++s) {
        bool has_data = false;
        for (size_t h = 0; h < 2; ++h) {
            const int8_t raw = static_cast<int8_t>(gt[s * 2 + h]);
            if (raw == BCF_INT8_VECTOR_END) break;
            if (raw >= 2) {
                has_data = true;
                ++an;
                if ((raw >> 1) == 2) ++ac0;
            }
        }
        if (has_data) ++ns;
    }
}

} // namespace vcflib::bcfio
