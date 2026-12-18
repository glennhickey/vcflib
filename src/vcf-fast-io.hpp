#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <string_view>
#include <sys/types.h>
#include <vector>
#include <zlib.h>

namespace vcflib::fastio {

inline constexpr size_t IO_BUF_SIZE = 256 * 1024;

inline const char* find_byte(const char* p, const char* end, char ch) noexcept {
    const void* res = std::memchr(p, static_cast<unsigned char>(ch), static_cast<size_t>(end - p));
    return res ? static_cast<const char*>(res) : end;
}

inline void append_uint(std::string& out, uint64_t v) {
    char tmp[24];
    char* p = tmp + sizeof(tmp);
    do {
        *--p = static_cast<char>('0' + (v % 10));
        v /= 10;
    } while (v != 0);
    out.append(p, static_cast<size_t>((tmp + sizeof(tmp)) - p));
}

inline void append_int(std::string& out, int64_t v) {
    if (v < 0) {
        out.push_back('-');
        v = -v;
    }
    append_uint(out, static_cast<uint64_t>(v));
}

inline bool is_gzip_file(const char* path) {
    const size_t len = std::strlen(path);
    if (len >= 3 && std::strcmp(path + len - 3, ".gz") == 0) return true;
    if (len >= 4 && std::strcmp(path + len - 4, ".bgz") == 0) return true;
    FILE* f = std::fopen(path, "rb");
    if (!f) return false;
    unsigned char magic[2] = {0, 0};
    const size_t r = std::fread(magic, 1, 2, f);
    std::fclose(f);
    return r == 2 && magic[0] == 0x1f && magic[1] == 0x8b;
}

inline int find_gt_index(std::string_view fmt, std::string& cached_fmt, int& cached_idx) {
    if (fmt == cached_fmt) return cached_idx;
    cached_fmt.assign(fmt.data(), fmt.size());
    int idx = 0;
    const char* p = fmt.data();
    const char* const end = p + fmt.size();
    while (p <= end) {
        const char* colon = find_byte(p, end, ':');
        if (static_cast<size_t>(colon - p) == 2 && p[0] == 'G' && p[1] == 'T') {
            cached_idx = idx;
            return idx;
        }
        if (colon == end) break;
        p = colon + 1;
        ++idx;
    }
    cached_idx = -1;
    return -1;
}

class BufferedWriter {
public:
    explicit BufferedWriter(FILE* out) : out_(out), buf_(IO_BUF_SIZE), pos_(0) {}
    ~BufferedWriter() { flush(); }

    inline void write(const char* data, size_t len) {
        if (len >= buf_.size()) {
            flush();
            std::fwrite(data, 1, len, out_);
            return;
        }
        if (pos_ + len > buf_.size()) flush();
        std::memcpy(buf_.data() + pos_, data, len);
        pos_ += len;
    }

    inline void write(std::string_view sv) { write(sv.data(), sv.size()); }

    inline void put_char(char c) {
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
        if (pos_ > 0) {
            std::fwrite(buf_.data(), 1, pos_, out_);
            pos_ = 0;
        }
    }

private:
    FILE* out_;
    std::vector<char> buf_;
    size_t pos_;
};

class LineReader {
public:
    LineReader(FILE* fp, gzFile gz)
        : fp_(fp), gz_(gz), buf_(IO_BUF_SIZE), pos_(0), len_(0), eof_(false), bytes_read_(0) {}

    bool next_line(std::string& line) {
        line.clear();
        while (true) {
            if (pos_ < len_) {
                const char* cur = buf_.data() + pos_;
                const char* end = buf_.data() + len_;
                const char* nl = find_byte(cur, end, '\n');
                if (nl < end) {
                    const size_t chunk_len = static_cast<size_t>(nl - cur);
                    line.append(cur, chunk_len);
                    pos_ += chunk_len + 1;
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    return true;
                }
                line.append(cur, static_cast<size_t>(end - cur));
                pos_ = len_;
            }
            if (eof_) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
            const int n = gz_
                ? gzread(gz_, buf_.data(), static_cast<unsigned>(buf_.size()))
                : static_cast<int>(std::fread(buf_.data(), 1, buf_.size(), fp_));
            if (n <= 0) {
                eof_ = true;
                pos_ = len_ = 0;
            } else {
                pos_ = 0;
                len_ = static_cast<size_t>(n);
                bytes_read_ += static_cast<off_t>(n);
            }
        }
    }

    off_t approx_pos() const {
        if (gz_) return static_cast<off_t>(gzoffset(gz_));
        return bytes_read_ - static_cast<off_t>(len_ - pos_);
    }

private:
    FILE* fp_;
    gzFile gz_;
    std::vector<char> buf_;
    size_t pos_;
    size_t len_;
    bool eof_;
    off_t bytes_read_;
};

} // namespace vcflib::fastio
