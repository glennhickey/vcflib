#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <string_view>
#include <sys/types.h>
#include <vector>
#include <zlib.h>

#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace vcflib::fastio {

inline constexpr size_t IO_BUF_SIZE = 256 * 1024;

#if (!defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) && defined(__AVX2__)
inline constexpr size_t GT_BLOCK_SAMPLES = 8;
inline bool simd_try_gt_01(const char* p, uint32_t& ones_count) noexcept {
    const __m256i v = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(p));
    const __m256i v_mask = _mm256_set1_epi32(static_cast<int>(0xFFFEFFFEu));
    const __m256i v_pat  = _mm256_set1_epi32(static_cast<int>(0x09307C30u));
    if (_mm256_movemask_epi8(_mm256_cmpeq_epi8(_mm256_and_si256(v, v_mask), v_pat)) != -1) return false;
    const __m256i v_one = _mm256_set1_epi8('1');
    ones_count = static_cast<uint32_t>(__builtin_popcount(
        static_cast<uint32_t>(_mm256_movemask_epi8(_mm256_cmpeq_epi8(v, v_one)))));
    return true;
}
#elif (!defined(__BYTE_ORDER__) || __BYTE_ORDER__ == __ORDER_LITTLE_ENDIAN__) && defined(__ARM_NEON)
inline constexpr size_t GT_BLOCK_SAMPLES = 4;
inline bool simd_try_gt_01(const char* p, uint32_t& ones_count) noexcept {
    const uint8x16_t v = vld1q_u8(reinterpret_cast<const uint8_t*>(p));
    const uint8x16_t masked = vandq_u8(v, vreinterpretq_u8_u32(vdupq_n_u32(0xFFFEFFFEu)));
    const uint8x16_t eq = vceqq_u8(masked, vreinterpretq_u8_u32(vdupq_n_u32(0x09307C30u)));
    if (vminvq_u8(eq) == 0) return false;
    const uint8x16_t ones = vandq_u8(v, vreinterpretq_u8_u32(vdupq_n_u32(0x00010001u)));
    ones_count = static_cast<uint32_t>(vaddvq_u8(ones));
    return true;
}
#else
inline constexpr size_t GT_BLOCK_SAMPLES = 0;
inline bool simd_try_gt_01(const char*, uint32_t&) noexcept { return false; }
#endif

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
