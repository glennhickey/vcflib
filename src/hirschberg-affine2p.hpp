#pragma once

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <string>
#include <utility>
#include <vector>

#if defined(__AVX2__)
#include <immintrin.h>
#elif defined(__ARM_NEON)
#include <arm_neon.h>
#endif

namespace vcflib {

struct HirschbergPenalties {
    int32_t match_orig = 0, mismatch = 19, o1 = 39, e1 = 3, o2 = 81, e2 = 1;
    int32_t X = 19, O1 = 39, E1 = 3, O2 = 81, E2 = 1; // Normalized costs (Eizenga when match < 0)

    void init(int match, int misms, int gap_o1, int gap_e1, int gap_o2, int gap_e2) {
        match_orig = match; mismatch = misms;
        o1 = gap_o1; e1 = gap_e1; o2 = gap_o2; e2 = gap_e2;
        if (match < 0) {
            X = 2 * misms - 2 * match;
            O1 = 2 * gap_o1; E1 = 2 * gap_e1 - match;
            O2 = 2 * gap_o2; E2 = 2 * gap_e2 - match;
        } else {
            X = misms;
            O1 = gap_o1; E1 = gap_e1; O2 = gap_o2; E2 = gap_e2;
        }
        if (E1 < E2) {
            std::swap(o1, o2);
            std::swap(e1, e2);
            std::swap(O1, O2);
            std::swap(E1, E2);
        }
    }
};

struct HirschbergWorkspace {
    std::vector<int32_t> fwd_H, fwd_I1, fwd_I2, rev_H, rev_I1, rev_I2;
    std::vector<int32_t> ad_buf;
    std::string a_rev, b_rev, sweep_b_rev;
    std::vector<uint8_t> bt;
    std::vector<int32_t> base_H, base_I1, base_I2, base_D1, base_D2, base_pH, base_pI1, base_pI2;
};

namespace detail {

constexpr int32_t HB_INF = 0x2f2f2f2f;
constexpr uint8_t HB_STATE_H = 0, HB_STATE_I1 = 1, HB_STATE_I2 = 2;

inline void hb_sweep_antidiag_u16(
    const char* A, size_t n,
    const char* B_rev, size_t m,
    uint8_t init_state,
    const HirschbergPenalties& p,
    HirschbergWorkspace& ws,
    std::vector<int32_t>& out_H,
    std::vector<int32_t>& out_I1,
    std::vector<int32_t>& out_I2)
{
    constexpr uint16_t INF16 = 0xFFFFu;
    const size_t N1 = n + 1;
    ws.ad_buf.resize(11 * N1); // plenty for 11 * N1 uint16_t entries
    uint16_t* base = reinterpret_cast<uint16_t*>(ws.ad_buf.data());
    uint16_t* H_d2   = base;
    uint16_t* H_d1   = base + N1;
    uint16_t* H_cur  = base + 2 * N1;
    uint16_t* I1_d1  = base + 3 * N1;
    uint16_t* I1_cur = base + 4 * N1;
    uint16_t* I2_d1  = base + 5 * N1;
    uint16_t* I2_cur = base + 6 * N1;
    uint16_t* D1_d1  = base + 7 * N1;
    uint16_t* D1_cur = base + 8 * N1;
    uint16_t* D2_d1  = base + 9 * N1;
    uint16_t* D2_cur = base + 10 * N1;

    const uint16_t X = static_cast<uint16_t>(p.X);
    const uint16_t E1 = static_cast<uint16_t>(p.E1);
    const uint16_t E2 = static_cast<uint16_t>(p.E2);
    const uint16_t OE1 = static_cast<uint16_t>(p.O1 + p.E1);
    const uint16_t OE2 = static_cast<uint16_t>(p.O2 + p.E2);

    auto sadd = [](uint16_t a, uint16_t b) -> uint16_t {
        uint32_t s = static_cast<uint32_t>(a) + static_cast<uint32_t>(b);
        return s > INF16 ? INF16 : static_cast<uint16_t>(s);
    };

#if defined(__AVX2__)
    const __m256i v_X = _mm256_set1_epi16(static_cast<short>(X));
    const __m256i v_E1 = _mm256_set1_epi16(static_cast<short>(E1));
    const __m256i v_E2 = _mm256_set1_epi16(static_cast<short>(E2));
    const __m256i v_OE1 = _mm256_set1_epi16(static_cast<short>(OE1));
    const __m256i v_OE2 = _mm256_set1_epi16(static_cast<short>(OE2));
#elif defined(__ARM_NEON)
    const uint16x8_t v_X = vdupq_n_u16(X);
    const uint16x8_t v_E1 = vdupq_n_u16(E1);
    const uint16x8_t v_E2 = vdupq_n_u16(E2);
    const uint16x8_t v_OE1 = vdupq_n_u16(OE1);
    const uint16x8_t v_OE2 = vdupq_n_u16(OE2);
#endif

    // d = 0
    H_d1[0]  = (init_state == HB_STATE_H)  ? 0 : INF16;
    I1_d1[0] = (init_state == HB_STATE_I1) ? 0 : INF16;
    I2_d1[0] = (init_state == HB_STATE_I2) ? 0 : INF16;
    D1_d1[0] = D2_d1[0] = INF16;

    const size_t d_max = n + m;
    for (size_t d = 1; d <= d_max; ++d) {
        if (d <= m) {
            I1_cur[0] = std::min(sadd(H_d1[0], OE1), sadd(I1_d1[0], E1));
            I2_cur[0] = std::min(sadd(H_d1[0], OE2), sadd(I2_d1[0], E2));
            D1_cur[0] = D2_cur[0] = INF16;
            H_cur[0]  = std::min(I1_cur[0], I2_cur[0]);
        }

        if (d >= 2) {
            const size_t i_lo = std::max<size_t>(1, (d > m) ? (d - m) : 0);
            const size_t i_hi = std::min<size_t>(n, d - 1);
            const char* b_ptr = B_rev + (m - d);
            size_t i = i_lo;

#if defined(__AVX2__)
            for (; i + 16 <= i_hi + 1; i += 16) {
                const __m256i h_left  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d1 + i));
                const __m256i h_up    = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d1 + i - 1));
                const __m256i h_diag  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d2 + i - 1));
                const __m256i i1_left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(I1_d1 + i));
                const __m256i i2_left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(I2_d1 + i));
                const __m256i d1_up   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(D1_d1 + i - 1));
                const __m256i d2_up   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(D2_d1 + i - 1));

                const __m256i i1 = _mm256_min_epu16(_mm256_adds_epu16(h_left, v_OE1), _mm256_adds_epu16(i1_left, v_E1));
                const __m256i i2 = _mm256_min_epu16(_mm256_adds_epu16(h_left, v_OE2), _mm256_adds_epu16(i2_left, v_E2));
                const __m256i d1 = _mm256_min_epu16(_mm256_adds_epu16(h_up,   v_OE1), _mm256_adds_epu16(d1_up,   v_E1));
                const __m256i d2 = _mm256_min_epu16(_mm256_adds_epu16(h_up,   v_OE2), _mm256_adds_epu16(d2_up,   v_E2));

                const __m128i va = _mm_loadu_si128(reinterpret_cast<const __m128i*>(A + i - 1));
                const __m128i vb = _mm_loadu_si128(reinterpret_cast<const __m128i*>(b_ptr + i));
                const __m256i mask16 = _mm256_cvtepi8_epi16(_mm_cmpeq_epi8(va, vb));
                const __m256i sub = _mm256_andnot_si256(mask16, v_X);

                const __m256i h = _mm256_min_epu16(
                    _mm256_adds_epu16(h_diag, sub),
                    _mm256_min_epu16(_mm256_min_epu16(i1, i2), _mm256_min_epu16(d1, d2)));

                _mm256_storeu_si256(reinterpret_cast<__m256i*>(I1_cur + i), i1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(I2_cur + i), i2);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(D1_cur + i), d1);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(D2_cur + i), d2);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(H_cur  + i), h);
            }
#elif defined(__ARM_NEON)
            for (; i + 8 <= i_hi + 1; i += 8) {
                const uint16x8_t h_left  = vld1q_u16(H_d1 + i);
                const uint16x8_t h_up    = vld1q_u16(H_d1 + i - 1);
                const uint16x8_t h_diag  = vld1q_u16(H_d2 + i - 1);
                const uint16x8_t i1_left = vld1q_u16(I1_d1 + i);
                const uint16x8_t i2_left = vld1q_u16(I2_d1 + i);
                const uint16x8_t d1_up   = vld1q_u16(D1_d1 + i - 1);
                const uint16x8_t d2_up   = vld1q_u16(D2_d1 + i - 1);

                const uint16x8_t i1 = vminq_u16(vqaddq_u16(h_left, v_OE1), vqaddq_u16(i1_left, v_E1));
                const uint16x8_t i2 = vminq_u16(vqaddq_u16(h_left, v_OE2), vqaddq_u16(i2_left, v_E2));
                const uint16x8_t d1 = vminq_u16(vqaddq_u16(h_up,   v_OE1), vqaddq_u16(d1_up,   v_E1));
                const uint16x8_t d2 = vminq_u16(vqaddq_u16(h_up,   v_OE2), vqaddq_u16(d2_up,   v_E2));

                const uint8x8_t va = vld1_u8(reinterpret_cast<const uint8_t*>(A + i - 1));
                const uint8x8_t vb = vld1_u8(reinterpret_cast<const uint8_t*>(b_ptr + i));
                const uint8x8_t eq8 = vceq_u8(va, vb);
                const uint16x8_t mask16 = vreinterpretq_u16_s16(vmovl_s8(vreinterpret_s8_u8(eq8)));
                const uint16x8_t sub = vbicq_u16(v_X, mask16);

                const uint16x8_t h = vminq_u16(
                    vqaddq_u16(h_diag, sub),
                    vminq_u16(vminq_u16(i1, i2), vminq_u16(d1, d2)));

                vst1q_u16(I1_cur + i, i1);
                vst1q_u16(I2_cur + i, i2);
                vst1q_u16(D1_cur + i, d1);
                vst1q_u16(D2_cur + i, d2);
                vst1q_u16(H_cur  + i, h);
            }
#endif
            for (; i <= i_hi; ++i) {
                const uint16_t i1 = std::min(sadd(H_d1[i], OE1), sadd(I1_d1[i], E1));
                const uint16_t i2 = std::min(sadd(H_d1[i], OE2), sadd(I2_d1[i], E2));
                const uint16_t d1 = std::min(sadd(H_d1[i - 1], OE1), sadd(D1_d1[i - 1], E1));
                const uint16_t d2 = std::min(sadd(H_d1[i - 1], OE2), sadd(D2_d1[i - 1], E2));
                const uint16_t sub = (A[i - 1] == b_ptr[i]) ? 0 : X;
                const uint16_t h = std::min(sadd(H_d2[i - 1], sub), std::min(std::min(i1, i2), std::min(d1, d2)));
                I1_cur[i] = i1; I2_cur[i] = i2; D1_cur[i] = d1; D2_cur[i] = d2; H_cur[i] = h;
            }
        }

        if (d <= n) {
            I1_cur[d] = I2_cur[d] = INF16;
            D1_cur[d] = std::min(sadd(H_d1[d - 1], OE1), sadd(D1_d1[d - 1], E1));
            D2_cur[d] = std::min(sadd(H_d1[d - 1], OE2), sadd(D2_d1[d - 1], E2));
            H_cur[d]  = std::min(D1_cur[d], D2_cur[d]);
        }

        if (d >= m) {
            const size_t i_out = d - m;
            out_H[i_out]  = (H_cur[i_out]  >= INF16) ? HB_INF : static_cast<int32_t>(H_cur[i_out]);
            out_I1[i_out] = (I1_cur[i_out] >= INF16) ? HB_INF : static_cast<int32_t>(I1_cur[i_out]);
            out_I2[i_out] = (I2_cur[i_out] >= INF16) ? HB_INF : static_cast<int32_t>(I2_cur[i_out]);
        }

        uint16_t* tmp = H_d2; H_d2 = H_d1; H_d1 = H_cur; H_cur = tmp;
        std::swap(I1_d1, I1_cur); std::swap(I2_d1, I2_cur);
        std::swap(D1_d1, D1_cur); std::swap(D2_d1, D2_cur);
    }
}

inline void hb_sweep_antidiag_i32(
    const char* A, size_t n,
    const char* B_rev, size_t m,
    uint8_t init_state,
    const HirschbergPenalties& p,
    HirschbergWorkspace& ws,
    std::vector<int32_t>& out_H,
    std::vector<int32_t>& out_I1,
    std::vector<int32_t>& out_I2)
{
    const size_t N1 = n + 1;
    ws.ad_buf.resize(11 * N1);
    int32_t* base = ws.ad_buf.data();
    int32_t* H_d2   = base;
    int32_t* H_d1   = base + N1;
    int32_t* H_cur  = base + 2 * N1;
    int32_t* I1_d1  = base + 3 * N1;
    int32_t* I1_cur = base + 4 * N1;
    int32_t* I2_d1  = base + 5 * N1;
    int32_t* I2_cur = base + 6 * N1;
    int32_t* D1_d1  = base + 7 * N1;
    int32_t* D1_cur = base + 8 * N1;
    int32_t* D2_d1  = base + 9 * N1;
    int32_t* D2_cur = base + 10 * N1;

    const int32_t X = p.X, E1 = p.E1, E2 = p.E2;
    const int32_t OE1 = p.O1 + p.E1, OE2 = p.O2 + p.E2;
    const bool use_simd = (static_cast<uint64_t>(n + m) * static_cast<uint64_t>(std::max(0, std::max(E1, E2))) < 0x10000000ULL &&
                           OE1 >= 0 && OE2 >= 0 && E1 >= 0 && E2 >= 0 && X >= 0);

    auto sadd = [](int32_t a, int32_t b) -> int32_t {
        int64_t s = static_cast<int64_t>(a) + static_cast<int64_t>(b);
        return s > HB_INF ? HB_INF : static_cast<int32_t>(s);
    };

#if defined(__AVX2__)
    const __m256i v_X = _mm256_set1_epi32(X);
    const __m256i v_E1 = _mm256_set1_epi32(E1);
    const __m256i v_E2 = _mm256_set1_epi32(E2);
    const __m256i v_OE1 = _mm256_set1_epi32(OE1);
    const __m256i v_OE2 = _mm256_set1_epi32(OE2);
#elif defined(__ARM_NEON)
    const int32x4_t v_X = vdupq_n_s32(X);
    const int32x4_t v_E1 = vdupq_n_s32(E1);
    const int32x4_t v_E2 = vdupq_n_s32(E2);
    const int32x4_t v_OE1 = vdupq_n_s32(OE1);
    const int32x4_t v_OE2 = vdupq_n_s32(OE2);
#endif

    // d = 0
    H_d1[0]  = (init_state == HB_STATE_H)  ? 0 : HB_INF;
    I1_d1[0] = (init_state == HB_STATE_I1) ? 0 : HB_INF;
    I2_d1[0] = (init_state == HB_STATE_I2) ? 0 : HB_INF;
    D1_d1[0] = D2_d1[0] = HB_INF;

    const size_t d_max = n + m;
    for (size_t d = 1; d <= d_max; ++d) {
        if (d <= m) {
            I1_cur[0] = std::min(sadd(H_d1[0], OE1), sadd(I1_d1[0], E1));
            I2_cur[0] = std::min(sadd(H_d1[0], OE2), sadd(I2_d1[0], E2));
            D1_cur[0] = D2_cur[0] = HB_INF;
            H_cur[0]  = std::min(I1_cur[0], I2_cur[0]);
        }

        if (d >= 2) {
            const size_t i_lo = std::max<size_t>(1, (d > m) ? (d - m) : 0);
            const size_t i_hi = std::min<size_t>(n, d - 1);
            const char* b_ptr = B_rev + (m - d);
            size_t i = i_lo;

            if (use_simd) {
#if defined(__AVX2__)
                for (; i + 8 <= i_hi + 1; i += 8) {
                    const __m256i h_left  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d1 + i));
                    const __m256i h_up    = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d1 + i - 1));
                    const __m256i h_diag  = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(H_d2 + i - 1));
                    const __m256i i1_left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(I1_d1 + i));
                    const __m256i i2_left = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(I2_d1 + i));
                    const __m256i d1_up   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(D1_d1 + i - 1));
                    const __m256i d2_up   = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(D2_d1 + i - 1));

                    const __m256i i1 = _mm256_min_epi32(_mm256_add_epi32(h_left, v_OE1), _mm256_add_epi32(i1_left, v_E1));
                    const __m256i i2 = _mm256_min_epi32(_mm256_add_epi32(h_left, v_OE2), _mm256_add_epi32(i2_left, v_E2));
                    const __m256i d1 = _mm256_min_epi32(_mm256_add_epi32(h_up,   v_OE1), _mm256_add_epi32(d1_up,   v_E1));
                    const __m256i d2 = _mm256_min_epi32(_mm256_add_epi32(h_up,   v_OE2), _mm256_add_epi32(d2_up,   v_E2));

                    uint64_t raw_a, raw_b;
                    std::memcpy(&raw_a, A + i - 1, 8);
                    std::memcpy(&raw_b, b_ptr + i, 8);
                    const __m128i eq8 = _mm_cmpeq_epi8(
                        _mm_cvtsi64_si128(static_cast<long long>(raw_a)),
                        _mm_cvtsi64_si128(static_cast<long long>(raw_b)));
                    const __m256i sub = _mm256_andnot_si256(_mm256_cvtepi8_epi32(eq8), v_X);

                    const __m256i h = _mm256_min_epi32(
                        _mm256_add_epi32(h_diag, sub),
                        _mm256_min_epi32(_mm256_min_epi32(i1, i2), _mm256_min_epi32(d1, d2)));

                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(I1_cur + i), i1);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(I2_cur + i), i2);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(D1_cur + i), d1);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(D2_cur + i), d2);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(H_cur  + i), h);
                }
#elif defined(__ARM_NEON)
                for (; i + 4 <= i_hi + 1; i += 4) {
                    const int32x4_t h_left  = vld1q_s32(H_d1 + i);
                    const int32x4_t h_up    = vld1q_s32(H_d1 + i - 1);
                    const int32x4_t h_diag  = vld1q_s32(H_d2 + i - 1);
                    const int32x4_t i1_left = vld1q_s32(I1_d1 + i);
                    const int32x4_t i2_left = vld1q_s32(I2_d1 + i);
                    const int32x4_t d1_up   = vld1q_s32(D1_d1 + i - 1);
                    const int32x4_t d2_up   = vld1q_s32(D2_d1 + i - 1);

                    const int32x4_t i1 = vminq_s32(vaddq_s32(h_left, v_OE1), vaddq_s32(i1_left, v_E1));
                    const int32x4_t i2 = vminq_s32(vaddq_s32(h_left, v_OE2), vaddq_s32(i2_left, v_E2));
                    const int32x4_t d1 = vminq_s32(vaddq_s32(h_up,   v_OE1), vaddq_s32(d1_up,   v_E1));
                    const int32x4_t d2 = vminq_s32(vaddq_s32(h_up,   v_OE2), vaddq_s32(d2_up,   v_E2));

                    uint32_t raw_a, raw_b;
                    std::memcpy(&raw_a, A + i - 1, 4);
                    std::memcpy(&raw_b, b_ptr + i, 4);
                    const uint8x8_t eq8 = vceq_u8(
                        vreinterpret_u8_u32(vdup_n_u32(raw_a)),
                        vreinterpret_u8_u32(vdup_n_u32(raw_b)));
                    const int32x4_t mask32 = vmovl_s16(vget_low_s16(vmovl_s8(vreinterpret_s8_u8(eq8))));
                    const int32x4_t sub = vbicq_s32(v_X, mask32);

                    const int32x4_t h = vminq_s32(
                        vaddq_s32(h_diag, sub),
                        vminq_s32(vminq_s32(i1, i2), vminq_s32(d1, d2)));

                    vst1q_s32(I1_cur + i, i1);
                    vst1q_s32(I2_cur + i, i2);
                    vst1q_s32(D1_cur + i, d1);
                    vst1q_s32(D2_cur + i, d2);
                    vst1q_s32(H_cur  + i, h);
                }
#endif
            }
            for (; i <= i_hi; ++i) {
                const int32_t i1 = std::min(sadd(H_d1[i], OE1), sadd(I1_d1[i], E1));
                const int32_t i2 = std::min(sadd(H_d1[i], OE2), sadd(I2_d1[i], E2));
                const int32_t d1 = std::min(sadd(H_d1[i - 1], OE1), sadd(D1_d1[i - 1], E1));
                const int32_t d2 = std::min(sadd(H_d1[i - 1], OE2), sadd(D2_d1[i - 1], E2));
                const int32_t sub = (A[i - 1] == b_ptr[i]) ? 0 : X;
                const int32_t h = std::min(sadd(H_d2[i - 1], sub), std::min(std::min(i1, i2), std::min(d1, d2)));
                I1_cur[i] = i1; I2_cur[i] = i2; D1_cur[i] = d1; D2_cur[i] = d2; H_cur[i] = h;
            }
        }

        if (d <= n) {
            I1_cur[d] = I2_cur[d] = HB_INF;
            D1_cur[d] = std::min(sadd(H_d1[d - 1], OE1), sadd(D1_d1[d - 1], E1));
            D2_cur[d] = std::min(sadd(H_d1[d - 1], OE2), sadd(D2_d1[d - 1], E2));
            H_cur[d]  = std::min(D1_cur[d], D2_cur[d]);
        }

        if (d >= m) {
            const size_t i_out = d - m;
            out_H[i_out]  = (H_cur[i_out]  >= HB_INF) ? HB_INF : H_cur[i_out];
            out_I1[i_out] = (I1_cur[i_out] >= HB_INF) ? HB_INF : I1_cur[i_out];
            out_I2[i_out] = (I2_cur[i_out] >= HB_INF) ? HB_INF : I2_cur[i_out];
        }

        int32_t* tmp = H_d2; H_d2 = H_d1; H_d1 = H_cur; H_cur = tmp;
        std::swap(I1_d1, I1_cur); std::swap(I2_d1, I2_cur);
        std::swap(D1_d1, D1_cur); std::swap(D2_d1, D2_cur);
    }
}

// Linear-space 5-state anti-diagonal DP sweep computing final column into out_{H,I1,I2}[0..n].
inline void hb_sweep_column(
    const char* A, size_t n,
    const char* B, size_t m,
    uint8_t init_state,
    const HirschbergPenalties& p,
    HirschbergWorkspace& ws,
    std::vector<int32_t>& out_H,
    std::vector<int32_t>& out_I1,
    std::vector<int32_t>& out_I2)
{
    const size_t N1 = n + 1;
    out_H.resize(N1); out_I1.resize(N1); out_I2.resize(N1);

    if (m == 0) {
        std::fill(out_H.begin(), out_H.end(), HB_INF);
        std::fill(out_I1.begin(), out_I1.end(), HB_INF);
        std::fill(out_I2.begin(), out_I2.end(), HB_INF);
        if (init_state == HB_STATE_H) {
            out_H[0] = 0;
            for (size_t i = 1; i <= n; ++i) {
                out_H[i] = std::min(p.O1 + static_cast<int32_t>(i) * p.E1,
                                    p.O2 + static_cast<int32_t>(i) * p.E2);
            }
        } else if (init_state == HB_STATE_I1) {
            out_I1[0] = 0;
        } else {
            out_I2[0] = 0;
        }
        return;
    }

    ws.sweep_b_rev.assign(B, m);
    std::reverse(ws.sweep_b_rev.begin(), ws.sweep_b_rev.end());
    const char* B_rev = ws.sweep_b_rev.data();

    const int32_t X = p.X, O1 = p.O1, E1 = p.E1, O2 = p.O2, E2 = p.E2;
    const uint64_t max_finite =
        4ULL * static_cast<uint64_t>(std::max(0, std::max(O1, O2))) +
        4ULL * static_cast<uint64_t>(std::max(0, std::max(E1, E2))) +
        static_cast<uint64_t>(n + m) * static_cast<uint64_t>(std::max(0, E2)) +
        static_cast<uint64_t>(std::max<int32_t>(0, X));

    if (O1 >= 0 && O2 >= 0 && E1 >= E2 && E2 > 0 && X >= 0 && max_finite < 65000ULL) {
        hb_sweep_antidiag_u16(A, n, B_rev, m, init_state, p, ws, out_H, out_I1, out_I2);
    } else {
        hb_sweep_antidiag_i32(A, n, B_rev, m, init_state, p, ws, out_H, out_I1, out_I2);
    }
}

inline int32_t hb_pick(int32_t a, int32_t b, uint8_t& dir) {
    if (a <= b) { dir = 0; return a; }
    dir = 1;
    return b;
}

// Base-case exact 5-state traceback for small subproblems: (n+1)*(m+1) <= 16384
inline void hb_solve_small(
    const char* A, size_t n,
    const char* B, size_t m,
    uint8_t start_state, uint8_t end_state, bool swap_id,
    const HirschbergPenalties& p, HirschbergWorkspace& ws,
    std::vector<char>& cigar_rev_out)
{
    const size_t N1 = n + 1, M1 = m + 1;
    ws.bt.resize(N1 * M1 * 5);
    ws.base_H.resize(N1); ws.base_I1.resize(N1); ws.base_I2.resize(N1);
    ws.base_D1.resize(N1); ws.base_D2.resize(N1);
    ws.base_pH.resize(N1); ws.base_pI1.resize(N1); ws.base_pI2.resize(N1);

    int32_t *pH = ws.base_pH.data(), *pI1 = ws.base_pI1.data(), *pI2 = ws.base_pI2.data();
    int32_t *cH = ws.base_H.data(),  *cI1 = ws.base_I1.data(),  *cI2 = ws.base_I2.data();
    int32_t *cD1 = ws.base_D1.data(), *cD2 = ws.base_D2.data();
    uint8_t* bt = ws.bt.data();

    const int32_t X = p.X, O1 = p.O1, E1 = p.E1, OE1 = O1 + E1, O2 = p.O2, E2 = p.E2, OE2 = O2 + E2;

    for (size_t i = 0; i <= n; ++i) pH[i] = pI1[i] = pI2[i] = cD1[i] = cD2[i] = HB_INF;
    if (start_state == HB_STATE_H) {
        pH[0] = 0;
        for (size_t i = 1; i <= n; ++i) {
            int32_t d1 = O1 + static_cast<int32_t>(i) * E1;
            int32_t d2 = O2 + static_cast<int32_t>(i) * E2;
            cD1[i] = d1; cD2[i] = d2;
            bt[i * M1 * 5 + 3] = bt[i * M1 * 5 + 4] = (i == 1) ? 0 : 1;
            bt[i * M1 * 5 + 0] = (d1 <= d2) ? 3 : 4;
            pH[i] = std::min(d1, d2);
        }
    } else {
        (start_state == HB_STATE_I1 ? pI1[0] : pI2[0]) = 0;
    }

    for (size_t j = 1; j <= m; ++j) {
        const char bj = B[j - 1];
        const size_t idx0 = j * 5;
        cI1[0] = hb_pick(pH[0] + OE1, pI1[0] + E1, bt[idx0 + 1]);
        cI2[0] = hb_pick(pH[0] + OE2, pI2[0] + E2, bt[idx0 + 2]);
        bt[idx0 + 0] = (cI1[0] <= cI2[0]) ? 1 : 2;
        cH[0] = std::min(cI1[0], cI2[0]);
        cD1[0] = cD2[0] = HB_INF;

        for (size_t i = 1; i <= n; ++i) {
            const size_t idx = (i * M1 + j) * 5;
            cI1[i] = hb_pick(pH[i] + OE1, pI1[i] + E1, bt[idx + 1]);
            cI2[i] = hb_pick(pH[i] + OE2, pI2[i] + E2, bt[idx + 2]);
            cD1[i] = hb_pick(cH[i - 1] + OE1, cD1[i - 1] + E1, bt[idx + 3]);
            cD2[i] = hb_pick(cH[i - 1] + OE2, cD2[i - 1] + E2, bt[idx + 4]);

            int32_t best = pH[i - 1] + (A[i - 1] == bj ? 0 : X);
            uint8_t src = 0;
            if (cI1[i] < best) { best = cI1[i]; src = 1; }
            if (cI2[i] < best) { best = cI2[i]; src = 2; }
            if (cD1[i] < best) { best = cD1[i]; src = 3; }
            if (cD2[i] < best) { best = cD2[i]; src = 4; }
            cH[i] = best;
            bt[idx] = src;
        }
        std::swap(pH, cH); std::swap(pI1, cI1); std::swap(pI2, cI2);
    }

    const char ins_ch = swap_id ? 'D' : 'I';
    const char del_ch = swap_id ? 'I' : 'D';
    size_t i = n, j = m;
    uint8_t st = end_state;
    const size_t start_len = cigar_rev_out.size();
    while (i > 0 || j > 0) {
        const uint8_t bp = bt[(i * M1 + j) * 5 + st];
        if (st == 0) {
            if (bp == 0) { cigar_rev_out.push_back((A[i - 1] == B[j - 1]) ? 'M' : 'X'); --i; --j; }
            else st = bp;
        } else {
            cigar_rev_out.push_back((st <= 2) ? ins_ch : del_ch);
            if (st <= 2) --j; else --i;
            if (bp == 0) st = 0;
        }
    }
    std::reverse(cigar_rev_out.begin() + start_len, cigar_rev_out.end());
}

// Exact O(n) solver when m == 1
inline void hb_solve_m1(
    const char* A, size_t n, char b0,
    uint8_t start_state, uint8_t end_state, bool swap_id,
    const HirschbergPenalties& p, std::vector<char>& cigar_out)
{
    const char ins_ch = swap_id ? 'D' : 'I';
    const char del_ch = swap_id ? 'I' : 'D';
    if (n == 0) { cigar_out.push_back(ins_ch); return; }

    if (start_state != HB_STATE_H || end_state != HB_STATE_H) {
        if (end_state == HB_STATE_I1 || end_state == HB_STATE_I2) {
            cigar_out.insert(cigar_out.end(), n, del_ch);
            cigar_out.push_back(ins_ch);
        } else {
            cigar_out.push_back(ins_ch);
            cigar_out.insert(cigar_out.end(), n, del_ch);
        }
        return;
    }

    auto gap_cost = [&](size_t len) -> int32_t {
        if (len == 0) return 0;
        return std::min(p.O1 + static_cast<int32_t>(len) * p.E1, p.O2 + static_cast<int32_t>(len) * p.E2);
    };
    int32_t best_cost = gap_cost(n) + std::min(p.O1 + p.E1, p.O2 + p.E2);
    ssize_t best_k = -1;
    for (size_t k = 0; k < n; ++k) {
        int32_t c = gap_cost(k) + (A[k] == b0 ? 0 : p.X) + gap_cost(n - 1 - k);
        if (c < best_cost) { best_cost = c; best_k = static_cast<ssize_t>(k); }
    }
    if (best_k < 0) {
        cigar_out.insert(cigar_out.end(), n, del_ch);
        cigar_out.push_back(ins_ch);
    } else {
        const size_t k = static_cast<size_t>(best_k);
        cigar_out.insert(cigar_out.end(), k, del_ch);
        cigar_out.push_back(A[k] == b0 ? 'M' : 'X');
        cigar_out.insert(cigar_out.end(), n - 1 - k, del_ch);
    }
}

inline void hb_recurse(
    const char* A_fwd, const char* A_rev, size_t n, size_t a_off, size_t a_tot,
    const char* B_fwd, const char* B_rev, size_t m, size_t b_off, size_t b_tot,
    uint8_t start_state, uint8_t end_state, bool swap_id,
    const HirschbergPenalties& p, HirschbergWorkspace& ws, std::vector<char>& cigar_out)
{
    const char ins_ch = swap_id ? 'D' : 'I';
    const char del_ch = swap_id ? 'I' : 'D';
    if (n == 0) { cigar_out.insert(cigar_out.end(), m, ins_ch); return; }
    if (m == 0) { cigar_out.insert(cigar_out.end(), n, del_ch); return; }
    if ((n + 1) * (m + 1) <= 16384) {
        hb_solve_small(A_fwd + a_off, n, B_fwd + b_off, m, start_state, end_state, swap_id, p, ws, cigar_out);
        return;
    }
    if (m == 1) {
        hb_solve_m1(A_fwd + a_off, n, B_fwd[b_off], start_state, end_state, swap_id, p, cigar_out);
        return;
    }

    const size_t b_left = m / 2, b_right = m - b_left;
    hb_sweep_column(A_fwd + a_off, n, B_fwd + b_off, b_left, start_state, p, ws, ws.fwd_H, ws.fwd_I1, ws.fwd_I2);
    hb_sweep_column(A_rev + (a_tot - a_off - n), n, B_rev + (b_tot - b_off - m), b_right,
                    end_state, p, ws, ws.rev_H, ws.rev_I1, ws.rev_I2);

    int32_t best_score = HB_INF;
    size_t best_i = 0;
    uint8_t best_state = HB_STATE_H;
    for (size_t i = 0; i <= n; ++i) {
        const size_t ri = n - i;
        const int32_t sH = ws.fwd_H[i] + ws.rev_H[ri];
        if (sH < best_score) { best_score = sH; best_i = i; best_state = HB_STATE_H; }
        const int32_t sI1 = ws.fwd_I1[i] + ws.rev_I1[ri] - p.O1;
        if (sI1 < best_score) { best_score = sI1; best_i = i; best_state = HB_STATE_I1; }
        const int32_t sI2 = ws.fwd_I2[i] + ws.rev_I2[ri] - p.O2;
        if (sI2 < best_score) { best_score = sI2; best_i = i; best_state = HB_STATE_I2; }
    }

    hb_recurse(A_fwd, A_rev, best_i, a_off, a_tot, B_fwd, B_rev, b_left, b_off, b_tot,
               start_state, best_state, swap_id, p, ws, cigar_out);
    hb_recurse(A_fwd, A_rev, n - best_i, a_off + best_i, a_tot, B_fwd, B_rev, b_right, b_off + b_left, b_tot,
               best_state, end_state, swap_id, p, ws, cigar_out);
}

} // namespace detail

// Exact linear-space global alignment under gap_affine_2p penalties.
// Appends unpacked CIGAR operations ('M', 'X', 'I', 'D') matching WFA2 semantics.
inline void hirschberg_affine2p(
    const char* pattern, size_t pattern_len,
    const char* text, size_t text_len,
    const HirschbergPenalties& penalties,
    HirschbergWorkspace& ws,
    std::vector<char>& cigar_out)
{
    if (pattern_len == 0) { cigar_out.insert(cigar_out.end(), text_len, 'I'); return; }
    if (text_len == 0)    { cigar_out.insert(cigar_out.end(), pattern_len, 'D'); return; }

    const bool swap_id = (pattern_len > text_len);
    const char* A_fwd = swap_id ? text : pattern;
    const size_t n    = swap_id ? text_len : pattern_len;
    const char* B_fwd = swap_id ? pattern : text;
    const size_t m    = swap_id ? pattern_len : text_len;

    ws.a_rev.assign(A_fwd, n);
    std::reverse(ws.a_rev.begin(), ws.a_rev.end());
    ws.b_rev.assign(B_fwd, m);
    std::reverse(ws.b_rev.begin(), ws.b_rev.end());

    cigar_out.reserve(cigar_out.size() + pattern_len + text_len);
    detail::hb_recurse(
        A_fwd, ws.a_rev.data(), n, 0, n,
        B_fwd, ws.b_rev.data(), m, 0, m,
        detail::HB_STATE_H, detail::HB_STATE_H,
        swap_id, penalties, ws, cigar_out);
}

} // namespace vcflib
