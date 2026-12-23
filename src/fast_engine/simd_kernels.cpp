//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#include "simd_kernels.hpp"
#include "blt_common/snp_pos_info.hh"

#include <atomic>
#include <cstring>
#include <stdexcept>
#include <string>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#define FS_X86_64 1
#else
#define FS_X86_64 0
#endif

#if defined(__GNUC__) || defined(__clang__)
#define FS_NOINLINE __attribute__((noinline))
#else
#define FS_NOINLINE
#endif

namespace fast_strelka {

namespace {

alignas(64) constexpr uint8_t kDigtExpect2[4][10] = {
    {2, 0, 0, 0, 1, 1, 1, 0, 0, 0}, // A
    {0, 2, 0, 0, 1, 0, 0, 1, 1, 0}, // C
    {0, 0, 2, 0, 0, 1, 0, 1, 0, 1}, // G
    {0, 0, 0, 2, 0, 0, 1, 0, 1, 1}  // T
};

alignas(64) constexpr uint8_t kDigtBiasHigh[4][6] = {
    {1, 1, 1, 0, 0, 0}, // A
    {2, 0, 0, 1, 1, 0}, // C
    {0, 2, 0, 2, 0, 1}, // G
    {0, 0, 2, 0, 2, 2}  // T
};

alignas(64) constexpr uint8_t kDigtBiasLow[4][6] = {
    {2, 2, 2, 0, 0, 0}, // A
    {1, 0, 0, 2, 2, 0}, // C
    {0, 1, 0, 1, 0, 2}, // G
    {0, 0, 1, 0, 1, 1}  // T
};

alignas(64) constexpr uint8_t kCharToBamCode[256] = {
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15, 0,15,15,
    15, 1,15, 2,15,15,15, 4,15,15,15,15,15,15,15,15,
    15,15,15,15, 8,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,
    15,15,15,15,15,15,15,15,15,15,15,15,15,15,15,15
};

alignas(16) constexpr int8_t kBamCodeToChar[16] = {
    '=', 'A', 'C', 'N', 'G', 'N', 'N', 'N', 'T', 'N', 'N', 'N', 'N', 'N', 'N', 'N'
};

SimdLevel detectBestSimdLevel() {
#if FS_X86_64 && (defined(__GNUC__) || defined(__clang__))
    if (__builtin_cpu_supports("avx512f")) return SimdLevel::AVX512;
    if (__builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma")) return SimdLevel::AVX2;
    if (__builtin_cpu_supports("sse4.2")) return SimdLevel::SSE42;
#endif
    return SimdLevel::Scalar;
}

std::atomic<int> gSimdLevelOverride{static_cast<int>(SimdLevel::Auto)};
std::atomic<int> gResolvedSimdLevel{0};

} // namespace

bool isSimdLevelSupported(SimdLevel lvl) {
    switch (lvl) {
        case SimdLevel::Auto:
        case SimdLevel::Scalar:
            return true;
#if FS_X86_64 && (defined(__GNUC__) || defined(__clang__))
        case SimdLevel::SSE42:
            return __builtin_cpu_supports("sse4.2");
        case SimdLevel::AVX2:
            return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
        case SimdLevel::AVX512:
            return __builtin_cpu_supports("avx512f");
#else
        default:
            return false;
#endif
    }
    return false;
}

void setSimdLevel(SimdLevel lvl) {
    if (!isSimdLevelSupported(lvl)) {
        throw std::runtime_error(std::string("Requested SIMD level not supported by this CPU: ") + simdLevelName(lvl));
    }
    gSimdLevelOverride.store(static_cast<int>(lvl), std::memory_order_release);
    SimdLevel resolved = (lvl == SimdLevel::Auto) ? detectBestSimdLevel() : lvl;
    gResolvedSimdLevel.store(static_cast<int>(resolved), std::memory_order_release);
}

SimdLevel getActiveSimdLevel() {
    int r = gResolvedSimdLevel.load(std::memory_order_acquire);
    if (r != 0) return static_cast<SimdLevel>(r);
    int ov = gSimdLevelOverride.load(std::memory_order_acquire);
    SimdLevel resolved = (ov == static_cast<int>(SimdLevel::Auto)) ? detectBestSimdLevel()
                                                                   : static_cast<SimdLevel>(ov);
    gResolvedSimdLevel.store(static_cast<int>(resolved), std::memory_order_release);
    return resolved;
}

const char* simdLevelName(SimdLevel lvl) {
    switch (lvl) {
        case SimdLevel::Auto:   return "auto";
        case SimdLevel::Scalar: return "scalar";
        case SimdLevel::SSE42:  return "sse42";
        case SimdLevel::AVX2:   return "avx2";
        case SimdLevel::AVX512: return "avx512";
        default:                return "unknown";
    }
}

SimdLevel parseSimdLevel(const char* name) {
    std::string s(name ? name : "auto");
    if (s == "auto") return SimdLevel::Auto;
    if (s == "scalar") return SimdLevel::Scalar;
    if (s == "sse42" || s == "sse4.2") return SimdLevel::SSE42;
    if (s == "avx2") return SimdLevel::AVX2;
    if (s == "avx512" || s == "avx-512") return SimdLevel::AVX512;
    throw std::runtime_error("Unknown --simd level: " + s + " (expected auto|scalar|sse42|avx2|avx512)");
}

// ---------------------------------------------------------------------------
// K1a: accumulateDiploidGtLhood (10 floats)
// ---------------------------------------------------------------------------
namespace {

FS_NOINLINE void k1a_scalar(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    for (unsigned gt = 0; gt < 10; ++gt) lhood[gt] = 0.0f;
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], val1Tab[q], val2Tab[q]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const float v = val[kDigtExpect2[obs][refGt]];
            for (unsigned gt = 0; gt < 10; ++gt) lhood[gt] += v;
        } else {
            const uint8_t* ex = kDigtExpect2[obs];
            for (unsigned gt = 0; gt < 10; ++gt) lhood[gt] += val[ex[gt]];
        }
    }
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k1a_sse42(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    __m128 a0 = _mm_setzero_ps(), a1 = _mm_setzero_ps(), a2 = _mm_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], val1Tab[q], val2Tab[q]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const __m128 vv = _mm_set1_ps(val[kDigtExpect2[obs][refGt]]);
            a0 = _mm_add_ps(a0, vv);
            a1 = _mm_add_ps(a1, vv);
            a2 = _mm_add_ps(a2, vv);
        } else {
            const uint8_t* ex = kDigtExpect2[obs];
            a0 = _mm_add_ps(a0, _mm_set_ps(val[ex[3]], val[ex[2]], val[ex[1]], val[ex[0]]));
            a1 = _mm_add_ps(a1, _mm_set_ps(val[ex[7]], val[ex[6]], val[ex[5]], val[ex[4]]));
            a2 = _mm_add_ps(a2, _mm_set_ps(0.0f, 0.0f, val[ex[9]], val[ex[8]]));
        }
    }
    alignas(16) float t[4];
    _mm_storeu_ps(lhood + 0, a0);
    _mm_storeu_ps(lhood + 4, a1);
    _mm_store_ps(t, a2);
    lhood[8] = t[0];
    lhood[9] = t[1];
}

__attribute__((target("avx2,fma"), noinline)) void k1a_avx2(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    __m256 a0 = _mm256_setzero_ps();
    __m128 a1 = _mm_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], val1Tab[q], val2Tab[q]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const float v = val[kDigtExpect2[obs][refGt]];
            a0 = _mm256_add_ps(a0, _mm256_set1_ps(v));
            a1 = _mm_add_ps(a1, _mm_set1_ps(v));
        } else {
            const uint8_t* ex = kDigtExpect2[obs];
            a0 = _mm256_add_ps(a0, _mm256_set_ps(
                val[ex[7]], val[ex[6]], val[ex[5]], val[ex[4]],
                val[ex[3]], val[ex[2]], val[ex[1]], val[ex[0]]));
            a1 = _mm_add_ps(a1, _mm_set_ps(0.0f, 0.0f, val[ex[9]], val[ex[8]]));
        }
    }
    alignas(16) float t[4];
    _mm256_storeu_ps(lhood + 0, a0);
    _mm_store_ps(t, a1);
    lhood[8] = t[0];
    lhood[9] = t[1];
}

__attribute__((target("avx512f"), noinline)) void k1a_avx512(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    __m512 a = _mm512_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], val1Tab[q], val2Tab[q]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            a = _mm512_add_ps(a, _mm512_set1_ps(val[kDigtExpect2[obs][refGt]]));
        } else {
            const uint8_t* ex = kDigtExpect2[obs];
            a = _mm512_add_ps(a, _mm512_set_ps(
                0.0f, 0.0f, 0.0f, 0.0f, 0.0f, 0.0f,
                val[ex[9]], val[ex[8]], val[ex[7]], val[ex[6]],
                val[ex[5]], val[ex[4]], val[ex[3]], val[ex[2]],
                val[ex[1]], val[ex[0]]));
        }
    }
    alignas(64) float t[16];
    _mm512_store_ps(t, a);
    for (unsigned g = 0; g < 10; ++g) lhood[g] = t[g];
}
#endif

// ---------------------------------------------------------------------------
// K1b: accumulateHetRatioLhood (6 high + 6 low floats = 12 floats)
// ---------------------------------------------------------------------------
FS_NOINLINE void k1b_scalar(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float lhoodHigh[6], float lhoodLow[6]) {
    (void)refGt;
    for (unsigned h = 0; h < 6; ++h) { lhoodHigh[h] = 0.0f; lhoodLow[h] = 0.0f; }
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], hetValTab[q * 2 + 0], hetValTab[q * 2 + 1]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            // Exact match to Strelka2 v2.9.10 original strand-bias behavior (val_high[3]=lhood_high[0]=0, low_remap[3]=0)
            const float vh = (obs == refGt) ? 0.0f : val[0];
            const float vl = val[0];
            for (unsigned h = 0; h < 6; ++h) {
                lhoodHigh[h] += vh;
                lhoodLow[h] += vl;
            }
        } else {
            const uint8_t* kh = kDigtBiasHigh[obs];
            const uint8_t* kl = kDigtBiasLow[obs];
            for (unsigned h = 0; h < 6; ++h) {
                lhoodHigh[h] += val[kh[h]];
                lhoodLow[h] += val[kl[h]];
            }
        }
    }
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k1b_sse42(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float lhoodHigh[6], float lhoodLow[6]) {
    (void)refGt;
    __m128 ah0 = _mm_setzero_ps(), ah1 = _mm_setzero_ps();
    __m128 al0 = _mm_setzero_ps(), al1 = _mm_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], hetValTab[q * 2 + 0], hetValTab[q * 2 + 1]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const __m128 vh = _mm_set1_ps((obs == refGt) ? 0.0f : val[0]);
            const __m128 vl = _mm_set1_ps(val[0]);
            ah0 = _mm_add_ps(ah0, vh); ah1 = _mm_add_ps(ah1, vh);
            al0 = _mm_add_ps(al0, vl); al1 = _mm_add_ps(al1, vl);
        } else {
            const uint8_t* kh = kDigtBiasHigh[obs];
            const uint8_t* kl = kDigtBiasLow[obs];
            ah0 = _mm_add_ps(ah0, _mm_set_ps(val[kh[3]], val[kh[2]], val[kh[1]], val[kh[0]]));
            ah1 = _mm_add_ps(ah1, _mm_set_ps(0.0f, 0.0f, val[kh[5]], val[kh[4]]));
            al0 = _mm_add_ps(al0, _mm_set_ps(val[kl[3]], val[kl[2]], val[kl[1]], val[kl[0]]));
            al1 = _mm_add_ps(al1, _mm_set_ps(0.0f, 0.0f, val[kl[5]], val[kl[4]]));
        }
    }
    alignas(16) float th[4], tl[4];
    _mm_storeu_ps(lhoodHigh + 0, ah0); _mm_store_ps(th, ah1); lhoodHigh[4] = th[0]; lhoodHigh[5] = th[1];
    _mm_storeu_ps(lhoodLow + 0, al0);  _mm_store_ps(tl, al1); lhoodLow[4] = tl[0];  lhoodLow[5] = tl[1];
}

__attribute__((target("avx2,fma"), noinline)) void k1b_avx2(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float lhoodHigh[6], float lhoodLow[6]) {
    (void)refGt;
    __m256 ah = _mm256_setzero_ps();
    __m256 al = _mm256_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], hetValTab[q * 2 + 0], hetValTab[q * 2 + 1]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const __m256 vh = _mm256_set1_ps((obs == refGt) ? 0.0f : val[0]);
            const __m256 vl = _mm256_set1_ps(val[0]);
            ah = _mm256_add_ps(ah, vh);
            al = _mm256_add_ps(al, vl);
        } else {
            const uint8_t* kh = kDigtBiasHigh[obs];
            const uint8_t* kl = kDigtBiasLow[obs];
            ah = _mm256_add_ps(ah, _mm256_set_ps(
                0.0f, 0.0f, val[kh[5]], val[kh[4]], val[kh[3]], val[kh[2]], val[kh[1]], val[kh[0]]));
            al = _mm256_add_ps(al, _mm256_set_ps(
                0.0f, 0.0f, val[kl[5]], val[kl[4]], val[kl[3]], val[kl[2]], val[kl[1]], val[kl[0]]));
        }
    }
    alignas(32) float th[8], tl[8];
    _mm256_store_ps(th, ah);
    _mm256_store_ps(tl, al);
    for (unsigned h = 0; h < 6; ++h) { lhoodHigh[h] = th[h]; lhoodLow[h] = tl[h]; }
}

__attribute__((target("avx512f"), noinline)) void k1b_avx512(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float lhoodHigh[6], float lhoodLow[6]) {
    (void)refGt;
    __m512 acc = _mm512_setzero_ps(); // [high0..5, 0, 0, low0..5, 0, 0]
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const float val[3] = {lnDe[i], hetValTab[q * 2 + 0], hetValTab[q * 2 + 1]};
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const float vh = (obs == refGt) ? 0.0f : val[0];
            const float vl = val[0];
            acc = _mm512_add_ps(acc, _mm512_set_ps(
                vl, vl, vl, vl, vl, vl, vl, vl,
                vh, vh, vh, vh, vh, vh, vh, vh));
        } else {
            const uint8_t* kh = kDigtBiasHigh[obs];
            const uint8_t* kl = kDigtBiasLow[obs];
            acc = _mm512_add_ps(acc, _mm512_set_ps(
                0.0f, 0.0f, val[kl[5]], val[kl[4]], val[kl[3]], val[kl[2]], val[kl[1]], val[kl[0]],
                0.0f, 0.0f, val[kh[5]], val[kh[4]], val[kh[3]], val[kh[2]], val[kh[1]], val[kh[0]]));
        }
    }
    alignas(64) float t[16];
    _mm512_store_ps(t, acc);
    for (unsigned h = 0; h < 6; ++h) {
        lhoodHigh[h] = t[h];
        lhoodLow[h] = t[8 + h];
    }
}
#endif

// ---------------------------------------------------------------------------
// K1b-multi: Single-pass fused biased het-ratio accumulation (permute-SIMD)
// ---------------------------------------------------------------------------
// For a 4-float source vector [v0, v1, v2, 0]:
//   AVX2 permutevar8x32 indices select {0,1,2} for the 6 het genotypes (AC,AG,AT,CG,CT,GT).
//   AVX-512 permutexvar_ps packs [high0..5, 0, 0, low0..5, 0, 0] in a single instruction!
alignas(32) constexpr int32_t kBiasPermHi8[4][8] = {
    {1, 1, 1, 0, 0, 0, 3, 3}, // A
    {2, 0, 0, 1, 1, 0, 3, 3}, // C
    {0, 2, 0, 2, 0, 1, 3, 3}, // G
    {0, 0, 2, 0, 2, 2, 3, 3}  // T
};
alignas(32) constexpr int32_t kBiasPermLo8[4][8] = {
    {2, 2, 2, 0, 0, 0, 3, 3}, // A
    {1, 0, 0, 2, 2, 0, 3, 3}, // C
    {0, 1, 0, 1, 0, 2, 3, 3}, // G
    {0, 0, 1, 0, 1, 1, 3, 3}  // T
};
alignas(64) constexpr int32_t kBiasPermHL16[4][16] = {
    {1, 1, 1, 0, 0, 0, 3, 3,  2, 2, 2, 0, 0, 0, 3, 3}, // A
    {2, 0, 0, 1, 1, 0, 3, 3,  1, 0, 0, 2, 2, 0, 3, 3}, // C
    {0, 2, 0, 2, 0, 1, 3, 3,  0, 1, 0, 1, 0, 2, 3, 3}, // G
    {0, 0, 2, 0, 2, 2, 3, 3,  0, 0, 1, 0, 1, 1, 3, 3}  // T
};

FS_NOINLINE void k1bm_scalar(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float* lhoodHighAll, float* lhoodLowAll) {
    for (unsigned s = 0; s < nSteps; ++s) {
        k1b_scalar(calls, lnDe, nCalls, hetValTabs + static_cast<size_t>(s) * 128u,
                   refGt, isStrandSpecific, isSsFwd,
                   lhoodHighAll + s * 6u, lhoodLowAll + s * 6u);
    }
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k1bm_sse42(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float* lhoodHighAll, float* lhoodLowAll) {
    if (nSteps == 0) return;
    constexpr unsigned kMaxStackSteps = 32;
    if (nSteps > kMaxStackSteps) {
        for (unsigned s = 0; s < nSteps; ++s) {
            k1b_sse42(calls, lnDe, nCalls, hetValTabs + static_cast<size_t>(s) * 128u,
                      refGt, isStrandSpecific, isSsFwd,
                      lhoodHighAll + s * 6u, lhoodLowAll + s * 6u);
        }
        return;
    }
    __m128 ah0[kMaxStackSteps], ah1[kMaxStackSteps], al0[kMaxStackSteps], al1[kMaxStackSteps];
    for (unsigned s = 0; s < nSteps; ++s) {
        ah0[s] = _mm_setzero_ps(); ah1[s] = _mm_setzero_ps();
        al0[s] = _mm_setzero_ps(); al1[s] = _mm_setzero_ps();
    }
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2u;
        const float v0 = lnDe[i];
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const __m128 vh = _mm_set1_ps((obs == refGt) ? 0.0f : v0);
            const __m128 vl = _mm_set1_ps(v0);
            for (unsigned s = 0; s < nSteps; ++s) {
                ah0[s] = _mm_add_ps(ah0[s], vh); ah1[s] = _mm_add_ps(ah1[s], vh);
                al0[s] = _mm_add_ps(al0[s], vl); al1[s] = _mm_add_ps(al1[s], vl);
            }
        } else {
            const uint8_t* kh = kDigtBiasHigh[obs];
            const uint8_t* kl = kDigtBiasLow[obs];
            for (unsigned s = 0; s < nSteps; ++s) {
                const float* tab = hetValTabs + static_cast<size_t>(s) * 128u + q2;
                const float val[3] = {v0, tab[0], tab[1]};
                ah0[s] = _mm_add_ps(ah0[s], _mm_set_ps(val[kh[3]], val[kh[2]], val[kh[1]], val[kh[0]]));
                ah1[s] = _mm_add_ps(ah1[s], _mm_set_ps(0.0f, 0.0f, val[kh[5]], val[kh[4]]));
                al0[s] = _mm_add_ps(al0[s], _mm_set_ps(val[kl[3]], val[kl[2]], val[kl[1]], val[kl[0]]));
                al1[s] = _mm_add_ps(al1[s], _mm_set_ps(0.0f, 0.0f, val[kl[5]], val[kl[4]]));
            }
        }
    }
    alignas(16) float th[4], tl[4];
    for (unsigned s = 0; s < nSteps; ++s) {
        _mm_storeu_ps(lhoodHighAll + s * 6u, ah0[s]);
        _mm_store_ps(th, ah1[s]);
        lhoodHighAll[s * 6u + 4] = th[0]; lhoodHighAll[s * 6u + 5] = th[1];
        _mm_storeu_ps(lhoodLowAll + s * 6u, al0[s]);
        _mm_store_ps(tl, al1[s]);
        lhoodLowAll[s * 6u + 4] = tl[0]; lhoodLowAll[s * 6u + 5] = tl[1];
    }
}

__attribute__((target("avx2,fma"), noinline)) void k1bm_avx2(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float* lhoodHighAll, float* lhoodLowAll) {
    if (nSteps == 0) return;
    constexpr unsigned kMaxStackSteps = 32;
    if (nSteps > kMaxStackSteps) {
        for (unsigned s = 0; s < nSteps; ++s) {
            k1b_avx2(calls, lnDe, nCalls, hetValTabs + static_cast<size_t>(s) * 128u,
                     refGt, isStrandSpecific, isSsFwd,
                     lhoodHighAll + s * 6u, lhoodLowAll + s * 6u);
        }
        return;
    }
    __m256 ah[kMaxStackSteps], al[kMaxStackSteps];
    for (unsigned s = 0; s < nSteps; ++s) {
        ah[s] = _mm256_setzero_ps();
        al[s] = _mm256_setzero_ps();
    }
    const __m256i pHi[4] = {
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermHi8[0])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermHi8[1])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermHi8[2])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermHi8[3]))
    };
    const __m256i pLo[4] = {
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermLo8[0])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermLo8[1])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermLo8[2])),
        _mm256_load_si256(reinterpret_cast<const __m256i*>(kBiasPermLo8[3]))
    };
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2u;
        const float v0 = lnDe[i];
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const __m256 vh = _mm256_set1_ps((obs == refGt) ? 0.0f : v0);
            const __m256 vl = _mm256_set1_ps(v0);
            for (unsigned s = 0; s < nSteps; ++s) {
                ah[s] = _mm256_add_ps(ah[s], vh);
                al[s] = _mm256_add_ps(al[s], vl);
            }
        } else {
            const __m256i permH = pHi[obs];
            const __m256i permL = pLo[obs];
            for (unsigned s = 0; s < nSteps; ++s) {
                const float* tab = hetValTabs + static_cast<size_t>(s) * 128u + q2;
                const __m256 v4 = _mm256_set_ps(0.0f, 0.0f, 0.0f, 0.0f, 0.0f, tab[1], tab[0], v0);
                ah[s] = _mm256_add_ps(ah[s], _mm256_permutevar8x32_ps(v4, permH));
                al[s] = _mm256_add_ps(al[s], _mm256_permutevar8x32_ps(v4, permL));
            }
        }
    }
    alignas(32) float th[8], tl[8];
    for (unsigned s = 0; s < nSteps; ++s) {
        _mm256_store_ps(th, ah[s]);
        _mm256_store_ps(tl, al[s]);
        for (unsigned h = 0; h < 6; ++h) {
            lhoodHighAll[s * 6u + h] = th[h];
            lhoodLowAll[s * 6u + h] = tl[h];
        }
    }
}

__attribute__((target("avx512f"), noinline)) void k1bm_avx512(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd,
    float* lhoodHighAll, float* lhoodLowAll) {
    if (nSteps == 0) return;
    constexpr unsigned kMaxStackSteps = 32;
    if (nSteps > kMaxStackSteps) {
        for (unsigned s = 0; s < nSteps; ++s) {
            k1b_avx512(calls, lnDe, nCalls, hetValTabs + static_cast<size_t>(s) * 128u,
                       refGt, isStrandSpecific, isSsFwd,
                       lhoodHighAll + s * 6u, lhoodLowAll + s * 6u);
        }
        return;
    }
    __m512 acc[kMaxStackSteps];
    for (unsigned s = 0; s < nSteps; ++s) acc[s] = _mm512_setzero_ps();
    const __m512i pHL[4] = {
        _mm512_load_si512(reinterpret_cast<const __m512i*>(kBiasPermHL16[0])),
        _mm512_load_si512(reinterpret_cast<const __m512i*>(kBiasPermHL16[1])),
        _mm512_load_si512(reinterpret_cast<const __m512i*>(kBiasPermHL16[2])),
        _mm512_load_si512(reinterpret_cast<const __m512i*>(kBiasPermHL16[3]))
    };
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2u;
        const float v0 = lnDe[i];
        const unsigned obs = bc.base_id;
        if (isStrandSpecific && (isSsFwd != static_cast<bool>(bc.is_fwd_strand))) {
            const float vh = (obs == refGt) ? 0.0f : v0;
            const __m512 vhl = _mm512_set_ps(
                v0, v0, v0, v0, v0, v0, v0, v0,
                vh, vh, vh, vh, vh, vh, vh, vh);
            for (unsigned s = 0; s < nSteps; ++s) {
                acc[s] = _mm512_add_ps(acc[s], vhl);
            }
        } else {
            const __m512i perm = pHL[obs];
            for (unsigned s = 0; s < nSteps; ++s) {
                const float* tab = hetValTabs + static_cast<size_t>(s) * 128u + q2;
                const __m512 v4 = _mm512_castps128_ps512(_mm_set_ps(0.0f, tab[1], tab[0], v0));
                acc[s] = _mm512_add_ps(acc[s], _mm512_permutexvar_ps(perm, v4));
            }
        }
    }
    alignas(64) float t[16];
    for (unsigned s = 0; s < nSteps; ++s) {
        _mm512_store_ps(t, acc[s]);
        for (unsigned h = 0; h < 6; ++h) {
            lhoodHighAll[s * 6u + h] = t[h];
            lhoodLowAll[s * 6u + h] = t[8 + h];
        }
    }
}
#endif

// ---------------------------------------------------------------------------
// K2a: accumulateSomaticHetGridLhood (float)
// ---------------------------------------------------------------------------
FS_NOINLINE void k2a_scalar(
    const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    const unsigned totalHet = hetResolution * 2;
    for (unsigned gt = 0; gt < totalHet; ++gt) lhood[gt] = 0.0f;
    for (unsigned h = 0; h < hetResolution; ++h) {
        const float* tab = cvTab + static_cast<size_t>(h) * 128;
        float lh = 0.0f, ll = 0.0f;
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            const float c0 = tab[q2 + 0];
            const float c1 = tab[q2 + 1];
            if (bc.base_id == refGt) { lh += c0; ll += c1; }
            else                     { lh += c1; ll += c0; }
        }
        lhood[totalHet - (h + 1)] = lh;
        lhood[h] = ll;
    }
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k2a_sse42(
    const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    const unsigned totalHet = hetResolution * 2;
    unsigned h = 0;
    for (; h + 4 <= hetResolution; h += 4) {
        const float* t0 = cvTab + static_cast<size_t>(h + 0) * 128;
        const float* t1 = cvTab + static_cast<size_t>(h + 1) * 128;
        const float* t2 = cvTab + static_cast<size_t>(h + 2) * 128;
        const float* t3 = cvTab + static_cast<size_t>(h + 3) * 128;
        __m128 vh = _mm_setzero_ps(), vl = _mm_setzero_ps();
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            const unsigned oH = (bc.base_id == refGt) ? 0u : 1u;
            const unsigned oL = oH ^ 1u;
            vh = _mm_add_ps(vh, _mm_set_ps(t3[q2 + oH], t2[q2 + oH], t1[q2 + oH], t0[q2 + oH]));
            vl = _mm_add_ps(vl, _mm_set_ps(t3[q2 + oL], t2[q2 + oL], t1[q2 + oL], t0[q2 + oL]));
        }
        alignas(16) float rh[4], rl[4];
        _mm_store_ps(rh, vh); _mm_store_ps(rl, vl);
        for (unsigned k = 0; k < 4; ++k) {
            lhood[totalHet - (h + k + 1)] = rh[k];
            lhood[h + k] = rl[k];
        }
    }
    for (; h < hetResolution; ++h) {
        const float* tab = cvTab + static_cast<size_t>(h) * 128;
        float lh = 0.0f, ll = 0.0f;
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            if (bc.base_id == refGt) { lh += tab[q2]; ll += tab[q2 + 1]; }
            else                     { lh += tab[q2 + 1]; ll += tab[q2]; }
        }
        lhood[totalHet - (h + 1)] = lh;
        lhood[h] = ll;
    }
}

__attribute__((target("avx2,fma"), noinline)) void k2a_avx2(
    const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    const unsigned totalHet = hetResolution * 2;
    unsigned h = 0;
    for (; h + 8 <= hetResolution; h += 8) {
        const float* t0 = cvTab + static_cast<size_t>(h + 0) * 128;
        const float* t1 = cvTab + static_cast<size_t>(h + 1) * 128;
        const float* t2 = cvTab + static_cast<size_t>(h + 2) * 128;
        const float* t3 = cvTab + static_cast<size_t>(h + 3) * 128;
        const float* t4 = cvTab + static_cast<size_t>(h + 4) * 128;
        const float* t5 = cvTab + static_cast<size_t>(h + 5) * 128;
        const float* t6 = cvTab + static_cast<size_t>(h + 6) * 128;
        const float* t7 = cvTab + static_cast<size_t>(h + 7) * 128;
        __m256 vh = _mm256_setzero_ps(), vl = _mm256_setzero_ps();
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            const unsigned oH = (bc.base_id == refGt) ? 0u : 1u;
            const unsigned oL = oH ^ 1u;
            vh = _mm256_add_ps(vh, _mm256_set_ps(
                t7[q2 + oH], t6[q2 + oH], t5[q2 + oH], t4[q2 + oH],
                t3[q2 + oH], t2[q2 + oH], t1[q2 + oH], t0[q2 + oH]));
            vl = _mm256_add_ps(vl, _mm256_set_ps(
                t7[q2 + oL], t6[q2 + oL], t5[q2 + oL], t4[q2 + oL],
                t3[q2 + oL], t2[q2 + oL], t1[q2 + oL], t0[q2 + oL]));
        }
        alignas(32) float rh[8], rl[8];
        _mm256_store_ps(rh, vh); _mm256_store_ps(rl, vl);
        for (unsigned k = 0; k < 8; ++k) {
            lhood[totalHet - (h + k + 1)] = rh[k];
            lhood[h + k] = rl[k];
        }
    }
    for (; h < hetResolution; ++h) {
        const float* tab = cvTab + static_cast<size_t>(h) * 128;
        float lh = 0.0f, ll = 0.0f;
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            if (bc.base_id == refGt) { lh += tab[q2]; ll += tab[q2 + 1]; }
            else                     { lh += tab[q2 + 1]; ll += tab[q2]; }
        }
        lhood[totalHet - (h + 1)] = lh;
        lhood[h] = ll;
    }
}

__attribute__((target("avx512f"), noinline)) void k2a_avx512(
    const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    const unsigned totalHet = hetResolution * 2;
    // Fast exact single-pass for typical hetResolution == 9 (fits in one 16-lane vector + 1 scalar)
    unsigned h = 0;
    for (; h + 8 <= hetResolution; h += 8) {
        const float* t0 = cvTab + static_cast<size_t>(h + 0) * 128;
        const float* t1 = cvTab + static_cast<size_t>(h + 1) * 128;
        const float* t2 = cvTab + static_cast<size_t>(h + 2) * 128;
        const float* t3 = cvTab + static_cast<size_t>(h + 3) * 128;
        const float* t4 = cvTab + static_cast<size_t>(h + 4) * 128;
        const float* t5 = cvTab + static_cast<size_t>(h + 5) * 128;
        const float* t6 = cvTab + static_cast<size_t>(h + 6) * 128;
        const float* t7 = cvTab + static_cast<size_t>(h + 7) * 128;
        __m512 vhl = _mm512_setzero_ps(); // [high0..7, low0..7]
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            const unsigned oH = (bc.base_id == refGt) ? 0u : 1u;
            const unsigned oL = oH ^ 1u;
            vhl = _mm512_add_ps(vhl, _mm512_set_ps(
                t7[q2 + oL], t6[q2 + oL], t5[q2 + oL], t4[q2 + oL],
                t3[q2 + oL], t2[q2 + oL], t1[q2 + oL], t0[q2 + oL],
                t7[q2 + oH], t6[q2 + oH], t5[q2 + oH], t4[q2 + oH],
                t3[q2 + oH], t2[q2 + oH], t1[q2 + oH], t0[q2 + oH]));
        }
        alignas(64) float r[16];
        _mm512_store_ps(r, vhl);
        for (unsigned k = 0; k < 8; ++k) {
            lhood[totalHet - (h + k + 1)] = r[k];
            lhood[h + k] = r[8 + k];
        }
    }
    for (; h < hetResolution; ++h) {
        const float* tab = cvTab + static_cast<size_t>(h) * 128;
        float lh = 0.0f, ll = 0.0f;
        for (size_t i = 0; i < nCalls; ++i) {
            const base_call& bc = calls[i];
            const unsigned q2 = static_cast<unsigned>(bc.get_qscore()) * 2;
            if (bc.base_id == refGt) { lh += tab[q2]; ll += tab[q2 + 1]; }
            else                     { lh += tab[q2 + 1]; ll += tab[q2]; }
        }
        lhood[totalHet - (h + 1)] = lh;
        lhood[h] = ll;
    }
}
#endif

// ---------------------------------------------------------------------------
// K2b: accumulateSomaticStrandRatioLhood (float)
// ---------------------------------------------------------------------------
FS_NOINLINE void k2b_scalar(
    const base_call* calls, size_t nCalls, unsigned refGt,
    const float* cvTab, const float* lnCompTab, const float* lnErrThirdTab,
    float& lhoodFwd, float& lhoodRev) {
    float lf = 0.0f, lr = 0.0f;
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const bool isRef = (bc.base_id == refGt);
        const float valOn = isRef ? cvTab[q * 2 + 0] : cvTab[q * 2 + 1];
        const float valOff = isRef ? lnCompTab[q] : lnErrThirdTab[q];
        lf += bc.is_fwd_strand ? valOn : valOff;
        lr += bc.is_fwd_strand ? valOff : valOn;
    }
    lhoodFwd = lf;
    lhoodRev = lr;
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k2b_sse42(
    const base_call* calls, size_t nCalls, unsigned refGt,
    const float* cvTab, const float* lnCompTab, const float* lnErrThirdTab,
    float& lhoodFwd, float& lhoodRev) {
    __m128 acc = _mm_setzero_ps();
    for (size_t i = 0; i < nCalls; ++i) {
        const base_call& bc = calls[i];
        const unsigned q = bc.get_qscore();
        const bool isRef = (bc.base_id == refGt);
        const float valOn = isRef ? cvTab[q * 2 + 0] : cvTab[q * 2 + 1];
        const float valOff = isRef ? lnCompTab[q] : lnErrThirdTab[q];
        const __m128 d = bc.is_fwd_strand ? _mm_set_ps(0.0f, 0.0f, valOff, valOn)
                                          : _mm_set_ps(0.0f, 0.0f, valOn, valOff);
        acc = _mm_add_ps(acc, d);
    }
    alignas(16) float out[4];
    _mm_store_ps(out, acc);
    lhoodFwd = out[0];
    lhoodRev = out[1];
}
#endif

// ---------------------------------------------------------------------------
// K3: scoreMatchSegmentFast (exact i = 0..segLength-1 accumulation order)
// ---------------------------------------------------------------------------
FS_NOINLINE void k3_scalar(
    const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp) {
    double acc = lnp;
    for (unsigned i = 0; i < segLength; ++i) {
        const unsigned rp = readOffset + i;
        const uint8_t sbase = (bamPacked[rp >> 1] >> ((1u - (rp & 1u)) << 2)) & 0xFu;
        if (sbase == 0xFu) continue;
        const uint8_t q = qual[rp];
        bool isRef = (sbase == 0u);
        if (!isRef) isRef = (sbase == kCharToBamCode[static_cast<uint8_t>(refPtr[i])]);
        acc += isRef ? lnCompErrTab[q] : lnErrThirdTab[q];
    }
    lnp = acc;
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) void k3_sse42(
    const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp) {
    const __m128i lut = _mm_loadu_si128(reinterpret_cast<const __m128i*>(kBamCodeToChar));
    const __m128i vAny = _mm_set1_epi8(15);
    const __m128i vN = _mm_set1_epi8('N');
    const __m128i vZero = _mm_setzero_si128();
    const __m128i vMask0F = _mm_set1_epi8(0x0F);

    double acc = lnp;
    unsigned i = 0;
    if ((readOffset & 1u) == 0u) {
        for (; i + 16 <= segLength; i += 16) {
            const uint8_t* bp = bamPacked + ((readOffset + i) >> 1);
            __m128i raw8 = _mm_loadl_epi64(reinterpret_cast<const __m128i*>(bp));
            __m128i hi = _mm_and_si128(_mm_srli_epi16(raw8, 4), vMask0F);
            __m128i lo = _mm_and_si128(raw8, vMask0F);
            __m128i codes = _mm_unpacklo_epi8(hi, lo);

            int anyMask = _mm_movemask_epi8(_mm_cmpeq_epi8(codes, vAny));
            if (anyMask == 0xFFFF) continue;

            __m128i readChars = _mm_shuffle_epi8(lut, codes);
            __m128i refChars = _mm_loadu_si128(reinterpret_cast<const __m128i*>(refPtr + i));
            __m128i isCodeRef = _mm_cmpeq_epi8(codes, vZero);
            __m128i charMatch = _mm_cmpeq_epi8(readChars, refChars);
            __m128i readIsN = _mm_cmpeq_epi8(readChars, vN);
            __m128i isRefVec = _mm_or_si128(isCodeRef, _mm_andnot_si128(readIsN, charMatch));

            int refMask = _mm_movemask_epi8(isRefVec);
            int activeMask = (~anyMask) & 0xFFFF;
            const uint8_t* qp = qual + readOffset + i;
            if (activeMask == 0xFFFF) {
                for (unsigned k = 0; k < 16; ++k) {
                    const uint8_t q = qp[k];
                    acc += ((refMask >> k) & 1) ? lnCompErrTab[q] : lnErrThirdTab[q];
                }
            } else {
                for (unsigned k = 0; k < 16; ++k) {
                    if (!((activeMask >> k) & 1)) continue;
                    const uint8_t q = qp[k];
                    acc += ((refMask >> k) & 1) ? lnCompErrTab[q] : lnErrThirdTab[q];
                }
            }
        }
    }
    for (; i < segLength; ++i) {
        const unsigned rp = readOffset + i;
        const uint8_t sbase = (bamPacked[rp >> 1] >> ((1u - (rp & 1u)) << 2)) & 0xFu;
        if (sbase == 0xFu) continue;
        const uint8_t q = qual[rp];
        bool isRef = (sbase == 0u);
        if (!isRef) isRef = (sbase == kCharToBamCode[static_cast<uint8_t>(refPtr[i])]);
        acc += isRef ? lnCompErrTab[q] : lnErrThirdTab[q];
    }
    lnp = acc;
}

__attribute__((target("avx2,fma"), noinline)) void k3_avx2(
    const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp) {
    const __m128i lut128 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(kBamCodeToChar));
    const __m256i lut = _mm256_broadcastsi128_si256(lut128);
    const __m256i vAny = _mm256_set1_epi8(15);
    const __m256i vN = _mm256_set1_epi8('N');
    const __m256i vZero = _mm256_setzero_si256();
    const __m256i vMask0F = _mm256_set1_epi8(0x0F);

    double acc = lnp;
    unsigned i = 0;
    if ((readOffset & 1u) == 0u) {
        for (; i + 32 <= segLength; i += 32) {
            const uint8_t* bp = bamPacked + ((readOffset + i) >> 1);
            __m128i raw16 = _mm_loadu_si128(reinterpret_cast<const __m128i*>(bp));
            __m256i rawExp = _mm256_cvtepu8_epi16(raw16);
            __m256i hi = _mm256_and_si256(_mm256_srli_epi16(rawExp, 4), vMask0F);
            __m256i lo = _mm256_slli_epi16(_mm256_and_si256(rawExp, vMask0F), 8);
            __m256i codes = _mm256_or_si256(hi, lo);

            int anyMask = _mm256_movemask_epi8(_mm256_cmpeq_epi8(codes, vAny));
            if (static_cast<uint32_t>(anyMask) == 0xFFFFFFFFu) continue;

            __m256i readChars = _mm256_shuffle_epi8(lut, codes);
            __m256i refChars = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(refPtr + i));
            __m256i isCodeRef = _mm256_cmpeq_epi8(codes, vZero);
            __m256i charMatch = _mm256_cmpeq_epi8(readChars, refChars);
            __m256i readIsN = _mm256_cmpeq_epi8(readChars, vN);
            __m256i isRefVec = _mm256_or_si256(isCodeRef, _mm256_andnot_si256(readIsN, charMatch));

            uint32_t refMask = static_cast<uint32_t>(_mm256_movemask_epi8(isRefVec));
            uint32_t activeMask = ~static_cast<uint32_t>(anyMask);
            const uint8_t* qp = qual + readOffset + i;
            if (activeMask == 0xFFFFFFFFu) {
                for (unsigned k = 0; k < 32; ++k) {
                    const uint8_t q = qp[k];
                    acc += ((refMask >> k) & 1u) ? lnCompErrTab[q] : lnErrThirdTab[q];
                }
            } else {
                for (unsigned k = 0; k < 32; ++k) {
                    if (!((activeMask >> k) & 1u)) continue;
                    const uint8_t q = qp[k];
                    acc += ((refMask >> k) & 1u) ? lnCompErrTab[q] : lnErrThirdTab[q];
                }
            }
        }
    }
    for (; i < segLength; ++i) {
        const unsigned rp = readOffset + i;
        const uint8_t sbase = (bamPacked[rp >> 1] >> ((1u - (rp & 1u)) << 2)) & 0xFu;
        if (sbase == 0xFu) continue;
        const uint8_t q = qual[rp];
        bool isRef = (sbase == 0u);
        if (!isRef) isRef = (sbase == kCharToBamCode[static_cast<uint8_t>(refPtr[i])]);
        acc += isRef ? lnCompErrTab[q] : lnErrThirdTab[q];
    }
    lnp = acc;
}
#endif

// ---------------------------------------------------------------------------
// K4: standardizeRefSeqFast
// ---------------------------------------------------------------------------
FS_NOINLINE bool k4_scalar(char* data, size_t len) {
    for (size_t i = 0; i < len; ++i) {
        unsigned char c = static_cast<unsigned char>(data[i]);
        if (c >= 'a' && c <= 'z') c = static_cast<unsigned char>(c - 32);
        if (!(c == 'A' || c == 'C' || c == 'G' || c == 'T' || c == 'N')) return false;
        data[i] = static_cast<char>(c);
    }
    return true;
}

#if FS_X86_64
__attribute__((target("sse4.2"), noinline)) bool k4_sse42(char* data, size_t len) {
    const __m128i vSubA = _mm_set1_epi8(static_cast<char>('a' - 128));
    const __m128i vHi = _mm_set1_epi8(static_cast<char>(26 - 128));
    const __m128i v32 = _mm_set1_epi8(32);
    const __m128i vA = _mm_set1_epi8('A');
    const __m128i vC = _mm_set1_epi8('C');
    const __m128i vG = _mm_set1_epi8('G');
    const __m128i vT = _mm_set1_epi8('T');
    const __m128i vN = _mm_set1_epi8('N');

    size_t i = 0;
    for (; i + 16 <= len; i += 16) {
        __m128i x = _mm_loadu_si128(reinterpret_cast<const __m128i*>(data + i));
        __m128i isLower = _mm_cmpgt_epi8(vHi, _mm_sub_epi8(x, vSubA));
        __m128i u = _mm_sub_epi8(x, _mm_and_si128(isLower, v32));
        __m128i ok = _mm_or_si128(
            _mm_or_si128(_mm_cmpeq_epi8(u, vA), _mm_cmpeq_epi8(u, vC)),
            _mm_or_si128(_mm_cmpeq_epi8(u, vG), _mm_or_si128(_mm_cmpeq_epi8(u, vT), _mm_cmpeq_epi8(u, vN))));
        if (_mm_movemask_epi8(ok) != 0xFFFF) return false;
        _mm_storeu_si128(reinterpret_cast<__m128i*>(data + i), u);
    }
    return k4_scalar(data + i, len - i);
}

__attribute__((target("avx2,fma"), noinline)) bool k4_avx2(char* data, size_t len) {
    const __m256i vSubA = _mm256_set1_epi8(static_cast<char>('a' - 128));
    const __m256i vHi = _mm256_set1_epi8(static_cast<char>(26 - 128));
    const __m256i v32 = _mm256_set1_epi8(32);
    const __m256i vA = _mm256_set1_epi8('A');
    const __m256i vC = _mm256_set1_epi8('C');
    const __m256i vG = _mm256_set1_epi8('G');
    const __m256i vT = _mm256_set1_epi8('T');
    const __m256i vN = _mm256_set1_epi8('N');

    size_t i = 0;
    for (; i + 32 <= len; i += 32) {
        __m256i x = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data + i));
        __m256i isLower = _mm256_cmpgt_epi8(vHi, _mm256_sub_epi8(x, vSubA));
        __m256i u = _mm256_sub_epi8(x, _mm256_and_si256(isLower, v32));
        __m256i ok = _mm256_or_si256(
            _mm256_or_si256(_mm256_cmpeq_epi8(u, vA), _mm256_cmpeq_epi8(u, vC)),
            _mm256_or_si256(_mm256_cmpeq_epi8(u, vG), _mm256_or_si256(_mm256_cmpeq_epi8(u, vT), _mm256_cmpeq_epi8(u, vN))));
        if (static_cast<uint32_t>(_mm256_movemask_epi8(ok)) != 0xFFFFFFFFu) return false;
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(data + i), u);
    }
    return k4_scalar(data + i, len - i);
}
#endif

} // namespace

// ---------------------------------------------------------------------------
// Public wrappers
// ---------------------------------------------------------------------------
void accumulateDiploidGtLhoodLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512) { k1a_avx512(calls, lnDe, nCalls, val1Tab, val2Tab, refGt, isStrandSpecific, isSsFwd, lhood); return; }
    if (lvl == SimdLevel::AVX2)   { k1a_avx2(calls, lnDe, nCalls, val1Tab, val2Tab, refGt, isStrandSpecific, isSsFwd, lhood); return; }
    if (lvl == SimdLevel::SSE42)  { k1a_sse42(calls, lnDe, nCalls, val1Tab, val2Tab, refGt, isStrandSpecific, isSsFwd, lhood); return; }
#endif
    k1a_scalar(calls, lnDe, nCalls, val1Tab, val2Tab, refGt, isStrandSpecific, isSsFwd, lhood);
}

void accumulateDiploidGtLhood(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]) {
    accumulateDiploidGtLhoodLevel(getActiveSimdLevel(), calls, lnDe, nCalls, val1Tab, val2Tab, refGt, isStrandSpecific, isSsFwd, lhood);
}

void accumulateHetRatioLhoodLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhoodHigh[6], float lhoodLow[6]) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512) { k1b_avx512(calls, lnDe, nCalls, hetValTab, refGt, isStrandSpecific, isSsFwd, lhoodHigh, lhoodLow); return; }
    if (lvl == SimdLevel::AVX2)   { k1b_avx2(calls, lnDe, nCalls, hetValTab, refGt, isStrandSpecific, isSsFwd, lhoodHigh, lhoodLow); return; }
    if (lvl == SimdLevel::SSE42)  { k1b_sse42(calls, lnDe, nCalls, hetValTab, refGt, isStrandSpecific, isSsFwd, lhoodHigh, lhoodLow); return; }
#endif
    k1b_scalar(calls, lnDe, nCalls, hetValTab, refGt, isStrandSpecific, isSsFwd, lhoodHigh, lhoodLow);
}

void accumulateHetRatioLhood(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhoodHigh[6], float lhoodLow[6]) {
    accumulateHetRatioLhoodLevel(getActiveSimdLevel(), calls, lnDe, nCalls, hetValTab, refGt, isStrandSpecific, isSsFwd, lhoodHigh, lhoodLow);
}

void accumulateHetRatioLhoodMultiLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float* lhoodHighAll, float* lhoodLowAll) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512) { k1bm_avx512(calls, lnDe, nCalls, hetValTabs, nSteps, refGt, isStrandSpecific, isSsFwd, lhoodHighAll, lhoodLowAll); return; }
    if (lvl == SimdLevel::AVX2)   { k1bm_avx2(calls, lnDe, nCalls, hetValTabs, nSteps, refGt, isStrandSpecific, isSsFwd, lhoodHighAll, lhoodLowAll); return; }
    if (lvl == SimdLevel::SSE42)  { k1bm_sse42(calls, lnDe, nCalls, hetValTabs, nSteps, refGt, isStrandSpecific, isSsFwd, lhoodHighAll, lhoodLowAll); return; }
#endif
    k1bm_scalar(calls, lnDe, nCalls, hetValTabs, nSteps, refGt, isStrandSpecific, isSsFwd, lhoodHighAll, lhoodLowAll);
}

void accumulateHetRatioLhoodMulti(
    const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float* lhoodHighAll, float* lhoodLowAll) {
    accumulateHetRatioLhoodMultiLevel(getActiveSimdLevel(), calls, lnDe, nCalls, hetValTabs, nSteps, refGt, isStrandSpecific, isSsFwd, lhoodHighAll, lhoodLowAll);
}

void accumulateSomaticHetGridLhoodLevel(
    SimdLevel lvl, const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512) { k2a_avx512(calls, nCalls, refGt, hetResolution, cvTab, lhood); return; }
    if (lvl == SimdLevel::AVX2)   { k2a_avx2(calls, nCalls, refGt, hetResolution, cvTab, lhood); return; }
    if (lvl == SimdLevel::SSE42)  { k2a_sse42(calls, nCalls, refGt, hetResolution, cvTab, lhood); return; }
#endif
    k2a_scalar(calls, nCalls, refGt, hetResolution, cvTab, lhood);
}

void accumulateSomaticHetGridLhood(
    const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood) {
    accumulateSomaticHetGridLhoodLevel(getActiveSimdLevel(), calls, nCalls, refGt, hetResolution, cvTab, lhood);
}

void accumulateSomaticStrandRatioLhoodLevel(
    SimdLevel lvl, const base_call* calls, size_t nCalls, unsigned refGt,
    const float* cvTab, const float* lnCompTab, const float* lnErrThirdTab,
    float& lhoodFwd, float& lhoodRev) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512 || lvl == SimdLevel::AVX2 || lvl == SimdLevel::SSE42) {
        k2b_sse42(calls, nCalls, refGt, cvTab, lnCompTab, lnErrThirdTab, lhoodFwd, lhoodRev);
        return;
    }
#endif
    k2b_scalar(calls, nCalls, refGt, cvTab, lnCompTab, lnErrThirdTab, lhoodFwd, lhoodRev);
}

void accumulateSomaticStrandRatioLhood(
    const base_call* calls, size_t nCalls, unsigned refGt,
    const float* cvTab, const float* lnCompTab, const float* lnErrThirdTab,
    float& lhoodFwd, float& lhoodRev) {
    accumulateSomaticStrandRatioLhoodLevel(getActiveSimdLevel(), calls, nCalls, refGt, cvTab, lnCompTab, lnErrThirdTab, lhoodFwd, lhoodRev);
}

void scoreMatchSegmentFastLevel(
    SimdLevel lvl, const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512 || lvl == SimdLevel::AVX2) {
        k3_avx2(bamPacked, readOffset, segLength, qual, refPtr, lnCompErrTab, lnErrThirdTab, lnp);
        return;
    }
    if (lvl == SimdLevel::SSE42) {
        k3_sse42(bamPacked, readOffset, segLength, qual, refPtr, lnCompErrTab, lnErrThirdTab, lnp);
        return;
    }
#endif
    k3_scalar(bamPacked, readOffset, segLength, qual, refPtr, lnCompErrTab, lnErrThirdTab, lnp);
}

void scoreMatchSegmentFast(
    const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp) {
    scoreMatchSegmentFastLevel(getActiveSimdLevel(), bamPacked, readOffset, segLength, qual, refPtr, lnCompErrTab, lnErrThirdTab, lnp);
}

bool standardizeRefSeqFastLevel(SimdLevel lvl, char* data, size_t len) {
    if (lvl == SimdLevel::Auto) lvl = getActiveSimdLevel();
#if FS_X86_64
    if (lvl == SimdLevel::AVX512 || lvl == SimdLevel::AVX2) return k4_avx2(data, len);
    if (lvl == SimdLevel::SSE42) return k4_sse42(data, len);
#endif
    return k4_scalar(data, len);
}

bool standardizeRefSeqFast(char* data, size_t len) {
    return standardizeRefSeqFastLevel(getActiveSimdLevel(), data, len);
}

} // namespace fast_strelka
