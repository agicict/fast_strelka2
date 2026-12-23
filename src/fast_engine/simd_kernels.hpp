//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <cstddef>
#include <cstdint>

struct base_call;

namespace fast_strelka {

enum class SimdLevel : int {
    Auto = 0,
    Scalar = 1,
    SSE42 = 2,
    AVX2 = 3,
    AVX512 = 4
};

// Runtime ISA dispatch control (default Auto uses __builtin_cpu_supports).
void setSimdLevel(SimdLevel lvl);
SimdLevel getActiveSimdLevel();
bool isSimdLevelSupported(SimdLevel lvl);
const char* simdLevelName(SimdLevel lvl);
SimdLevel parseSimdLevel(const char* name);

// K1a: Germline diploid genotype likelihood accumulation over DIGT::SIZE (10) floats.
// Accumulates strictly in i = 0..nCalls-1 order (0 ULP bit-identical to original blt_float_t loop).
void accumulateDiploidGtLhood(
    const base_call* calls,
    const float* lnDe,
    size_t nCalls,
    const float* val1Tab,
    const float* val2Tab,
    unsigned refGt,
    bool isStrandSpecific,
    bool isSsFwd,
    float lhood[10]);

// K1b: Germline biased het-ratio likelihood accumulation over the 6 het genotypes (GT 4..9).
// hetValTab layout: [qscore * 2 + 0] = val_high[1], [qscore * 2 + 1] = val_high[2], qscore in 0..63.
void accumulateHetRatioLhood(
    const base_call* calls,
    const float* lnDe,
    size_t nCalls,
    const float* hetValTab,
    unsigned refGt,
    bool isStrandSpecific,
    bool isSsFwd,
    float lhoodHigh[6],
    float lhoodLow[6]);

// K1b-multi: Single-pass fused biased het-ratio accumulation across ALL nSteps ratios.
// hetValTabs layout: [step * 128 + qscore * 2 + {0, 1}], step in 0..nSteps-1.
// lhoodHighAll / lhoodLowAll layout: [step * 6 + h], h in 0..5.
void accumulateHetRatioLhoodMulti(
    const base_call* calls,
    const float* lnDe,
    size_t nCalls,
    const float* hetValTabs,
    unsigned nSteps,
    unsigned refGt,
    bool isStrandSpecific,
    bool isSsFwd,
    float* lhoodHighAll,
    float* lhoodLowAll);

// K2a: Somatic diploid het-grid likelihood accumulation across hetResolution ratios (float).
// cvTab layout: [hetIdx * 128 + qscore * 2 + {0, 1}], where 0 = match@het_ratio, 1 = match@chet_ratio.
void accumulateSomaticHetGridLhood(
    const base_call* calls,
    size_t nCalls,
    unsigned refGt,
    unsigned hetResolution,
    const float* cvTab,
    float* lhood);

// K2b: Somatic strand-specific ratio likelihood accumulation (float).
// cvTab layout: [qscore * 2 + {0=ref on-strand, 1=alt on-strand}].
void accumulateSomaticStrandRatioLhood(
    const base_call* calls,
    size_t nCalls,
    unsigned refGt,
    const float* cvTab,
    const float* lnCompTab,
    const float* lnErrThirdTab,
    float& lhoodFwd,
    float& lhoodRev);

// K3: Devirtualized + SIMD read-vs-ref match segment scoring (double accumulator, exact order).
void scoreMatchSegmentFast(
    const uint8_t* bamPacked,
    unsigned readOffset,
    unsigned segLength,
    const uint8_t* qual,
    const char* refPtr,
    const double* lnCompErrTab,
    const double* lnErrThirdTab,
    double& lnp);

// K4: Vectorized ASCII uppercase + strict ACGTN fast path.
bool standardizeRefSeqFast(char* data, size_t len);

// Explicit level-selectable entry points for unit tests (test_simd_kernels).
void accumulateDiploidGtLhoodLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* val1Tab, const float* val2Tab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhood[10]);

void accumulateHetRatioLhoodLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTab, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float lhoodHigh[6], float lhoodLow[6]);

void accumulateHetRatioLhoodMultiLevel(
    SimdLevel lvl, const base_call* calls, const float* lnDe, size_t nCalls,
    const float* hetValTabs, unsigned nSteps, unsigned refGt,
    bool isStrandSpecific, bool isSsFwd, float* lhoodHighAll, float* lhoodLowAll);

void accumulateSomaticHetGridLhoodLevel(
    SimdLevel lvl, const base_call* calls, size_t nCalls, unsigned refGt,
    unsigned hetResolution, const float* cvTab, float* lhood);

void accumulateSomaticStrandRatioLhoodLevel(
    SimdLevel lvl, const base_call* calls, size_t nCalls, unsigned refGt,
    const float* cvTab, const float* lnCompTab, const float* lnErrThirdTab,
    float& lhoodFwd, float& lhoodRev);

void scoreMatchSegmentFastLevel(
    SimdLevel lvl, const uint8_t* bamPacked, unsigned readOffset, unsigned segLength,
    const uint8_t* qual, const char* refPtr,
    const double* lnCompErrTab, const double* lnErrThirdTab, double& lnp);

bool standardizeRefSeqFastLevel(SimdLevel lvl, char* data, size_t len);

} // namespace fast_strelka
