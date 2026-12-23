//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#include "simd_kernels.hpp"
#include "blt_common/snp_pos_info.hh"
#include "blt_util/qscore_cache.hh"

#include <cmath>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace fast_strelka;

namespace {

bool checkEqBits(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}
bool checkEqBitsF(float a, float b) {
    return std::memcmp(&a, &b, sizeof(float)) == 0;
}

void require(bool cond, const char* msg) {
    if (!cond) {
        std::cerr << "FAIL: " << msg << "\n";
        std::exit(1);
    }
}

} // namespace

int main() {
    const std::vector<SimdLevel> allLevels = {
        SimdLevel::Scalar, SimdLevel::SSE42, SimdLevel::AVX2, SimdLevel::AVX512
    };
    std::vector<SimdLevel> levels;
    for (auto l : allLevels) {
        if (isSimdLevelSupported(l)) {
            levels.push_back(l);
            std::cout << "Testing SIMD level: " << simdLevelName(l) << "\n";
        } else {
            std::cout << "Skipping unsupported SIMD level: " << simdLevelName(l) << "\n";
        }
    }

    std::mt19937 rng(20261222u);
    std::uniform_int_distribution<unsigned> distBase(0, 3);
    std::uniform_int_distribution<unsigned> distQ(0, 63);
    std::uniform_int_distribution<unsigned> distBool(0, 1);
    std::uniform_real_distribution<float> distLog(-15.0f, -0.001f);

    // Prepare realistic qscore tables
    float val1[64], val2[64], lnCompF[64], lnErr3F[64];
    double lnComp[71], lnErr3[71];
    const double lnThird = -std::log(3.0);
    const double lnHalf = std::log(0.5);
    for (unsigned q = 0; q <= 70; ++q) {
        lnComp[q] = qphred_to_ln_comp_error_prob(static_cast<int>(q));
        lnErr3[q] = qphred_to_ln_error_prob(static_cast<int>(q)) + lnThird;
    }
    for (unsigned q = 0; q < 64; ++q) {
        const float e = static_cast<float>(qphred_to_error_prob(static_cast<int>(q)));
        const float ce = 1.0f - e;
        lnCompF[q] = static_cast<float>(lnComp[q]);
        lnErr3F[q] = static_cast<float>(lnErr3[q]);
        val1[q] = static_cast<float>(std::log(ce + e / 3.0) + lnHalf);
        val2[q] = lnCompF[q];
    }

    constexpr unsigned kMaxHetRes = 12;
    std::vector<float> hetTab(kMaxHetRes * 128, 0.0f);
    for (unsigned h = 0; h < kMaxHetRes; ++h) {
        const float r = 0.05f + 0.04f * h;
        const float cr = 1.0f - r;
        for (unsigned q = 0; q < 64; ++q) {
            const float e = static_cast<float>(qphred_to_error_prob(static_cast<int>(q)));
            const float ce = 1.0f - e;
            hetTab[h * 128 + q * 2 + 0] = std::log(ce * r + (e / 3.0f) * cr);
            hetTab[h * 128 + q * 2 + 1] = std::log(ce * cr + (e / 3.0f) * r);
        }
    }

    const std::vector<size_t> testLens = {0, 1, 2, 7, 15, 16, 17, 31, 32, 33, 63, 64, 151, 500};

    // Test K1a, K1b, K2a, K2b
    for (int trial = 0; trial < 200; ++trial) {
        const size_t n = (trial < static_cast<int>(testLens.size()))
                             ? testLens[trial]
                             : (rng() % 300);
        std::vector<base_call> calls;
        std::vector<float> lnDe(n);
        calls.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            calls.emplace_back(
                static_cast<uint8_t>(distBase(rng)),
                static_cast<uint8_t>(distQ(rng)),
                distBool(rng) != 0,
                0, 0, false, false, false);
            lnDe[i] = distLog(rng);
        }
        const unsigned refGt = distBase(rng);
        const bool isSs = (trial % 3 == 1);
        const bool isFwd = (trial % 2 == 0);

        float refK1a[10], refK1bH[6], refK1bL[6];
        accumulateDiploidGtLhoodLevel(SimdLevel::Scalar, calls.data(), lnDe.data(), n, val1, val2, refGt, isSs, isFwd, refK1a);
        accumulateHetRatioLhoodLevel(SimdLevel::Scalar, calls.data(), lnDe.data(), n, hetTab.data(), refGt, isSs, isFwd, refK1bH, refK1bL);

        const unsigned hetRes = (trial % 3 == 0) ? 11 : ((trial % 3 == 1) ? 9 : 5);
        std::vector<float> refMultiH(hetRes * 6, 0.0f), refMultiL(hetRes * 6, 0.0f);
        accumulateHetRatioLhoodMultiLevel(SimdLevel::Scalar, calls.data(), lnDe.data(), n, hetTab.data(), hetRes, refGt, isSs, isFwd, refMultiH.data(), refMultiL.data());
        std::vector<float> refK2a(hetRes * 2, 0.0f);
        accumulateSomaticHetGridLhoodLevel(SimdLevel::Scalar, calls.data(), n, refGt, hetRes, hetTab.data(), refK2a.data());

        float refK2bF = 0.0f, refK2bR = 0.0f;
        accumulateSomaticStrandRatioLhoodLevel(SimdLevel::Scalar, calls.data(), n, refGt, hetTab.data(), lnCompF, lnErr3F, refK2bF, refK2bR);

        for (auto lvl : levels) {
            float gotK1a[10], gotK1bH[6], gotK1bL[6];
            accumulateDiploidGtLhoodLevel(lvl, calls.data(), lnDe.data(), n, val1, val2, refGt, isSs, isFwd, gotK1a);
            accumulateHetRatioLhoodLevel(lvl, calls.data(), lnDe.data(), n, hetTab.data(), refGt, isSs, isFwd, gotK1bH, gotK1bL);
            for (int g = 0; g < 10; ++g) require(checkEqBitsF(refK1a[g], gotK1a[g]), "K1a bit mismatch");
            for (int h = 0; h < 6; ++h) {
                require(checkEqBitsF(refK1bH[h], gotK1bH[h]), "K1b high bit mismatch");
                require(checkEqBitsF(refK1bL[h], gotK1bL[h]), "K1b low bit mismatch");
            }
            std::vector<float> gotMultiH(hetRes * 6, 0.0f), gotMultiL(hetRes * 6, 0.0f);
            accumulateHetRatioLhoodMultiLevel(lvl, calls.data(), lnDe.data(), n, hetTab.data(), hetRes, refGt, isSs, isFwd, gotMultiH.data(), gotMultiL.data());
            for (size_t idx = 0; idx < refMultiH.size(); ++idx) {
                require(checkEqBitsF(refMultiH[idx], gotMultiH[idx]), "K1bm high bit mismatch");
                require(checkEqBitsF(refMultiL[idx], gotMultiL[idx]), "K1bm low bit mismatch");
            }
            std::vector<float> gotK2a(hetRes * 2, 0.0f);
            accumulateSomaticHetGridLhoodLevel(lvl, calls.data(), n, refGt, hetRes, hetTab.data(), gotK2a.data());
            for (size_t g = 0; g < refK2a.size(); ++g) require(checkEqBitsF(refK2a[g], gotK2a[g]), "K2a bit mismatch");

            float gotK2bF = 0.0f, gotK2bR = 0.0f;
            accumulateSomaticStrandRatioLhoodLevel(lvl, calls.data(), n, refGt, hetTab.data(), lnCompF, lnErr3F, gotK2bF, gotK2bR);
            require(checkEqBitsF(refK2bF, gotK2bF), "K2b fwd bit mismatch");
            require(checkEqBitsF(refK2bR, gotK2bR), "K2b rev bit mismatch");
        }
    }

    // Test K3: scoreMatchSegmentFast (even & odd offsets, ANY, '=', N, mismatch)
    const uint8_t bamCodes[7] = {0, 1, 2, 4, 8, 15, 3};
    const char refAlphabet[6] = {'A', 'C', 'G', 'T', 'N', 'R'};
    for (int trial = 0; trial < 200; ++trial) {
        const unsigned len = (trial < static_cast<int>(testLens.size()))
                                 ? static_cast<unsigned>(testLens[trial])
                                 : (rng() % 200);
        const unsigned off = (trial % 2 == 0) ? 0u : ((trial % 4 == 1) ? 1u : (rng() % 7));
        const unsigned totalLen = off + len + 4;
        std::vector<uint8_t> packed((totalLen + 1) / 2, 0);
        std::vector<uint8_t> quals(totalLen, 30);
        std::string ref(len + 1, 'A');
        for (unsigned i = 0; i < totalLen; ++i) {
            uint8_t code = (trial == 0) ? 15 : bamCodes[rng() % 7];
            packed[i >> 1] |= static_cast<uint8_t>(code << ((1u - (i & 1u)) << 2));
            quals[i] = static_cast<uint8_t>(distQ(rng));
        }
        for (unsigned i = 0; i < len; ++i) {
            ref[i] = (trial == 1) ? 'N' : refAlphabet[rng() % 6];
        }
        double refLnp = -1.25;
        scoreMatchSegmentFastLevel(SimdLevel::Scalar, packed.data(), off, len, quals.data(), ref.c_str(), lnComp, lnErr3, refLnp);
        for (auto lvl : levels) {
            double gotLnp = -1.25;
            scoreMatchSegmentFastLevel(lvl, packed.data(), off, len, quals.data(), ref.c_str(), lnComp, lnErr3, gotLnp);
            require(checkEqBits(refLnp, gotLnp), "K3 bit mismatch");
        }
    }

    // Test K4: standardizeRefSeqFast
    const char goodChars[10] = {'A', 'C', 'G', 'T', 'N', 'a', 'c', 'g', 't', 'n'};
    for (int trial = 0; trial < 100; ++trial) {
        const size_t len = (trial < static_cast<int>(testLens.size()))
                               ? testLens[trial]
                               : (rng() % 200);
        std::string orig(len, 'A');
        for (size_t i = 0; i < len; ++i) orig[i] = goodChars[rng() % 10];
        const bool injectIupac = (len > 0 && (trial % 5 == 0));
        if (injectIupac) orig[rng() % len] = 'R';

        std::string refS = orig;
        bool refOk = standardizeRefSeqFastLevel(SimdLevel::Scalar, refS.data(), refS.size());
        require(refOk == !injectIupac, "K4 scalar IUPAC detection mismatch");
        for (auto lvl : levels) {
            std::string got = orig;
            bool ok = standardizeRefSeqFastLevel(lvl, got.data(), got.size());
            require(ok == refOk, "K4 return mismatch");
            if (ok) require(got == refS, "K4 output mismatch");
        }
    }

    std::cout << "ALL SIMD kernel bit-exactness tests PASSED!\n";
    return 0;
}
