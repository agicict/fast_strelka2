//
// Strelka - Small Variant Caller
// Copyright (c) 2009-2018 Illumina, Inc.
// Modified in 2026 for fast_strelka2 (GPL-3.0-or-later).
//
// This program is free software: you can redistribute it and/or modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// at your option) any later version.
//
// This program is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with this program.  If not, see <http://www.gnu.org/licenses/>.
//
//

/// \author Chris Saunders
/// \author Sangtae Kim
///

#include "position_somatic_snv_strand_grid_lhood_cached.hh"
#include "profile_stats.hpp"
#include "simd_kernels.hpp"
#include "strelka_digt_states.hh"
#include "strelka_common/het_ratio_cache.hh"

#include "blt_util/digt.hh"
#include "blt_util/logSumUtil.hh"

#include <cmath>
#include <vector>


static const blt_float_t one_third(1./3.);
static const blt_float_t ln_one_third(std::log(one_third));
static const blt_float_t one_half(1./2.);
static const blt_float_t ln_one_half(std::log(one_half));


namespace {

struct SomaticLhoodTables {
    bool init = false;
    float simpleVal[64][3];
    float lnComp[64];
    float lnErrThird[64];
    unsigned hetRes = 0;
    std::vector<float> hetGridCv;    // [hetIdx * 128 + q * 2 + {0=match@hr, 1=match@chr}]
    std::vector<float> strandCv;     // [hetIdx * 128 + q * 2 + {0=ref on-strand, 1=alt on-strand}]

    void ensureInit(unsigned hr) {
        if (init && hetRes == hr) return;
        for (unsigned q = 0; q < 64; ++q) {
            const blt_float_t e = static_cast<blt_float_t>(qphred_to_error_prob(static_cast<int>(q)));
            const blt_float_t ce = 1.0f - e;
            lnComp[q] = static_cast<blt_float_t>(qphred_to_ln_comp_error_prob(static_cast<int>(q)));
            lnErrThird[q] = static_cast<blt_float_t>(qphred_to_ln_error_prob(static_cast<int>(q))) + ln_one_third;
            simpleVal[q][0] = lnErrThird[q];
            simpleVal[q][1] = std::log((ce) + ((e) * one_third)) + ln_one_half;
            simpleVal[q][2] = lnComp[q];
        }
        hetRes = hr;
        hetGridCv.assign(static_cast<size_t>(hr) * 128u, 0.0f);
        strandCv.assign(static_cast<size_t>(hr) * 128u, 0.0f);
        for (unsigned h = 0; h < hr; ++h) {
            const blt_float_t het_ratio = (h + 1) * DIGT_GRID::RATIO_INCREMENT;
            const blt_float_t chet_ratio = 1.0f - het_ratio;
            float* gt = hetGridCv.data() + static_cast<size_t>(h) * 128u;
            float* st = strandCv.data() + static_cast<size_t>(h) * 128u;
            for (unsigned q = 0; q < 64; ++q) {
                const blt_float_t e = static_cast<blt_float_t>(qphred_to_error_prob(static_cast<int>(q)));
                const blt_float_t ce = 1.0f - e;
                const blt_float_t vMatchHr = std::log((ce) * het_ratio + ((e) * one_third) * chet_ratio);
                const blt_float_t vMatchChr = std::log((ce) * chet_ratio + ((e) * one_third) * het_ratio);
                gt[q * 2 + 0] = vMatchHr;
                gt[q * 2 + 1] = vMatchChr;
                st[q * 2 + 0] = vMatchChr;
                st[q * 2 + 1] = vMatchHr;
            }
        }
        init = true;
    }
};

thread_local SomaticLhoodTables gSomTables;

} // namespace

void
get_diploid_gt_lhood_cached_simple(
    const snp_pos_info& pi,
    const unsigned ref_gt,
    blt_float_t* const lhood)
{
    fast_strelka::ScopedProf _p(fast_strelka::ProfBucket::LhoodCached);
    gSomTables.ensureInit(DIGT_GRID::HET_RES);

    // get likelihood of each genotype
    float lRef = 0.0f, lHet = 0.0f, lHom = 0.0f;
    for (const base_call& bc : pi.calls)
    {
        const float* sv = gSomTables.simpleVal[bc.get_qscore()];
        if (bc.base_id == ref_gt)
        {
            lRef += sv[2];
            lHet += sv[1];
            lHom += sv[0];
        }
        else
        {
            lRef += sv[0];
            lHet += sv[1];
            lHom += sv[2];
        }
    }
    lhood[SOMATIC_DIGT::REF] = lRef;
    lhood[SOMATIC_DIGT::HET] = lHet;
    lhood[SOMATIC_DIGT::HOM] = lHom;
}

static
void
get_high_low_het_ratio_lhood_cached(
    const snp_pos_info& pi,
    const unsigned ref_gt,
    const blt_float_t het_ratio,
    const unsigned het_ratio_index,
    het_ratio_cache<2>& hrcache,
    blt_float_t* lhood_high,
    blt_float_t* lhood_low)
{
    const blt_float_t chet_ratio(1.-het_ratio);

    const unsigned n_calls(pi.calls.size());

    for (unsigned i(0); i<n_calls; ++i)
    {
        const base_call& bc(pi.calls[i]);

        std::pair<bool,cache_val<2>*> ret(hrcache.get_val(bc.get_qscore(),het_ratio_index));
        cache_val<2>& cv(*ret.second);
        if (! ret.first)
        {
            const blt_float_t eprob(bc.error_prob());
            const blt_float_t ceprob(1-eprob);

            // precalculate the result for expect values of het_ratio and chet_ratio
            cv.val[0] = std::log((ceprob)*het_ratio+((eprob)*one_third)*chet_ratio);    // mismatch for lhood_low, match for lhood_high
            cv.val[1] = std::log((ceprob)*chet_ratio+((eprob)*one_third)*het_ratio);    // match for lhood_low, mismatch for lhood_high
        }

        const uint8_t obs_id(bc.base_id);

        if (obs_id == ref_gt)   // match
        {
            *lhood_high += cv.val[0];
            *lhood_low += cv.val[1];
        }
        else                    // mismatch
        {
            *lhood_high += cv.val[1];
            *lhood_low += cv.val[0];
        }
    }
}

void
get_diploid_het_grid_lhood_cached(
    const snp_pos_info& pi,
    const unsigned ref_gt,
    const unsigned hetResolution,
    blt_float_t* const lhood)
{
    fast_strelka::ScopedProf _p(fast_strelka::ProfBucket::LhoodCached);
    gSomTables.ensureInit(hetResolution);
    fast_strelka::accumulateSomaticHetGridLhood(
        pi.calls.data(), pi.calls.size(), ref_gt, hetResolution,
        gSomTables.hetGridCv.data(), lhood);
}

// calculate probability of strand-specific noise
//
// accelerated version with no hyrax q-val mods:
//
// the ratio key can be used as a proxy for the het ratio to look up cached results:
//
void
get_strand_ratio_lhood_spi(
    const snp_pos_info& pi,
    const unsigned ref_gt,
    const blt_float_t het_ratio,
    const unsigned het_ratio_index,
    het_ratio_cache<2>& /*hrcache*/,
    blt_float_t* lhood)
{
    fast_strelka::ScopedProf _p(fast_strelka::ProfBucket::LhoodCached);
    gSomTables.ensureInit(DIGT_GRID::HET_RES);
    float localCv[128];
    const float* cvPtr = nullptr;
    if (het_ratio_index < gSomTables.hetRes)
    {
        cvPtr = gSomTables.strandCv.data() + static_cast<size_t>(het_ratio_index) * 128u;
    }
    else
    {
        const blt_float_t chet_ratio = 1.0f - het_ratio;
        for (unsigned q = 0; q < 64; ++q)
        {
            const blt_float_t e = static_cast<blt_float_t>(qphred_to_error_prob(static_cast<int>(q)));
            const blt_float_t ce = 1.0f - e;
            localCv[q * 2 + 0] = std::log((ce) * chet_ratio + ((e) * one_third) * het_ratio);
            localCv[q * 2 + 1] = std::log((ce) * het_ratio + ((e) * one_third) * chet_ratio);
        }
        cvPtr = localCv;
    }
    float lhood_fwd = 0.0f, lhood_rev = 0.0f;
    fast_strelka::accumulateSomaticStrandRatioLhood(
        pi.calls.data(), pi.calls.size(), ref_gt,
        cvPtr, gSomTables.lnComp, gSomTables.lnErrThird, lhood_fwd, lhood_rev);
    *lhood = getLogSum(lhood_fwd,lhood_rev)+ln_one_half;
}

