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

/// \file

/// \author Chris Saunders
///

#include "blt_common/adjust_joint_eprob.hh"
#include "blt_util/sort_prefix.hh"
#include "profile_stats.hpp"

#include <cmath>

#include <algorithm>
#include <cstddef>
#include <iostream>
#include <vector>


typedef unsigned icall_t;
typedef std::vector<icall_t> icalls_t;


namespace
{

struct sort_icall_by_eprob
{
    explicit
    sort_icall_by_eprob(const snp_pos_info& pi) : _pi(pi) {}

    bool
    operator()(const icall_t& a, const icall_t& b) const
    {
        return (_pi.calls[a].get_qscore() > _pi.calls[b].get_qscore());
    }

    const snp_pos_info& _pi;
};

}


static
blt_float_t
get_dependent_eprob(const unsigned qscore,
                    const blt_float_t vexp)
{
    static const blt_float_t dep_converge_prob(0.75);

    const blt_float_t eprob(qphred_to_error_prob(static_cast<int>(qscore)));
    const blt_float_t val(std::pow(eprob,vexp));
    const blt_float_t frac((1-val)/(1-eprob));
    return std::max(eprob,frac*val+(1-frac)*dep_converge_prob);
}



blt_float_t
dependent_prob_cache::
get_dependent_val(const unsigned qscore,
                  const blt_float_t vexp)
{
    assert(qscore <= MAX_QSCORE);
    if (! _is_init[qscore])
    {
        _val[qscore] = get_dependent_eprob(qscore,vexp);
        _is_init[qscore] = true;
    }

    return _val[qscore];
}



//#define DEBUG_ADJUST

static
void
adjust_icalls_eprob(const blt_options& opt,
                    dependent_prob_cache& dpc,
                    icalls_t& ic,
                    const snp_pos_info& pi,
                    std::vector<float>& dependent_eprob)
{
    const unsigned ic_size(ic.size());

#ifdef DEBUG_ADJUST
    for (unsigned i(0); i<ic_size; ++i)
    {
        base_call& bi(pi.calls[ic[i]]);
        std::cerr << "BEFORE: " << i << " " << bi.is_neighbor_mismatch << " " << dependent_eprob[ic[i]] << "\n";
    }
#endif

    if (ic_size == 1)
    {
        const unsigned idx(ic[0]);
        dependent_eprob[idx] = static_cast<float>(get_dependent_eprob(pi.calls[idx].get_qscore(), blt_float_t(1.)));
        return;
    }

    static const bool is_use_vexp_frac(true);

    // produce weighted fraction of reads with a neighboring mismatch:
    blt_float_t vexp_frac;
    if (is_use_vexp_frac)
    {
        static const struct WeightTab {
            blt_float_t w[64];
            WeightTab() {
                const blt_float_t lnran(std::log(0.75));
                for (unsigned q = 0; q < 64; ++q) {
                    w[q] = static_cast<blt_float_t>(static_cast<double>(lnran) - qphred_to_ln_error_prob(static_cast<int>(q)));
                }
            }
        } wt;
        blt_float_t num(0);
        blt_float_t den(0);
        for (unsigned i(0); i<ic_size; ++i)
        {
            const base_call& bi(pi.calls[ic[i]]);
            const blt_float_t weight(wt.w[bi.get_qscore()]);
            den += weight;
            if (bi.is_neighbor_mismatch)
            {
                num += weight;
            }
        }
        blt_float_t mismatch_frac(0);
        if (ic_size && (den>0.)) mismatch_frac=(num/den);
        vexp_frac=(1-mismatch_frac)*opt.bsnp_ssd_no_mismatch+mismatch_frac*opt.bsnp_ssd_one_mismatch;
    }
    else
    {
        vexp_frac=opt.bsnp_ssd_no_mismatch;
    }

    const bool is_limit_vexp(opt.is_min_vexp);
    const blt_float_t min_vexp(opt.min_vexp);

    // used cached dependent probs once we reach the min_vexp level:
    bool is_min_vexp(false);

    // All elements ranked after the position where vexp reaches its minimum get a value which only depends on their
    // qscore, so their relative order isn't used:
    unsigned rankedCount(ic_size);
    if (is_limit_vexp && is_use_vexp_frac)
    {
        blt_float_t v(1.);
        for (unsigned i(0); i<ic_size; ++i)
        {
            blt_float_t next(v);
            next *= (1-vexp_frac);
            if (next<=min_vexp)
            {
                rankedCount = i+1;
                break;
            }
            v = std::max(min_vexp,next);
        }
    }

    // Keep exact std::sort tie order to preserve bit-identical float summation at high depth.
    // Packed (qscore,index) keys give std::sort the same comparison results, hence the same permutation.
    if (ic_size < (1u<<24))
    {
        for (icall_t& v : ic) v |= (static_cast<icall_t>(pi.calls[v].get_qscore()) << 24);
        sortPrefixLikeStdSort(ic.begin(), ic.end(), rankedCount,
                              [](const icall_t a, const icall_t b) { return (a>>24) > (b>>24); });
        for (icall_t& v : ic) v &= 0xffffffu;
    }
    else
    {
        std::sort(ic.begin(), ic.end(), sort_icall_by_eprob(pi));
    }

    blt_float_t vexp(1.);
    for (unsigned i(0); i<ic_size; ++i)
    {
        const unsigned idx(ic[i]);
        const unsigned q(pi.calls[idx].get_qscore());
        if (! is_min_vexp)
        {
            dependent_eprob[idx] = static_cast<float>(get_dependent_eprob(q,vexp));

            blt_float_t next_vexp(vexp);
            if (is_use_vexp_frac)
            {
                next_vexp *= (1-vexp_frac);
            }
            else
            {
                if (pi.calls[idx].is_neighbor_mismatch)
                {
                    next_vexp *= (1-opt.bsnp_ssd_one_mismatch);
                }
                else
                {
                    next_vexp *= (1-opt.bsnp_ssd_no_mismatch);
                }
            }
            if (is_limit_vexp)
            {
                is_min_vexp=(next_vexp<=min_vexp);
                vexp = std::max(min_vexp,next_vexp);
            }
            else
            {
                vexp = next_vexp;
            }
        }
        else
        {
            // cached version (fast-fill remaining elements without recomputing next_vexp):
            for (; i<ic_size; ++i)
            {
                const unsigned idx2(ic[i]);
                dependent_eprob[idx2] = static_cast<float>(dpc.get_dependent_val(pi.calls[idx2].get_qscore(),vexp));
            }
            break;
        }
    }

#ifdef DEBUG_ADJUST
    for (unsigned i(0); i<ic_size; ++i)
    {
        base_call& bi(pi.calls[ic[i]]);
        std::cerr << "AFTER: " << i << " " << bi.is_neighbor_mismatch << " " << dependent_eprob[ic[i]] << "\n";
    }
#endif
}



// downweight qvals at a site based on dependency effects:
//
void
adjust_joint_eprob(const blt_options& opt,
                   dependent_prob_cache& dpc,
                   const snp_pos_info& pi,
                   std::vector<float>& dependent_eprob)
{
    fast_strelka::ScopedProf _p(fast_strelka::ProfBucket::AdjustJointEprob);
    const unsigned n_calls(pi.calls.size());
    dependent_eprob.resize(n_calls);
    for (unsigned i(0); i<n_calls; ++i)
    {
        dependent_eprob[i] = static_cast<float>(pi.calls[i].error_prob());
    }

    if (! opt.is_dependent_eprob()) return;

    // split icalls into fwd and reverse strand and allele types (reuse thread_local vectors):
    //
    static const unsigned group_size(8); // (is_fwd*base_id)
    thread_local icalls_t icalls[group_size];
    for (unsigned i(0); i<group_size; ++i) icalls[i].clear();
    for (unsigned i(0); i<n_calls; ++i)
    {
        // exclude q2's and filtered bases:
        const base_call& b(pi.calls[i]);
#ifdef NOREFFILTER
        if (b.is_call_filter && (b.base_id != pi.ref_base_id)) continue;
#else
        if (b.is_call_filter) continue;
#endif

        //if(b.is_call_filter or (b.error_prob>=0.5)) continue;
        if (b.get_qscore()<3) continue;

        const unsigned group_index((b.is_fwd_strand)+(2*b.base_id));
        icalls[group_index].push_back(i);
    }

    // process each isize array:
    for (unsigned i(0); i<group_size; ++i)
    {
        if (! icalls[i].empty())
        {
            adjust_icalls_eprob(opt,dpc,icalls[i],pi,dependent_eprob);
        }
    }
}


