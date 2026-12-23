//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <algorithm>
#include <cstddef>
#include <iterator>


/// Sort like std::sort(first,last,comp), but only the first \p needed elements of the result are guaranteed.
///
/// These elements are the ones which std::sort would produce, including the (unspecified, but deterministic)
/// order of equal elements. libstdc++'s introsort handles the right part of each partition in a separate recursion
/// which can't change the left part, and the final insertion pass never moves an element across a partition cut.
/// Therefore right parts which start at or after \p needed can be skipped. See tests/test_fast_paths.cpp.
template <typename Iter, typename Comp>
void
sortPrefixLikeStdSort(Iter first, Iter last, const std::ptrdiff_t needed, Comp compIn)
{
#if defined(_GLIBCXX_RELEASE) && (_GLIBCXX_RELEASE >= 9) && (_GLIBCXX_RELEASE <= 14) && !defined(_GLIBCXX_DEBUG) // uses library internals
    if ((last-first) > 16 && needed < (last-first))
    {
        auto comp = __gnu_cxx::__ops::__iter_comp_iter(compIn);
        auto depthLimit = std::__lg(last-first)*2;
        const Iter begin(first);
        Iter end(last);
        while ((end-begin) > 16)
        {
            if (depthLimit == 0)
            {
                std::__partial_sort(begin, end, end, comp);
                break;
            }
            --depthLimit;
            const Iter cut(std::__unguarded_partition_pivot(begin, end, comp));
            if ((cut-begin) < needed)
            {
                std::__introsort_loop(cut, end, depthLimit, comp);
                // everything up to the current end is still needed: finish the left part in the regular way
                std::__introsort_loop(begin, cut, depthLimit, comp);
                break;
            }
            end = cut;
        }
        std::__final_insertion_sort(begin, end, comp);
        return;
    }
#endif
    std::sort(first, last, compIn);
}
