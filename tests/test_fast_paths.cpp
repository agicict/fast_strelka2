//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
// Property tests of the exact fast paths: each one is compared to the original algorithm on random input.

#include "blt_util/reference_contig_segment.hh"
#include "blt_util/sort_prefix.hh"
#include "starling_common/HelperPool.hh"
#include "starling_common/IndelData.hh"
#include "starling_common/ReferenceRepeatFinder.hh"
#include "starling_common/SplitHandoff.hh"

#include <atomic>
#include <climits>
#include <cstdio>
#include <cstdlib>
#include <mutex>
#include <random>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

static void check(const bool ok, const char* what)
{
    if (ok) return;
    std::fprintf(stderr, "FAIL: %s\n", what);
    std::exit(1);
}

// first k elements have to be the ones of std::sort, including the order of ties
static void testSortPrefix()
{
    std::mt19937 g(7);
    auto comp = [](const unsigned a, const unsigned b) { return (a>>24) > (b>>24); };
    for (int t(0); t<60000; ++t)
    {
        const unsigned n(g()%((t%50) ? 300 : 20000)+1);
        const unsigned k(std::min<unsigned>(n, g()%((t%3) ? 8 : n)+1));
        const unsigned levels(g()%41+1);
        const int mode(g()%4);
        std::vector<unsigned> a(n);
        for (unsigned i(0); i<n; ++i)
        {
            const unsigned q((mode==0) ? g()%levels : (mode==1) ? i%levels : (mode==2) ? (i*levels/n) : (g()%20 ? 37 : g()%levels));
            a[i] = (q<<24)|i;
        }
        std::vector<unsigned> b(a);
        std::sort(a.begin(), a.end(), comp);
        sortPrefixLikeStdSort(b.begin(), b.end(), static_cast<std::ptrdiff_t>(k), comp);
        check(std::equal(a.begin(), a.begin()+k, b.begin()), "sort prefix");
    }
}

// Strelka2 v2.9.10 version of ReferenceRepeatFinder
struct NaiveRepeatFinder
{
    NaiveRepeatFinder(const reference_contig_segment& r, unsigned u, unsigned b, unsigned m)
        : ref(r), maxUnit(u), buffer(b), minSpan(m), span(b, std::vector<unsigned>(u)), anchor(b) {}

    void update(const pos_t pos)
    {
        const char base(ref.get_base(pos));
        const auto posIndex(pos % buffer);
        anchor[posIndex] = true;
        for (unsigned len(1); len<=maxUnit; ++len)
        {
            const char prev(ref.get_base(pos-len));
            const unsigned i(len-1);
            if (prev != 'N' and base == prev) span[posIndex][i] = span[(pos-1) % buffer][i]+1;
            else                              span[posIndex][i] = len;
            const unsigned s(span[posIndex][i]);
            if (s >= std::max(len*2u, minSpan))
            {
                if (s == len*2u or s == minSpan)
                    for (pos_t p(pos-1u); p > static_cast<pos_t>(pos-s); --p) anchor[p % buffer] = false;
                anchor[posIndex] = false;
            }
        }
    }
    void init(const pos_t pos)
    {
        pos_t minPos(pos-2*maxUnit+1);
        if (minPos < ref.get_offset()) minPos = ref.get_offset();
        for (pos_t p(minPos); p < static_cast<pos_t>(pos+maxUnit*2u); ++p) update(p);
    }

    const reference_contig_segment& ref;
    unsigned maxUnit, buffer, minSpan;
    std::vector<std::vector<unsigned>> span;
    std::vector<bool> anchor;
};

static void testRepeatFinder()
{
    std::mt19937 g(11);
    for (int t(0); t<400; ++t)
    {
        reference_contig_segment ref;
        ref.set_offset(g()%3 ? 0 : 5000);
        while (ref.seq().size() < 3000)
        {
            std::string unit;
            for (unsigned i(0), n(g()%60+1); i<n; ++i) unit += (g()%40 ? "ACGT"[g()%4] : 'N');
            for (unsigned i(0), n(g()%3 ? 1 : g()%80+1); i<n; ++i) ref.seq() += unit;
        }
        const unsigned maxUnit(t%4 ? 50 : g()%60+1), buffer(1000), minSpan(g()%12+1);
        NaiveRepeatFinder a(ref, maxUnit, buffer, minSpan);
        ReferenceRepeatFinder b(ref, maxUnit, buffer, minSpan);
        const pos_t begin(ref.get_offset()+g()%200);
        a.init(begin);
        b.initRepeatSpan(begin);
        const pos_t end(std::min<pos_t>(ref.end()+200, begin+2900));
        for (pos_t p(begin+2*maxUnit); p<end; ++p)
        {
            a.update(p);
            b.updateRepeatSpan(p);
            for (unsigned back(0); back<220; back+=(back<3 ? 1 : 31)) check(a.anchor[(p-back) % buffer] == b.isAnchor(p-back), "repeat finder anchor");
        }
    }
}

static void testHelperPool()
{
    const unsigned workers(16);
    HelperPool pool(workers);
    std::atomic<uint64_t> total(0);
    std::atomic<unsigned> caught(0);
    std::vector<std::thread> threads;
    for (unsigned w(0); w<workers; ++w)
    {
        threads.emplace_back([&, w]()
        {
            pool.enter(w);
            for (unsigned r(0); (w<3) && (r<3000); ++r)
            {
                std::vector<unsigned> hits(r%40+1, 0);
                const bool isThrow(r%97 == 5);
                try
                {
                    pool.run(hits.size(), [&](const unsigned i)
                    {
                        ++hits[i];
                        if (isThrow && (i%2)) throw std::runtime_error(std::to_string(i));
                    });
                    check(! (isThrow && hits.size() > 1), "missing exception");
                }
                catch (const std::runtime_error& e)
                {
                    check(std::string(e.what()) == "1", "exception of the lowest index");
                    if (! pool.isHelpAvailable()) std::this_thread::yield();
                    ++caught;
                }
                for (unsigned i(0); i<hits.size(); ++i) check((hits[i] == 1) || (isThrow && i>1), "each task runs once");
                total += hits.size();
            }
            pool.helpUntilAllDone();
        });
    }
    for (auto& t : threads) t.join();
    check(total > 0 && caught > 0, "pool did no work");
}

static void testDetectorSpeculation()
{
    const int maxIndel(49);
    const DetectorCoord pred = predictedCoord(100000);

    // 1. Regression for prevEnd vs left-alignment: bypassed region closes at 100020; anchor at 100030 is only 10bp away (< 2*49).
    {
        DetectorCoord real;
        real.isBeginning = false;
        real.start = -1;
        real.follow = 100019;
        real.prevAnchor = 100019;
        real.prevVariant = 100000;
        real.prevEnd = -1;
        real.numVariants = 0;
        real.syncBeg = 99700;
        real.syncEnd = 100020;
        const std::vector<DetectorEvent> ev = {{100030, false, false, true}};
        check(!isDetectorSpeculationValid(real, pred, 99990, INT_MAX, maxIndel, ev),
              "detector must reject prevEnd within 2*maxIndelSize of anchor start");
    }

    // 2. Boundary: 97bp away (< 98) rejects; 98bp+ away (>= 98) converges and preserves real prevEnd.
    {
        DetectorCoord real;
        real.isBeginning = false;
        real.start = -1;
        real.follow = 100019;
        real.prevAnchor = 100019;
        real.prevVariant = 100000;
        real.prevEnd = -1;
        real.numVariants = 0;
        real.syncBeg = 99700;
        real.syncEnd = 100020;
        const std::vector<DetectorEvent> evTooClose = {{100117, false, false, true}};
        check(!isDetectorSpeculationValid(real, pred, 99990, INT_MAX, maxIndel, evTooClose),
              "detector must reject prevEnd at distance 2*maxIndelSize-1");

        DetectorCoord convSpec, convReal;
        const std::vector<DetectorEvent> evFar = {{100200, false, false, true}};
        check(isDetectorSpeculationValid(real, pred, 99990, INT_MAX, maxIndel, evFar, &convSpec, &convReal),
              "detector must accept prevEnd >= 2*maxIndelSize before anchor start");
        check(convReal.prevEnd == 100020, "convReal must retain true prevEnd");
        check(convSpec.prevEnd == -1, "convSpec must reflect speculative prevEnd");
    }

    // 3. Preserving real prevVariant == -1 rather than polluting with predicted prevVariant.
    {
        DetectorCoord real;
        real.isBeginning = false;
        real.start = 95000;
        real.follow = 95000;
        real.prevAnchor = 95000;
        real.prevVariant = -1;
        real.prevEnd = -1;
        DetectorCoord convSpec, convReal;
        const std::vector<DetectorEvent> ev = {{100000, false, false, true}};
        check(isDetectorSpeculationValid(real, pred, 100000, INT_MAX, maxIndel, ev, &convSpec, &convReal),
              "detector must accept matching drained state with prevVariant == -1");
        check(convReal.prevVariant == -1, "convReal must preserve prevVariant == -1");
        check(convSpec.prevVariant == pred.prevVariant, "convSpec must carry speculative prevVariant");
    }
}

static void testBreakpointConsensusConcurrency()
{
    const unsigned workers(16);
    HelperPool pool(workers);
    std::vector<std::thread> threads;
    for (int iter(0); iter < 200; ++iter)
    {
        BreakpointInsertSequenceManager mgr;
        mgr.addObservation("ACGT");
        mgr.addObservation("TTTTGGGG");
        mgr.addObservation("ACGTACGTAC");
        mgr.addObservation("CCCCAAAAGG");
        mgr.addObservation("ACGTACGTAC");
        std::mutex lazyMtx;
        std::atomic<unsigned> ready(0);
        std::atomic<bool> go(false);
        std::vector<std::string> results(workers);
        threads.clear();
        for (unsigned w(0); w < workers; ++w)
        {
            threads.emplace_back([&, w]()
            {
                lazyValueMutex() = &lazyMtx;
                ready.fetch_add(1, std::memory_order_release);
                while (!go.load(std::memory_order_acquire)) {}
                results[w] = mgr.get();
                lazyValueMutex() = nullptr;
            });
        }
        while (ready.load(std::memory_order_acquire) != workers) {}
        go.store(true, std::memory_order_release);
        for (auto& t : threads) t.join();
        for (unsigned w(0); w < workers; ++w)
        {
            check(results[w] == "ACGTACGTAC", "breakpoint consensus mismatch under concurrent get()");
        }
    }
}

int main()
{
    testSortPrefix();
    testRepeatFinder();
    testHelperPool();
    testDetectorSpeculation();
    testBreakpointConsensusConcurrency();
    std::puts("test_fast_paths: sort prefix, repeat finder, helper pool, detector speculation, breakpoint consensus OK");
    return 0;
}
