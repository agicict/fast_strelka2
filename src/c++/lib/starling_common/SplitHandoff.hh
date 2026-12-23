//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once
/// \file
/// Exact state hand-off between sub-intervals of one canonical Strelka2 segment.
///
/// Strelka2 processes a (12Mb) segment in one pass, and some state survives a zero-coverage gap:
///   1. active region detector coordinates (start/anchor/variant positions, open regions)
///   2. ActiveRegionReadBuffer variant cells, addressed by (read_id % 1000, pos % 1000)
///   3. the read id counter (offset of 2.)
///   4. ReferenceRepeatFinder ring rows
///   5. largest observed read size / indel span (stage sizes)
/// Each sub-interval is run speculatively from a predicted state while it records every use of
/// pre-gap state. split_exec.hpp checks those uses against the true predecessor state in genomic order
/// and re-runs an interval from the true state if the speculation can't be proven to be equivalent.
#include <algorithm>
#include <cstdint>
#include <vector>
#include <utility>
/// Active-region detector coordinates which survive a zero-coverage gap in a single-pass run
struct DetectorCoord
{
    bool isBeginning = true;
    int start = -1, follow = -1, prevAnchor = -1, prevVariant = -1, prevEnd = -1;
    unsigned numVariants = 0;
    int syncBeg = 0, syncEnd = 0;     ///< still-open synchronized region

    bool operator==(const DetectorCoord& o) const
    {
        return isBeginning == o.isBeginning && start == o.start && follow == o.follow && prevAnchor == o.prevAnchor
               && prevVariant == o.prevVariant && prevEnd == o.prevEnd && numVariants == o.numVariants
               && syncBeg == o.syncBeg && syncEnd == o.syncEnd;
    }
};

/// Typical drained single-pass state used as the speculative start of every interval but the first
inline DetectorCoord predictedCoord(const int intervalBegin)
{
    DetectorCoord c;
    c.isBeginning = false;
    c.start = c.follow = c.prevAnchor = intervalBegin - 5000;   // inside the verified zero-coverage gap
    c.prevVariant = c.start - 100;
    return c;
}
/// One position at which the detector state machine can act (raw, state-independent inputs)
struct DetectorEvent { int pos; bool cand, depthZero, anchor; };

/// Exact mirror of [Sample]ActiveRegionDetector::updateEndPosition, driven by recorded events
struct DetectorSim
{
    struct Closed { int beg, end, prevEnd; bool begIsAnchor; };
    DetectorCoord c;
    std::vector<Closed> closed;
    bool startIsAnchor = false;
    bool prevAnchorIsAnchor = false;
    bool syncBegIsAnchor = false;
    void begin(const int firstPos)
    {
        if (! c.isBeginning) return;
        c.start = c.follow = c.prevAnchor = firstPos;
        c.isBeginning = false;
        startIsAnchor = false;
        prevAnchorIsAnchor = false;
    }
    void step(const DetectorEvent& e)
    {
        const int callPos(e.pos + 1);
        if (c.syncEnd && (c.syncEnd <= callPos - 9) && !(c.start >= 0 && c.start < c.syncEnd - 1))
        {
            closed.push_back({c.syncBeg, c.syncEnd, c.prevEnd, syncBegIsAnchor});
            c.prevEnd = c.syncEnd;
            c.syncBeg = c.syncEnd = 0;
            syncBegIsAnchor = false;
        }
        const bool cand(e.cand && !(e.depthZero && c.numVariants == 0));
        const bool anchor(e.anchor && !cand);
        if (!cand && !anchor) return;
        const unsigned dist(static_cast<unsigned>(e.pos - c.prevVariant));
        if (dist > 13u && c.follow >= 0)
        {
            if (c.numVariants >= 2)
            {
                const int rb(c.start), re(c.follow+1);
                if (c.syncEnd)
                {
                    if (rb < c.syncBeg) { c.syncBeg = rb; syncBegIsAnchor = startIsAnchor; }
                    else if (rb == c.syncBeg) { syncBegIsAnchor = syncBegIsAnchor || startIsAnchor; }
                    if (re > c.syncEnd) c.syncEnd = re;
                }
                else
                {
                    c.syncBeg = rb; c.syncEnd = re; syncBegIsAnchor = startIsAnchor;
                }
                c.start = 0;
                startIsAnchor = false;
            }
            c.numVariants = 0;
        }
        if (anchor)
        {
            if (c.numVariants == 0) { c.start = e.pos; startIsAnchor = true; }
            if (c.follow < 0) c.follow = e.pos;
            c.prevAnchor = e.pos;
            prevAnchorIsAnchor = true;
        }
        if (cand)
        {
            if (!c.start) { c.start = c.prevAnchor; startIsAnchor = prevAnchorIsAnchor; }
            ++c.numVariants;
            c.prevVariant = e.pos;
            c.follow = -1;
        }
    }
    /// closed regions which can influence reads after the gap, in comparable form
    std::vector<std::pair<std::pair<int,int>,int>> effective(const int firstPos, const int minIndelPos, const int maxIndelSize) const
    {
        const int leftShiftMargin(2 * maxIndelSize);
        std::vector<std::pair<std::pair<int,int>,int>> r;
        for (const auto& x : closed)
        {
            if (x.end < firstPos - 1) continue;                      // wholly before the gap: buffers were drained
            const bool bypass(x.end - x.beg > 250);                  // oversized: only flags indels in range
            if (bypass && x.end <= minIndelPos) continue;            // ...and there are none
            const int beg((bypass && x.beg < firstPos - 1) ? -1 : x.beg);
            const int clampFloor(x.begIsAnchor ? (x.beg - leftShiftMargin) : -1);
            r.push_back({{beg, x.end}, bypass ? 0 : (x.prevEnd > clampFloor ? x.prevEnd : clampFloor)});
        }
        return r;
    }
};

/// true if the real predecessor state gives the same effective active regions as the predicted start
inline bool isDetectorSpeculationValid(
    const DetectorCoord& real,
    const DetectorCoord& predicted,
    const int firstPos,
    const int minIndelPos,
    const int maxIndelSize,
    const std::vector<DetectorEvent>& ev,
    DetectorCoord* convSpec = nullptr,
    DetectorCoord* convReal = nullptr)
{
    if (real == predicted)
    {
        if (convSpec) *convSpec = predicted;
        if (convReal) *convReal = real;
        return true;
    }
    const int prevMargin(2 * maxIndelSize);
    DetectorSim a, b;
    a.c = predicted; b.c = real;
    a.begin(firstPos); b.begin(firstPos);
    for (const auto& e : ev)
    {
        a.step(e); b.step(e);
        const DetectorCoord &x(a.c), &y(b.c);
        const bool sameVar((x.prevVariant == y.prevVariant) || ((e.pos - x.prevVariant > 13) && (e.pos - y.prevVariant > 13)));
        const bool samePrevEnd((x.prevEnd == y.prevEnd) ||
                               (a.startIsAnchor && b.startIsAnchor &&
                                x.prevEnd <= x.start - prevMargin && y.prevEnd <= y.start - prevMargin));
        if (x.numVariants == 0 && y.numVariants == 0 && x.start == y.start && x.prevAnchor == y.prevAnchor
            && x.follow >= 0 && y.follow >= 0 && sameVar && !x.syncEnd && !y.syncEnd && samePrevEnd)
        {
            if (a.effective(firstPos, minIndelPos, maxIndelSize) == b.effective(firstPos, minIndelPos, maxIndelSize))
            {
                if (convSpec) *convSpec = x;
                if (convReal) *convReal = y;
                return true;
            }
            return false;
        }
    }
    return false;
}

struct SplitHandoff
{
    static const unsigned MaxEvents = 512;

    // ---- input
    bool useDet = false;               ///< start the detector from inDet
    DetectorCoord inDet;
    bool hasInput = false;             ///< true predecessor state is provided below (non-speculative run)
    bool isTrueState = false;          ///< the input is not a prediction, no validation required
    unsigned inReadSize = 0, inIndelSpan = 0;  ///< largest sizes seen before the interval (predicted or true)
    std::vector<char> inMismatch;      ///< per cell: base if the stale cell is a MISMATCH, else 0
    std::vector<uint16_t> inRepeat;

    /// 0-based positions for which statistics are recorded (differs from the report range for overlapping intervals)
    int64_t statsBegin = INT64_MIN, statsEnd = INT64_MAX;

    /// Reads of the right overlap belong to the next interval: a single pass sees them later than the cut
    void addReadSize(const int64_t pos, const unsigned size)
    {
        if (pos < statsEnd) ownReadSize = std::max(ownReadSize, size);
    }
    void addIndelSpan(const int64_t pos, const unsigned span)
    {
        if (pos < statsEnd) ownIndelSpan = std::max(ownIndelSpan, span);
    }
    void addRefSpan(const unsigned span)
    {
        ownRefSpan = std::max(ownRefSpan, span);
    }

    // ---- uses of pre-gap state
    int firstPos = -1, lastPos = -1;   ///< first/last position seen by the detector
    int minIndelPos = 0x7fffffff;
    std::vector<DetectorEvent> events;
    std::vector<uint32_t> queries;     ///< stale variant cells which were read
    bool repeatDependent = false;

    // ---- output state
    DetectorCoord outDet;
    bool isReadDropped = false;        ///< read buffer limit reached: the selection of reads depends on all previous reads
    unsigned ownReadSize = 0, ownIndelSpan = 0;  ///< largest sizes of the reads of this interval
    unsigned ownRefSpan = 0;           ///< largest reference span of a read alignment (covers >maxIndelSize D / N)
    uint32_t idCount = 0;
    std::vector<uint64_t> cellWritten;                    ///< bitmap (empty if no cell was written)
    std::vector<std::pair<uint32_t,char>> cellMismatch;   ///< cells whose final type is MISMATCH
    std::vector<uint16_t> repeat;
    std::vector<uint8_t> repeatRowSet;
};
inline SplitHandoff*& splitHandoff()
{
    static thread_local SplitHandoff* p(nullptr);
    return p;
}
