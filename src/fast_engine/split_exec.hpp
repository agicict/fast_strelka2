//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

// Speculative parallel execution of the sub-intervals of one canonical segment, with exact validation.
//
// A canonical segment is cut inside of verified zero-coverage gaps (somatic: also inside of covered sequence, with an
// overlap on both sides, because no state reaches further than the reads there). All sub-intervals run in parallel from a
// predicted detector state. As soon as the prefix [0..k) of a segment is final, interval k is validated against the
// true single-pass state of that prefix; it is re-run from this state if the speculation can't be proven equivalent.
// The accepted output is therefore identical to the unsplit run by construction. See SplitHandoff.hh.

#include "segment_planner.hpp"

#include "appstats/RunStats.hh"
#include "starling_common/HelperPool.hh"
#include "starling_common/SplitHandoff.hh"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace fast_strelka {

struct SubResult {
    bool ready = false;
    WorkItem item;
    std::unique_ptr<SplitHandoff> hand;
    RunStats stats;
    std::vector<std::string> streams;
};

struct SplitCounters {
    std::atomic<uint64_t> intervals{0}, rerunDetector{0}, rerunCell{0}, rerunRepeat{0}, rerunSize{0}, fullFallback{0}, rerunMs{0};
};

class SplitSegment {
public:
    using RunFn = std::function<void(const WorkItem&, SplitHandoff*, RunStats&, std::vector<std::string>&)>;

    // isLocalState: the caller has no detector/haplotyping state (somatic). Then the only carried state is the largest
    // read/indel size, and an interval can also be cut inside of covered sequence if both sides overlap by coveredPad.
    SplitSegment(size_t subCount, unsigned maxIndelSize, bool isLocalState, int64_t coveredPad, SplitCounters& counters)
        : subs_(subCount), seenSizes_(subCount), seenDet_(subCount), maxIndelSize_(maxIndelSize), isLocalState_(isLocalState), coveredPad_(coveredPad), counters_(counters) {}

    // Overlap required on both sides of a covered cut: more than twice Strelka2's own segment border (799 by default)
    static int64_t coveredPadFor(unsigned maxIndelSize) { return std::max<int64_t>(2000, 800 + 4 * (kInitReadSize + static_cast<int64_t>(maxIndelSize))); }

    // Predicts the state in front of an interval. A wrong prediction costs a re-run, but never changes the result.
    std::unique_ptr<SplitHandoff> makeSpeculativeInput(const WorkItem& w) {
        auto h = std::make_unique<SplitHandoff>();
        if (w.subIdx > 0) {
            h->inReadSize = w.predReadSize;
            h->inIndelSpan = w.predIndelSpan;
            std::lock_guard<std::mutex> lk(mtx_);
            for (size_t k = 0; k < w.subIdx; ++k) {
                h->inReadSize = std::max(h->inReadSize, seenSizes_[k].first);
                h->inIndelSpan = std::max(h->inIndelSpan, seenSizes_[k].second);
            }
            if (!isLocalState_ && next_ == w.subIdx && !needFull_) {
                h = makeTrueInput();                      // the whole prefix is final, no speculation is needed
                h->isTrueState = true;
                return h;
            }
            h->useDet = true;
            h->inDet = predictedCoord(static_cast<int>(w.beg1));
            // The nearest finished predecessor normally ends in the true state, whatever its own start was
            for (size_t k = w.subIdx; !isLocalState_ && k-- > 0 && subs_[k].ready;) {
                if (!seenDet_[k].first) continue;         // no reads: state unchanged
                h->inDet = seenDet_[k].second;
                break;
            }
        }
        return h;
    }

    // Stores one finished interval and validates whatever prefix is available.
    // Returns true for exactly one caller: the one which completed the whole segment.
    bool submit(SubResult&& r, const RunFn& run) {
        std::unique_lock<std::mutex> lk(mtx_);
        const size_t idx = r.item.subIdx;
        subs_[idx] = std::move(r);
        subs_[idx].ready = true;
        seenSizes_[idx] = {subs_[idx].hand->ownReadSize, subs_[idx].hand->ownIndelSpan};
        seenDet_[idx] = {subs_[idx].hand->firstPos >= 0, subs_[idx].hand->outDet};
        if (isLocalState_) {
            if (++readyCount_ < subs_.size()) return false;
            lk.unlock();
            finishLocal(run);
            return true;
        }
        if (validating_) return false;
        validating_ = true;
        while (next_ < subs_.size() && subs_[next_].ready) {
            const size_t k = next_;
            lk.unlock();
            validate(k, run);       // only this thread touches subs_[k] and the carried state
            lk.lock();
            ++next_;
        }
        validating_ = false;
        if (next_ < subs_.size()) return false;
        lk.unlock();
        if (needFull_) runFull(run);
        return true;
    }

    std::vector<SubResult>& results() { return subs_; }

private:
    static constexpr uint32_t kIds = 1000, kPos = 1000;      // ActiveRegionReadBuffer::MaxDepth / MaxBufferSize
    static constexpr unsigned kInitReadSize = 250;           // STARLING_INIT_LARGEST_READ_SIZE

    // All intervals are available: re-run those which didn't know that an earlier interval increased the stage sizes.
    // These re-runs are independent of each other and are shared with idle threads.
    void finishLocal(const RunFn& run) {
        std::vector<size_t> redo;
        std::vector<std::pair<unsigned, unsigned>> before(subs_.size());
        bool hasCoveredCut = false, isReadDropped = false;
        unsigned maxRefSpan = 0;
        for (size_t k = 0; k < subs_.size(); ++k) {
            ++counters_.intervals;
            before[k] = {readSize_, indelSpan_};
            if (!isSizePredicted(*subs_[k].hand)) redo.push_back(k);
            readSize_ = std::max(readSize_, subs_[k].hand->ownReadSize);
            indelSpan_ = std::max(indelSpan_, subs_[k].hand->ownIndelSpan);
            maxRefSpan = std::max(maxRefSpan, subs_[k].hand->ownRefSpan);
            if (subs_[k].item.padLeft > 0) hasCoveredCut = true;
            if (subs_[k].hand->isReadDropped) isReadDropped = true;
        }
        const int64_t maxReach = std::max<int64_t>(
            800 + 2 * static_cast<int64_t>(readSize_) + 3 * static_cast<int64_t>(indelSpan_),
            800 + 2 * static_cast<int64_t>(maxRefSpan));
        if (hasCoveredCut && (isReadDropped || maxReach > coveredPad_)) {
            ++counters_.fullFallback;     // reads reach further than the overlap was designed for, or a buffer limit has a long memory
            runFull(run);
            return;
        }
        std::atomic<bool> rerunDropped{false};
        const auto rerun = [&](unsigned i) {
            const auto t0 = std::chrono::steady_clock::now();
            SubResult& sub = subs_[redo[i]];
            SplitHandoff h;
            h.hasInput = true;
            h.inReadSize = before[redo[i]].first;
            h.inIndelSpan = before[redo[i]].second;
            RunStats st;
            std::vector<std::string> out;
            run(sub.item, &h, st, out);
            if (h.isReadDropped) rerunDropped.store(true, std::memory_order_relaxed);
            sub.stats = st;
            sub.streams = std::move(out);
            ++counters_.rerunSize;
            counters_.rerunMs += std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
        };
        if (redo.size() > 1 && HelperPool::instance()) HelperPool::instance()->run(static_cast<unsigned>(redo.size()), rerun);
        else for (unsigned i = 0; i < redo.size(); ++i) rerun(i);
        if (hasCoveredCut && rerunDropped.load(std::memory_order_relaxed)) {
            ++counters_.fullFallback;
            runFull(run);
            return;
        }
        for (SubResult& sub : subs_) sub.hand.reset();
    }

    // Complete single-pass state after the validated prefix. Only valid while no thread validates.
    std::unique_ptr<SplitHandoff> makeTrueInput() const {
        auto h = std::make_unique<SplitHandoff>();
        h->hasInput = true;
        h->useDet = true;
        h->inDet = det_;
        h->inReadSize = readSize_;
        h->inIndelSpan = indelSpan_;
        h->inRepeat = repeat_;
        if (!mismatch_.empty()) {
            h->inMismatch.resize(mismatch_.size());
            const size_t cut = static_cast<size_t>(idBase_) * kPos;
            std::copy(mismatch_.begin() + cut, mismatch_.end(), h->inMismatch.begin());
            std::copy(mismatch_.begin(), mismatch_.begin() + cut, h->inMismatch.begin() + (mismatch_.size() - cut));
        }
        return h;
    }

    void validate(size_t k, const RunFn& run) {
        if (needFull_) return;
        SubResult& sub = subs_[k];
        ++counters_.intervals;
        DetectorCoord convSpec, convReal;
        bool usedSpeculation = (k > 0 && !sub.hand->isTrueState);
        if (k > 0 && !isSpeculationValid(*sub.hand, convSpec, convReal)) {
            const auto t0 = std::chrono::steady_clock::now();
            auto h = makeTrueInput();
            RunStats st;
            std::vector<std::string> out;
            run(sub.item, h.get(), st, out);
            sub.stats = st;
            sub.streams = std::move(out);
            sub.hand = std::move(h);
            usedSpeculation = false;
            counters_.rerunMs += std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - t0).count();
        }
        accumulate(*sub.hand, usedSpeculation, convSpec, convReal);
        // The interval must have drained inside of its trailing gap, otherwise the cut wasn't state-free.
        if (k + 1 < subs_.size() && sub.hand->lastPos >= static_cast<int>(sub.item.end1) - 1) {
            needFull_ = true;
            ++counters_.fullFallback;
        }
        sub.hand.reset();
        if (k + 1 == subs_.size()) { std::vector<char>().swap(mismatch_); std::vector<uint16_t>().swap(repeat_); }
    }

    bool isSpeculationValid(const SplitHandoff& h, DetectorCoord& convSpec, DetectorCoord& convReal) {
        if (h.isTrueState) return true;
        if (!isSizePredicted(h)) { ++counters_.rerunSize; return false; }
        if (h.firstPos < 0) return true;                      // detector never ran: no other carried state
        if (h.repeatDependent) { ++counters_.rerunRepeat; return false; }
        if (!mismatch_.empty()) {
            for (const uint32_t c : h.queries) {
                if (mismatch_[toAbs(c)]) { ++counters_.rerunCell; return false; }
            }
        }
        if (!isDetectorSpeculationValid(det_, h.inDet, h.firstPos, h.minIndelPos, static_cast<int>(maxIndelSize_), h.events, &convSpec, &convReal)) {
            ++counters_.rerunDetector;
            return false;
        }
        return true;
    }

    // Sizes up to the initial stage size are equivalent
    bool isSizePredicted(const SplitHandoff& h) const {
        return std::max(readSize_, kInitReadSize) == std::max(h.inReadSize, kInitReadSize) &&
               std::max(indelSpan_, maxIndelSize_) == std::max(h.inIndelSpan, maxIndelSize_);
    }

    uint32_t toAbs(uint32_t c) const { return ((c / kPos + idBase_) % kIds) * kPos + c % kPos; }

    // Compose the state after the prefix with the state written by one accepted interval.
    void accumulate(const SplitHandoff& h, bool usedSpeculation, const DetectorCoord& convSpec, const DetectorCoord& convReal) {
        readSize_ = std::max(readSize_, h.ownReadSize);
        indelSpan_ = std::max(indelSpan_, h.ownIndelSpan);
        if (!h.cellWritten.empty()) {
            if (mismatch_.empty()) mismatch_.assign(kIds * kPos, 0);
            for (uint32_t id = 0; id < kIds; ++id) {
                char* row = &mismatch_[toAbs(id * kPos)];
                for (uint32_t p = 0; p < kPos; ++p) {
                    const uint32_t c = id * kPos + p;
                    if ((h.cellWritten[c >> 6] >> (c & 63)) & 1) row[p] = 0;
                }
            }
            for (const auto& m : h.cellMismatch) mismatch_[toAbs(m.first)] = m.second;
        }
        idBase_ = (idBase_ + h.idCount) % kIds;
        if (h.firstPos < 0) return;
        det_ = h.outDet;
        if (usedSpeculation) {
            det_.prevVariant = (h.outDet.prevVariant != convSpec.prevVariant) ? h.outDet.prevVariant : convReal.prevVariant;
            det_.prevEnd = (h.outDet.prevEnd != convSpec.prevEnd) ? h.outDet.prevEnd : convReal.prevEnd;
        }
        if (repeat_.empty()) repeat_.assign(h.repeat.size(), 0);
        const size_t rows = h.repeatRowSet.size();
        const size_t stride = rows ? h.repeat.size() / rows : 0;
        for (size_t r = 0; r < rows; ++r) {
            if (h.repeatRowSet[r]) std::copy_n(h.repeat.begin() + r * stride, stride, repeat_.begin() + r * stride);
        }
    }

    void runFull(const RunFn& run) {
        WorkItem w = subs_.front().item;
        w.end1 = subs_.back().item.end1;
        w.subCount = 1;
        w.padLeft = w.padRight = 0;
        std::vector<SubResult> one(1);
        one[0].item = w;
        run(w, nullptr, one[0].stats, one[0].streams);
        subs_ = std::move(one);
    }

    std::mutex mtx_;
    std::vector<SubResult> subs_;
    std::vector<std::pair<unsigned, unsigned>> seenSizes_;
    std::vector<std::pair<bool, DetectorCoord>> seenDet_;
    size_t next_ = 0;
    bool validating_ = false;
    bool needFull_ = false;
    size_t readyCount_ = 0;
    const unsigned maxIndelSize_;
    const bool isLocalState_;
    const int64_t coveredPad_;
    SplitCounters& counters_;

    // true single-pass state after the validated prefix
    DetectorCoord det_;
    unsigned readSize_ = 0, indelSpan_ = 0;
    uint32_t idBase_ = 0;
    std::vector<char> mismatch_;
    std::vector<uint16_t> repeat_;
};

} // namespace fast_strelka
