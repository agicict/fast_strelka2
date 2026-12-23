//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <array>
#include <atomic>
#include <chrono>
#include <cstdint>
#include <iomanip>
#include <iostream>

namespace fast_strelka {

enum class ProfBucket : int {
    Total = 0,
    BamRead,
    InsertRead,
    StageHead,          // initializeSplicedReadSegmentsAtPos + ActiveRegionDetector::updateEndPosition
    StageReadBuffer,    // align_pos + pileup_pos_reads + write_reads + clearReadBuffer
    AlignPos,
    GetCandAlns,
    ScoreCandAlns,
    ScoreIndels,
    ScoreCandAln,
    PileupPosReads,
    MismatchFilter,
    StagePostAlign,
    ProcessPosSnp,
    ProcessPosIndel,
    AdjustJointEprob,
    LhoodCached,
    GvcfWrite,
    StageOther,
    Count
};

inline const char* profBucketName(ProfBucket b) {
    switch (b) {
        case ProfBucket::Total:           return "Total";
        case ProfBucket::BamRead:         return "BamRead+Filter";
        case ProfBucket::InsertRead:      return "InsertRead+IndelInit";
        case ProfBucket::StageHead:       return "Stage::HEAD(incl.ARD)";
        case ProfBucket::StageReadBuffer: return "Stage::READ_BUFFER";
        case ProfBucket::AlignPos:        return "  AlignPos";
        case ProfBucket::GetCandAlns:     return "    GetCandAlns";
        case ProfBucket::ScoreCandAlns:   return "    ScoreCandAlns";
        case ProfBucket::ScoreIndels:     return "    ScoreIndels";
        case ProfBucket::ScoreCandAln:    return "      ScoreCandidateAln";
        case ProfBucket::PileupPosReads:  return "  PileupPosReads";
        case ProfBucket::MismatchFilter:  return "    MismatchFilterMap";
        case ProfBucket::StagePostAlign:  return "Stage::POST_ALIGN";
        case ProfBucket::ProcessPosSnp:   return "  ProcessPosSnp";
        case ProfBucket::ProcessPosIndel: return "  ProcessPosIndel";
        case ProfBucket::AdjustJointEprob:return "    AdjustJointEprob";
        case ProfBucket::LhoodCached:     return "    LhoodCached";
        case ProfBucket::GvcfWrite:       return "    Gvcf/VcfWrite";
        case ProfBucket::StageOther:      return "Stage::Other";
        default:                          return "Unknown";
    }
}

struct ThreadProf {
    bool enabled = false;
    std::array<uint64_t, static_cast<size_t>(ProfBucket::Count)> ns{};
    std::array<uint64_t, static_cast<size_t>(ProfBucket::Count)> calls{};

    void reset() {
        ns.fill(0);
        calls.fill(0);
    }

    void dump(std::ostream& os, const char* label = "Profile") const {
        const double totalNs = static_cast<double>(ns[static_cast<size_t>(ProfBucket::Total)]);
        const double denom = totalNs > 0.0 ? totalNs : 1.0;
        os << "\n=== " << label << " (total=" << std::fixed << std::setprecision(3)
           << (totalNs * 1e-9) << "s) ===\n";
        for (int i = 0; i < static_cast<int>(ProfBucket::Count); ++i) {
            if (calls[i] == 0 && ns[i] == 0) continue;
            const double sec = static_cast<double>(ns[i]) * 1e-9;
            const double pct = 100.0 * static_cast<double>(ns[i]) / denom;
            os << "  " << std::left << std::setw(24) << profBucketName(static_cast<ProfBucket>(i))
               << std::right << std::setw(8) << std::fixed << std::setprecision(3) << sec << "s"
               << std::setw(7) << std::fixed << std::setprecision(1) << pct << "%"
               << "  calls=" << calls[i] << "\n";
        }
    }
};

inline ThreadProf& threadProf() {
    thread_local ThreadProf tp;
    return tp;
}

class ScopedProf {
public:
    explicit ScopedProf(ProfBucket b) : bucket_(b) {
        auto& tp = threadProf();
        active_ = tp.enabled;
        if (active_) {
            t0_ = std::chrono::steady_clock::now();
        }
    }
    ~ScopedProf() {
        if (active_) {
            const auto now = std::chrono::steady_clock::now();
            const auto dt = std::chrono::duration_cast<std::chrono::nanoseconds>(now - t0_).count();
            auto& tp = threadProf();
            const size_t idx = static_cast<size_t>(bucket_);
            tp.ns[idx] += static_cast<uint64_t>(dt);
            tp.calls[idx] += 1;
            if ((bucket_ == ProfBucket::StageReadBuffer && (tp.calls[idx] & 0x3FFULL) == 0) ||
                (bucket_ == ProfBucket::GetCandAlns && (tp.calls[idx] & 0xFFULL) == 0) ||
                (bucket_ == ProfBucket::ScoreIndels && (tp.calls[idx] & 0xFFULL) == 0)) {
                static thread_local auto lastLive = now;
                if (std::chrono::duration_cast<std::chrono::seconds>(now - lastLive).count() >= 10) {
                    lastLive = now;
                    tp.dump(std::cerr, "LIVE-SNAPSHOT");
                }
            }
        }
    }
    ScopedProf(const ScopedProf&) = delete;
    ScopedProf& operator=(const ScopedProf&) = delete;

private:
    ProfBucket bucket_;
    bool active_ = false;
    std::chrono::steady_clock::time_point t0_;
};

} // namespace fast_strelka
