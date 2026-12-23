//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include "shared_fasta.hpp"

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <vector>

extern "C" {
#include "htslib/hts.h"
#include "htslib/sam.h"
#include "htslib/tbx.h"
}

namespace fast_strelka {

// Represents one canonical Strelka2 segment S_k matching workflowUtil.py::getChromIntervals.
// Coordinates are 1-based inclusive [beg1, end1] for exact parity with Strelka2 CLI regions.
struct CanonicalSegment {
    size_t canonId = 0;         // Global order index 0..K-1 (determines output concat order!)
    int32_t chromIdx = 0;       // Contig index in FASTA order
    int32_t tid = -1;           // BAM header tid
    std::string chrom;
    int64_t beg1 = 1;           // 1-based inclusive
    int64_t end1 = 1;           // 1-based inclusive
    int32_t binId = 0;          // 0-based segment index within chrom
    bool hasCustomRegion = false;
    bool isEmpty = false;       // Verified Invariant A: zero reads + zero aux records + not continuousVf
    uint64_t estBytes = 0;      // Estimated compressed BAM bytes across all input files
};

// Represents one executable sub-unit within a CanonicalSegment.
// If a canonical segment is NOT split, it has exactly 1 WorkItem spanning [beg1, end1].
struct WorkItem {
    size_t canonId = 0;
    size_t subIdx = 0;          // 0..subCount-1 within canonId
    size_t subCount = 1;
    int32_t tid = -1;
    std::string chrom;
    int64_t beg1 = 1;           // 1-based inclusive
    int64_t end1 = 1;           // 1-based inclusive
    bool isFirstOverall = false; // True ONLY for canonId == 0 && subIdx == 0 (writes VCF headers)
    uint64_t estBytes = 0;
    unsigned predReadSize = 0;  // predicted stage sizes in front of this interval, see SplitSegment::makeSpeculativeInput
    unsigned predIndelSpan = 0;
    int64_t padLeft = 0;        // >0: the left/right cut is inside of covered sequence (somatic only): this many bases
    int64_t padRight = 0;       //     are processed additionally on that side, their output is dropped

    int64_t runBeg1() const { return beg1 - padLeft; }
    int64_t runEnd1() const { return end1 + padRight; }
};

struct AuxTabix {
    tbx_t* tbx = nullptr;
    htsFile* fp = nullptr;
    std::string path;

    bool hasOverlap(const std::string& chrom, int64_t beg0, int64_t end0Excl) const {
        if (!tbx || !fp) return false;
        int tid = tbx_name2id(tbx, chrom.c_str());
        if (tid < 0) return false;
        hts_itr_t* itr = tbx_itr_queryi(tbx, tid, std::max<int64_t>(0, beg0), std::max<int64_t>(0, end0Excl));
        if (!itr) return false;
        bool found = false;
        if (itr->n_off > 0) {
            kstring_t ks = {0, 0, nullptr};
            if (tbx_itr_next(fp, tbx, itr, &ks) >= 0) found = true;
            if (ks.s) free(ks.s);
        }
        tbx_itr_destroy(itr);
        return found;
    }
};

struct ParsedRegionSpec {
    std::string chrom;
    bool hasRange = false;
    int64_t beg1 = 1;
    int64_t end1 = -1;
};

inline ParsedRegionSpec parseRegionSpec(const std::string& regionStr) {
    ParsedRegionSpec r;
    size_t colon = regionStr.rfind(':');
    if (colon == std::string::npos) {
        r.chrom = regionStr;
        return r;
    }
    std::string maybeChrom = regionStr.substr(0, colon);
    std::string rest = regionStr.substr(colon + 1);
    size_t dash = rest.find('-');
    if (dash == std::string::npos) {
        // Could be contig name containing ':' (e.g. HLA)
        r.chrom = regionStr;
        return r;
    }
    try {
        int64_t b = std::stoll(rest.substr(0, dash));
        int64_t e = std::stoll(rest.substr(dash + 1));
        if (b >= 1 && e >= b) {
            r.chrom = maybeChrom;
            r.hasRange = true;
            r.beg1 = b;
            r.end1 = e;
            return r;
        }
    } catch (...) {}
    r.chrom = regionStr;
    return r;
}

// Loads a BAM/CRAM index trying both `<bam>.bai` and `<stem>.bai` (handles GATK `*.recal.bai`).
inline hts_idx_t* loadAlignmentIndexFlex(const std::string& bamPath, const std::string& fastaPath) {
    htsFile* fp = hts_open(bamPath.c_str(), "rb");
    if (!fp) {
        throw std::runtime_error("Cannot open alignment file: " + bamPath);
    }
    if (!fastaPath.empty()) {
        hts_set_fai_filename(fp, (fastaPath + ".fai").c_str());
    }
    hts_idx_t* idx = sam_index_load(fp, bamPath.c_str());
    if (idx) {
        hts_close(fp);
        return idx;
    }

    auto tryPath = [&](const std::string& idxPath) -> hts_idx_t* {
        std::ifstream f(idxPath, std::ios::binary);
        if (!f.good()) return nullptr;
        return sam_index_load2(fp, bamPath.c_str(), idxPath.c_str());
    };

    if (bamPath.size() > 4 && bamPath.substr(bamPath.size() - 4) == ".bam") {
        std::string stem = bamPath.substr(0, bamPath.size() - 4);
        if (auto* p = tryPath(stem + ".bai")) { hts_close(fp); return p; }
        if (auto* p = tryPath(bamPath + ".bai")) { hts_close(fp); return p; }
    }
    if (bamPath.size() > 5 && bamPath.substr(bamPath.size() - 5) == ".cram") {
        std::string stem = bamPath.substr(0, bamPath.size() - 5);
        if (auto* p = tryPath(stem + ".crai")) { hts_close(fp); return p; }
        if (auto* p = tryPath(bamPath + ".crai")) { hts_close(fp); return p; }
    }
    hts_close(fp);
    throw std::runtime_error("Cannot load alignment index (.bai/.crai) for: " + bamPath);
}

// Estimates compressed BAM bytes overlapping [beg0, end0Excl) in O(1) using index chunk virtual offsets.
inline uint64_t estimateBamCompressedBytes(const hts_idx_t* idx, int32_t tid, int64_t beg0, int64_t end0Excl) {
    if (!idx || tid < 0) return 0;
    hts_itr_t* itr = sam_itr_queryi(const_cast<hts_idx_t*>(idx), tid, std::max<int64_t>(0, beg0), std::max<int64_t>(0, end0Excl));
    if (!itr) return 0;
    uint64_t bytes = 0;
    for (int i = 0; i < itr->n_off; ++i) {
        uint64_t ub = itr->off[i].u >> 16;
        uint64_t vb = itr->off[i].v >> 16;
        if (vb >= ub) bytes += (vb - ub) + 1;
    }
    hts_itr_destroy(itr);
    return bytes;
}

// Exact overlap check across a single open BAM handle + immutable index.
// Returns true if AT LEAST ONE alignment record overlaps [beg0, end0Excl).
// Handles RNA-seq CIGAR 'N' splice skips automatically via htslib binning + bam_endpos.
inline bool bamHasAnyOverlap(htsFile* fp, const hts_idx_t* idx, int32_t tid, int64_t beg0, int64_t end0Excl, bam1_t* b) {
    if (!fp || !idx || tid < 0) return false;
    hts_itr_t* itr = sam_itr_queryi(const_cast<hts_idx_t*>(idx), tid, std::max<int64_t>(0, beg0), std::max<int64_t>(0, end0Excl));
    if (!itr) return false;
    bool found = false;
    if (itr->n_off > 0) {
        if (sam_itr_next(fp, itr, b) >= 0) found = true;
    }
    hts_itr_destroy(itr);
    return found;
}

// Exact match to Strelka2 workflowUtil.py::getChromIntervals + getNextGenomeSegment.
inline std::vector<CanonicalSegment> enumerateCanonicalSegments(
    const SharedFastaReader& fasta,
    const bam_hdr_t* bamHdr,
    int64_t scanSizeMb,
    const std::vector<std::string>& regions,
    const std::string& callRegionsBed) {
    const int64_t scanSize = scanSizeMb * 1000000LL;
    std::vector<CanonicalSegment> segs;

    // Optional callRegions contig skip set matching strelkaSharedWorkflow.py::getChromIsSkipped
    tbx_t* callTbx = nullptr;
    if (!callRegionsBed.empty()) {
        callTbx = tbx_index_load(callRegionsBed.c_str());
        if (!callTbx) {
            throw std::runtime_error("Cannot load tabix index for callRegions BED: " + callRegionsBed);
        }
    }

    auto emitChrom = [&](int32_t cidx, const SharedFastaReader::Entry& e, int64_t cStart1, int64_t cEnd1, bool custom) {
        if (callTbx && tbx_name2id(callTbx, e.name.c_str()) < 0) {
            return;
        }
        const int64_t chromSize = cEnd1 - cStart1 + 1;
        if (chromSize <= 0) return;
        const int64_t numSegs = 1 + ((chromSize - 1) / scanSize);
        const int64_t baseSize = chromSize / numSegs;
        const int64_t nPlusOne = chromSize % numSegs;
        int32_t tid = bam_name2id(const_cast<bam_hdr_t*>(bamHdr), e.name.c_str());
        int64_t start = cStart1;
        for (int64_t i = 0; i < numSegs; ++i) {
            int64_t sz = baseSize + (i < nPlusOne ? 1 : 0);
            int64_t end = std::min(start + sz - 1, cStart1 + chromSize - 1);
            CanonicalSegment s;
            s.canonId = segs.size();
            s.chromIdx = cidx;
            s.tid = tid;
            s.chrom = e.name;
            s.beg1 = start;
            s.end1 = end;
            s.binId = static_cast<int32_t>(i);
            s.hasCustomRegion = custom;
            segs.push_back(std::move(s));
            start = end + 1;
        }
    };

    const auto& entries = fasta.entries();
    if (regions.empty()) {
        for (size_t i = 0; i < entries.size(); ++i) {
            emitChrom(static_cast<int32_t>(i), entries[i], 1, entries[i].length, false);
        }
    } else {
        for (const auto& regStr : regions) {
            ParsedRegionSpec spec = parseRegionSpec(regStr);
            bool found = false;
            for (size_t i = 0; i < entries.size(); ++i) {
                if (entries[i].name != spec.chrom) continue;
                found = true;
                int64_t b = spec.hasRange ? spec.beg1 : 1;
                int64_t e = spec.hasRange ? std::min(spec.end1, entries[i].length) : entries[i].length;
                emitChrom(static_cast<int32_t>(i), entries[i], b, e, spec.hasRange);
                break;
            }
            if (!found) {
                throw std::runtime_error("Requested region contig not found in FASTA: " + spec.chrom);
            }
        }
    }

    if (callTbx) tbx_destroy(callTbx);
    return segs;
}

} // namespace fast_strelka
