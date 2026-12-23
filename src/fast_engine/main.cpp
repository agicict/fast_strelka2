//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
//
// fast-strelka2-engine: Unified multi-threaded native C++ engine for Strelka2 v2.9.10.
// Replaces thousands of pyflow OS processes with a single work-stealing thread pool,
// immutable shared EVS/FASTA/BAM-index state, verified Zero-Read Fast-Path (Invariant A),
// speculative Zero-Coverage Gap Sub-Splitting with exact state validation (split_exec.hpp),
// and parallel libdeflate BGZF compression with bounded-memory ordered writing.
//

#include "bgzf_writer.hpp"
#include "gvcf_coalesce.hpp"
#include "mem_ostream.hpp"
#include "profile_stats.hpp"
#include "resource_detect.hpp"
#include "segment_planner.hpp"
#include "shared_fasta.hpp"
#include "simd_kernels.hpp"
#include "split_exec.hpp"

#include "starling_common/HelperPool.hh"

#include "applications/GetChromDepth/ReadChromDepthUtil.hh"
#include "applications/starling/gvcf_options.hh"
#include "applications/starling/starling_info.hh"
#include "applications/starling/starling_option_parser.hh"
#include "applications/starling/starling_run.hh"
#include "applications/starling/starling_streams.hh"
#include "applications/strelka/somaticVariantEmpiricalScoringFeatures.hh"
#include "applications/strelka/strelka_info.hh"
#include "applications/strelka/strelka_option_parser.hh"
#include "applications/strelka/strelka_run.hh"
#include "applications/strelka/strelka_streams.hh"
#include "appstats/RunStats.hh"
#include "appstats/RunStatsManager.hh"
#include "blt_util/log.hh"
#include "blt_util/qscore_cache.hh"
#include "calibration/VariantScoringModelServer.hh"
#include "htsapi/bam_header_util.hh"
#include "htsapi/bam_streamer.hh"
#include "htsapi/samtools_fasta_util.hh"

#include <boost/filesystem.hpp>
#include <boost/program_options.hpp>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <cstring>
#include <cstdlib>
#include <exception>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <mutex>
#include <queue>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <unordered_map>
#include <vector>

extern "C" {
#include "htslib/sam.h"
#include "htslib/tbx.h"
}

namespace fs = boost::filesystem;
namespace po = boost::program_options;

using namespace fast_strelka;

namespace {

struct EngineConfig {
    std::string mode;              // "germline" or "somatic"
    std::string outDir;            // results/variants directory
    std::string statsDir;          // results/stats directory
    std::string regionsDir;        // results/regions directory (optional somatic callable BED)
    std::string configCmdline;     // optional ##cmdline= string
    std::string chromDepthOut;     // optional chromDepth output path (for WGS)
    int jobs = 0;                  // 0 = auto (cpuPercent)
    int memGb = 0;                 // 0 = auto (memPercent)
    double cpuPercent = 100.0;
    double memPercent = 80.0;
    int64_t scanSizeMb = 12;
    int bgzfLevel = 4;
    uint64_t splitThresholdBytes = 256ULL * 1024ULL; // compressed BAM bytes above which a segment is cut
    int64_t minSplitSpan = 200000;  // 200 kb min sub-segment span
    uint64_t coveredSplitBytes = 6ULL * 1024ULL * 1024ULL;   // somatic: compressed BAM bytes above which covered sequence is cut
    int maxSubSplits = 64;          // 1 = no splitting; >1 stays exact, see split_exec.hpp
    bool estimateDepth = false;     // run in-process parallel GetChromDepth
    bool profile = false;           // emit per-work-item timing breakdown
    bool verbose = false;
    std::string simd = "auto";
    std::vector<std::string> regions;
    std::vector<std::string> callContinuousVf;
    std::vector<std::string> passthroughArgs; // passed verbatim to Strelka2's own option parser
};

EngineConfig parseEngineArgs(int argc, char* argv[]) {
    EngineConfig cfg;
    std::vector<std::string> engineArgs;
    bool afterDashDash = false;
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (!afterDashDash && a == "--") {
            afterDashDash = true;
            continue;
        }
        if (afterDashDash) {
            cfg.passthroughArgs.push_back(std::move(a));
        } else {
            engineArgs.push_back(std::move(a));
        }
    }

    for (size_t i = 0; i < engineArgs.size(); ++i) {
        const std::string& a = engineArgs[i];
        auto needVal = [&](const char* name) -> std::string {
            if (i + 1 >= engineArgs.size()) {
                throw std::runtime_error(std::string("Missing value for ") + name);
            }
            return engineArgs[++i];
        };
        if (a == "--mode") cfg.mode = needVal("--mode");
        else if (a == "--out-dir") cfg.outDir = needVal("--out-dir");
        else if (a == "--stats-dir") cfg.statsDir = needVal("--stats-dir");
        else if (a == "--regions-dir") cfg.regionsDir = needVal("--regions-dir");
        else if (a == "--config-cmdline") cfg.configCmdline = needVal("--config-cmdline");
        else if (a == "--chrom-depth-out") cfg.chromDepthOut = needVal("--chrom-depth-out");
        else if (a == "--jobs" || a == "-j") cfg.jobs = std::stoi(needVal("-j"));
        else if (a == "--mem-gb" || a == "-g") cfg.memGb = std::stoi(needVal("-g"));
        else if (a == "--cpu-percent") cfg.cpuPercent = std::stod(needVal("--cpu-percent"));
        else if (a == "--mem-percent") cfg.memPercent = std::stod(needVal("--mem-percent"));
        else if (a == "--scan-size-mb") cfg.scanSizeMb = std::stoll(needVal("--scan-size-mb"));
        else if (a == "--bgzf-level") cfg.bgzfLevel = std::stoi(needVal("--bgzf-level"));
        else if (a == "--split-threshold-kb") cfg.splitThresholdBytes = static_cast<uint64_t>(std::stoull(needVal("--split-threshold-kb"))) * 1024ULL;
        else if (a == "--max-sub-splits") cfg.maxSubSplits = std::stoi(needVal("--max-sub-splits"));
        else if (a == "--covered-split-kb") cfg.coveredSplitBytes = std::max<uint64_t>(1, std::stoull(needVal("--covered-split-kb"))) * 1024ULL;
        else if (a == "--min-split-span") cfg.minSplitSpan = std::max<int64_t>(1, std::stoll(needVal("--min-split-span")));
        else if (a == "--region") cfg.regions.push_back(needVal("--region"));
        else if (a == "--call-continuous-vf") cfg.callContinuousVf.push_back(needVal("--call-continuous-vf"));
        else if (a == "--estimate-depth") cfg.estimateDepth = true;
        else if (a == "--profile") cfg.profile = true;
        else if (a == "--simd") cfg.simd = needVal("--simd");
        else if (a == "--verbose") cfg.verbose = true;
        else if (a == "--help" || a == "-h") {
            std::cout << "Usage: fast-strelka2-engine --mode <germline|somatic> --out-dir <dir> [--stats-dir <dir>] "
                         "[--jobs N] [--mem-gb G] [--cpu-percent P] [--mem-percent P] [--scan-size-mb M] "
                         "[--bgzf-level L] [--split-threshold-kb K] [--max-sub-splits S] [--region REG]... "
                         "[--call-continuous-vf CHROM]... [--estimate-depth] [--config-cmdline STR] [--verbose] "
                         "-- <strelka2/starling2 args>\n";
            std::exit(0);
        } else {
            throw std::runtime_error("Unknown engine option: " + a);
        }
    }

    if (cfg.mode != "germline" && cfg.mode != "somatic") {
        throw std::runtime_error("--mode must be 'germline' or 'somatic'");
    }
    if (cfg.outDir.empty()) {
        throw std::runtime_error("--out-dir is required");
    }
    setSimdLevel(parseSimdLevel(cfg.simd.c_str()));
    return cfg;
}

std::vector<char*> buildArgv(const std::string& prog, const std::vector<std::string>& args) {
    std::vector<char*> argv;
    argv.reserve(args.size() + 1);
    argv.push_back(const_cast<char*>(prog.c_str()));
    for (const auto& s : args) argv.push_back(const_cast<char*>(s.c_str()));
    return argv;
}

struct SharedBamHandle {
    std::string path;
    hts_idx_t* idx = nullptr;
    bam_hdr_t* hdr = nullptr;
    std::vector<std::string> sampleNames;

    ~SharedBamHandle() {
        if (idx) hts_idx_destroy(idx);
        if (hdr) bam_hdr_destroy(hdr);
    }
};

struct AuxTabixOwner {
    std::vector<AuxTabix> items;
    void open(const std::string& path) {
        if (path.empty()) return;
        htsFile* fp = hts_open(path.c_str(), "r");
        if (!fp) throw std::runtime_error("Cannot open auxiliary tabix file: " + path);
        tbx_t* tbx = tbx_index_load(path.c_str());
        if (!tbx) {
            hts_close(fp);
            throw std::runtime_error("Cannot load tabix index (.tbi) for: " + path);
        }
        items.push_back({tbx, fp, path});
    }
    void openAll(const std::vector<std::string>& paths) {
        for (const auto& p : paths) open(p);
    }
    bool anyOverlap(const std::string& chrom, int64_t beg0, int64_t end0Excl) const {
        for (const auto& it : items) {
            if (it.hasOverlap(chrom, beg0, end0Excl)) return true;
        }
        return false;
    }
    ~AuxTabixOwner() {
        for (auto& it : items) {
            if (it.tbx) tbx_destroy(it.tbx);
            if (it.fp) hts_close(it.fp);
        }
    }
};

struct ThreadBamSet {
    std::vector<htsFile*> fps;
    bam1_t* b = nullptr;

    ThreadBamSet(const std::vector<std::unique_ptr<SharedBamHandle>>& bams, const std::string& refFasta) {
        b = bam_init1();
        fps.reserve(bams.size());
        for (const auto& bh : bams) {
            htsFile* fp = hts_open(bh->path.c_str(), "rb");
            if (!fp) throw std::runtime_error("Worker cannot open BAM/CRAM: " + bh->path);
            if (!refFasta.empty()) hts_set_fai_filename(fp, (refFasta + ".fai").c_str());
            fps.push_back(fp);
        }
    }
    ~ThreadBamSet() {
        for (htsFile* fp : fps) {
            if (fp) hts_close(fp);
        }
        if (b) bam_destroy1(b);
    }
    bool anyOverlap(const std::vector<std::unique_ptr<SharedBamHandle>>& bams, int32_t tid, int64_t beg0, int64_t end0Excl) {
        for (size_t i = 0; i < bams.size(); ++i) {
            if (bamHasAnyOverlap(fps[i], bams[i]->idx, tid, beg0, end0Excl, b)) return true;
        }
        return false;
    }
};

// Recursively probes zero-coverage gaps around the midpoint of [beg1, end1] using BAI + aux tabix checks.
// Splits ONLY at verified zero-coverage gaps of width >= 2 * safeBorder (Invariant B).
void splitSegmentAtZeroGaps(
    size_t canonId,
    int32_t tid,
    const std::string& chrom,
    int64_t beg1,
    int64_t end1,
    int64_t safeBorder,
    int64_t minSplitSpan,
    uint64_t splitThresholdBytes,
    int remainingBudget,
    const std::vector<std::unique_ptr<SharedBamHandle>>& bams,
    ThreadBamSet& tbams,
    const AuxTabixOwner& aux,
    std::vector<std::pair<int64_t, int64_t>>& outIntervals) {
    const int64_t span = end1 - beg1 + 1;
    if (remainingBudget <= 0 || span < 2 * minSplitSpan) {
        outIntervals.emplace_back(beg1, end1);
        return;
    }

    uint64_t est = 0;
    for (const auto& bh : bams) {
        est += estimateBamCompressedBytes(bh->idx, tid, std::max<int64_t>(0, beg1 - 1 - safeBorder), end1 + safeBorder);
    }
    if (est < splitThresholdBytes) {
        outIntervals.emplace_back(beg1, end1);
        return;
    }

    // Probe near midpoint, expanding outward in steps of 25 kb up to 35% of span
    const int64_t mid = beg1 + span / 2;
    const int64_t maxOffset = std::min<int64_t>((span * 35) / 100, 2000000);
    const int64_t step = 25000;
    int64_t splitPos = -1;

    auto isZeroGap = [&](int64_t c1) -> bool {
        if (c1 - minSplitSpan < beg1 || c1 + minSplitSpan > end1) return false;
        const int64_t qBeg0 = std::max<int64_t>(0, (c1 - 1) - safeBorder);
        const int64_t qEnd0 = (c1 - 1) + safeBorder + 1;
        if (aux.anyOverlap(chrom, qBeg0, qEnd0)) return false;
        if (tbams.anyOverlap(bams, tid, qBeg0, qEnd0)) return false;
        return true;
    };

    if (isZeroGap(mid)) {
        splitPos = mid;
    } else {
        for (int64_t off = step; off <= maxOffset; off += step) {
            if (isZeroGap(mid + off)) { splitPos = mid + off; break; }
            if (isZeroGap(mid - off)) { splitPos = mid - off; break; }
        }
    }

    if (splitPos < 0) {
        // No safe zero-coverage gap near center (e.g. dense contiguous transcript/exon cluster)
        outIntervals.emplace_back(beg1, end1);
        return;
    }

    const int leftBudget = (remainingBudget - 1) / 2;
    const int rightBudget = (remainingBudget - 1) - leftBudget;
    splitSegmentAtZeroGaps(canonId, tid, chrom, beg1, splitPos - 1, safeBorder, minSplitSpan, splitThresholdBytes, leftBudget, bams, tbams, aux, outIntervals);
    splitSegmentAtZeroGaps(canonId, tid, chrom, splitPos, end1, safeBorder, minSplitSpan, splitThresholdBytes, rightBudget, bams, tbams, aux, outIntervals);
}

// Parallel in-process GetChromDepth matching Strelka2's GetChromDepth.cpp + mergeChromDepth.py identically.
std::string runParallelChromDepth(
    const SharedFastaReader& fasta,
    const std::string& refFasta,
    const std::vector<std::string>& bamPaths,
    const std::string& outPath,
    int nThreads,
    bool verbose) {
    const auto& entries = fasta.entries();
    const size_t nContigs = entries.size();
    const size_t nTasks = nContigs * bamPaths.size();
    std::vector<double> taskDepths(nTasks, 0.0);
    std::atomic<size_t> nextIdx{0};
    std::exception_ptr firstErr;
    std::mutex errMtx;

    const int workers = std::max(1, std::min<int>(nThreads, static_cast<int>(nTasks)));
    auto fn = [&]() {
        try {
            while (true) {
                size_t k = nextIdx.fetch_add(1);
                if (k >= nTasks) break;
                const size_t sIdx = k / nContigs;
                const size_t cIdx = k % nContigs;
                taskDepths[k] = readChromDepthFromAlignment(refFasta, bamPaths[sIdx], entries[cIdx].name);
            }
        } catch (...) {
            std::lock_guard<std::mutex> lk(errMtx);
            if (!firstErr) firstErr = std::current_exception();
        }
    };

    std::vector<std::thread> threads;
    for (int t = 0; t < workers; ++t) threads.emplace_back(fn);
    for (auto& th : threads) th.join();
    if (firstErr) std::rethrow_exception(firstErr);

    std::vector<double> depths(nContigs, 0.0);
    for (size_t s = 0; s < bamPaths.size(); ++s) {
        for (size_t c = 0; c < nContigs; ++c) {
            depths[c] += taskDepths[s * nContigs + c];
        }
    }

    std::ofstream ofs(outPath);
    if (!ofs) throw std::runtime_error("Cannot write chromDepth file: " + outPath);
    const int prec = (bamPaths.size() > 1) ? 3 : 2;
    for (size_t i = 0; i < nContigs; ++i) {
        ofs << entries[i].name << "\t" << std::fixed << std::setprecision(prec) << depths[i] << "\n";
    }
    ofs.close();
    if (verbose) {
        std::cerr << "[fast-strelka2] Computed chromDepth for " << bamPaths.size() << " sample(s) x "
                  << nContigs << " contigs using " << workers << " threads -> " << outPath << "\n";
    }
    return outPath;
}

// Writes merged RunStats XML and TSV report matching MergeRunStats output.
void writeMergedRunStats(const std::string& statsDir, const RunStats& merged) {
    if (statsDir.empty()) return;
    fs::create_directories(statsDir);
    const std::string xmlPath = (fs::path(statsDir) / "runStats.xml").string();
    const std::string tsvPath = (fs::path(statsDir) / "runStats.tsv").string();
    merged.save(xmlPath.c_str());
    merged.report(tsvPath.c_str());
}

// Helper to emit an exact empty-block gVCF record matching gvcf_writer.cpp::write_site_record.
std::string makeEmptyGvcfBlockLine(
    const SharedFastaReader& fasta,
    const std::string& chrom,
    int64_t beg1,
    int64_t end1,
    const std::string& blockLabel) {
    const char refBase = fasta.fetchStandardizedBase(chrom, beg1 - 1);
    std::string line;
    line.reserve(chrom.size() + blockLabel.size() + 80);
    line.append(chrom);
    line.push_back('\t');
    line.append(std::to_string(beg1));
    line.append("\t.\t");
    line.push_back(refBase);
    line.append("\t.\t.\tLowGQX\t");
    if (end1 > beg1) {
        line.append("END=");
        line.append(std::to_string(end1));
        line.push_back(';');
        line.append(blockLabel);
    } else {
        line.push_back('.');
    }
    line.append("\tGT:GQX:DP:DPF:MIN_DP\t.:.:0:0:0\n");
    return line;
}

// Container holding compressed output chunks for one CanonicalSegment.
struct CompressedSegmentResult {
    std::vector<std::vector<uint8_t>> streams; // Germline: [0]=variants, [1..S]=genome.S{i}; Somatic: [0]=snv, [1]=indel, [2]=callable
};

// Largest stage read size (Strelka2 pads the read length by 25%) among the first mapped reads of all files
unsigned sampleStageReadSize(const std::vector<std::unique_ptr<SharedBamHandle>>& bams, const std::string& refFasta) {
    ThreadBamSet t(bams, refFasta);
    int maxLen = 0;
    for (htsFile* fp : t.fps) {
        bam_hdr_t* hdr = sam_hdr_read(fp);
        for (int n = 0; hdr && n < 5000 && sam_read1(fp, hdr, t.b) >= 0; ++n) maxLen = std::max(maxLen, t.b->core.l_qseq);
        if (hdr) bam_hdr_destroy(hdr);
    }
    return static_cast<unsigned>(1.25 * maxLen);
}

// Largest deletion total of one read in front of each interval. Only a prediction: the engine filters more reads.
void predictIndelSpans(
    const std::vector<std::unique_ptr<SharedBamHandle>>& bams,
    ThreadBamSet& tbams,
    unsigned maxIndelSize,
    std::vector<WorkItem>& items) {
    std::vector<unsigned> own(items.size(), 0);
    for (size_t f = 0; f < bams.size(); ++f) {
        hts_itr_t* itr = sam_itr_queryi(bams[f]->idx, items.front().tid, items.front().beg1 - 1, items.back().end1);
        if (!itr) continue;
        size_t k = 0;
        while (sam_itr_next(tbams.fps[f], itr, tbams.b) >= 0) {
            const bam1_core_t& c = tbams.b->core;
            if (c.flag & (BAM_FUNMAP | BAM_FSECONDARY | BAM_FQCFAIL | BAM_FDUP | BAM_FSUPPLEMENTARY)) continue;
            while (k + 1 < items.size() && c.pos >= items[k + 1].beg1 - 1) ++k;
            unsigned span = 0;
            const uint32_t* cigar = bam_get_cigar(tbams.b);
            for (uint32_t i = 0; i < c.n_cigar; ++i) {
                if (bam_cigar_op(cigar[i]) == BAM_CDEL && bam_cigar_oplen(cigar[i]) <= maxIndelSize) span += bam_cigar_oplen(cigar[i]);
            }
            own[k] = std::max(own[k], span);
        }
        hts_itr_destroy(itr);
    }
    unsigned prefix = 0;
    for (size_t k = 0; k < items.size(); ++k) {
        items[k].predIndelSpan = prefix;
        prefix = std::max(prefix, own[k]);
    }
}

// Work claims of one or two items. An expensive interval is claimed together with its small predecessor, which runs
// first: its final detector state is a much better prediction than the default one, and a re-run doubles the latency.
constexpr size_t kNoWork = static_cast<size_t>(-1);

std::vector<std::pair<size_t, size_t>> chainPredecessors(const std::vector<WorkItem>& work) {
    constexpr uint64_t kExpensiveBytes = 4ull << 20;
    std::unordered_map<uint64_t, size_t> index;
    const auto key = [](size_t canonId, size_t subIdx) { return (static_cast<uint64_t>(canonId) << 24) | subIdx; };
    for (size_t i = 0; i < work.size(); ++i) index[key(work[i].canonId, work[i].subIdx)] = i;
    std::vector<char> used(work.size(), 0);
    std::vector<std::pair<size_t, size_t>> claims;
    for (size_t i = 0; i < work.size(); ++i) {
        if (used[i]) continue;
        used[i] = 1;
        const WorkItem& w = work[i];
        if (w.subIdx > 0 && w.estBytes >= kExpensiveBytes) {
            const auto it = index.find(key(w.canonId, w.subIdx - 1));
            if (it != index.end() && !used[it->second] && work[it->second].estBytes < w.estBytes / 4) {
                used[it->second] = 1;
                claims.emplace_back(it->second, i);
                continue;
            }
        }
        claims.emplace_back(i, kNoWork);
    }
    return claims;
}

using AuxOpenFn = std::function<void(AuxTabixOwner&)>;

// Plans every canonical segment in parallel: verifies empty segments (Invariant A) and cuts large segments at
// verified zero-coverage gaps. `onEmpty` stores the ready-made result of an empty segment.
std::vector<WorkItem> planWork(
    const EngineConfig& cfg,
    int nThreads,
    int64_t safeBorder,
    const std::string& refFasta,
    const std::vector<std::unique_ptr<SharedBamHandle>>& bams,
    const AuxOpenFn& openAux,
    const std::function<bool(const CanonicalSegment&)>& mayBeEmpty,
    bool allowSubSplit,
    unsigned maxIndelSize,
    int64_t coveredPad,       // >0: also cut inside of covered sequence, with this overlap
    const std::function<void(const CanonicalSegment&)>& onEmpty,
    std::vector<CanonicalSegment>& canonSegs) {
    std::vector<std::vector<WorkItem>> planned(canonSegs.size());
    std::atomic<size_t> nextSeg{0};
    const unsigned stageReadSize = (allowSubSplit && cfg.maxSubSplits > 1) ? sampleStageReadSize(bams, refFasta) : 0;
    std::exception_ptr err;
    std::mutex errMtx;

    auto planFn = [&]() {
        try {
            // htsFile handles have a file position: every planning thread needs its own
            ThreadBamSet tbams(bams, refFasta);
            AuxTabixOwner aux;
            openAux(aux);
            for (size_t i = nextSeg.fetch_add(1); i < canonSegs.size(); i = nextSeg.fetch_add(1)) {
                CanonicalSegment& seg = canonSegs[i];
                const int64_t qBeg0 = std::max<int64_t>(0, (seg.beg1 - 1) - safeBorder);
                const int64_t qEnd0 = (seg.end1 - 1) + safeBorder + 1;
                seg.estBytes = 0;
                for (const auto& bh : bams) seg.estBytes += estimateBamCompressedBytes(bh->idx, seg.tid, qBeg0, qEnd0);

                // Never use the empty fast-path on canonId == 0 so exact VCF headers are emitted by the caller
                seg.isEmpty = seg.canonId > 0 && mayBeEmpty(seg) && !aux.anyOverlap(seg.chrom, qBeg0, qEnd0) &&
                              (seg.estBytes == 0 || !tbams.anyOverlap(bams, seg.tid, qBeg0, qEnd0));
                if (seg.isEmpty) {
                    onEmpty(seg);
                    continue;
                }

                std::vector<std::pair<int64_t, int64_t>> subs;
                if (allowSubSplit && cfg.maxSubSplits > 1 && seg.estBytes >= cfg.splitThresholdBytes) {
                    splitSegmentAtZeroGaps(seg.canonId, seg.tid, seg.chrom, seg.beg1, seg.end1, safeBorder, cfg.minSplitSpan,
                                           cfg.splitThresholdBytes, cfg.maxSubSplits, bams, tbams, aux, subs);
                } else {
                    subs.emplace_back(seg.beg1, seg.end1);
                }
                std::vector<char> isCoveredCut(subs.size(), 0);   // left end of interval i is a covered cut
                if (allowSubSplit && cfg.maxSubSplits > 1 && coveredPad > 0) {
                    std::vector<std::pair<int64_t, int64_t>> fine;
                    std::vector<char> fineCut;
                    const std::function<void(int64_t, int64_t, char, int)> halve = [&](int64_t b, int64_t e, char cut, int depth) {
                        uint64_t est = 0;
                        for (const auto& bh : bams) est += estimateBamCompressedBytes(bh->idx, seg.tid, b - 1, e);
                        if (depth == 0 || est < cfg.coveredSplitBytes || e - b + 1 < 4 * coveredPad) {
                            fine.emplace_back(b, e);
                            fineCut.push_back(cut);
                            return;
                        }
                        const int64_t mid = b + (e - b + 1) / 2;
                        halve(b, mid - 1, cut, depth - 1);
                        halve(mid, e, 1, depth - 1);
                    };
                    for (const auto& sub : subs) halve(sub.first, sub.second, 0, 8);
                    subs.swap(fine);
                    isCoveredCut.swap(fineCut);
                }
                for (size_t si = 0; si < subs.size(); ++si) {
                    WorkItem w;
                    w.padLeft = isCoveredCut[si] ? coveredPad : 0;
                    w.padRight = (si + 1 < subs.size() && isCoveredCut[si + 1]) ? coveredPad : 0;
                    w.canonId = seg.canonId;
                    w.predReadSize = si ? stageReadSize : 0;
                    w.subIdx = si;
                    w.subCount = subs.size();
                    w.tid = seg.tid;
                    w.chrom = seg.chrom;
                    w.beg1 = subs[si].first;
                    w.end1 = subs[si].second;
                    w.isFirstOverall = (seg.canonId == 0 && si == 0);
                    for (const auto& bh : bams) {
                        w.estBytes += estimateBamCompressedBytes(bh->idx, seg.tid, std::max<int64_t>(0, w.beg1 - 1 - safeBorder), w.end1 + safeBorder);
                    }
                    planned[i].push_back(std::move(w));
                }
                // A wrong prediction is expensive where a few bases hold much data: look at the reads there
                if (planned[i].size() > 1 && seg.estBytes > 100 * static_cast<uint64_t>(seg.end1 - seg.beg1 + 1)) {
                    predictIndelSpans(bams, tbams, maxIndelSize, planned[i]);
                }
            }
        } catch (...) {
            std::lock_guard<std::mutex> lk(errMtx);
            if (!err) err = std::current_exception();
        }
    };
    std::vector<std::thread> threads;
    const int planners = std::max(1, std::min<int>({nThreads, 48, static_cast<int>(canonSegs.size())}));
    for (int t = 0; t < planners; ++t) threads.emplace_back(planFn);
    for (auto& t : threads) t.join();
    if (err) std::rethrow_exception(err);

    std::vector<WorkItem> work;
    for (auto& v : planned) for (auto& w : v) work.push_back(std::move(w));
    // Largest estimated work first (LPT rule) so that stragglers start at t=0
    std::sort(work.begin(), work.end(), [](const WorkItem& a, const WorkItem& b) {
        if (a.isFirstOverall != b.isFirstOverall) return a.isFirstOverall > b.isFirstOverall;
        if (a.estBytes != b.estBytes) return a.estBytes > b.estBytes;
        if (a.canonId != b.canonId) return a.canonId < b.canonId;
        return a.subIdx < b.subIdx;
    });
    return work;
}

// Drops records outside of the 1-based closed range [beg1,end1]. Header lines are kept.
void keepOwnedVcfLines(std::string& text, int64_t beg1, int64_t end1) {
    size_t in = 0, out = 0;
    while (in < text.size()) {
        size_t eol = text.find('\n', in);
        eol = (eol == std::string::npos) ? text.size() : eol + 1;
        bool keep = (text[in] == '#');
        if (!keep) {
            const size_t tab = text.find('\t', in);
            const int64_t pos = std::strtoll(text.c_str() + tab + 1, nullptr, 10);
            keep = (pos >= beg1 && pos <= end1);
        }
        if (keep) {
            if (out != in) std::memmove(&text[out], &text[in], eol - in);
            out += eol - in;
        }
        in = eol;
    }
    text.resize(out);
}

// Clips BED blocks to the 0-based half-open range [beg0,end0)
void keepOwnedBedLines(std::string& text, int64_t beg0, int64_t end0) {
    std::string res;
    res.reserve(text.size());
    size_t in = 0;
    while (in < text.size()) {
        size_t eol = text.find('\n', in);
        if (eol == std::string::npos) eol = text.size();
        const size_t t1 = text.find('\t', in);
        const size_t t2 = text.find('\t', t1 + 1);
        const int64_t b = std::max<int64_t>(beg0, std::strtoll(text.c_str() + t1 + 1, nullptr, 10));
        const int64_t e = std::min<int64_t>(end0, std::strtoll(text.c_str() + t2 + 1, nullptr, 10));
        if (b < e) {
            res.append(text, in, t1 + 1 - in);
            res += std::to_string(b);
            res += '\t';
            res += std::to_string(e);
            res += '\n';
        }
        in = eol + 1;
    }
    text.swap(res);
}

// Appends BED text of the next genomic interval. RegionProcessor extends a block while positions are consecutive, so
// two blocks which touch at the cut are one block in the unsplit run.
void appendBedWithCoalesce(std::string& dst, const std::string& src) {
    if (src.empty()) return;
    if (!dst.empty()) {
        const size_t dBeg = dst.rfind('\n', dst.size() - 2) == std::string::npos ? 0 : dst.rfind('\n', dst.size() - 2) + 1;
        const size_t dT1 = dst.find('\t', dBeg), dT2 = dst.find('\t', dT1 + 1);
        const size_t sT1 = src.find('\t'), sT2 = src.find('\t', sT1 + 1), sEol = src.find('\n');
        if (dT2 != std::string::npos && sT2 != std::string::npos && sEol != std::string::npos &&
            dst.compare(dBeg, dT1 - dBeg, src, 0, sT1) == 0 &&
            dst.compare(dT2 + 1, dst.size() - 1 - (dT2 + 1), src, sT1 + 1, sT2 - sT1 - 1) == 0) {
            dst.resize(dT2 + 1);
            dst.append(src, sT2 + 1, std::string::npos);
            return;
        }
    }
    dst.append(src);
}

void printSplitCounters(const SplitCounters& c, double sec) {
    std::cerr << "[fast-strelka2] Calling finished at " << std::fixed << std::setprecision(2) << sec << "s; split intervals=" << c.intervals
              << " re-run: detector=" << c.rerunDetector << " cell=" << c.rerunCell << " repeat=" << c.rerunRepeat << " size=" << c.rerunSize
              << " full=" << c.fullFallback << " (" << c.rerunMs << " ms)\n";
}

int runGermlineEngine(const EngineConfig& cfg, int nThreads, uint64_t memBudgetBytes) {
    const auto tStart = std::chrono::steady_clock::now();

    // Parse options once using Strelka2's own parser for 100% option compatibility
    starling_options baseOpt;
    if (!cfg.configCmdline.empty()) {
        baseOpt.cmdline = cfg.configCmdline;
    } else {
        std::ostringstream oss;
        oss << "fast-strelka2-engine --mode germline";
        for (const auto& a : cfg.passthroughArgs) oss << ' ' << a;
        baseOpt.cmdline = oss.str();
    }

    std::vector<std::string> parseArgs = cfg.passthroughArgs;
    if (std::find(parseArgs.begin(), parseArgs.end(), "--region") == parseArgs.end()) {
        parseArgs.push_back("--region");
        parseArgs.push_back("placeholder:1-1");
    }
    auto argv = buildArgv("starling2", parseArgs);
    po::variables_map vm;
    po::options_description visible(get_starling_option_parser(baseOpt));
    po::parsed_options parsed = po::command_line_parser(static_cast<int>(argv.size()), argv.data()).options(visible).run();
    po::store(parsed, vm);
    po::notify(vm);
    finalize_starling_options(starling_info::get(), vm, baseOpt);

    // Ensure gvcf outputPrefix is non-empty so starling_streams enables VCF+gVCF output
    if (baseOpt.gvcf.outputPrefix.empty()) {
        baseOpt.gvcf.outputPrefix = (fs::path(cfg.outDir) / "segment.").string();
    }

    // Shared immutable FASTA reader
    SharedFastaReader fasta(baseOpt.referenceFilename);
    setSharedRegionFetcher(baseOpt.referenceFilename, [&](const std::string& chrom, int b, int e, std::string& out) {
        fasta.fetchRegion(chrom, b, e, out);
    });

    // Optional in-process parallel GetChromDepth (WGS germline; sums across all samples)
    if (cfg.estimateDepth && !baseOpt.alignFileOpt.alignmentFilenames.empty()) {
        std::string depthFile = cfg.chromDepthOut.empty() ? (fs::path(cfg.statsDir.empty() ? cfg.outDir : cfg.statsDir) / "chromDepth.tsv").string() : cfg.chromDepthOut;
        fs::create_directories(fs::path(depthFile).parent_path());
        runParallelChromDepth(fasta, baseOpt.referenceFilename, baseOpt.alignFileOpt.alignmentFilenames, depthFile, nThreads, cfg.verbose);
        baseOpt.gvcf.chrom_depth_file = depthFile;
    }

    // Pre-warm qphred_cache singleton before spawning threads
    (void)qphred_cache::get_error_prob(0);

    // Pre-load EVS JSON scoring models ONCE into shared immutable FlatRandomForestModel cache
    const gvcf_deriv_options gvcfDopt(baseOpt.gvcf, baseOpt.isRNA);
    const auto callType = baseOpt.isRNA ? SCORING_CALL_TYPE::RNA : SCORING_CALL_TYPE::GERMLINE;
    if (!baseOpt.snv_scoring_model_filename.empty()) {
        (void)VariantScoringModelServer::getCached(gvcfDopt.snvFeatureSet.getFeatureMap(), baseOpt.snv_scoring_model_filename, callType, SCORING_VARIANT_TYPE::SNV);
    }
    if (!baseOpt.indel_scoring_model_filename.empty()) {
        (void)VariantScoringModelServer::getCached(gvcfDopt.indelFeatureSet.getFeatureMap(), baseOpt.indel_scoring_model_filename, callType, SCORING_VARIANT_TYPE::INDEL);
    }

    // Load immutable BAM headers & indices ONCE (supports both *.bam.bai and GATK *.recal.bai)
    const size_t nSamples = baseOpt.alignFileOpt.alignmentFilenames.size();
    std::vector<std::unique_ptr<SharedBamHandle>> bams;
    bams.reserve(nSamples);
    for (const auto& bp : baseOpt.alignFileOpt.alignmentFilenames) {
        auto bh = std::make_unique<SharedBamHandle>();
        bh->path = bp;
        bh->idx = loadAlignmentIndexFlex(bp, baseOpt.referenceFilename);
        htsFile* fp = hts_open(bp.c_str(), "rb");
        if (!fp) throw std::runtime_error("Cannot open BAM/CRAM: " + bp);
        hts_set_fai_filename(fp, (baseOpt.referenceFilename + ".fai").c_str());
        bh->hdr = sam_hdr_read(fp);
        hts_close(fp);
        if (!bh->hdr) throw std::runtime_error("Cannot read header from BAM/CRAM: " + bp);
        bam_streamer::registerSharedIndex(bp, bh->idx);
        bams.push_back(std::move(bh));
    }

    const AuxOpenFn openAux = [&](AuxTabixOwner& aux) {
        aux.openAll(baseOpt.input_candidate_indel_vcf);
        aux.openAll(baseOpt.force_output_vcf);
        aux.open(baseOpt.ploidy_region_vcf);
        aux.open(baseOpt.gvcf.nocompress_region_bedfile);
        aux.open(baseOpt.callRegionsBedFilename);
    };
    const bool hasAux = !baseOpt.input_candidate_indel_vcf.empty() || !baseOpt.force_output_vcf.empty() ||
                        !baseOpt.ploidy_region_vcf.empty() || !baseOpt.gvcf.nocompress_region_bedfile.empty() ||
                        !baseOpt.callRegionsBedFilename.empty();

    const std::unordered_set<std::string> contVfSet(cfg.callContinuousVf.begin(), cfg.callContinuousVf.end());

    // Enumerate canonical Strelka2 segments matching workflowUtil.py
    auto canonSegs = enumerateCanonicalSegments(fasta, bams.front()->hdr, cfg.scanSizeMb, cfg.regions, baseOpt.callRegionsBedFilename);
    const size_t nCanon = canonSegs.size();
    if (nCanon == 0) {
        throw std::runtime_error("No genomic segments to process.");
    }

    // Safe border strictly wider than Strelka2's max border (100 + maxIndelSize + 250 + 400 = 799)
    const int64_t safeBorder = std::max<int64_t>(5000, static_cast<int64_t>(baseOpt.maxIndelSize) + 2000);
    const bool allowEmptyFastPath = baseOpt.gvcf.is_min_gqx && baseOpt.gvcf.is_block_compression && !baseOpt.isWriteRealignedReads() && contVfSet.empty();
    // The hand-off state is implemented for one sample without auxiliary tracks; other modes run unsplit as before.
    const bool allowSubSplit = !baseOpt.isWriteRealignedReads() && contVfSet.empty() && !hasAux && nSamples == 1;

    std::vector<std::unique_ptr<CompressedSegmentResult>> readyResults(nCanon);
    const std::vector<WorkItem> nonEmptyWork = planWork(
        cfg, nThreads, safeBorder, baseOpt.referenceFilename, bams, openAux,
        [&](const CanonicalSegment& seg) { return allowEmptyFastPath && contVfSet.count(seg.chrom) == 0; },
        allowSubSplit, baseOpt.maxIndelSize, 0,
        [&](const CanonicalSegment& seg) {
            auto res = std::make_unique<CompressedSegmentResult>();
            res->streams.resize(1 + nSamples);
            // variants.vcf.gz gets 0 lines for an empty segment
            const std::string line = makeEmptyGvcfBlockLine(fasta, seg.chrom, seg.beg1, seg.end1, gvcfDopt.block_label);
            const auto compressed = compressToBgzf(line.data(), line.size(), cfg.bgzfLevel);
            for (size_t s = 0; s < nSamples; ++s) res->streams[1 + s] = compressed;
            readyResults[seg.canonId] = std::move(res);
        },
        canonSegs);

    if (cfg.verbose) {
        size_t emptyCount = 0;
        for (const auto& s : canonSegs) if (s.isEmpty) ++emptyCount;
        std::cerr << "[fast-strelka2] Germline plan: canon=" << nCanon
                  << " empty_fastpath=" << emptyCount
                  << " work_items=" << nonEmptyWork.size()
                  << " threads=" << nThreads
                  << " mem_budget_mb=" << (memBudgetBytes >> 20) << "\n";
    }

    // Prepare final BGZF output files
    fs::create_directories(cfg.outDir);
    const std::string variantsPath = (fs::path(cfg.outDir) / "variants.vcf.gz").string();
    std::vector<std::string> gvcfPaths;
    std::vector<std::unique_ptr<BgzfFileWriter>> writers;
    writers.push_back(std::make_unique<BgzfFileWriter>(variantsPath));
    for (size_t s = 0; s < nSamples; ++s) {
        std::string gp = (fs::path(cfg.outDir) / ("genome.S" + std::to_string(s + 1) + ".vcf.gz")).string();
        gvcfPaths.push_back(gp);
        writers.push_back(std::make_unique<BgzfFileWriter>(gp));
    }

    // Ordered streaming flush state with bounded-memory backpressure
    std::mutex stateMtx;
    std::condition_variable memCv;
    SplitCounters splitCounters;
    std::unordered_map<size_t, std::shared_ptr<SplitSegment>> splitSegments;
    const std::vector<std::pair<size_t, size_t>> claims = chainPredecessors(nonEmptyWork);
    std::atomic<size_t> nextWorkIdx{0};
    std::atomic<uint64_t> inFlightBytes{0};
    size_t nextFlushId = 0;
    std::exception_ptr firstErr;
    RunStats mergedStats;

    auto flushReadyLocked = [&]() {
        while (nextFlushId < nCanon && readyResults[nextFlushId]) {
            auto res = std::move(readyResults[nextFlushId]);
            uint64_t freed = 0;
            for (size_t st = 0; st < writers.size(); ++st) {
                freed += res->streams[st].size();
                writers[st]->writeChunk(res->streams[st]);
            }
            if (freed > 0) inFlightBytes.fetch_sub(std::min<uint64_t>(freed, inFlightBytes.load()));
            ++nextFlushId;
        }
        memCv.notify_all();
    };

    // Flush any leading empty chunks (canonId==0 is never empty, so just initializes cleanly)
    {
        std::lock_guard<std::mutex> lk(stateMtx);
        flushReadyLocked();
    }

    // Pre-allocate stats slots (one per thread, merged at end)
    std::vector<RunStats> threadStats(nThreads);

    std::vector<double> workDurations(nonEmptyWork.size(), 0.0);

    // Runs the original caller on one interval and returns its raw text streams: [0]=variants, [1..S]=genome.S{i}
    const SplitSegment::RunFn runInterval = [&](const WorkItem& w, SplitHandoff* hand, RunStats& stats, std::vector<std::string>& out) {
        starling_options segOpt = baseOpt;
        segOpt.regions.clear();
        segOpt.regions.push_back(w.chrom + ":" + std::to_string(w.beg1) + "-" + std::to_string(w.end1));
        segOpt.gvcf.is_skip_header = !w.isFirstOverall;
        segOpt.gvcf.include_headers.clear();
        segOpt.is_ploidy_prior = true;
        if (contVfSet.count(w.chrom) > 0) {
            segOpt.is_ploidy_prior = false;
            if (w.isFirstOverall) segOpt.gvcf.include_headers.push_back("VF");
        } else if (w.isFirstOverall && !contVfSet.empty()) {
            segOpt.gvcf.include_headers.push_back("VF");
        }
        segOpt.segmentStatsFilename.clear();

        // Redirect output streams directly to fast in-memory buffers
        FastMemOStream varStream(16384);
        std::vector<std::unique_ptr<FastMemOStream>> gvcfStreams;
        FastStarlingStreamSinks sinks;
        sinks.variants = &varStream;
        for (size_t s = 0; s < nSamples; ++s) {
            gvcfStreams.push_back(std::make_unique<FastMemOStream>(65536));
            sinks.gvcf.push_back(gvcfStreams.back().get());
        }

        struct ThreadBinding {
            ~ThreadBinding() {
                threadProf().enabled = false;
                splitHandoff() = nullptr;
                starling_streams::setThreadStreamSinks(nullptr);
                RunStatsManager::setThreadStatsSink(nullptr);
            }
        };
        {
            ThreadBinding binding;
            starling_streams::setThreadStreamSinks(&sinks);
            RunStatsManager::setThreadStatsSink(&stats);
            splitHandoff() = hand;
            if (cfg.profile) { threadProf().reset(); threadProf().enabled = true; }
            {
                ScopedProf _ptot(ProfBucket::Total);
                starling_run(starling_info::get(), segOpt);
            }
        }
        if (cfg.profile) {
            std::lock_guard<std::mutex> lk(stateMtx);
            threadProf().dump(std::cerr, (w.chrom + ":" + std::to_string(w.beg1) + "-" + std::to_string(w.end1)).c_str());
        }
        out.resize(1 + nSamples);
        out[0] = varStream.take();
        for (size_t s = 0; s < nSamples; ++s) out[1 + s] = gvcfStreams[s]->take();
    };

    HelperPool helperPool(nThreads);
    auto workerFn = [&](int tidx) {
        size_t chainedWork = kNoWork;
        helperPool.enter(tidx);
        try {
            while (true) {
                // Soft backpressure if in-flight compressed buffers exceed 80% of budget
                if (inFlightBytes.load() > (memBudgetBytes * 4) / 5) {
                    std::unique_lock<std::mutex> lk(stateMtx);
                    memCv.wait_for(lk, std::chrono::milliseconds(50), [&]() {
                        return inFlightBytes.load() <= (memBudgetBytes * 3) / 5 || firstErr != nullptr;
                    });
                }
                if (firstErr) break;

                size_t wi = chainedWork;
                chainedWork = kNoWork;
                if (wi == kNoWork) {
                    const size_t c = nextWorkIdx.fetch_add(1);
                    if (c >= claims.size()) break;
                    wi = claims[c].first;
                    chainedWork = claims[c].second;
                }
                const auto wt0 = std::chrono::steady_clock::now();
                const WorkItem& w = nonEmptyWork[wi];

                auto publish = [&](std::vector<std::string>& raw) {
                    auto res = std::make_unique<CompressedSegmentResult>();
                    uint64_t bytes = 0;
                    for (std::string& r : raw) {
                        res->streams.push_back(compressToBgzf(r.data(), r.size(), cfg.bgzfLevel));
                        bytes += res->streams.back().size();
                        std::string().swap(r);
                    }
                    inFlightBytes.fetch_add(bytes);
                    std::lock_guard<std::mutex> lk(stateMtx);
                    readyResults[w.canonId] = std::move(res);
                    flushReadyLocked();
                };

                if (w.subCount == 1) {
                    std::vector<std::string> raw;
                    runInterval(w, nullptr, threadStats[tidx], raw);
                    workDurations[wi] = std::chrono::duration<double>(std::chrono::steady_clock::now() - wt0).count();
                    publish(raw);
                } else {
                    std::shared_ptr<SplitSegment> seg;
                    {
                        std::lock_guard<std::mutex> lk(stateMtx);
                        auto& slot = splitSegments[w.canonId];
                        if (!slot) slot = std::make_shared<SplitSegment>(w.subCount, baseOpt.maxIndelSize, false, 0, splitCounters);
                        seg = slot;
                    }
                    SubResult r;
                    r.item = w;
                    r.hand = seg->makeSpeculativeInput(w);
                    runInterval(w, r.hand.get(), r.stats, r.streams);
                    workDurations[wi] = std::chrono::duration<double>(std::chrono::steady_clock::now() - wt0).count();
                    if (seg->submit(std::move(r), runInterval)) {
                        // Join in genomic order; boundary DP=0 gVCF blocks are coalesced exactly
                        std::vector<std::string> raw(1 + nSamples);
                        for (SubResult& sub : seg->results()) {
                            threadStats[tidx].merge(sub.stats);
                            raw[0].append(sub.streams[0]);
                            for (size_t s = 0; s < nSamples; ++s) appendGvcfSubChunkWithCoalesce(raw[1 + s], sub.streams[1 + s], gvcfDopt.block_label);
                            std::vector<std::string>().swap(sub.streams);
                        }
                        publish(raw);
                        std::lock_guard<std::mutex> lk(stateMtx);
                        splitSegments.erase(w.canonId);
                    }
                }
            }
        } catch (...) {
            std::lock_guard<std::mutex> lk(stateMtx);
            if (!firstErr) firstErr = std::current_exception();
            memCv.notify_all();
        }
        helperPool.helpUntilAllDone();  // serve per-read tasks of the intervals which are still running
    };

    std::vector<std::thread> threads;
    threads.reserve(nThreads);
    HelperPool::instance() = &helperPool;
    for (int t = 0; t < nThreads; ++t) threads.emplace_back(workerFn, t);
    for (auto& th : threads) th.join();
    HelperPool::instance() = nullptr;
    if (cfg.verbose) printSplitCounters(splitCounters, std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count());

    if (firstErr) {
        bam_streamer::clearSharedIndices();
        clearSharedRegionFetcher();
        std::rethrow_exception(firstErr);
    }

    // Flush remaining chunks and finalize BGZF EOF markers
    {
        std::lock_guard<std::mutex> lk(stateMtx);
        flushReadyLocked();
    }
    for (auto& wr : writers) wr->close();

    // Build .tbi tabix indexes in parallel across output files
    std::vector<std::string> allOutPaths;
    allOutPaths.push_back(variantsPath);
    for (const auto& gp : gvcfPaths) allOutPaths.push_back(gp);

    std::vector<std::thread> idxThreads;
    std::exception_ptr idxErr;
    std::mutex idxMtx;
    for (const auto& p : allOutPaths) {
        idxThreads.emplace_back([&, p]() {
            try {
                buildTabixIndex(p, tbx_conf_vcf, std::max(1, nThreads / static_cast<int>(allOutPaths.size())));
            } catch (...) {
                std::lock_guard<std::mutex> lk(idxMtx);
                if (!idxErr) idxErr = std::current_exception();
            }
        });
    }
    for (auto& th : idxThreads) th.join();
    if (idxErr) std::rethrow_exception(idxErr);

    // Create legacy genome.vcf.gz and genome.vcf.gz.tbi symlinks -> genome.S1.vcf.gz[.tbi]
    const fs::path legacyGvcf = fs::path(cfg.outDir) / "genome.vcf.gz";
    const fs::path legacyTbi = fs::path(cfg.outDir) / "genome.vcf.gz.tbi";
    boost::system::error_code ec;
    fs::remove(legacyGvcf, ec);
    fs::remove(legacyTbi, ec);
    fs::create_symlink("genome.S1.vcf.gz", legacyGvcf);
    fs::create_symlink("genome.S1.vcf.gz.tbi", legacyTbi);

    // Merge and write RunStats
    for (const auto& ts : threadStats) mergedStats.merge(ts);
    const double wallSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
    mergedStats.runStatsData.lifeTime.wall = wallSec;
    writeMergedRunStats(cfg.statsDir, mergedStats);

    bam_streamer::clearSharedIndices();
    clearSharedRegionFetcher();
    if (cfg.verbose) {
        std::vector<size_t> order(nonEmptyWork.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return workDurations[a] > workDurations[b]; });
        std::cerr << "[fast-strelka2] Top 10 slowest germline work items:\n";
        for (size_t k = 0; k < std::min<size_t>(10, order.size()); ++k) {
            const auto& w = nonEmptyWork[order[k]];
            std::cerr << "  " << std::fixed << std::setprecision(2) << workDurations[order[k]] << "s  "
                      << w.chrom << ":" << w.beg1 << "-" << w.end1
                      << "  (sub " << w.subIdx << "/" << w.subCount << ", est=" << (w.estBytes >> 10) << "KiB)\n";
        }
        std::cerr << "[fast-strelka2] Germline completed in " << std::fixed << std::setprecision(2) << wallSec << "s\n";
    }
    return 0;
}

int runSomaticEngine(const EngineConfig& cfg, int nThreads, uint64_t memBudgetBytes) {
    const auto tStart = std::chrono::steady_clock::now();

    strelka_options baseOpt;
    if (!cfg.configCmdline.empty()) {
        baseOpt.cmdline = cfg.configCmdline;
    } else {
        std::ostringstream oss;
        oss << "fast-strelka2-engine --mode somatic";
        for (const auto& a : cfg.passthroughArgs) oss << ' ' << a;
        baseOpt.cmdline = oss.str();
    }

    std::vector<std::string> parseArgs = cfg.passthroughArgs;
    if (std::find(parseArgs.begin(), parseArgs.end(), "--region") == parseArgs.end()) {
        parseArgs.push_back("--region");
        parseArgs.push_back("placeholder:1-1");
    }
    auto argv = buildArgv("strelka2", parseArgs);
    po::variables_map vm;
    po::options_description visible(get_strelka_option_parser(baseOpt));
    po::parsed_options parsed = po::command_line_parser(static_cast<int>(argv.size()), argv.data()).options(visible).run();
    po::store(parsed, vm);
    po::notify(vm);
    finalize_strelka_options(strelka_info::get(), vm, baseOpt);

    // Ensure snv/indel output flags are active for strelka_streams
    const bool wantCallable = !baseOpt.somatic_callable_filename.empty();
    if (baseOpt.somatic_snv_filename.empty()) {
        baseOpt.somatic_snv_filename = (fs::path(cfg.outDir) / "segment.somatic.snvs.vcf").string();
    }
    if (baseOpt.somatic_indel_filename.empty()) {
        baseOpt.somatic_indel_filename = (fs::path(cfg.outDir) / "segment.somatic.indels.vcf").string();
    }

    SharedFastaReader fasta(baseOpt.referenceFilename);
    setSharedRegionFetcher(baseOpt.referenceFilename, [&](const std::string& chrom, int b, int e, std::string& out) {
        fasta.fetchRegion(chrom, b, e, out);
    });

    // Optional in-process parallel GetChromDepth (WGS somatic)
    if (cfg.estimateDepth && !baseOpt.alignFileOpt.alignmentFilenames.empty()) {
        std::string depthBam = baseOpt.alignFileOpt.alignmentFilenames.front();
        // Match strelkaSomaticWorkflow.py: prefer normal BAM if present
        for (size_t i = 0; i < baseOpt.alignFileOpt.alignmentFilenames.size(); ++i) {
            if (!baseOpt.alignFileOpt.isAlignmentTumor[i]) {
                depthBam = baseOpt.alignFileOpt.alignmentFilenames[i];
                break;
            }
        }
        std::string depthFile = cfg.chromDepthOut.empty() ? (fs::path(cfg.statsDir.empty() ? cfg.outDir : cfg.statsDir) / "chromDepth.tsv").string() : cfg.chromDepthOut;
        fs::create_directories(fs::path(depthFile).parent_path());
        runParallelChromDepth(fasta, baseOpt.referenceFilename, std::vector<std::string>{depthBam}, depthFile, nThreads, cfg.verbose);
        baseOpt.sfilter.chrom_depth_file = depthFile;
    }

    (void)qphred_cache::get_error_prob(0);

    // Pre-load somatic EVS scoring models ONCE
    if (baseOpt.isUseSomaticSNVScoring()) {
        (void)VariantScoringModelServer::getCached(SOMATIC_SNV_SCORING_FEATURES().getFeatureMap(),
                                                   baseOpt.somatic_snv_scoring_model_filename,
                                                   SCORING_CALL_TYPE::SOMATIC, SCORING_VARIANT_TYPE::SNV);
    }
    if (baseOpt.isUseSomaticIndelScoring()) {
        (void)VariantScoringModelServer::getCached(SOMATIC_INDEL_SCORING_FEATURES().getFeatureMap(),
                                                   baseOpt.somatic_indel_scoring_model_filename,
                                                   SCORING_CALL_TYPE::SOMATIC, SCORING_VARIANT_TYPE::INDEL);
    }

    // Load immutable BAM headers & indices ONCE (supports GATK *.recal.bai)
    std::vector<std::unique_ptr<SharedBamHandle>> bams;
    bams.reserve(baseOpt.alignFileOpt.alignmentFilenames.size());
    for (const auto& bp : baseOpt.alignFileOpt.alignmentFilenames) {
        auto bh = std::make_unique<SharedBamHandle>();
        bh->path = bp;
        bh->idx = loadAlignmentIndexFlex(bp, baseOpt.referenceFilename);
        htsFile* fp = hts_open(bp.c_str(), "rb");
        if (!fp) throw std::runtime_error("Cannot open BAM/CRAM: " + bp);
        hts_set_fai_filename(fp, (baseOpt.referenceFilename + ".fai").c_str());
        bh->hdr = sam_hdr_read(fp);
        hts_close(fp);
        if (!bh->hdr) throw std::runtime_error("Cannot read header from BAM/CRAM: " + bp);
        bam_streamer::registerSharedIndex(bp, bh->idx);
        bams.push_back(std::move(bh));
    }

    const AuxOpenFn openAux = [&](AuxTabixOwner& aux) {
        aux.openAll(baseOpt.input_candidate_indel_vcf);
        aux.openAll(baseOpt.force_output_vcf);
        aux.openAll(baseOpt.noise_vcf);
        aux.open(baseOpt.callRegionsBedFilename);
    };
    const bool hasAux = !baseOpt.input_candidate_indel_vcf.empty() || !baseOpt.force_output_vcf.empty() ||
                        !baseOpt.noise_vcf.empty() || !baseOpt.callRegionsBedFilename.empty();

    auto canonSegs = enumerateCanonicalSegments(fasta, bams.front()->hdr, cfg.scanSizeMb, cfg.regions, baseOpt.callRegionsBedFilename);
    const size_t nCanon = canonSegs.size();
    if (nCanon == 0) throw std::runtime_error("No genomic segments to process.");

    const int64_t safeBorder = std::max<int64_t>(5000, static_cast<int64_t>(baseOpt.maxIndelSize) + 2000);
    // Haplotyping is disabled in somatic mode, so the only state crossing a gap is the largest read/indel size.
    // A callable-region BED block may span a cut; appendBedWithCoalesce joins it again.
    const bool allowSubSplit = !baseOpt.isWriteRealignedReads() && !hasAux && !baseOpt.isHaplotypingEnabled;
    const int64_t coveredPad = baseOpt.is_max_input_depth ? 0 : SplitSegment::coveredPadFor(baseOpt.maxIndelSize);
    const size_t nOutStreams = wantCallable ? 3 : 2;

    std::vector<std::unique_ptr<CompressedSegmentResult>> readyResults(nCanon);
    const std::vector<WorkItem> nonEmptyWork = planWork(
        cfg, nThreads, safeBorder, baseOpt.referenceFilename, bams, openAux,
        [](const CanonicalSegment&) { return true; },
        allowSubSplit, baseOpt.maxIndelSize, coveredPad,
        [&](const CanonicalSegment& seg) {
            auto res = std::make_unique<CompressedSegmentResult>();
            res->streams.resize(nOutStreams);
            readyResults[seg.canonId] = std::move(res);
        },
        canonSegs);

    if (cfg.verbose) {
        size_t emptyCount = 0;
        for (const auto& s : canonSegs) if (s.isEmpty) ++emptyCount;
        std::cerr << "[fast-strelka2] Somatic plan: canon=" << nCanon
                  << " empty_fastpath=" << emptyCount
                  << " work_items=" << nonEmptyWork.size()
                  << " threads=" << nThreads << "\n";
    }

    fs::create_directories(cfg.outDir);
    const std::string snvPath = (fs::path(cfg.outDir) / "somatic.snvs.vcf.gz").string();
    const std::string indelPath = (fs::path(cfg.outDir) / "somatic.indels.vcf.gz").string();
    const fs::path callDir = fs::path(cfg.regionsDir.empty() ? cfg.outDir : cfg.regionsDir);
    if (wantCallable) fs::create_directories(callDir);
    const std::string callPath = (callDir / "somatic.callable.regions.bed.gz").string();

    std::vector<std::unique_ptr<BgzfFileWriter>> writers;
    writers.push_back(std::make_unique<BgzfFileWriter>(snvPath));
    writers.push_back(std::make_unique<BgzfFileWriter>(indelPath));
    if (wantCallable) writers.push_back(std::make_unique<BgzfFileWriter>(callPath));

    std::mutex stateMtx;
    std::condition_variable memCv;
    SplitCounters splitCounters;
    std::unordered_map<size_t, std::shared_ptr<SplitSegment>> splitSegments;
    std::atomic<size_t> nextWorkIdx{0};
    std::atomic<uint64_t> inFlightBytes{0};
    size_t nextFlushId = 0;
    std::exception_ptr firstErr;
    RunStats mergedStats;
    std::vector<RunStats> threadStats(nThreads);

    auto flushReadyLocked = [&]() {
        while (nextFlushId < nCanon && readyResults[nextFlushId]) {
            auto res = std::move(readyResults[nextFlushId]);
            uint64_t freed = 0;
            for (size_t st = 0; st < writers.size(); ++st) {
                freed += res->streams[st].size();
                writers[st]->writeChunk(res->streams[st]);
            }
            if (freed > 0) inFlightBytes.fetch_sub(std::min<uint64_t>(freed, inFlightBytes.load()));
            ++nextFlushId;
        }
        memCv.notify_all();
    };

    std::vector<double> workDurations(nonEmptyWork.size(), 0.0);

    // Runs the original caller on one interval and returns its raw text streams: snvs, indels[, callable]
    const SplitSegment::RunFn runInterval = [&](const WorkItem& w, SplitHandoff* hand, RunStats& stats, std::vector<std::string>& out) {
        strelka_options segOpt = baseOpt;
        segOpt.regions.clear();
        segOpt.regions.push_back(w.chrom + ":" + std::to_string(w.runBeg1()) + "-" + std::to_string(w.runEnd1()));
        segOpt.sfilter.is_skip_header = !w.isFirstOverall;
        segOpt.segmentStatsFilename.clear();
        if (hand && w.padLeft > 0) hand->statsBegin = w.beg1 - 1;
        if (hand && w.padRight > 0) hand->statsEnd = w.end1;

        FastMemOStream snvStream(16384);
        FastMemOStream indelStream(16384);
        FastMemOStream callStream(wantCallable ? 16384 : 0);
        FastStrelkaStreamSinks sinks;
        sinks.snv = &snvStream;
        sinks.indel = &indelStream;
        if (wantCallable) sinks.callable = &callStream;

        struct ThreadBinding {
            ~ThreadBinding() {
                threadProf().enabled = false;
                splitHandoff() = nullptr;
                strelka_streams::setThreadStreamSinks(nullptr);
                RunStatsManager::setThreadStatsSink(nullptr);
            }
        };
        {
            ThreadBinding binding;
            strelka_streams::setThreadStreamSinks(&sinks);
            RunStatsManager::setThreadStatsSink(&stats);
            splitHandoff() = hand;
            if (cfg.profile) { threadProf().reset(); threadProf().enabled = true; }
            {
                ScopedProf _ptot(ProfBucket::Total);
                strelka_run(strelka_info::get(), segOpt);
            }
        }
        if (cfg.profile) {
            std::lock_guard<std::mutex> lk(stateMtx);
            threadProf().dump(std::cerr, (w.chrom + ":" + std::to_string(w.beg1) + "-" + std::to_string(w.end1)).c_str());
        }
        out.resize(nOutStreams);
        out[0] = snvStream.take();
        out[1] = indelStream.take();
        if (wantCallable) out[2] = callStream.take();
        if (w.padLeft > 0 || w.padRight > 0) {
            // A side without overlap stays open: e.g. an indel at the first position has POS=beg1-1
            const int64_t lo = w.padLeft > 0 ? w.beg1 : INT64_MIN;
            const int64_t hi = w.padRight > 0 ? w.end1 : INT64_MAX;
            keepOwnedVcfLines(out[0], lo, hi);
            keepOwnedVcfLines(out[1], lo, hi);
            if (wantCallable) keepOwnedBedLines(out[2], w.padLeft > 0 ? lo - 1 : 0, hi);
        }
    };

    HelperPool helperPool(nThreads);
    auto workerFn = [&](int tidx) {
        helperPool.enter(tidx);
        try {
            while (true) {
                if (inFlightBytes.load() > (memBudgetBytes * 4) / 5) {
                    std::unique_lock<std::mutex> lk(stateMtx);
                    memCv.wait_for(lk, std::chrono::milliseconds(50), [&]() {
                        return inFlightBytes.load() <= (memBudgetBytes * 3) / 5 || firstErr != nullptr;
                    });
                }
                if (firstErr) break;
                size_t wi = nextWorkIdx.fetch_add(1);
                if (wi >= nonEmptyWork.size()) break;
                const auto wt0 = std::chrono::steady_clock::now();
                const WorkItem& w = nonEmptyWork[wi];

                auto publish = [&](std::vector<std::string>& raw) {
                    auto res = std::make_unique<CompressedSegmentResult>();
                    uint64_t bytes = 0;
                    for (std::string& r : raw) {
                        res->streams.push_back(compressToBgzf(r.data(), r.size(), cfg.bgzfLevel));
                        bytes += res->streams.back().size();
                        std::string().swap(r);
                    }
                    inFlightBytes.fetch_add(bytes);
                    std::lock_guard<std::mutex> lk(stateMtx);
                    readyResults[w.canonId] = std::move(res);
                    flushReadyLocked();
                };

                if (w.subCount == 1) {
                    std::vector<std::string> raw;
                    runInterval(w, nullptr, threadStats[tidx], raw);
                    workDurations[wi] = std::chrono::duration<double>(std::chrono::steady_clock::now() - wt0).count();
                    publish(raw);
                } else {
                    std::shared_ptr<SplitSegment> seg;
                    {
                        std::lock_guard<std::mutex> lk(stateMtx);
                        auto& slot = splitSegments[w.canonId];
                        if (!slot) slot = std::make_shared<SplitSegment>(w.subCount, baseOpt.maxIndelSize, true, coveredPad, splitCounters);
                        seg = slot;
                    }
                    SubResult r;
                    r.item = w;
                    r.hand = seg->makeSpeculativeInput(w);
                    runInterval(w, r.hand.get(), r.stats, r.streams);
                    workDurations[wi] = std::chrono::duration<double>(std::chrono::steady_clock::now() - wt0).count();
                    if (seg->submit(std::move(r), runInterval)) {
                        std::vector<std::string> raw(nOutStreams);
                        for (SubResult& sub : seg->results()) {
                            threadStats[tidx].merge(sub.stats);
                            raw[0].append(sub.streams[0]);
                            raw[1].append(sub.streams[1]);
                            if (wantCallable) appendBedWithCoalesce(raw[2], sub.streams[2]);
                            std::vector<std::string>().swap(sub.streams);
                        }
                        publish(raw);
                        std::lock_guard<std::mutex> lk(stateMtx);
                        splitSegments.erase(w.canonId);
                    }
                }
            }
        } catch (...) {
            std::lock_guard<std::mutex> lk(stateMtx);
            if (!firstErr) firstErr = std::current_exception();
            memCv.notify_all();
        }
        helperPool.helpUntilAllDone();  // serve per-read tasks of the intervals which are still running
    };

    std::vector<std::thread> threads;
    threads.reserve(nThreads);
    HelperPool::instance() = &helperPool;
    for (int t = 0; t < nThreads; ++t) threads.emplace_back(workerFn, t);
    for (auto& th : threads) th.join();
    HelperPool::instance() = nullptr;
    if (cfg.verbose) printSplitCounters(splitCounters, std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count());

    if (firstErr) {
        bam_streamer::clearSharedIndices();
        clearSharedRegionFetcher();
        std::rethrow_exception(firstErr);
    }

    {
        std::lock_guard<std::mutex> lk(stateMtx);
        flushReadyLocked();
    }
    for (auto& wr : writers) wr->close();

    std::vector<std::pair<std::string, tbx_conf_t>> toIdx = {
        {snvPath, tbx_conf_vcf},
        {indelPath, tbx_conf_vcf}
    };
    if (wantCallable) toIdx.push_back({callPath, tbx_conf_bed});

    std::vector<std::thread> idxThreads;
    std::exception_ptr idxErr;
    std::mutex idxMtx;
    for (const auto& pair : toIdx) {
        idxThreads.emplace_back([&, pair]() {
            try {
                buildTabixIndex(pair.first, pair.second, std::max(1, nThreads / static_cast<int>(toIdx.size())));
            } catch (...) {
                std::lock_guard<std::mutex> lk(idxMtx);
                if (!idxErr) idxErr = std::current_exception();
            }
        });
    }
    for (auto& th : idxThreads) th.join();
    if (idxErr) std::rethrow_exception(idxErr);

    for (const auto& ts : threadStats) mergedStats.merge(ts);
    const double wallSec = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
    mergedStats.runStatsData.lifeTime.wall = wallSec;
    writeMergedRunStats(cfg.statsDir, mergedStats);

    bam_streamer::clearSharedIndices();
    clearSharedRegionFetcher();
    if (cfg.verbose) {
        std::vector<size_t> order(nonEmptyWork.size());
        for (size_t i = 0; i < order.size(); ++i) order[i] = i;
        std::sort(order.begin(), order.end(), [&](size_t a, size_t b) { return workDurations[a] > workDurations[b]; });
        std::cerr << "[fast-strelka2] Top 10 slowest somatic work items:\n";
        for (size_t k = 0; k < std::min<size_t>(10, order.size()); ++k) {
            const auto& w = nonEmptyWork[order[k]];
            std::cerr << "  " << std::fixed << std::setprecision(2) << workDurations[order[k]] << "s  "
                      << w.chrom << ":" << w.beg1 << "-" << w.end1
                      << "  (sub " << w.subIdx << "/" << w.subCount << ", est=" << (w.estBytes >> 10) << "KiB)\n";
        }
        std::cerr << "[fast-strelka2] Somatic completed in " << std::fixed << std::setprecision(2) << wallSec << "s\n";
    }
    return 0;
}

} // namespace

int main(int argc, char* argv[]) {
    try {
        EngineConfig cfg = parseEngineArgs(argc, argv);
        DetectedResources res = detectSystemResources();
        int nThreads = computeWorkerThreads(res, cfg.jobs, cfg.cpuPercent);
        uint64_t memBudgetBytes = computeMemoryBudgetBytes(res, cfg.memGb, cfg.memPercent);

        if (cfg.verbose) {
            std::cerr << "[fast-strelka2] Detected CPUs=" << res.cpus
                      << " RAM=" << (res.ramBytes >> 20) << "MiB"
                      << " -> using threads=" << nThreads
                      << " mem_budget=" << (memBudgetBytes >> 20) << "MiB\n";
        }

        if (cfg.mode == "germline") {
            return runGermlineEngine(cfg, nThreads, memBudgetBytes);
        }
        return runSomaticEngine(cfg, nThreads, memBudgetBytes);
    } catch (const std::exception& e) {
        std::cerr << "[fast-strelka2] ERROR: " << e.what() << "\n";
        return 1;
    }
}
