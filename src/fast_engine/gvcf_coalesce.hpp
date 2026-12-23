//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <charconv>
#include <cstdint>
#include <string>
#include <string_view>

namespace fast_strelka {

// Exact zero-coverage gVCF block coalescer operating strictly within ONE canonical segment.
// Matches gvcf_writer.cpp::write_site_record formatting identically:
//   <chrom>\t<pos1>\t.\t<ref>\t.\t.\t<filter>\t<END=end1;label | .>\tGT:GQX:DP:DPF:MIN_DP\t.:.:0:0:0\n
// Never coalesces across distinct canonical segments.

struct ParsedEmptyBlock {
    bool valid = false;
    std::string_view chrom;
    int64_t pos1 = 0;
    int64_t end1 = 0;
    std::string_view ref;
    std::string_view filter;
    std::string_view blockLabel;
};

inline bool parseInt64SV(std::string_view sv, int64_t& out) {
    if (sv.empty()) return false;
    auto res = std::from_chars(sv.data(), sv.data() + sv.size(), out);
    return res.ec == std::errc() && res.ptr == sv.data() + sv.size();
}

inline ParsedEmptyBlock parseEmptyGvcfLine(std::string_view line) {
    ParsedEmptyBlock b;
    if (!line.empty() && line.back() == '\n') line.remove_suffix(1);
    if (line.empty() || line.front() == '#') return b;

    std::string_view cols[10];
    size_t start = 0;
    for (int i = 0; i < 9; ++i) {
        size_t tab = line.find('\t', start);
        if (tab == std::string_view::npos) return b;
        cols[i] = line.substr(start, tab - start);
        start = tab + 1;
    }
    if (line.find('\t', start) != std::string_view::npos) return b; // Must be single-sample gVCF (10 cols)
    cols[9] = line.substr(start);

    if (cols[2] != "." || cols[4] != "." || cols[5] != ".") return b;
    if (cols[8] != "GT:GQX:DP:DPF:MIN_DP" || cols[9] != ".:.:0:0:0") return b;
    if (!parseInt64SV(cols[1], b.pos1)) return b;

    b.chrom = cols[0];
    b.ref = cols[3];
    b.filter = cols[6];

    if (cols[7] == ".") {
        b.end1 = b.pos1;
    } else if (cols[7].substr(0, 4) == "END=") {
        size_t semi = cols[7].find(';');
        if (semi == std::string_view::npos) return b;
        if (!parseInt64SV(cols[7].substr(4, semi - 4), b.end1)) return b;
        if (b.end1 < b.pos1) return b;
        b.blockLabel = cols[7].substr(semi + 1);
    } else {
        return b;
    }

    b.valid = true;
    return b;
}

inline std::string_view lastLineOf(const std::string& s) {
    if (s.empty()) return {};
    size_t end = s.size();
    if (s[end - 1] == '\n') --end;
    size_t nl = s.rfind('\n', end == 0 ? 0 : end - 1);
    size_t start = (nl == std::string::npos) ? 0 : (nl + 1);
    return std::string_view(s.data() + start, s.size() - start);
}

inline std::string_view firstLineOf(const std::string& s) {
    if (s.empty()) return {};
    size_t nl = s.find('\n');
    if (nl == std::string::npos) return std::string_view(s);
    return std::string_view(s.data(), nl + 1);
}

// Appends `nextChunk` onto `accum` for the same canonical segment, coalescing the
// boundary zero-coverage LowGQX DP=0 block when exact adjacency & equality hold.
inline void appendGvcfSubChunkWithCoalesce(
    std::string& accum,
    const std::string& nextChunk,
    const std::string& defaultBlockLabel) {
    if (nextChunk.empty()) return;
    if (accum.empty()) {
        accum = nextChunk;
        return;
    }

    const std::string_view prevLast = lastLineOf(accum);
    const std::string_view nextFirst = firstLineOf(nextChunk);
    const ParsedEmptyBlock p = parseEmptyGvcfLine(prevLast);
    const ParsedEmptyBlock n = parseEmptyGvcfLine(nextFirst);

    if (p.valid && n.valid &&
        p.chrom == n.chrom &&
        p.filter == n.filter &&
        (p.end1 + 1) == n.pos1 &&
        (p.blockLabel.empty() || n.blockLabel.empty() || p.blockLabel == n.blockLabel)) {
        const std::string_view label = !p.blockLabel.empty() ? p.blockLabel
                                       : (!n.blockLabel.empty() ? n.blockLabel : std::string_view(defaultBlockLabel));
        // Replace trailing line of `accum` with coalesced record [p.pos1, n.end1]
        const size_t cutPos = accum.size() - prevLast.size();
        std::string merged;
        merged.reserve(prevLast.size() + 32);
        merged.append(p.chrom);
        merged.push_back('\t');
        merged.append(std::to_string(p.pos1));
        merged.append("\t.\t");
        merged.append(p.ref);
        merged.append("\t.\t.\t");
        merged.append(p.filter);
        merged.append("\tEND=");
        merged.append(std::to_string(n.end1));
        merged.push_back(';');
        merged.append(label);
        merged.append("\tGT:GQX:DP:DPF:MIN_DP\t.:.:0:0:0\n");

        accum.resize(cutPos);
        accum.append(merged);
        accum.append(nextChunk.data() + nextFirst.size(), nextChunk.size() - nextFirst.size());
    } else {
        accum.append(nextChunk);
    }
}

} // namespace fast_strelka
