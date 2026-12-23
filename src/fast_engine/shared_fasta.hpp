//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include "blt_util/blt_exception.hh"
#include "blt_util/seq_util.hh"

#include <algorithm>
#include <cerrno>
#include <cstdint>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unistd.h>
#include <unordered_map>
#include <vector>

namespace fast_strelka {

// Thread-safe FASTA reader parsing .fai once and serving lock-free pread() slices.
// Safe for huge genomes (e.g. 64 GB H_sapiens_ENS_99.genome.fa) with near-zero RSS overhead.
class SharedFastaReader {
public:
    struct Entry {
        std::string name;
        int64_t length = 0;
        uint64_t offset = 0;
        int64_t lineBases = 0;
        int64_t lineWidth = 0;
    };

    explicit SharedFastaReader(const std::string& fastaPath) : fastaPath_(fastaPath) {
        const std::string faiPath = fastaPath + ".fai";
        std::ifstream ifs(faiPath);
        if (!ifs) {
            throw std::runtime_error("Cannot open FASTA index: " + faiPath);
        }
        std::string line;
        while (std::getline(ifs, line)) {
            if (line.empty()) continue;
            std::istringstream iss(line);
            Entry e;
            if (!(iss >> e.name >> e.length >> e.offset >> e.lineBases >> e.lineWidth)) {
                throw std::runtime_error("Malformed .fai line: " + line);
            }
            if (e.lineBases <= 0 || e.lineWidth < e.lineBases) {
                throw std::runtime_error("Invalid lineBases/lineWidth in .fai for contig: " + e.name);
            }
            const size_t idx = entries_.size();
            nameToIdx_[e.name] = idx;
            entries_.push_back(std::move(e));
        }
        if (entries_.empty()) {
            throw std::runtime_error("Empty FASTA index: " + faiPath);
        }
        fd_ = ::open(fastaPath.c_str(), O_RDONLY);
        if (fd_ < 0) {
            throw std::runtime_error("Cannot open FASTA file: " + fastaPath + ": " + std::strerror(errno));
        }
    }

    ~SharedFastaReader() {
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
    }

    SharedFastaReader(const SharedFastaReader&) = delete;
    SharedFastaReader& operator=(const SharedFastaReader&) = delete;

    const std::string& path() const { return fastaPath_; }
    const std::vector<Entry>& entries() const { return entries_; }

    const Entry& getEntry(const std::string& chrom) const {
        auto it = nameToIdx_.find(chrom);
        if (it == nameToIdx_.end()) {
            std::ostringstream oss;
            oss << "Can't find contig '" << chrom << "' in FASTA index for '" << fastaPath_ << "'";
            throw blt_exception(oss.str().c_str());
        }
        return entries_[it->second];
    }

    // Fetches 0-based closed interval [beginPos, endPos] identically to htslib faidx_fetch_seq.
    // Lock-free and safe to call concurrently from many threads.
    void fetchRegion(const std::string& chrom, int64_t beginPos, int64_t endPos, std::string& out) const {
        const Entry& e = getEntry(chrom);
        if (beginPos < 0) beginPos = 0;
        if (endPos >= e.length) endPos = e.length - 1;
        if (beginPos > endPos) {
            out.clear();
            return;
        }

        const int64_t totalBases = endPos - beginPos + 1;
        out.clear();
        out.reserve(static_cast<size_t>(totalBases));

        const int64_t startLine = beginPos / e.lineBases;
        const int64_t startCol = beginPos % e.lineBases;
        const int64_t endLine = endPos / e.lineBases;
        const int64_t endCol = endPos % e.lineBases;

        const uint64_t fileStart = e.offset + static_cast<uint64_t>(startLine) * static_cast<uint64_t>(e.lineWidth)
                                   + static_cast<uint64_t>(startCol);
        const uint64_t fileEnd = e.offset + static_cast<uint64_t>(endLine) * static_cast<uint64_t>(e.lineWidth)
                                 + static_cast<uint64_t>(endCol) + 1;
        const size_t rawLen = static_cast<size_t>(fileEnd - fileStart);

        // Read in bounded chunks to handle arbitrary slice sizes cleanly
        std::string raw(rawLen, '\0');
        size_t done = 0;
        while (done < rawLen) {
            ssize_t n = ::pread(fd_, raw.data() + done, rawLen - done, static_cast<off_t>(fileStart + done));
            if (n < 0) {
                if (errno == EINTR) continue;
                throw std::runtime_error("pread failed on FASTA " + fastaPath_ + ": " + std::strerror(errno));
            }
            if (n == 0) {
                throw std::runtime_error("Unexpected EOF reading FASTA " + fastaPath_);
            }
            done += static_cast<size_t>(n);
        }

        // Strip newlines/CR matching faidx_fetch_seq
        if (startLine == endLine) {
            out.assign(raw.data(), static_cast<size_t>(totalBases));
        } else {
            out.resize(static_cast<size_t>(totalBases));
            char* dst = out.data();
            const char* src = raw.data();
            const char* srcEnd = raw.data() + rawLen;
            while (src < srcEnd && static_cast<size_t>(dst - out.data()) < static_cast<size_t>(totalBases)) {
                const char* nl = static_cast<const char*>(std::memchr(src, '\n', static_cast<size_t>(srcEnd - src)));
                const char* segEnd = nl ? nl : srcEnd;
                size_t len = static_cast<size_t>(segEnd - src);
                if (len > 0 && src[len - 1] == '\r') --len;
                const size_t rem = static_cast<size_t>(totalBases) - static_cast<size_t>(dst - out.data());
                if (len > rem) len = rem;
                std::memcpy(dst, src, len);
                dst += len;
                src = nl ? (nl + 1) : srcEnd;
            }
            out.resize(static_cast<size_t>(dst - out.data()));
        }
    }

    // Fast O(1) single-base standardized fetch for empty-segment gVCF emission.
    char fetchStandardizedBase(const std::string& chrom, int64_t pos0) const {
        const Entry& e = getEntry(chrom);
        if (pos0 < 0 || pos0 >= e.length) return 'N';
        const uint64_t filePos = e.offset
                                 + static_cast<uint64_t>(pos0 / e.lineBases) * static_cast<uint64_t>(e.lineWidth)
                                 + static_cast<uint64_t>(pos0 % e.lineBases);
        char c = 'N';
        while (true) {
            ssize_t n = ::pread(fd_, &c, 1, static_cast<off_t>(filePos));
            if (n < 0 && errno == EINTR) continue;
            if (n != 1) {
                throw std::runtime_error("pread 1-byte failed on FASTA " + fastaPath_);
            }
            break;
        }
        std::string s(1, c);
        standardize_ref_seq(fastaPath_.c_str(), chrom.c_str(), s, static_cast<pos_t>(pos0));
        return s[0];
    }

private:
    std::string fastaPath_;
    int fd_ = -1;
    std::vector<Entry> entries_;
    std::unordered_map<std::string, size_t> nameToIdx_;
};

} // namespace fast_strelka
