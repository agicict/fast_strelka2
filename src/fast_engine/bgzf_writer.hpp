//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <algorithm>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

#include <libdeflate.h>
#include <cstdio>
#include <fcntl.h>
#include <unistd.h>

extern "C" {
#include "htslib/tbx.h"
}

namespace fast_strelka {

// Standard 28-byte empty BGZF EOF block (RFC1952 + BC subfield)
inline constexpr uint8_t kBgzfEofBlock[28] = {
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00,
    0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
    0x00, 0x00, 0x00, 0x00
};

// Maximum uncompressed bytes per BGZF block (RFC/htslib limit is 65280)
inline constexpr size_t kBgzfMaxPayload = 65280;

// Thread-local libdeflate compressor cache to avoid repeated alloc/free
inline libdeflate_compressor* getThreadCompressor(int level) {
    thread_local libdeflate_compressor* comp = nullptr;
    thread_local int comp_level = -1;
    if (!comp || comp_level != level) {
        if (comp) libdeflate_free_compressor(comp);
        comp = libdeflate_alloc_compressor(level);
        if (!comp) throw std::runtime_error("libdeflate_alloc_compressor failed");
        comp_level = level;
    }
    return comp;
}

inline void writeU16LE(uint8_t* p, uint16_t v) {
    p[0] = static_cast<uint8_t>(v & 0xffu);
    p[1] = static_cast<uint8_t>((v >> 8) & 0xffu);
}

inline void writeU32LE(uint8_t* p, uint32_t v) {
    p[0] = static_cast<uint8_t>(v & 0xffu);
    p[1] = static_cast<uint8_t>((v >> 8) & 0xffu);
    p[2] = static_cast<uint8_t>((v >> 16) & 0xffu);
    p[3] = static_cast<uint8_t>((v >> 24) & 0xffu);
}

// Compresses raw bytes into a contiguous sequence of valid BGZF blocks (NO EOF marker).
// Safe to call concurrently from any worker thread.
inline std::vector<uint8_t> compressToBgzf(const char* data, size_t size, int level = 4) {
    std::vector<uint8_t> out;
    if (size == 0) return out;
    libdeflate_compressor* comp = getThreadCompressor(level);
    const size_t maxBlocks = (size + kBgzfMaxPayload - 1) / kBgzfMaxPayload;
    out.reserve(std::min<size_t>(size + maxBlocks * 64, (size / 2) + maxBlocks * 64));

    std::vector<uint8_t> scratch;
    size_t offset = 0;
    while (offset < size) {
        size_t chunk = std::min(kBgzfMaxPayload, size - offset);
        const size_t bound = libdeflate_deflate_compress_bound(comp, chunk);
        if (scratch.size() < bound) scratch.resize(bound);

        size_t compBytes = libdeflate_deflate_compress(comp, data + offset, chunk, scratch.data(), scratch.size());
        // If incompressible or exceeds BGZF 64 KiB block limit, split chunk smaller
        while ((compBytes == 0 || (compBytes + 26) > 65536) && chunk > 1024) {
            chunk /= 2;
            const size_t b2 = libdeflate_deflate_compress_bound(comp, chunk);
            if (scratch.size() < b2) scratch.resize(b2);
            compBytes = libdeflate_deflate_compress(comp, data + offset, chunk, scratch.data(), scratch.size());
        }
        if (compBytes == 0 || (compBytes + 26) > 65536) {
            throw std::runtime_error("BGZF block compression exceeded 65536 bytes");
        }

        const uint32_t crc = libdeflate_crc32(0, data + offset, chunk);
        const size_t blockSize = 18 + compBytes + 8; // 18-byte BGZF header + deflate + 8-byte footer
        const size_t pos = out.size();
        out.resize(pos + blockSize);
        uint8_t* dst = out.data() + pos;

        // BGZF header (18 bytes)
        dst[0] = 0x1f; dst[1] = 0x8b; dst[2] = 0x08; dst[3] = 0x04;
        writeU32LE(dst + 4, 0);          // MTIME
        dst[8] = 0;                      // XFL
        dst[9] = 0xff;                   // OS (unknown)
        writeU16LE(dst + 10, 6);         // XLEN = 6
        dst[12] = 'B'; dst[13] = 'C';    // SI1, SI2
        writeU16LE(dst + 14, 2);         // SLEN = 2
        writeU16LE(dst + 16, static_cast<uint16_t>(blockSize - 1)); // BSIZE

        std::memcpy(dst + 18, scratch.data(), compBytes);

        // Footer (8 bytes)
        writeU32LE(dst + 18 + compBytes, crc);
        writeU32LE(dst + 18 + compBytes + 4, static_cast<uint32_t>(chunk));

        offset += chunk;
    }
    return out;
}

inline void writeAllFd(int fd, const uint8_t* data, size_t size, const std::string& path) {
    size_t written = 0;
    while (written < size) {
        ssize_t n = ::write(fd, data + written, size - written);
        if (n < 0) {
            if (errno == EINTR) continue;
            throw std::runtime_error("write failed on " + path + ": " + std::strerror(errno));
        }
        written += static_cast<size_t>(n);
    }
}

class BgzfFileWriter {
public:
    explicit BgzfFileWriter(const std::string& path) : path_(path) {
        fd_ = ::open(path.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0644);
        if (fd_ < 0) {
            throw std::runtime_error("Failed to open output BGZF file: " + path + ": " + std::strerror(errno));
        }
    }

    ~BgzfFileWriter() {
        if (fd_ >= 0) {
            ::close(fd_);
            fd_ = -1;
        }
    }

    BgzfFileWriter(const BgzfFileWriter&) = delete;
    BgzfFileWriter& operator=(const BgzfFileWriter&) = delete;

    void writeChunk(const std::vector<uint8_t>& bgzfBytes) {
        if (!bgzfBytes.empty()) {
            writeAllFd(fd_, bgzfBytes.data(), bgzfBytes.size(), path_);
        }
    }

    void close() {
        if (fd_ >= 0) {
            writeAllFd(fd_, kBgzfEofBlock, sizeof(kBgzfEofBlock), path_);
            if (::close(fd_) != 0) {
                fd_ = -1;
                throw std::runtime_error("Failed to close output BGZF file: " + path_);
            }
            fd_ = -1;
        }
    }

    const std::string& path() const { return path_; }

private:
    std::string path_;
    int fd_ = -1;
};

inline void buildTabixIndex(const std::string& bgzfPath, const tbx_conf_t& conf, int nThreads = 1) {
    int ret = tbx_index_build3(bgzfPath.c_str(), nullptr, 0, nThreads, &conf);
    if (ret != 0) {
        throw std::runtime_error("tbx_index_build3 failed for " + bgzfPath + " (code " + std::to_string(ret) + ")");
    }
}

} // namespace fast_strelka
