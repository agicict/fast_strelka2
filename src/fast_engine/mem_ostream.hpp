//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <cstring>
#include <ostream>
#include <streambuf>
#include <string>

namespace fast_strelka {

// Buffered in-memory streambuf with a 16 KiB put area so std::ostream avoids
// virtual xsputn()/overflow() dispatch on every formatted token.
class FastStringBuf : public std::streambuf {
public:
    static constexpr size_t kPutBufSize = 16384;

    explicit FastStringBuf(size_t initialReserve = 0) {
        if (initialReserve > 0) buf_.reserve(initialReserve);
        setp(putBuf_, putBuf_ + kPutBufSize);
    }

    void flushPut() {
        const ptrdiff_t n = pptr() - pbase();
        if (n > 0) {
            buf_.append(pbase(), static_cast<size_t>(n));
            setp(putBuf_, putBuf_ + kPutBufSize);
        }
    }

    std::string& str() {
        flushPut();
        return buf_;
    }

    const std::string& str() const {
        const_cast<FastStringBuf*>(this)->flushPut();
        return buf_;
    }

    void clear() {
        setp(putBuf_, putBuf_ + kPutBufSize);
        buf_.clear();
    }

    std::string take() {
        flushPut();
        std::string out;
        out.swap(buf_);
        return out;
    }

protected:
    int sync() override {
        flushPut();
        return 0;
    }

    int_type overflow(int_type ch) override {
        flushPut();
        if (traits_type::eq_int_type(ch, traits_type::eof())) {
            return traits_type::not_eof(ch);
        }
        *pptr() = traits_type::to_char_type(ch);
        pbump(1);
        return ch;
    }

    std::streamsize xsputn(const char* s, std::streamsize count) override {
        if (count <= 0) return 0;
        const ptrdiff_t avail = epptr() - pptr();
        if (count <= avail) {
            std::memcpy(pptr(), s, static_cast<size_t>(count));
            pbump(static_cast<int>(count));
            return count;
        }
        flushPut();
        if (static_cast<size_t>(count) >= kPutBufSize) {
            buf_.append(s, static_cast<size_t>(count));
        } else {
            std::memcpy(pptr(), s, static_cast<size_t>(count));
            pbump(static_cast<int>(count));
        }
        return count;
    }

private:
    char putBuf_[kPutBufSize];
    std::string buf_;
};

class FastMemOStream : public std::ostream {
public:
    explicit FastMemOStream(size_t initialReserve = 0)
        : std::ostream(&sbuf_), sbuf_(initialReserve) {}

    std::string& str() { return sbuf_.str(); }
    const std::string& str() const { return sbuf_.str(); }
    void clear() { sbuf_.clear(); std::ostream::clear(); }
    std::string take() { return sbuf_.take(); }

private:
    FastStringBuf sbuf_;
};

} // namespace fast_strelka
