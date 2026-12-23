//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
//
// fast_strelka2: intra-interval parallelism for stragglers
//

/// \file
///
/// A locus without any coverage gap can't be split into genomic intervals, so its interval may keep one thread busy
/// long after the work queue is empty. Worker threads which have no more intervals enter the HelperPool, and the
/// remaining workers may hand out independent per-read tasks to them.
///
/// Results never depend on the number of helpers: tasks of one batch don't read each other's output, and writes to
/// shared objects are collected per task (see RealignWrites) and applied in the original read order by the caller.

#pragma once

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <exception>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>


class HelperPool
{
public:
    /// More helpers don't pay off for the usual number of reads per position, and each one polls the worker's slot
    static constexpr unsigned MaxHelpersPerWorker = 12;

    /// the pool of the running engine, or nullptr
    static HelperPool*& instance()
    {
        static HelperPool* p(nullptr);
        return p;
    }

    explicit HelperPool(const unsigned workerCount) : _slots(workerCount), _busyWorkers(workerCount) {}

    /// Has to be called by each worker thread before its first interval
    void enter(const unsigned workerIndex)
    {
        currentSlot() = &_slots[workerIndex];
    }

    /// true if the calling worker has helpers, and isn't already inside of a batch
    bool isHelpAvailable() const
    {
        const Slot* const s(currentSlot());
        return (s && (! s->isOpen) && (s->watchers.load(std::memory_order_relaxed) > 0));
    }

    /// Run fn(0..count-1), each exactly once, on the calling thread and on its helpers. Returns when all are complete.
    /// The exception of the lowest failing index is rethrown.
    void run(const unsigned count, const std::function<void(unsigned)>& fn)
    {
        Slot* const s(currentSlot());
        if ((! s) || s->isOpen || (count < 2) || (count > MaxTasks))
        {
            for (unsigned i(0); i<count; ++i) fn(i);
            return;
        }
        s->isOpen = true;
        struct OpenGuard { Slot* s; ~OpenGuard() { s->isOpen = false; } } guard{s};
        s->fn = &fn;
        s->errors.assign(count, nullptr);
        s->done.store(0, std::memory_order_relaxed);
        s->generation = (s->generation+1) & 0xffffffffu;
        s->state.store(pack(s->generation, count, 0), std::memory_order_release);

        while (process(*s)) {}
        for (unsigned spin(0); s->done.load(std::memory_order_acquire) != count; ++spin)
        {
            if (spin < 4000) __builtin_ia32_pause();
            else std::this_thread::sleep_for(std::chrono::microseconds(20));
        }
        for (const std::exception_ptr& e : s->errors)
        {
            if (e)
            {
                const std::exception_ptr first(e);
                s->errors.clear();
                std::rethrow_exception(first);
            }
        }
    }

    /// Called once by each worker after its last interval: serve the remaining workers until none is busy any more
    void helpUntilAllDone()
    {
        Slot* const own(currentSlot());
        currentSlot() = nullptr;
        std::unique_lock<std::mutex> lk(_mtx);
        if (own) own->isBusy.store(false, std::memory_order_relaxed);
        --_busyWorkers;
        _cv.notify_all();
        while (_busyWorkers > 0)
        {
            Slot* target(nullptr);
            for (Slot& s : _slots)
            {
                if (! s.isBusy.load(std::memory_order_relaxed)) continue;
                const unsigned w(s.watchers.load(std::memory_order_relaxed));
                if (w >= MaxHelpersPerWorker) continue;
                if ((! target) || (w < target->watchers.load(std::memory_order_relaxed))) target = &s;
            }
            if (! target)
            {
                _cv.wait(lk);
                continue;
            }
            ++target->watchers;
            lk.unlock();
            watch(*target);
            lk.lock();
            --target->watchers;
        }
    }

private:
    static constexpr unsigned MaxTasks = 0xffff;

    /// One slot per worker. Batches of a worker reuse it, so there is no object lifetime to manage for the helpers:
    /// a task is claimed by an atomic step on 'state', and the owner can't open the next batch before each claimed
    /// task is counted in 'done'.
    struct alignas(128) Slot
    {
        std::atomic<uint64_t> state{0};           ///< generation:32, count:16, next:16
        std::atomic<unsigned> watchers{0};
        std::atomic<bool> isBusy{true};
        const std::function<void(unsigned)>* fn = nullptr;
        std::vector<std::exception_ptr> errors;
        uint64_t generation = 0;
        bool isOpen = false;                      ///< only used by the owner
        alignas(128) std::atomic<unsigned> done{0};
    };

    static uint64_t pack(const uint64_t generation, const uint64_t count, const uint64_t next)
    {
        return (generation<<32) | (count<<16) | next;
    }

    static Slot*& currentSlot()
    {
        static thread_local Slot* p(nullptr);
        return p;
    }

    /// claim and run one task
    static bool process(Slot& s)
    {
        uint64_t v(s.state.load(std::memory_order_acquire));
        while (true)
        {
            const unsigned next(v & 0xffff), count((v>>16) & 0xffff);
            if (next >= count) return false;
            if (s.state.compare_exchange_weak(v, v+1, std::memory_order_acq_rel, std::memory_order_acquire)) break;
        }
        const unsigned i(v & 0xffff);
        try
        {
            (*s.fn)(i);
        }
        catch (...)
        {
            s.errors[i] = std::current_exception();
        }
        s.done.fetch_add(1, std::memory_order_release);
        return true;
    }

    /// serve one worker until it is finished
    static void watch(Slot& s)
    {
        unsigned misses(0);
        while (s.isBusy.load(std::memory_order_relaxed))
        {
            if (process(s))
            {
                misses = 0;
                continue;
            }
            // batches of one locus follow each other closely: poll for a short time before sleeping
            ++misses;
            if (misses < 2000) for (unsigned i(0); i<8; ++i) __builtin_ia32_pause();
            else std::this_thread::sleep_for(std::chrono::microseconds(misses < 4000 ? 50 : 1000));
        }
    }

    std::mutex _mtx;
    std::condition_variable _cv;
    std::vector<Slot> _slots;
    unsigned _busyWorkers;                        ///< guarded by _mtx
};


/// Mutex for lazily computed values of shared read-only objects, only set while a batch is running
inline std::mutex*& lazyValueMutex()
{
    static thread_local std::mutex* p(nullptr);
    return p;
}

struct LazyValueLock
{
    LazyValueLock() : _m(lazyValueMutex())
    {
        if (_m) _m->lock();
    }
    ~LazyValueLock()
    {
        if (_m) _m->unlock();
    }
    LazyValueLock(const LazyValueLock&) = delete;
    LazyValueLock& operator=(const LazyValueLock&) = delete;
private:
    std::mutex* _m;
};
