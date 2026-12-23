//
// Strelka - Small Variant Caller
// Copyright (c) 2009-2018 Illumina, Inc.
// Modified in 2026 for fast_strelka2 (GPL-3.0-or-later).
// Modified for fast-strelka2: header-only thread-accurate std::chrono + getrusage(RUSAGE_THREAD) timer.
//

#pragma once

#include "boost/serialization/nvp.hpp"
#include "boost/utility.hpp"

#include <chrono>
#include <iosfwd>
#include <sys/resource.h>

/// Replacement for boost::timer cpu_times with serialization/merge.
struct CpuTimes
{
    CpuTimes() {}

    CpuTimes(double w, double u, double s) : wall(w), user(u), system(s) {}

    void
    merge(
        const CpuTimes& rhs)
    {
        wall += rhs.wall;
        user += rhs.user;
        system += rhs.system;
    }

    void
    difference(
        const CpuTimes& rhs)
    {
        wall -= rhs.wall;
        user -= rhs.user;
        system -= rhs.system;
    }

    template<class Archive>
    void serialize(Archive& ar, const unsigned /*version*/)
    {
        ar& BOOST_SERIALIZATION_NVP(wall)
        & BOOST_SERIALIZATION_NVP(user)
        & BOOST_SERIALIZATION_NVP(system)
        ;
    }

    void
    reportSec(
        std::ostream& os) const
    {
        static const char tlabel('s');
        static const double factor(1.);
        report(factor,&tlabel,os);
    }

    void
    reportHr(
        std::ostream& os) const
    {
        static const char tlabel('h');
        static const double factor(1./3600.);
        report(factor,&tlabel,os);
    }

    void
    report(
        const double factor,
        const char* tlabel,
        std::ostream& os) const;

    double wall = 0.;
    double user = 0.;
    double system = 0.;
};

BOOST_CLASS_IMPLEMENTATION(CpuTimes, boost::serialization::object_serializable)


/// Thread-safe, per-thread accurate time tracker using steady_clock + getrusage(RUSAGE_THREAD).
struct TimeTracker
{
    TimeTracker() = default;

    void
    clear()
    {
        _isReset = true;
        _isRunning = false;
        _acc = CpuTimes();
    }

    void
    resume()
    {
        if (_isRunning) return;
        _isReset = false;
        _isRunning = true;
        _startWall = std::chrono::steady_clock::now();
        struct rusage ru;
#ifdef RUSAGE_THREAD
        getrusage(RUSAGE_THREAD, &ru);
#else
        getrusage(RUSAGE_SELF, &ru);
#endif
        _startUser = ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6;
        _startSys = ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6;
    }

    void
    stop()
    {
        if (!_isRunning) return;
        const auto nowWall = std::chrono::steady_clock::now();
        struct rusage ru;
#ifdef RUSAGE_THREAD
        getrusage(RUSAGE_THREAD, &ru);
#else
        getrusage(RUSAGE_SELF, &ru);
#endif
        const double endUser = ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6;
        const double endSys = ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6;
        _acc.wall += std::chrono::duration<double>(nowWall - _startWall).count();
        _acc.user += (endUser - _startUser);
        _acc.system += (endSys - _startSys);
        _isRunning = false;
    }

    CpuTimes
    getTimes() const
    {
        if (_isReset) return CpuTimes();
        if (!_isRunning) return _acc;
        CpuTimes cur = _acc;
        const auto nowWall = std::chrono::steady_clock::now();
        struct rusage ru;
#ifdef RUSAGE_THREAD
        getrusage(RUSAGE_THREAD, &ru);
#else
        getrusage(RUSAGE_SELF, &ru);
#endif
        const double endUser = ru.ru_utime.tv_sec + ru.ru_utime.tv_usec * 1e-6;
        const double endSys = ru.ru_stime.tv_sec + ru.ru_stime.tv_usec * 1e-6;
        cur.wall += std::chrono::duration<double>(nowWall - _startWall).count();
        cur.user += (endUser - _startUser);
        cur.system += (endSys - _startSys);
        return cur;
    }

    double
    getUserSeconds() const
    {
        return getTimes().user;
    }

    double
    getWallSeconds() const
    {
        return getTimes().wall;
    }

private:
    bool _isReset = true;
    bool _isRunning = false;
    CpuTimes _acc;
    std::chrono::steady_clock::time_point _startWall;
    double _startUser = 0.;
    double _startSys = 0.;
};


/// Scope guard for TimeTracker.
struct TimeScoper : private boost::noncopyable
{
    explicit
    TimeScoper(TimeTracker& t) : _t(t)
    {
        _t.resume();
    }

    ~TimeScoper()
    {
        _t.stop();
    }
private:
    TimeTracker& _t;
};
