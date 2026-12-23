//
// fast_strelka2 - High-Performance Multi-Threaded Drop-In Replacement for Strelka2 v2.9.10
// Copyright (c) 2026 fast_strelka2 contributors
// SPDX-License-Identifier: GPL-3.0-or-later
//
#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <sched.h>
#include <sstream>
#include <string>
#include <thread>
#include <unistd.h>

namespace fast_strelka {

struct DetectedResources {
    int cpus = 1;
    uint64_t ramBytes = 1ULL << 30;
};

inline bool readIntFile(const char* path, int64_t& val) {
    std::ifstream ifs(path);
    if (!ifs) return false;
    std::string s;
    if (!(ifs >> s) || s == "max") return false;
    try {
        val = std::stoll(s);
        return val > 0;
    } catch (...) {
        return false;
    }
}

inline DetectedResources detectSystemResources() {
    DetectedResources r;

    // 1. CPU count via sched_getaffinity (respects taskset / Docker --cpuset-cpus)
    cpu_set_t cpuset;
    CPU_ZERO(&cpuset);
    if (sched_getaffinity(0, sizeof(cpuset), &cpuset) == 0) {
        int cnt = CPU_COUNT(&cpuset);
        if (cnt > 0) r.cpus = cnt;
    } else {
        unsigned hc = std::thread::hardware_concurrency();
        if (hc > 0) r.cpus = static_cast<int>(hc);
    }

    // 2. cgroup v2 cpu.max ("quota period")
    {
        std::ifstream ifs("/sys/fs/cgroup/cpu.max");
        std::string quotaStr;
        int64_t period = 0;
        if (ifs >> quotaStr >> period && quotaStr != "max" && period > 0) {
            try {
                int64_t quota = std::stoll(quotaStr);
                if (quota > 0) {
                    int cgCpus = std::max(1, static_cast<int>(std::ceil(static_cast<double>(quota) / period)));
                    r.cpus = std::min(r.cpus, cgCpus);
                }
            } catch (...) {}
        }
    }
    // 3. cgroup v1 cpu.cfs_quota_us / cpu.cfs_period_us
    {
        int64_t quota = 0, period = 0;
        if (readIntFile("/sys/fs/cgroup/cpu/cpu.cfs_quota_us", quota) &&
            readIntFile("/sys/fs/cgroup/cpu/cpu.cfs_period_us", period) &&
            quota > 0 && period > 0) {
            int cgCpus = std::max(1, static_cast<int>(std::ceil(static_cast<double>(quota) / period)));
            r.cpus = std::min(r.cpus, cgCpus);
        }
    }

    // 4. Physical RAM via sysconf
    long pages = sysconf(_SC_PHYS_PAGES);
    long pageSize = sysconf(_SC_PAGE_SIZE);
    if (pages > 0 && pageSize > 0) {
        r.ramBytes = static_cast<uint64_t>(pages) * static_cast<uint64_t>(pageSize);
    }

    // 5. cgroup v2 / v1 memory limit
    int64_t cgMem = 0;
    if (readIntFile("/sys/fs/cgroup/memory.max", cgMem) && cgMem > 0) {
        r.ramBytes = std::min(r.ramBytes, static_cast<uint64_t>(cgMem));
    } else if (readIntFile("/sys/fs/cgroup/memory/memory.limit_in_bytes", cgMem) && cgMem > 0) {
        // Ignore sentinel "no limit" values close to INT64_MAX
        if (static_cast<uint64_t>(cgMem) < (1ULL << 50)) {
            r.ramBytes = std::min(r.ramBytes, static_cast<uint64_t>(cgMem));
        }
    }

    return r;
}

inline int computeWorkerThreads(const DetectedResources& res, int explicitJobs, double cpuPercent) {
    if (explicitJobs > 0) return explicitJobs;
    double pct = std::clamp(cpuPercent, 1.0, 100.0);
    return std::max(1, static_cast<int>(std::floor(res.cpus * (pct / 100.0))));
}

inline uint64_t computeMemoryBudgetBytes(const DetectedResources& res, int explicitMemGb, double memPercent) {
    if (explicitMemGb > 0) {
        return static_cast<uint64_t>(explicitMemGb) * (1024ULL * 1024ULL * 1024ULL);
    }
    double pct = std::clamp(memPercent, 5.0, 95.0);
    return static_cast<uint64_t>(static_cast<double>(res.ramBytes) * (pct / 100.0));
}

} // namespace fast_strelka
