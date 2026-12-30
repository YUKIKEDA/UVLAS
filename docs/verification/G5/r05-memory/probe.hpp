#pragma once
#include <cstdio>
#include <cstdlib>
#include <cstring>

// One thread in one invocation of the public path overload. No allocation
// while observing a successful vector allocation or a PG admission check.
namespace r05 {
using Count = unsigned long long;
struct Meter {
    Count bytes{}, calls{}, external{}, forecast{};
    const char* source = "";
    int line{};
    bool enabled{};
};
inline thread_local Meter meter;
inline void vector_bytes(Count bytes) {
    if (!meter.enabled)
        return;
    if (meter.bytes + bytes < meter.bytes)
        std::abort();
    meter.bytes += bytes;
    ++meter.calls;
}
inline void forecast(Count external, Count total, const char* source, int line) {
    if (!meter.enabled)
        return;
    if (total > meter.forecast)
        meter.forecast = total;
    if (external > meter.external) {
        meter.external = external;
        meter.source = source;
        meter.line = line;
    }
}
inline void record(const char* stage) {
    if (!meter.enabled)
        return;
    const char* slash = std::strrchr(meter.source, '/');
    auto* file = std::fopen("memory.csv", "a");
    if (!file ||
        std::fprintf(file, "%s,%llu,%llu,%llu,%llu,%s,%d\n", stage, meter.calls, meter.bytes,
                     meter.external, meter.forecast, slash ? slash + 1 : meter.source,
                     meter.line) < 0 ||
        std::fclose(file) != 0)
        std::abort();
}
struct Run {
    Run() {
        meter = {};
        meter.enabled = true;
    }
    ~Run() {
        record("return");
        meter.enabled = false;
    }
};
} // namespace r05
