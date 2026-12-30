#include "io/critical_intervals.hpp"

#include <algorithm>
#include <stdexcept>

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
using numeric::GrowthSign;
using Tracks = std::vector<std::optional<GrowthEndpoint>>;
void check(bool ok) {
    if (!ok)
        throw Code::InvalidInput;
}
void admit(bool ok) {
    if (!ok)
        throw Code::ResourceExceeded;
}
void poll(const std::stop_token& stop) {
    if (stop.stop_requested())
        throw Code::Cancelled;
}
void bound(const Rational& x, std::uint64_t bits) {
    using namespace boost::multiprecision;
    admit((!x || msb(abs(numerator(x))) < bits) && msb(denominator(x)) < bits);
}
void link(const GrowthPoint& point, Tracks& previous, Tracks& next, CriticalScan& scan,
          const std::stop_token& stop) {
    check(point.from_parent.size() <= previous.size());
    std::vector<char> used(previous.size()), seen(next.size());
    for (const auto& edge : point.from_parent) {
        poll(stop);
        const auto& [before, after] = edge.group;
        check(!before.empty() && before.size() == after.size());
        for (auto i : before) {
            poll(stop);
            check(i < used.size() && !used[i]);
            used[i] = 1;
        }
        for (auto j : after) {
            poll(stop);
            check(j < seen.size() && !seen[j]);
            seen[j] = 1;
        }
        if (before.size() == 1 && edge.confirmed && edge.angle == numeric::AngleDecision::Within)
            next[after.front()] = std::move(previous[before.front()]);
        else
            scan.interrupted = true;
    }
    if (std::ranges::find(used, 0) != used.end() || std::ranges::find(seen, 0) != seen.end())
        scan.interrupted = true;
}
GrowthSign observe(const GrowthObservation& observation, const FlutterTrial& trial, std::size_t j,
                   std::optional<GrowthEndpoint>& lower, CriticalScan& scan, std::uint64_t bits) {
    const auto& [rates, u, eligible] = observation;
    if (u) {
        bound(*u, bits);
        check(*u >= 0);
    }
    if (!eligible || rates.kind != numeric::RootKind::Oscillatory) {
        lower.reset();
        scan.interrupted = true;
        return GrowthSign::Unresolved;
    }
    check(rates.principal.has_value() && !rates.at_static_boundary);
    const auto& g = rates.principal->growth;
    bound(g.lower, bits);
    bound(g.upper, bits);
    check(g.lower <= g.upper);
    if (!u)
        return GrowthSign::Unresolved;
    numeric::RateInterval interval{g.lower - *u, g.upper + *u};
    if (interval.upper < 0) {
        lower = GrowthEndpoint{trial.attempt, j, trial.speed, std::move(interval)};
        return GrowthSign::Decaying;
    }
    if (interval.lower > 0) {
        if (lower) {
            scan.intervals.push_back(
                {std::move(*lower), {trial.attempt, j, trial.speed, std::move(interval)}});
            lower.reset();
        }
        return GrowthSign::Growing;
    }
    return GrowthSign::Unresolved;
}
} // namespace

numeric::Result<CriticalScan> critical_intervals(std::span<const GrowthPoint> points,
                                                 FlutterQueueLimits limits,
                                                 const std::stop_token& stop) noexcept try {
    poll(stop);
    check(!points.empty());
    admit(points.size() <= limits.trials);
    Tracks previous;
    std::optional<CriticalScan> result;
    const FlutterTrial* parent = nullptr;
    for (const auto& point : points) {
        poll(stop);
        const auto& trial = point.trial;
        bound(trial.speed, limits.bits);
        bound(trial.step, limits.bits);
        check(trial.speed >= 0 && trial.step > 0 && trial.attempt != 0);
        admit(point.roots.size() <= limits.rows);
        limits.rows -= point.roots.size();
        Tracks next(point.roots.size());
        if (parent) {
            check(trial.from.has_value());
            bound(*trial.from, limits.bits);
            check(trial.source == parent->source && trial.requirements == parent->requirements &&
                  trial.step == parent->step && trial.branch == parent->branch &&
                  trial.parent == parent->attempt && trial.attempt > parent->attempt &&
                  *trial.from == parent->speed && trial.speed > parent->speed);
            link(point, previous, next, *result, stop);
        } else {
            check(!trial.from && !trial.parent && point.from_parent.empty());
            result = CriticalScan{trial, {}, {}, false};
        }
        if (next.empty())
            result->interrupted = true;
        auto& signs = result->signs.emplace_back();
        signs.reserve(next.size());
        for (std::size_t j = 0; j < next.size(); ++j) {
            poll(stop);
            signs.push_back(observe(point.roots[j], trial, j, next[j], *result, limits.bits));
        }
        previous = std::move(next);
        parent = &trial;
    }
    return std::move(*result);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.intervals"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.intervals"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.intervals"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.intervals"));
}
} // namespace uvlas::io
