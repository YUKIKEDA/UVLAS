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
void verify(bool same) {
    if (!same)
        throw Code::CheckpointCorrupt;
}
void compare(const GrowthPoint& point, const GrowthPoint& stored, const std::stop_token& stop) {
    verify(point.trial == stored.trial && point.roots.size() == stored.roots.size() &&
           point.from_parent.size() == stored.from_parent.size());
    for (std::size_t i = 0; i < point.roots.size(); ++i) {
        poll(stop);
        const auto& a = point.roots[i];
        const auto& b = stored.roots[i];
        verify(a.uncertainty == b.uncertainty && a.eligible == b.eligible &&
               a.rates.kind == b.rates.kind &&
               a.rates.at_static_boundary == b.rates.at_static_boundary &&
               a.rates.principal.has_value() == b.rates.principal.has_value());
        if (a.rates.principal)
            verify(a.rates.principal->growth == b.rates.principal->growth &&
                   a.rates.principal->angular_frequency == b.rates.principal->angular_frequency);
    }
    for (std::size_t i = 0; i < point.from_parent.size(); ++i) {
        poll(stop);
        const auto& a = point.from_parent[i];
        const auto& b = stored.from_parent[i];
        verify(a.angle == b.angle && a.confirmed == b.confirmed &&
               a.group.reference == b.group.reference && a.group.observed == b.group.observed);
    }
}
struct Individuals {
    Tracks previous;
    void operator()(const GrowthPoint& point, CriticalScan& result, std::uint64_t bits,
                    const std::stop_token& stop) {
        const auto& trial = point.trial;
        Tracks next(point.roots.size());
        if (trial.from) {
            link(point, previous, next, result, stop);
        }
        if (next.empty())
            result.interrupted = true;
        auto& signs = result.signs.emplace_back();
        signs.reserve(next.size());
        for (std::size_t j = 0; j < next.size(); ++j) {
            poll(stop);
            signs.push_back(observe(point.roots[j], trial, j, next[j], result, bits));
        }
        previous = std::move(next);
    }
};

using Enclosures = std::vector<std::optional<numeric::RateInterval>>;
Enclosures enclose(const GrowthPoint& point, std::uint64_t bits, const std::stop_token& stop) {
    Enclosures result(point.roots.size());
    for (std::size_t i = 0; i < point.roots.size(); ++i) {
        poll(stop);
        const auto& [rates, u, eligible] = point.roots[i];
        if (u) {
            bound(*u, bits);
            check(*u >= 0);
        }
        if (!eligible || rates.kind != numeric::RootKind::Oscillatory)
            continue;
        check(rates.principal && !rates.at_static_boundary);
        const auto& g = rates.principal->growth;
        bound(g.lower, bits);
        bound(g.upper, bits);
        check(g.lower <= g.upper);
        if (u) {
            numeric::RateInterval interval{g.lower - *u, g.upper + *u};
            bound(interval.lower, bits);
            bound(interval.upper, bits);
            result[i] = std::move(interval);
        }
    }
    return result;
}
using Membership = std::vector<std::optional<std::size_t>>;
void assign_group(Membership& owner, const std::vector<std::size_t>& members, std::size_t group,
                  const std::stop_token& stop) {
    check(!members.empty());
    for (auto id : members) {
        poll(stop);
        check(id < owner.size() && !owner[id]);
        owner[id] = group;
    }
}
std::optional<numeric::RateInterval>
hull(const Enclosures& bounds, const std::vector<std::size_t>& ids, const std::stop_token& stop) {
    auto result = bounds[ids.front()];
    for (auto id : ids) {
        poll(stop);
        if (!bounds[id] || !result)
            return {};
        result->lower = std::min(result->lower, bounds[id]->lower);
        result->upper = std::max(result->upper, bounds[id]->upper);
    }
    if (result->lower <= 0 && result->upper >= 0)
        return {};
    return result;
}
GroupEndpoint endpoint(const FlutterTrial& trial, std::vector<std::size_t> members,
                       numeric::RateInterval growth) {
    std::ranges::sort(members);
    return {trial.attempt, std::move(members), trial.speed, std::move(growth)};
}
struct Groups {
    const GrowthPoint* prior{};
    Enclosures previous;
    Membership arriving;
    // At an interior point, compare the entire incoming set with the
    // outgoing set. Equal dimensions alone cannot rule out a split/merge.
    bool continuous(const std::vector<std::size_t>& ids, const std::stop_token& stop) const {
        if (!prior->trial.from)
            return true;
        const auto owner = arriving[ids.front()];
        if (!owner || prior->from_parent[*owner].group.observed.size() != ids.size())
            return false;
        for (auto i : ids) {
            poll(stop);
            if (arriving[i] != owner)
                return false;
        }
        return true;
    }
    void operator()(const GrowthPoint& point, GroupCriticalScan& result, std::uint64_t bits,
                    const std::stop_token& stop) {
        auto current = enclose(point, bits, stop);
        if (current.empty())
            result.interrupted = true;
        if (prior) {
            Membership used(previous.size()), next(current.size());
            check(point.from_parent.size() <= used.size());
            for (std::size_t k = 0; k < point.from_parent.size(); ++k) {
                const auto& edge = point.from_parent[k];
                const auto& [before, after] = edge.group;
                assign_group(used, before, k, stop);
                assign_group(next, after, k, stop);
                if (before.size() != after.size() || !continuous(before, stop)) {
                    result.interrupted = true;
                    continue;
                }
                if (before.size() == 1)
                    continue;
                if (!edge.confirmed || edge.angle != numeric::AngleDecision::Within) {
                    result.interrupted = true;
                    continue;
                }
                const auto a = hull(previous, before, stop), b = hull(current, after, stop);
                if (!a || !b) {
                    result.interrupted = true;
                    continue;
                }
                if (a->upper < 0 && b->lower > 0)
                    result.intervals.push_back(
                        {endpoint(prior->trial, before, *a), endpoint(point.trial, after, *b)});
            }
            if (std::ranges::find(used, std::optional<std::size_t>{}) != used.end() ||
                std::ranges::find(next, std::optional<std::size_t>{}) != next.end())
                result.interrupted = true;
            arriving = std::move(next);
        }
        previous = std::move(current);
        prior = &point;
    }
};
template <class Scan, class Visitor>
numeric::Result<Scan> scan(std::span<const GrowthPoint> points, std::span<const GrowthPoint> saved,
                           const Scan* prefix, FlutterQueueLimits limits,
                           const std::stop_token& stop, Visitor visitor) noexcept try {
    poll(stop);
    if (prefix)
        verify(!saved.empty() && saved.size() <= points.size());
    check(!points.empty());
    admit(points.size() <= limits.trials);
    std::optional<Scan> result;
    const FlutterTrial* parent = nullptr;
    for (const auto& point : points) {
        poll(stop);
        const auto& trial = point.trial;
        bound(trial.speed, limits.bits);
        bound(trial.step, limits.bits);
        check(trial.speed >= 0 && trial.step > 0 && trial.attempt != 0);
        admit(point.roots.size() <= limits.rows);
        limits.rows -= point.roots.size();
        if (parent) {
            check(trial.from.has_value());
            bound(*trial.from, limits.bits);
            check(trial.source == parent->source && trial.requirements == parent->requirements &&
                  trial.step == parent->step && trial.branch == parent->branch &&
                  trial.parent == parent->attempt && trial.attempt > parent->attempt &&
                  *trial.from == parent->speed && trial.speed > parent->speed);
        } else {
            check(!trial.from && !trial.parent && point.from_parent.empty());
            result.emplace();
            result->seed = trial;
        }
        visitor(point, *result, limits.bits, stop);
        if (!saved.empty()) {
            compare(point, saved.front(), stop);
            saved = saved.subspan(1);
            if (saved.empty())
                verify(*result == *prefix);
        }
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
} // namespace
numeric::Result<CriticalScan> critical_intervals(std::span<const GrowthPoint> points,
                                                 FlutterQueueLimits limits,
                                                 const std::stop_token& stop) noexcept {
    return scan<CriticalScan>(points, {}, nullptr, limits, stop, Individuals{});
}
numeric::Result<CriticalScan> resume_critical_intervals(std::span<const GrowthPoint> checked,
                                                        std::span<const GrowthPoint> saved,
                                                        const CriticalScan& prefix,
                                                        FlutterQueueLimits limits,
                                                        const std::stop_token& stop) noexcept {
    return scan(checked, saved, &prefix, limits, stop, Individuals{});
}
numeric::Result<GroupCriticalScan> group_critical_intervals(std::span<const GrowthPoint> points,
                                                            FlutterQueueLimits limits,
                                                            const std::stop_token& stop) noexcept {
    return scan<GroupCriticalScan>(points, {}, nullptr, limits, stop, Groups{});
}
numeric::Result<GroupCriticalScan>
resume_group_critical_intervals(std::span<const GrowthPoint> checked,
                                std::span<const GrowthPoint> saved, const GroupCriticalScan& prefix,
                                FlutterQueueLimits limits, const std::stop_token& stop) noexcept {
    return scan(checked, saved, &prefix, limits, stop, Groups{});
}
} // namespace uvlas::io
