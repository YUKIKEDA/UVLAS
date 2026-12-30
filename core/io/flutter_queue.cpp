#include "io/flutter_queue.hpp"

#include <algorithm>
#include <stdexcept>

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
using U = std::uint64_t;
using Z = boost::multiprecision::cpp_int;
template <class T, class F>
numeric::Result<T> guarded(const std::stop_token& stop, F&& f) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    return f();
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.queue"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.queue"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.queue"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.queue"));
}
void admit(bool ok) {
    if (!ok)
        throw Code::ResourceExceeded;
}
void check(bool ok) {
    if (!ok)
        throw Code::InvalidInput;
}
void bound(const Rational& x, U bits) {
    check(x >= 0);
    admit((!x || boost::multiprecision::msb(numerator(x)) < bits) &&
          boost::multiprecision::msb(denominator(x)) < bits);
}
Z floor_count(const Rational& x) {
    return numerator(x) / denominator(x);
}
Z ceil_count(const Rational& x) {
    return (numerator(x) + denominator(x) - 1) / denominator(x);
}
// A remaining length L can be split into n admissible steps iff
// ceil(L/max) <= n <= floor(L/min). Choose n near the requested
// increment and leave enough length for all n-1 future steps.
std::optional<Rational> target(const FlutterRange& range, const FlutterContinuation& sweep,
                               const Rational& desired, U bits) {
    const Rational length = range.interval.upper - range.lower();
    const auto minimum = ceil_count(length / sweep.maximum);
    const auto maximum = floor_count(length / sweep.minimum);
    if (minimum > maximum)
        return {};
    const Z remaining = std::clamp(ceil_count(length / desired), minimum, maximum) - 1;
    const Rational low = std::max(sweep.minimum, Rational(length - remaining * sweep.maximum));
    const Rational high = std::min(sweep.maximum, Rational(length - remaining * sweep.minimum));
    Rational speed = range.lower() + std::clamp(desired, low, high);
    bound(speed, bits);
    return speed;
}
} // namespace
FlutterQueue::FlutterQueue(const FlutterSearch& search, FlutterQueueLimits limits)
    : source_(search.source.digest),
      requirements_(search.requirements.digest),
      step_(search.step),
      limits_(limits),
      points_(search.maximum_points),
      retries_(search.maximum_retries) {}
numeric::Result<FlutterQueue> FlutterQueue::make(const FlutterSearch& search,
                                                 FlutterQueueLimits limits,
                                                 const std::stop_token& stop) noexcept {
    return guarded<FlutterQueue>(stop, [&] {
        check(!search.intervals.empty() && !search.covered_branches.empty() &&
              search.maximum_points && search.step > 0);
        admit(search.intervals.size() <= limits.rows && search.branches.size() <= limits.rows &&
              search.covered_branches.size() <= limits.rows && limits.trials);
        bound(search.step, limits.bits);
        FlutterQueue queue(search, limits);
        for (auto id : search.covered_branches) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            auto b = std::ranges::find(search.branches, id, &FlutterBranch::id);
            check(b != search.branches.end() &&
                  std::ranges::count(search.branches, id, &FlutterBranch::id) == 1 &&
                  std::ranges::find(queue.branches_, id, &Branch::id) == queue.branches_.end());
            if (!b->sweep)
                throw Code::Unsupported;
            const auto& s = *b->sweep;
            check(s.minimum > 0 && s.minimum <= s.initial && s.initial <= s.maximum &&
                  s.maximum_points && s.speed_scale > 0);
            for (auto x : {&s.minimum, &s.initial, &s.maximum, &s.speed_scale})
                bound(*x, limits.bits);
            queue.branches_.push_back({id, s});
        }
        for (const auto& interval : search.intervals) {
            bound(interval.lower, limits.bits);
            bound(interval.upper, limits.bits);
            check(interval.lower < interval.upper);
        }
        auto intervals = search.intervals;
        std::ranges::sort(intervals,
                          [](const auto& a, const auto& b) { return a.lower < b.lower; });
        for (std::size_t i = 0; i < intervals.size();) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            auto domain = intervals[i++];
            while (i < intervals.size() && intervals[i].lower <= domain.upper) {
                domain.upper = std::max(domain.upper, intervals[i].upper);
                ++i;
            }
            admit(queue.branches_.size() <= limits.rows - queue.ranges_.size());
            for (const auto& b : queue.branches_) {
                queue.ranges_.push_back({b.id, domain, 0, {}});
                queue.targets_.push_back(domain.lower);
            }
        }
        return queue;
    });
}
numeric::Result<FlutterQueue> FlutterQueue::restore(
    const FlutterSearch& search, FlutterQueueLimits limits, std::span<const FlutterAttempt> journal,
    std::span<const FlutterRange> saved, std::span<const FlutterTrial> spectra,
    const std::optional<FlutterTrial>& pending, const std::stop_token& stop) noexcept {
    return guarded<FlutterQueue>(stop, [&]() -> numeric::Result<FlutterQueue> {
        admit(journal.size() <= limits.trials && spectra.size() <= limits.trials);
        auto queue = make(search, limits, stop);
        if (!queue)
            return std::unexpected(queue.error());
        auto validate = [&](const FlutterTrial& trial) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            if (trial.source != search.source.digest ||
                trial.requirements != search.requirements.digest || trial.step != search.step)
                throw Code::CheckpointIncompatible;
        };
        for (const auto& entry : journal) {
            validate(entry.trial);
            auto submitted = queue->submit(entry.trial, entry.report, stop);
            if (!submitted) {
                const auto code = submitted.error().code;
                if (code == Code::StaleGeneration || code == Code::InvalidInput)
                    throw Code::CheckpointCorrupt;
                return std::unexpected(submitted.error());
            }
            if (entry.report == FlutterReport::Seed || entry.report == FlutterReport::Corrected) {
                if (spectra.empty())
                    throw Code::CheckpointCorrupt;
                validate(spectra.front());
                if (spectra.front() != entry.trial)
                    throw Code::CheckpointCorrupt;
                spectra = spectra.subspan(1);
            }
        }
        if (saved.size() != queue->ranges_.size())
            throw Code::CheckpointCorrupt;
        for (std::size_t i = 0; i < saved.size(); ++i) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            const auto& a = saved[i];
            const auto& b = queue->ranges_[i];
            if (a.branch != b.branch || a.interval.lower != b.interval.lower ||
                a.interval.upper != b.interval.upper || a.parent != b.parent ||
                a.accepted != b.accepted || a.state != b.state)
                throw Code::CheckpointCorrupt;
        }
        if (pending)
            validate(*pending);
        const auto next = queue->next(stop);
        if (!next)
            return std::unexpected(next.error());
        if (!spectra.empty() || *next != pending)
            throw Code::CheckpointCorrupt;
        return queue;
    });
}
std::size_t FlutterQueue::first() const {
    auto best = ranges_.size();
    for (std::size_t i = 0; i < ranges_.size(); ++i) {
        const auto& range = ranges_[i];
        if (range.state != FlutterState::Pending)
            continue;
        if (best == ranges_.size() || range.lower() < ranges_[best].lower() ||
            (range.lower() == ranges_[best].lower() && targets_[i] < targets_[best]))
            best = i;
    }
    return best;
}
FlutterTrial FlutterQueue::trial(std::size_t i) const {
    admit(journal_.size() < limits_.trials);
    const auto& range = ranges_[i];
    return {source_,      requirements_,  step_,      range.branch, journal_.size() + 1,
            range.parent, range.accepted, targets_[i]};
}
numeric::Result<std::optional<FlutterTrial>>
FlutterQueue::next(const std::stop_token& stop) const noexcept {
    return guarded<std::optional<FlutterTrial>>(stop, [&]() -> std::optional<FlutterTrial> {
        auto i = first();
        if (i == ranges_.size())
            return {};
        return trial(i);
    });
}
numeric::Result<void> FlutterQueue::submit(const FlutterTrial& request, FlutterReport report,
                                           const std::stop_token& stop) noexcept {
    return guarded<void>(stop, [&]() -> numeric::Result<void> {
        auto i = first();
        if (i == ranges_.size() || request != trial(i))
            throw Code::StaleGeneration;
        auto range = ranges_[i];
        auto& branch = branches_[i % branches_.size()];
        const auto& policy = branch.policy;
        std::optional<Rational> next_speed;
        bool accepted = false;
        switch (report) {
        case FlutterReport::Seed:
        case FlutterReport::Corrected:
            check((report == FlutterReport::Seed) == !request.from);
            accepted = true;
            range.accepted = request.speed;
            range.parent = request.attempt;
            if (request.speed == range.interval.upper)
                range.state = FlutterState::ReachedUpper;
            else {
                const Rational desired =
                    request.from ? Rational(request.speed - *request.from) : policy.initial;
                next_speed = target(range, policy, desired, limits_.bits);
                if (!next_speed)
                    range.state = FlutterState::NoIncrement;
            }
            break;
        case FlutterReport::Reduce:
            check(request.from.has_value());
            if (!retries_ || branch.retries == policy.maximum_retries)
                range.state = FlutterState::RetryLimit;
            else {
                const Rational smaller =
                    std::max(policy.minimum, Rational((request.speed - *request.from) / 2));
                next_speed = target(range, policy, smaller, limits_.bits);
                if (!next_speed || *next_speed >= request.speed) {
                    next_speed.reset();
                    range.state = FlutterState::NoIncrement;
                }
            }
            break;
        case FlutterReport::LimitPoint:
            range.state =
                policy.enable_at_limit ? FlutterState::NeedsArclength : FlutterState::LimitPoint;
            break;
        case FlutterReport::AmbiguousBranch:
            range.state = FlutterState::AmbiguousBranch;
            break;
        case FlutterReport::Rejected:
            range.state = FlutterState::Rejected;
            break;
        default:
            throw Code::InvalidInput;
        }
        if (stop.stop_requested())
            throw Code::Cancelled;
        // Allocate and copy before mutating any accepted state. Journal
        // indices also identify the exact parent even after retries.
        static_assert(std::is_nothrow_move_assignable_v<FlutterRange> &&
                      std::is_nothrow_move_assignable_v<Rational>);
        journal_.push_back({request, report});
        ranges_[i] = std::move(range);
        if (next_speed)
            targets_[i] = std::move(*next_speed);
        if (accepted) {
            --points_;
            ++branch.points;
            if (!points_ || branch.points == policy.maximum_points) {
                for (auto& other : ranges_)
                    if (other.state == FlutterState::Pending &&
                        (!points_ || other.branch == branch.id))
                        other.state = FlutterState::PointLimit;
            }
        } else if (next_speed) {
            --retries_;
            ++branch.retries;
        }
        return {};
    });
}
} // namespace uvlas::io
