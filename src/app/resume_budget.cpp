#include "resume_budget.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::app {
namespace {

using core::Failure;
using core::FailureCode;
using core::ResourceKind;
constexpr auto operation = core::Operation::Recover;

std::unexpected<Failure> exhausted(ResourceKind kind, std::uint64_t required,
                                   std::uint64_t cap) noexcept {
    core::FailureDetails details;
    details.resources.emplace(kind, required, cap);
    return std::unexpected(Failure{FailureCode::ResourceExceeded, operation, details});
}

} // namespace

core::Result<ResumeBudget> ResumeBudget::restore(Record saved, NewtonProgress history,
                                                 ResumeLimits limits, std::uint64_t elapsed_ns,
                                                 const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    if (saved.wall_limit_ns == 0 || saved.elapsed_ns > saved.wall_limit_ns ||
        saved.started_iterations > saved.iteration_limit ||
        history.completed > saved.started_iterations ||
        saved.started_iterations - history.completed !=
            static_cast<std::uint64_t>(history.in_progress))
        return std::unexpected(Failure{FailureCode::CheckpointCorrupt, operation});
    saved.wall_limit_ns = std::min(saved.wall_limit_ns, limits.wall_ns);
    saved.iteration_limit = std::min(saved.iteration_limit, limits.iterations);
    if (saved.elapsed_ns >= saved.wall_limit_ns)
        return exhausted(ResourceKind::Nanoseconds, saved.elapsed_ns, saved.wall_limit_ns);
    if (saved.started_iterations > saved.iteration_limit)
        return exhausted(ResourceKind::Iterations, saved.started_iterations, saved.iteration_limit);
    const auto left = saved.wall_limit_ns - saved.elapsed_ns;
    const auto cap = std::min(left, limits.host_wall_ns.value_or(left));
    if (elapsed_ns >= cap)
        return exhausted(ResourceKind::Nanoseconds, elapsed_ns, cap);
    return ResumeBudget{saved, history.in_progress, cap};
}

core::Result<ResumeBudget::Record>
ResumeBudget::snapshot(std::uint64_t elapsed_ns, const std::stop_token& stop) const noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    if (elapsed_ns >= execution_limit_ns_)
        return exhausted(ResourceKind::Nanoseconds, elapsed_ns, execution_limit_ns_);
    // Admission bounds the sum even when the effective Case limit is UINT64_MAX.
    auto result = state_;
    result.elapsed_ns += elapsed_ns;
    return result;
}

core::Result<void> ResumeBudget::enter_newton(std::uint64_t elapsed_ns,
                                              const std::stop_token& stop) noexcept {
    if (const auto admitted = snapshot(elapsed_ns, stop); !admitted)
        return std::unexpected(admitted.error());
    if (continuing_) {
        continuing_ = false;
        return {};
    }
    if (state_.started_iterations >= state_.iteration_limit) {
        // Resuming in flight above consumes no additional step. A new start
        // requires one more, even though rejection leaves the count intact.
        if (state_.started_iterations == std::numeric_limits<std::uint64_t>::max())
            return std::unexpected(Failure{FailureCode::ResourceExceeded, operation});
        return exhausted(ResourceKind::Iterations, state_.started_iterations + 1,
                         state_.iteration_limit);
    }
    ++state_.started_iterations;
    return {};
}

} // namespace uvlas::app
