#include "numeric/execution.hpp"

#include <algorithm>

namespace uvlas::numeric {
namespace {
Failure exhausted(ResourceKind kind, std::uint64_t limit, std::uint64_t spent) noexcept {
    Failure error(Code::ResourceExceeded, "execution.budget");
    error.resource = Resource{kind, limit, spent};
    return error;
}
} // namespace
Result<ExecutionBudget>
ExecutionBudget::start(Clock::time_point validated, ExecutionLimit current,
                       std::optional<ExecutionRecord> saved,
                       std::optional<std::uint64_t> host_nanoseconds) noexcept {
    ExecutionRecord record{current, {}};
    if (saved) {
        if (saved->spent.nanoseconds > saved->limit.nanoseconds ||
            saved->spent.iterations > saved->limit.iterations)
            return std::unexpected(Failure(Code::CheckpointCorrupt, "execution.saved"));
        record.spent = saved->spent;
        record.limit.nanoseconds = std::min(current.nanoseconds, saved->limit.nanoseconds);
        record.limit.iterations = std::min(current.iterations, saved->limit.iterations);
    }
    if (record.spent.nanoseconds >= record.limit.nanoseconds)
        return std::unexpected(exhausted(ResourceKind::Nanoseconds, record.limit.nanoseconds,
                                         record.spent.nanoseconds));
    if (record.spent.iterations > record.limit.iterations)
        return std::unexpected(
            exhausted(ResourceKind::Iterations, record.limit.iterations, record.spent.iterations));
    const auto remaining = record.limit.nanoseconds - record.spent.nanoseconds;
    const auto available = std::min(remaining, host_nanoseconds.value_or(remaining));
    if (!available)
        return std::unexpected(exhausted(ResourceKind::Nanoseconds, 0, 0));
    return ExecutionBudget(validated, record, available);
}
Result<ExecutionRecord> ExecutionBudget::inspect(const std::stop_token& stop,
                                                 Clock::time_point now) const noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure(Code::Cancelled, "execution.stop"));
    if (now < start_)
        return std::unexpected(Failure(Code::InvalidInput, "execution.clock"));
    static_assert(std::is_same_v<Clock::period, std::nano> &&
                  sizeof(Clock::rep) <= sizeof(std::uint64_t));
    // Unsigned difference also covers times on opposite sides of the epoch.
    const auto elapsed = static_cast<std::uint64_t>(now.time_since_epoch().count()) -
                         static_cast<std::uint64_t>(start_.time_since_epoch().count());
    if (elapsed >= available_)
        return std::unexpected(exhausted(ResourceKind::Nanoseconds, available_, elapsed));
    auto out = record_;
    out.spent.nanoseconds += elapsed;
    return out;
}
Result<void> ExecutionBudget::begin_iteration(const std::stop_token& stop,
                                              Clock::time_point now) noexcept {
    auto current = inspect(stop, now);
    if (!current)
        return std::unexpected(current.error());
    if (record_.spent.iterations >= record_.limit.iterations)
        return std::unexpected(exhausted(ResourceKind::Iterations, record_.limit.iterations,
                                         record_.spent.iterations));
    ++record_.spent.iterations;
    return {};
}
} // namespace uvlas::numeric
