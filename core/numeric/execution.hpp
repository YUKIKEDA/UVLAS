#pragma once
#include "numeric/failure.hpp"

#include <chrono>
#include <stop_token>
#include <type_traits>

namespace uvlas::numeric {
struct ExecutionLimit {
    std::uint64_t nanoseconds, iterations;
};
struct ExecutionRecord {
    ExecutionLimit limit, spent;
};
// A single monotonic origin for preparation, restoration and solution.
// Only the cumulative record crosses a process boundary.
class ExecutionBudget {
public:
    using Clock = std::chrono::steady_clock;
    [[nodiscard]] static Result<ExecutionBudget>
    start(Clock::time_point validated, ExecutionLimit current,
          std::optional<ExecutionRecord> saved = {},
          std::optional<std::uint64_t> host_nanoseconds = {}) noexcept;
    [[nodiscard]] Result<ExecutionRecord>
    inspect(const std::stop_token& stop, Clock::time_point now = Clock::now()) const noexcept;
    [[nodiscard]] Result<void> begin_iteration(const std::stop_token& stop,
                                               Clock::time_point now = Clock::now()) noexcept;
    // Child solves share this origin. Only time spent in earlier processes
    // has already been deducted from the local deadline.
    struct Window {
        Clock::time_point origin;
        ExecutionRecord cumulative;
        std::uint64_t available_nanoseconds;
    };
    [[nodiscard]] Window window() const noexcept {
        return {start_, record_, available_};
    }
    ExecutionBudget(ExecutionBudget&&) noexcept = default;
    ExecutionBudget& operator=(ExecutionBudget&&) noexcept = default;

private:
    ExecutionBudget(Clock::time_point start, ExecutionRecord record,
                    std::uint64_t available) noexcept
        : start_(start), record_(record), available_(available) {}
    Clock::time_point start_;
    ExecutionRecord record_;
    std::uint64_t available_;
};
} // namespace uvlas::numeric
