#pragma once

#include "checkpoint_resume_budget.hpp"

namespace uvlas::app {

/// Supplied by the authenticated physical state, independently of the budget chunk.
struct NewtonProgress {
    std::uint64_t completed;
    bool in_progress;
};

struct ResumeLimits {
    std::uint64_t wall_ns{};
    std::uint64_t iterations{};
    std::optional<std::uint64_t> host_wall_ns;
};

/// Each elapsed argument is measured from the same start of Case preparation.
/// It is never a delta since the preceding call.
class ResumeBudget {
public:
    using Record = io::detail::CheckpointResumeBudget;

    [[nodiscard]] static core::Result<ResumeBudget> restore(Record, NewtonProgress, ResumeLimits,
                                                            std::uint64_t elapsed_ns,
                                                            const std::stop_token&) noexcept;

    [[nodiscard]] core::Result<Record> snapshot(std::uint64_t elapsed_ns,
                                                const std::stop_token&) const noexcept;
    /// Called once per outer iteration, including a partially completed first one.
    [[nodiscard]] core::Result<void> enter_newton(std::uint64_t elapsed_ns,
                                                  const std::stop_token&) noexcept;
    [[nodiscard]] std::uint64_t execution_limit_ns() const noexcept {
        return execution_limit_ns_;
    }

private:
    ResumeBudget(Record state, bool continuing, std::uint64_t cap) noexcept
        : state_(state), continuing_(continuing), execution_limit_ns_(cap) {}
    Record state_;
    bool continuing_;
    std::uint64_t execution_limit_ns_;
};

} // namespace uvlas::app
