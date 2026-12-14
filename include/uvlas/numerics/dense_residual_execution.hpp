#pragma once

#include <array>
#include <span>
#include <uvlas/core/checked_dimensions.hpp>
#include <uvlas/core/floating_point_environment.hpp>

namespace uvlas::numerics::linear {
namespace detail {
class DenseResidualTeam;
}

/// Actual half-open row range and thread controls observed on a residual worker.
struct DenseResidualWorker {
    core::Index first_row{};
    core::Index after_last_row{};
    core::FloatingPointEnvironment controls{core::FloatingPointRounding::Unknown,
                                            core::FloatingPointRounding::Unknown, false, false};

    bool operator==(const DenseResidualWorker&) const = default;
};

/// Owned execution observation for a successful dense residual evaluation.
/// Workers are retained by stable slot, in ascending row-range order.
class DenseResidualExecution {
public:
    static constexpr std::size_t capacity = 4;

    /// Borrow the workers that actually evaluated nonempty row ranges.
    [[nodiscard]] std::span<const DenseResidualWorker> workers() const& noexcept {
        return std::span{workers_}.first(count_);
    }
    [[nodiscard]] std::span<const DenseResidualWorker> workers() const&& = delete;

private:
    friend class detail::DenseResidualTeam;
    DenseResidualExecution() = default;

    std::array<DenseResidualWorker, capacity> workers_{};
    std::size_t count_{};
};

} // namespace uvlas::numerics::linear
