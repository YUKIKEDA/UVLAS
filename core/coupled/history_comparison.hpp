#pragma once
#include "coupled/history_vector.hpp"
#include "numeric/verified_comparison.hpp"

#include <atomic>

namespace uvlas::coupled::j1::comparison_detail {
// Column of the original SI system at the packed aerodynamic inputs.
// Not a solve error bound until PG mapping widths have been added.
struct Column {
    TransientAction action;
    std::vector<numeric::ComparisonEntry> rows;
};
[[nodiscard]] numeric::Result<Column> original_column(const TransientModel&, const TransientInput&,
                                                      const TransientLimits&, std::size_t index,
                                                      TransientPoint&,
                                                      const std::stop_token& = {}) noexcept;
} // namespace uvlas::coupled::j1::comparison_detail

namespace uvlas::coupled::j1 {
// Only the verification pass builds the original system. Keep one comparison
// per immutable operating point across real and imaginary right-hand sides.
class HistoryComparison final {
    numeric::EigenStamp stamp_;
    const TransientModel& model_;
    const TransientInput& endpoint_;
    TransientParent::Owner parent_;
    std::atomic_flag busy_{};
    std::optional<numeric::VerifiedComparison> inverse_;
    std::vector<std::array<double, 6>> load_columns_;

public:
    // The owner keeps both immutable objects alive and at stable addresses.
    HistoryComparison(numeric::EigenStamp stamp, const TransientModel& model,
                      const TransientInput& endpoint) noexcept
        : stamp_(stamp), model_(model), endpoint_(endpoint), parent_(endpoint.parent) {}
    [[nodiscard]] numeric::Result<void> admit(numeric::EigenStamp live, numeric::ComparisonLimits,
                                              const TransientModel&,
                                              const TransientInput&) const noexcept;
    struct Bound {
        numeric::ComparisonBounds state;
        EndpointLoad load;
    };
    [[nodiscard]] numeric::Result<Bound> bound(numeric::ComparisonLimits, const TransientModel&,
                                               const TransientInput&, const TransientLimits&,
                                               const StepVariation&, const StepLinearization&,
                                               const std::stop_token&,
                                               const numeric::ExecutionBudget*) noexcept;
};
} // namespace uvlas::coupled::j1
