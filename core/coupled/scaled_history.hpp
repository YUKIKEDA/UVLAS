#pragma once
#include "coupled/history_vector.hpp"

namespace uvlas::coupled::j1 {
// Explicit scales in the same component order as history_dimension.
// Input and output gaps concern conversion only, not the equilibrium solve.
struct HistoryScaling {
    std::span<const double> diagonal;
    double multiplier;
    structure::Rational input_gap, physical_gap, output_gap;
    structure::PgTraceLimits workspace;
};
struct ScaledHistoryProduct {
    std::vector<numeric::WordPair> values;
    structure::Rational input_gap, output_gap;
    HistoryProduct physical;
};
// Apply D^-1 P D / multiplier. Keep the physical action for separate checks.
[[nodiscard]] numeric::Result<ScaledHistoryProduct>
apply_scaled_history(const TransientModel&, const TransientInput&, aero::detail::FixedAge,
                     std::span<const numeric::WordPair>, const HistoryScaling&,
                     const TransientControls&, const std::stop_token& = {},
                     numeric::ExecutionBudget* = nullptr, FixedAgeWorkspace* = nullptr) noexcept;
} // namespace uvlas::coupled::j1
