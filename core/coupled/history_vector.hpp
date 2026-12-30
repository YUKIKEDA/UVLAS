#pragma once
#include "coupled/transient_newton.hpp"

#include <optional>

namespace uvlas::coupled::j1 {
// Native SI coordinates, without modal normalization. Current then earlier
// (free position, free velocity), current then prior bound circulation,
// (position, previous position) per material ID, then released strengths.
// The attached trace and constrained columns are dependent coordinates.
struct HistoryProduct {
    std::vector<numeric::WordPair> values;
    structure::Rational conversion;
    StepLinearization step;
    // Absolute row errors in the physical units of values, relative to
    // the supplied physical two-word input. Missing means unresolved,
    // even when the computed component happens to be zero.
    std::vector<std::optional<double>> component_error;
    [[nodiscard]] numeric::Result<void> require_complete() const noexcept;
};
[[nodiscard]] numeric::Result<std::size_t>
history_dimension(const TransientModel&, const TransientParent::Owner&) noexcept;
[[nodiscard]] numeric::Result<HistoryProduct>
apply_history_vector(const TransientModel&, const TransientInput&, aero::detail::FixedAge,
                     std::span<const numeric::WordPair>,
                     const structure::Rational& conversion_limit, const TransientControls&,
                     const std::stop_token& = {}, numeric::ExecutionBudget* = nullptr,
                     FixedAgeWorkspace* = nullptr) noexcept;
} // namespace uvlas::coupled::j1
