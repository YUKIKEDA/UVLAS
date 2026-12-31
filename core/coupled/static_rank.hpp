#pragma once
#include "coupled/static_newton.hpp"
#include "numeric/branch_rank.hpp"

#include <limits>
#include <optional>

namespace uvlas::coupled::j1 {
[[nodiscard]] constexpr bool supports_static_rank(std::size_t chordwise, std::size_t spanwise,
                                                  std::size_t intervals) noexcept {
    return chordwise == 1 && (spanwise == 1 || spanwise == 2) && intervals > 0;
}
// The static Jacobian has three positions per free PG column, one bound
// circulation per panel and three coordinates per material vertex. Reserve
// one extra column for the speed in the augmented rank test.
[[nodiscard]] constexpr std::optional<std::size_t>
static_rank_order(std::size_t columns, std::size_t panels, std::size_t intervals) noexcept {
    constexpr auto max = std::numeric_limits<std::size_t>::max();
    if (!columns || !supports_static_rank(1, panels, intervals) ||
        intervals > (max - 1 - panels) / 3 / (panels + 1))
        return {};
    const auto extra = panels + 3 * intervals * (panels + 1);
    if (columns > (max - 1 - extra) / 3)
        return {};
    return 3 * columns + extra;
}
struct StaticRank {
    numeric::BranchRank rank;
    std::vector<numeric::ComparisonEntry> speed;
    structure::PgTriple peak_width; // force, normal speed, transport speed
    std::uint64_t comparison_bytes, comparison_actions;
};
// Test local regularity at the supplied state, not existence of a root.
// d(wind)/dU = wind/U, with the stored two words defining the wind.
// One or two panels across the span, one chordwise panel, a positive number of age rows.
// Newton budgets apply
// per column, comparison limits to the entire F_z and the number of rows.
// An unsuccessful comparison cannot prove singularity.
[[nodiscard]] numeric::Result<StaticRank>
static_rank(const structure::shell::PlateTrial&, const FreeEquilibrium&,
            const structure::Rational& speed, const NewtonLimits&, numeric::ComparisonLimits,
            const std::stop_token& = {}, const numeric::ExecutionBudget* = nullptr,
            const structure::Rational& projected_wind_gap = {}) noexcept;
} // namespace uvlas::coupled::j1
