#pragma once
#include "structure/pg_chart.hpp"

#include <variant>

namespace uvlas::structure {
struct PgVectorTerm {
    Power powers;
    PgTriple value;
};
struct PgPolynomialField {
    std::vector<PgVectorTerm> r, p, c;
};
struct PgCellField {
    unsigned s, t;
    PgPolynomialField field;
};
// Global (s,t) or a complete set of active half-cells in local (u,v).
using PgInitialField = std::variant<PgPolynomialField, std::vector<PgCellField>>;
struct PgInitialIncrement {
    PgValues displacement, velocity;
};
// Exact SI increments in the conditioned patch basis, before support constraints.
// Limits cover logical coefficient storage and work, excluding allocator scratch.
[[nodiscard]] numeric::Result<PgInitialIncrement>
initial_increment(const PgTransform&, const PgInitialField& displacement,
                  const PgInitialField& velocity, PgTraceLimits,
                  const std::stop_token& stop = {}) noexcept;
struct PgPatchIncrement {
    std::uint64_t physical;
    PgTraceId basis;
    PgInitialIncrement field;
};
[[nodiscard]] numeric::Result<PgPatchIncrement>
initial_increment(const PgGlobalPatch&, const PgInitialField& displacement,
                  const PgInitialField& velocity, PgTraceLimits,
                  const std::stop_token& stop = {}) noexcept;
struct PgFixedInitial {
    PgTraceId chart;
    PgValues position, velocity, free_position, free_velocity;
};
// Fixed supports. Supply one increment per chart block, in block order.
// Equilibrium inputs are independent coordinates and physical velocities.
[[nodiscard]] numeric::Result<PgFixedInitial>
initial_on_chart(const PgSparseChart&, PgChartInput position, PgChartInput velocity,
                 std::span<const PgPatchIncrement>, PgTraceLimits,
                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure
