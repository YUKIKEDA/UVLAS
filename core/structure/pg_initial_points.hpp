#pragma once
#include "structure/pg_initial.hpp"

namespace uvlas::structure {
enum class PgPointSide { Interior, Lower, Upper };
enum class PgInitialQuantity { Displacement, Velocity };
struct PgInitialPoint {
    std::uint64_t physical;
    PgInitialQuantity quantity;
    PgPointSide side_s, side_t;
    PgTriple coordinates, value, tolerance;
};
// Shell-only fixed supports. Budgets apply per chart solve and to the entire
// point pass. Both the supplied fields and retained state are exact here.
[[nodiscard]] numeric::Result<PgFixedInitial>
checked_initial(const PgSparseChart&, PgChartInput, PgChartInput, std::span<const PgGlobalPatch>,
                std::span<const PgPatchIncrement>, std::span<const PgInitialPoint>, PgTraceLimits,
                const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure
