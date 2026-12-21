#pragma once
#include "io/schema.hpp"
#include "structure/pg_initial.hpp"

namespace uvlas::io {
struct InitialShellLimits {
    QuantityLimits quantity;
    std::uint64_t actions;
    structure::PgTraceLimits coefficients; // per patch, including identity
};
// Require exact shell coverage and return increments in prepared patch order.
[[nodiscard]] numeric::Result<std::vector<structure::PgPatchIncrement>>
read_initial_shells(const FieldCatalog&, const SiRows&, std::span<const structure::PgGlobalPatch>,
                    InitialShellLimits, DocumentBudget&, std::optional<std::int64_t>& node,
                    const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
