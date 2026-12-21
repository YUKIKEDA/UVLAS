#pragma once
#include "io/schema.hpp"
#include "structure/pg_initial.hpp"

namespace uvlas::io {
struct InitialShellLimits {
    QuantityLimits quantity;
    std::uint64_t actions;
    structure::PgTraceLimits coefficients;
};
// Read the two complete fields of one named shell. The model assembler
// supplies its transform and checks overall entity coverage and point values.
[[nodiscard]] numeric::Result<structure::PgInitialIncrement>
read_initial_shell(const FieldCatalog&, const SiRows&, std::uint64_t shell,
                   const structure::PgTransform&, InitialShellLimits, DocumentBudget&,
                   std::optional<std::int64_t>& node, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
