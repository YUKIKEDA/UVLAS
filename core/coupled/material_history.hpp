#pragma once
#include "coupled/initial_history.hpp"
#include "coupled/material_start.hpp"

#include <variant>

namespace uvlas::coupled::j1 {
// Rebuild from the independently prepared Case on each host. The
// checkpoint supplies no trusted equilibrium, increments or tolerances.
struct MaterialReplay {
    std::variant<Equilibrium, FreeEquilibrium> equilibrium;
    std::vector<structure::PgPatchIncrement> fields;
    std::vector<structure::PgInitialPoint> points;
    Limits steady;
    [[nodiscard]] const EquilibriumState& branch() const& {
        if (const auto* free = std::get_if<FreeEquilibrium>(&equilibrium))
            return free->branch;
        return std::get<Equilibrium>(equilibrium);
    }
    const EquilibriumState& branch() const&& = delete;
};
[[nodiscard]] numeric::Result<structure::PgTraceId>
material_identity(const MaterialReplay&, structure::PgTraceLimits,
                  const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<InitialHistory>
save_material_history(const TransientModel&, const InitialForcing&, const MaterialStart&,
                      const MaterialReplay&, const InitialLimits&, InitialHistoryLimits,
                      const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<MaterialStart>
restore_material_history(const TransientModel&, std::span<const unsigned char>,
                         const MaterialReplay&, const InitialLimits&, InitialHistoryLimits,
                         const std::stop_token& stop = {},
                         const InitialForcing* expected_start = nullptr) noexcept;
} // namespace uvlas::coupled::j1
