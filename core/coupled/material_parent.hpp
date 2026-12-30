#pragma once
#include "coupled/transient_j1.hpp"

namespace uvlas::coupled::j1::initial {
// Seal only after the exact PG balance and differentiated flow have
// both been checked by the coupled initial block.
[[nodiscard]] numeric::Result<TransientParent::Owner>
material_parent(const TransientModel&, aero::detail::WakeGrowth::Owner,
                const structure::shell::PlateStart&, std::span<const aero::detail::InitialRate>,
                const TransientLimits&, const std::stop_token&) noexcept;
} // namespace uvlas::coupled::j1::initial
