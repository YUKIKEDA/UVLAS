#pragma once

#include "pg_aero_attachment.hpp"

namespace uvlas::coupling::detail::material_birth_detail {
/// Only the typed trial may supply the retained edge motions and load binding.
[[nodiscard]] core::Result<BareMaterialWakeBirth>
evaluate_bare_p0(const DiscreteNonpenetrationInput&, const DiscreteKnownFlowInput&,
                 const DiscreteKnownLoads&, std::span<const std::optional<CaseTrailingEdgeMotion>>,
                 const MaterialWakeBirthLimits&, aero::detail::SharedP1Workspace&,
                 aero::detail::LocalPacketWorkspace&, aero::detail::P1Workspace&,
                 core::ResourcePlan&, const std::stop_token&) noexcept;
} // namespace uvlas::coupling::detail::material_birth_detail
