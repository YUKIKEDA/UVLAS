#pragma once

#include "coupling/case_pg_flat_equilibrium.hpp"
#include "validate_case.hpp"

namespace uvlas::app {

using StaticObservationComparison =
    std::array<std::optional<coupling::detail::CasePgFlatObservationComparison>, 6>;

/// Compare selected SI components of an authenticated static observation from the same Case.
/// The acceptance fixture supplies the fixed A5-01 allowances for exactly those components.
[[nodiscard]] core::Result<StaticObservationComparison> compare_static_observation(
    const ValidatedCase&, const coupling::detail::CasePgFlatEquilibriumAccepted&,
    const coupling::detail::CasePgFlatEquilibriumIdentity&, core::ObservationId,
    std::span<const std::optional<structure::ExactRational>> fixed_tolerance,
    const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::app
