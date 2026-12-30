#pragma once

#include "coupled/inherited_flow.hpp"
#include "coupled/initial_j1.hpp"

namespace uvlas::coupled::j1 {
struct FrozenBand {
    aero::EdgeId trailing;
    aero::ReleaseEpoch epoch;
    numeric::WordPair strength;
};
struct MaterialStart {
    // Qualified physical state at t=0. Its old material rows and bound
    // rate are ready for predict_transient and advance_transient.
    TransientParent::Owner parent;
    InheritedFlow inherited;
    // The static parent has age rows, not a BDF history. Label its
    // material points oldest first (tail = 0, detached TE = intervals).
    // No previous coordinates or fictitious prior time steps are supplied.
    std::vector<aero::detail::MaterialPosition> detached;
    std::vector<FrozenBand> frozen;
    structure::Rational speed_conversion;
    // Evaluated on the displaced surface with the initial physical
    // velocity. Moment is about inherited.conditions.origin. Add the
    // right-rate triangle loads for the full aerodynamic resultant.
    aero::detail::EnclosedVector circulatory_force{}, circulatory_moment{};
    structure::shell::PlateStart plate;
    structure::PgValues total_force, circulatory_radius;
    std::vector<aero::detail::InitialRate> rates;
    std::vector<structure::Rational> flow_residual, flow_radius;
    aero::detail::P1Usage usage;
};
// Right derivative at t=0 from a prescribed equilibrium. No age-window
// retirement, change of convection policy or first-step error claim.
[[nodiscard]] numeric::Result<MaterialStart>
initialize_material(const TransientModel&, const Equilibrium&,
                    std::span<const structure::PgPatchIncrement>,
                    std::span<const structure::PgInitialPoint>, structure::PgChartInput external,
                    aero::Position wind_rate, const Limits&, const InitialLimits&,
                    const std::stop_token& stop = {}) noexcept;
// Induced velocities are recomputed on the inherited geometry.
[[nodiscard]] numeric::Result<MaterialStart>
initialize_free_material(const TransientModel&, const FreeEquilibrium&,
                         std::span<const structure::PgPatchIncrement>,
                         std::span<const structure::PgInitialPoint>,
                         structure::PgChartInput external, aero::Position wind_rate, const Limits&,
                         const InitialLimits&, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
