#pragma once
#include "coupled/inherited_flow.hpp"
#include "coupled/initial_j1.hpp"

namespace uvlas::coupled::j1 {
// Instantaneous fixed-age IVP. No growing material parent and no
// qualification of the truncation error of the first time step.
struct FixedStart {
    InheritedFlow inherited;
    structure::shell::PlateStart plate;
    structure::PgValues total_force, circulatory_radius;
    std::vector<aero::detail::InitialRate> rates;
    std::vector<structure::Rational> flow_residual, flow_radius;
    aero::detail::P1Usage usage;
};
[[nodiscard]] numeric::Result<FixedStart>
initialize_fixed(const TransientModel&, const Equilibrium&,
                 std::span<const structure::PgPatchIncrement>,
                 std::span<const structure::PgInitialPoint>, structure::PgChartInput external,
                 aero::Position wind_rate, const Limits&, const InitialLimits&,
                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
