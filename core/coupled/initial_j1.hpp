#pragma once
#include "coupled/startup.hpp"
#include "coupled/transient_j1.hpp"

namespace uvlas::coupled::j1 {
struct InitialForcing {
    structure::shell::PlateEndpoint structure; // free r,u and Cartesian external load
    aero::Position wind, wind_rate;
};
struct InitialScales {
    double force, flow_rate, acceleration, flow, length, velocity;
};
struct InitialLimits {
    TransientLimits transient;
    StartupLimits linear;
    InitialScales scales;
    // Logical caps per stage (coupling assembly, mass, exact recovery).
    structure::PgTraceLimits work;
};
struct InitialSolution {
    TransientParent::Owner parent;
    structure::shell::PlateStart plate;
    structure::PgValues total_force;
    std::vector<structure::Rational> flow_residual, flow_radius; // unnormalized differentiated rows
    aero::detail::P1Usage usage;
};
// Empty compatible wake, zero bound circulation. Recover acceleration
// from the original balance at the retained rate before creating any
// time stencil. Nonzero wind normal to a stationary plate is not repaired.
[[nodiscard]] numeric::Result<InitialSolution>
initialize_empty(const TransientModel&, const InitialForcing&, const InitialLimits&,
                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
