#pragma once
#include "aero/unsteady_tangent.hpp"
#include "coupled/pg_wing.hpp"
#include "structure/pg_chart.hpp"

namespace uvlas::coupled::j1 {
struct PlateGrid {
    transfer::Key key;
    unsigned chordwise, spanwise;
};
struct MappingLimits {
    structure::PgReferenceLimits reference;
    // Separate mesh and PG sample byte caps. Actions bound mapping and
    // velocity replay. Geometry and reference evaluation have own limits.
    std::uint64_t bytes, actions;
    transfer::Widths conversion;
    aero::ContactLimits contact;
};
// Fixed material rows. No wake points in this map. Pass an empty delta J
// to the endpoint tangent. All nodal velocity variation comes from dofs.
struct MovingWing {
    transfer::Prepared value;
    std::vector<aero::detail::BoundMotion> bound;
    std::vector<aero::detail::DofMotion> dofs;
    std::vector<aero::detail::Station> stations;
    transfer::Widths direction_error;
};
// Rectangular single-layer plate, midplane zeta=0, chord -t and span +s.
// Both motions use full physical Cartesian PG coefficients in SI.
[[nodiscard]] numeric::Result<MovingWing> moving_wing(const structure::PgGlobalPatch&, PlateGrid,
                                                      transfer::Motion state,
                                                      transfer::Motion direction,
                                                      const MappingLimits&,
                                                      const std::stop_token& stop = {}) noexcept;

struct PlateForces {
    structure::PgValues force, width;
};
struct MovingForces {
    transfer::Key key;
    PlateForces value, derivative;
};
// Read back the endpoint's vertex transpose in Cartesian coefficient
// order. Widths include rounding the map coefficients, excluding changes
// to the aerodynamic solution from rounding its inputs.
[[nodiscard]] numeric::Result<PlateForces> plate_forces(const MovingWing&,
                                                        const aero::detail::UnsteadySolution&,
                                                        std::uint64_t actions,
                                                        const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<MovingForces> plate_forces(const MovingWing&,
                                                         const aero::detail::UnsteadyTangent&,
                                                         std::uint64_t actions,
                                                         const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
