#pragma once
#include "coupled/mapping_radii.hpp"
#include "coupled/pg_motion.hpp"

namespace uvlas::coupled::j1::mapping {
// Owned PG packing data from the very same discrete motion. Append
// material points after the surface points before calling propagate.
struct MeasuredWing {
    MovingWing motion;
    std::vector<Field> points, surface_velocity;
    std::vector<Station> stations;
};
// Same inputs as moving_wing. The field payload has its own byte cap
// (limits.bytes); evaluations share the mapping action budget.
[[nodiscard]] numeric::Result<MeasuredWing> measured_wing(const structure::PgGlobalPatch&,
                                                          PlateGrid, transfer::Motion state,
                                                          transfer::Motion direction,
                                                          const MappingLimits&,
                                                          const std::stop_token& = {}) noexcept;
} // namespace uvlas::coupled::j1::mapping
