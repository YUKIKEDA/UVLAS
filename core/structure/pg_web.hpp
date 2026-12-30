#pragma once

#include "structure/pg_reference.hpp"

namespace uvlas::structure {
// A vertical member in the skin reference frame. Its centre plane follows
// the projected segment from first to last (skin chart coordinates) and
// the frame's third axis. Thickness in metres is normal to that plane.
struct PgWebSegment {
    PgPoint first, last;
    Rational thickness;
};
enum class PgWebLocation { Outside, Boundary, Interior };
struct PgWebPosition {
    PgGeometry underside; // actual lower skin, including g for all radicals below
    // Skin midsurface along the nominal segment. In local metres the
    // horizontal coordinates are origin + u * tangent, z = sum(z_i u^i).
    std::array<Rational, 2> origin, tangent;
    PgTriple z;
    // Actual projected point = origin + along*tangent + across*rot90(tangent).
    // depth is measured down from z(along), in metres. Neither a nominal
    // depth nor a centreline substitutes for the finite contact patch.
    PgRadical along, across, depth;
    PgRadical projected_jacobian, squared_area; // m^2 and m^4 per (s,t)
    // Conservative range for the whole part of this triangle inside
    // the footprint. No assertion of nonempty intersection.
    Rational minimum_depth, maximum_depth;
    PgWebLocation location;
};
// Local reference correspondence only; does not integrate a trimmed
// member, constrain a finite number of samples or authorize a joint.
[[nodiscard]] numeric::Result<PgWebPosition>
pg_web_position(const PgRank&, const PgFrame&, const PgVolumeTriangle&, const PgVolumeLocation&,
                const PgWebSegment&, PgReferenceLimits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure
