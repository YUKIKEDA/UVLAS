#pragma once

#include "structure/pg_web.hpp"

namespace uvlas::structure {
struct PgVerticalMember {
    std::uint64_t id;
    PgWebSegment segment;
};
struct PgMemberColumn {
    std::uint64_t id;
    PgWebLocation location;
    // Integral of 1,d,d^2 from the actual underside along the negative
    // local third axis, times the horizontal Jacobian per ds dt, in
    // m^3, m^4 and m^5. Empty outside or where the other member owns it.
    std::optional<std::array<PgRadical, 3>> moments;
};
struct PgWebTrim {
    PgGeometry underside; // position and common radical sqrt(g)
    PgVector bottom;
    PgRadical projected_jacobian;
    PgMemberColumn first;
    std::optional<PgMemberColumn> second;
    PgRadical shared_volume; // already counted once in the named owner
};
// One or two members extruded by the same positive vertical depth.
// A common footprint requires the continuous member's id, independent
// of input order. Returns local measures for lateral integration.
[[nodiscard]] numeric::Result<PgWebTrim>
pg_trim_web(const PgRank&, const PgFrame&, const PgVolumeTriangle&, const PgVolumeLocation&,
            std::span<const PgVerticalMember>, const Rational& depth,
            std::optional<std::uint64_t> continuous, PgReferenceLimits,
            const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure
