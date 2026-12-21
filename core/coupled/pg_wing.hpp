#pragma once
#include "aero/wing.hpp"
#include "coupled/pg_transfer.hpp"

namespace uvlas::coupled::transfer {
using structure::PgTriple;
using structure::Rational;
// Absolute component bounds for the quantities supplied to the discrete
// wing. Tangents use a dimensionless station parameter. No solver error
// or aerodynamic sensitivity is folded into these input errors.
struct Widths {
    Rational metres, speed, tangent, coefficient;
};
struct Motion {
    Key key;
    std::span<const PgTriple> q, v;
    aero::UnitId unit;
};
struct Prepared {
    Key key;
    aero::Contact::Owner contact;
    aero::Kinematics::Owner kinematics;
    std::vector<aero::detail::Station> stations;
    Widths error;
};
// The connectivity supplies IDs, reference map version and the prescribed
// wake. Both coordinates of each bound point are rebuilt from PG rows.
// One ordered site per bound point, one per bound face. No aliases.
[[nodiscard]] numeric::Result<Prepared> prepare(Patch, Motion, aero::TopologyInput, Widths,
                                                aero::ContactLimits, std::uint64_t actions,
                                                const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::transfer
