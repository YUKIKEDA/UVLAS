#pragma once
#include "coupled/pg_wing.hpp"
#include "structure/pg_plate_action.hpp"

namespace uvlas::coupled::j1 {
struct Conditions {
    transfer::Key key;
    unsigned chordwise, spanwise;
    structure::Rational step;
    structure::PgTriple transport;
    aero::Position wind, origin;
    numeric::WordPair core_radius;
    double density;
};
struct Limits {
    structure::shell::PlateLimits plate;
    structure::PgReferenceLimits reference;
    std::uint64_t bytes, actions; // per stage, excluding the plate and wing solvers
    transfer::Widths conversion;
    aero::ContactLimits contact;
    aero::detail::WingLimits wing;
};
struct Candidate {
    transfer::Key key;
    structure::shell::PlateAction structure_action;
    aero::detail::WingSolution wing;
    transfer::Widths conversion;
    structure::PgValues residual, applied_width;
    structure::PgDual dual;
    structure::PgValues free_width;
};
// Rectangular flat patch, span along +s, chord along -t, one prescribed
// age interval. Widths enclose the algebraic load at the discrete wing
// input, not propagated geometry, quadrature or nonlinear solution error.
[[nodiscard]] numeric::Result<Candidate> evaluate(const structure::shell::PlateTrial&,
                                                  structure::PgChartInput, const Conditions&,
                                                  const Limits&,
                                                  const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::coupled::j1
