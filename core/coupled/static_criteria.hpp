#pragma once
#include "coupled/static_newton.hpp"

namespace uvlas::coupled::j1::detail {
// Checked inside solve. All final comparisons are rational. Binary64
// projections are only for the iterative solver and diagnostics.
structure::Rational allowance(const State&, std::size_t i, const NewtonLimits&);
bool balanced(const State&, const NewtonLimits&);
numeric::KrylovVector scales(const State&, const NewtonLimits&);
bool transport_balanced(const AgeBalance&, const TransportCriteria&);
structure::Rational transport_search_limit(const TransportCriteria&, std::size_t axis,
                                           const NewtonLimits&);
structure::Rational correction(const numeric::Correction&, const NewtonLimits&,
                               std::size_t plate_entries, const structure::PgTriple& wake_position);
structure::Rational observation(const State&, const State&, const NewtonLimits&);
} // namespace uvlas::coupled::j1::detail
