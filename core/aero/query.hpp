#pragma once

#include "aero/exact.hpp"
#include "aero/induction.hpp"

namespace uvlas::aero::detail::p1 {
using Raw = std::array<Integer, 3>;
struct Resolved {
    Raw point;
    std::array<Raw, 3> vertices;
    Integer radius;
    Support support;
    bool belongs;
};
// For internal use by evaluate_p1. Only support membership is known here.
// Exact closed-triangle contact must still agree before assigning incidence.
Resolved resolve(const P1Query&, std::stop_token);
} // namespace uvlas::aero::detail::p1
