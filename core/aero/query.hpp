#pragma once

#include "aero/exact.hpp"
#include "aero/induction.hpp"

namespace uvlas::aero::detail::p1 {
using Raw = std::array<Integer, 3>;
struct MaterialWeight {
    PointId point;
    Integer weight; // units of 2^-1074
};
struct MaterialMap {
    std::array<MaterialWeight, 3> terms{};
    std::size_t count{};
};
struct Resolved {
    MaterialMap map;
    Raw point;
    std::array<Raw, 3> vertices;
    Integer radius;
    Support support;
    bool belongs;
};
// For internal use by evaluate_p1. Only support membership is known here.
// Exact closed-triangle contact must still agree before assigning incidence.
Resolved resolve(const P1Query&, std::stop_token);
// Internal assembly stages. Exclusions only apply to exact cancelling
// pairs selected by the shared trace assembly.
using Exclusions = std::array<bool, 3>;
P1Branch classify(const Resolved&);
numeric::Result<P1Result> evaluate_terms(const P1Query&, P1Accuracy, Exclusions,
                                         std::stop_token) noexcept;
} // namespace uvlas::aero::detail::p1
