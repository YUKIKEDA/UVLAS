#pragma once
#include "aero/topology.hpp"

namespace uvlas::aero::detail {
// Internal arithmetic stage only. The caller is responsible for admissibility
// (incidence, local geometry packet and near/far classification).
enum class P1Precision { Binary64, TwoWord };
struct P1Accuracy {
    P1Precision precision;
    double basis_width, derivative_width;
};
struct NearTriangle {
    Position query;
    std::array<Position, 3> vertices;
    numeric::WordPair radius;
};
// True value in 2^exponent * (hi + lo +/- radius), including conversion.
struct P1Enclosure {
    numeric::WordPair center;
    double radius;
    int exponent;
};
struct NearResult {
    NearTriangle source;
    P1Accuracy request;
    std::array<std::array<P1Enclosure, 3>, 3> basis;
    // [basis][component][query xyz, vertices xyz, radius]
    std::array<std::array<std::array<P1Enclosure, 13>, 3>, 3> jacobian;
};
[[nodiscard]] numeric::Result<NearResult> finite_core_near(const NearTriangle&, P1Accuracy,
                                                           std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
