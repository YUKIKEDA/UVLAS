#pragma once
#include "aero/topology.hpp"

#include <optional>

namespace uvlas::aero::detail {
// Internal arithmetic stage only. The caller is responsible for admissibility
// (incidence and local geometry packet).
enum class P1Precision { Binary64, TwoWord };
struct P1Accuracy {
    P1Precision precision;
    double basis_width, derivative_width;
};
struct P1Triangle {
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
// Each entry bounds the dimensionless difference between the two discrete
// formulas, including their roundoff. Not an integral error certificate.
struct QuadratureDifference {
    std::array<double, 3> basis;
    std::array<std::array<double, 13>, 3> jacobian;
};
enum class P1Branch { Analytic, Gauss12 };
struct P1Result {
    P1Triangle source;
    P1Accuracy request;
    P1Branch branch;
    std::optional<QuadratureDifference> difference;
    std::array<std::array<P1Enclosure, 3>, 3> basis;
    // [basis][component][query xyz, vertices xyz, radius]
    std::array<std::array<std::array<P1Enclosure, 13>, 3>, 3> jacobian;
};
[[nodiscard]] numeric::Result<P1Result> finite_core(const P1Triangle&, P1Accuracy,
                                                    std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
