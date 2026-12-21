#pragma once
#include "aero/contact.hpp"
#include "aero/p1_work.hpp"

#include <optional>

namespace uvlas::aero::detail {
// Local evaluation on one immutable, contact-checked snapshot.
enum class P1Precision { Binary64, TwoWord };
struct P1Accuracy {
    P1Precision precision;
    double basis_width, derivative_width;
    std::optional<P1Limits> budget{};
};
using QueryId = Id<struct QueryTag>;
struct FreePoint {
    Position coordinates;
};
struct SourceVertex {
    PointId id;
};
struct SourceEdge {
    EdgeId id;
    numeric::WordPair t;
}; // canonical direction
struct SourceFace {
    FacetId id;
    numeric::WordPair u, v;
};
using Source = std::variant<FreePoint, SourceVertex, SourceEdge, SourceFace>;
using Support = std::variant<std::monostate, PointId, EdgeId, FacetId>;
struct P1Query {
    Contact::Owner snapshot;
    QueryId id;
    Source source;
    FacetId target;
    numeric::WordPair radius;
};
enum class Incidence { Detached, Verified };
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
enum class P1Branch { Analytic, Gauss12, Contour };
struct P1Result {
    P1Query source;
    Support support;
    Incidence incidence;
    P1Accuracy request;
    P1Branch branch;
    std::optional<QuadratureDifference> difference;
    std::array<std::array<P1Enclosure, 3>, 3> basis;
    // [basis][component][query xyz, vertices xyz, radius]
    std::array<std::array<std::array<P1Enclosure, 13>, 3>, 3> jacobian;
    P1Usage usage{};
};
[[nodiscard]] numeric::Result<P1Result> evaluate_p1(const P1Query&, P1Accuracy,
                                                    std::stop_token = {}) noexcept;
} // namespace uvlas::aero::detail
