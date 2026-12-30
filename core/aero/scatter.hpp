#pragma once

#include "aero/induction.hpp"

namespace uvlas::aero::detail {
using StrengthId = Id<struct StrengthTag>;
struct SignedStrength {
    StrengthId id;
    int sign;
    auto operator<=>(const SignedStrength&) const = default;
};
struct WakeColumns {
    SignedStrength left, right;
};
struct BoundColumn {
    SignedStrength column;
};
struct ConstantWakeColumn {
    SignedStrength column;
};
struct FaceTrace {
    FaceId face;
    std::variant<std::array<SignedStrength, 3>, WakeColumns, BoundColumn, ConstantWakeColumn>
        columns;
};
struct ComplexWords {
    numeric::WordPair real, imag;
};
struct Strength {
    StrengthId id;
    ComplexWords value, direction;
};
struct Motion {
    PointId point;
    Position direction;
};
struct FixedRadius {};
struct MappedStation {
    FaceId face;
    std::uint64_t probe_steps;
};
struct ScatterInput {
    Contact::Owner snapshot;
    QueryId id;
    Source source;
    numeric::WordPair radius;
    std::span<const FaceTrace> faces;
    std::span<const Strength> strengths;
    std::span<const Motion> motions;        // one per canonical point
    std::optional<Position> free_direction; // independent FreePoint only
    std::variant<FixedRadius, numeric::WordPair> radius_direction;
    std::array<ComplexWords, 3> dual;
    std::optional<EdgeId> load_midpoint{};
    std::optional<MappedStation> station{};
};
struct ScatterAccuracy {
    P1Accuracy local;
    // Absolute full widths in each output's SI units, per real or imaginary component.
    double velocity, jvp, point_dual, strength_dual, radius_dual;
};
struct ComplexEnclosure {
    P1Enclosure real, imag;
};
struct PointDual {
    PointId id;
    std::array<P1Enclosure, 3> gradient;
};
struct StrengthDual {
    StrengthId id;
    ComplexEnclosure gradient;
};
struct FacetReport {
    FacetId id;
    P1Branch branch;
    std::array<bool, 3> cancelled;
    std::array<bool, 3> midpoint_excluded;
    std::optional<QuadratureDifference> difference;
};
struct ScatterResult {
    std::array<ComplexEnclosure, 3> velocity, jvp;
    std::vector<PointDual> points;
    std::vector<StrengthDual> strengths;
    std::optional<std::array<P1Enclosure, 3>> free_gradient;
    P1Enclosure radius_gradient; // partial derivative even if held fixed
    std::vector<FacetReport> facets;
    P1Usage usage{};
};
// The three real Cartesian unit duals replace input.dual. Only one
// forward pass, facet report and local-kernel charge are produced.
struct AxisDual {
    std::vector<PointDual> points;
    std::vector<StrengthDual> strengths;
    std::optional<std::array<P1Enclosure, 3>> free_gradient;
    P1Enclosure radius_gradient;
};
struct ScatterAxes {
    std::array<ComplexEnclosure, 3> velocity, jvp;
    std::array<AxisDual, 3> dual;
    std::vector<FacetReport> facets;
    P1Usage usage{};
};
[[nodiscard]] numeric::Result<ScatterAxes> scatter_p1_axes(const ScatterInput&, ScatterAccuracy,
                                                           const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<P1Cost> plan_scatter_induction(const ScatterInput&,
                                                             const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<ScatterResult> scatter_p1(const ScatterInput&, ScatterAccuracy,
                                                        const std::stop_token& = {}) noexcept;
} // namespace uvlas::aero::detail
