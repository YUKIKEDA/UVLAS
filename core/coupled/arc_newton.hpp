#pragma once
#include "coupled/static_newton.hpp"

namespace uvlas::coupled::j1 {
struct ArcSample {
    structure::Rational speed, residual;
};
struct ArcResult {
    FreeEquilibrium corrected;
    std::vector<ArcSample> path;
};
namespace detail {
using structure::Rational;
// The last row and its residual use one fixed, unnormalized tangent.
// The squared norm is used for the final exact physical check.
struct ArcEquation {
    virtual ~ArcEquation() = default;
    virtual numeric::Result<aero::Position> wind(const Rational&) const noexcept = 0;
    virtual numeric::Result<Rational> offset(structure::PgChartInput, std::span<const AgePoint>,
                                             const Rational&,
                                             const std::stop_token&) const noexcept = 0;
    virtual numeric::Result<Rational> action(std::span<const double>, std::span<const double>,
                                             const Rational&,
                                             const std::stop_token&) const noexcept = 0;
};
struct ArcSettings {
    const ArcEquation& plane;
    Rational start, minimum, maximum, speed_scale, norm_squared, tolerance;
};
[[nodiscard]] numeric::Result<ArcResult>
correct_arc(const structure::shell::PlateTrial&, structure::PgChartInput, const Conditions&,
            std::span<const AgePoint>, const TransportCriteria&, const NewtonLimits&,
            const ArcSettings&, const std::stop_token&, numeric::ExecutionBudget*) noexcept;
} // namespace detail
} // namespace uvlas::coupled::j1
