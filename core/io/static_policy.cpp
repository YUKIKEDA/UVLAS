#include "io/static_policy.hpp"

#include <algorithm>
#include <cmath>

namespace uvlas::io {
namespace {
using numeric::Code;
double lower(const Rational& x) {
    double value = x.convert_to<double>();
    if (!std::isfinite(value))
        throw Code::PrecisionUnresolved;
    if (Rational(value) > x)
        value = std::nextafter(value, 0.);
    if (value <= 0)
        throw Code::PrecisionUnresolved;
    return value;
}
} // namespace
numeric::Result<coupled::j1::NewtonLimits>
apply_static_policy(const StaticNumerics& policy, coupled::j1::NewtonLimits limits) noexcept try {
    if (limits.criteria || !policy.maximum_iterations || !policy.maximum_line_searches ||
        policy.minimum_step <= 0 || policy.minimum_step > 1 || policy.absolute < 0 ||
        policy.relative < 0 || policy.correction < 0 || policy.quadrature_absolute < 0 ||
        policy.quadrature_relative < 0 || !policy.primary.surface_degree ||
        !policy.primary.thickness_points ||
        policy.independent.surface_degree <= policy.primary.surface_degree ||
        policy.independent.thickness_points <= policy.primary.thickness_points ||
        limits.minimum_step < 0 || limits.minimum_step > 1)
        throw Code::InvalidInput;
    const auto& s = policy.scales;
    if (!s.aero || s.aero->aero_residual <= 0)
        throw Code::InvalidInput;
    for (unsigned k = 0; k < 3; ++k)
        if (s.force_balance[k] <= 0 || s.shell_position[k] <= 0)
            throw Code::InvalidInput;
    if (!limits.iterations || !limits.line_trials)
        throw Code::ResourceExceeded;
    limits.iterations = std::min({limits.iterations, policy.maximum_iterations, 30U});
    limits.line_trials = std::min({limits.line_trials, policy.maximum_line_searches, 12U});
    limits.minimum_step = std::max(limits.minimum_step, policy.minimum_step);
    auto& splits = limits.tangent.value.plate.determinant_splits;
    splits = std::min(splits, policy.maximum_subdivisions);
    limits.primary = policy.primary;
    limits.independent = policy.independent;
    // PlateIntegration certifies zero quadrature error. Exact zero budgets
    // are therefore admissible. Assembly projection is enclosed separately.
    limits.criteria =
        coupled::j1::NewtonCriteria{s.force_balance, s.shell_position,  policy.absolute,
                                    policy.relative, policy.correction, s.aero->aero_residual};
    auto& aero = limits.tangent.value.wing.velocity_scale;
    if (!std::isfinite(aero) || aero <= 0)
        throw Code::InvalidInput;
    if (s.aero->aero_residual < Rational(aero))
        aero = lower(s.aero->aero_residual);
    return limits;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "j1.policy"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "j1.policy"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "j1.policy"));
}
numeric::Result<coupled::j1::TransportCriteria>
transport_criteria(const StaticNumerics& policy) noexcept try {
    const auto& aero = policy.scales.aero;
    if (!aero || policy.absolute < 0 || policy.relative < 0)
        throw Code::InvalidInput;
    const auto fraction = std::min(policy.absolute, Rational(1, 10000000000LL));
    coupled::j1::TransportCriteria result{aero->transport_residual, {}, aero->wake_position};
    for (unsigned k = 0; k < 3; ++k) {
        if (result.scale[k] <= 0 || result.wake_position[k] <= 0)
            throw Code::InvalidInput;
        result.tolerance[k] = fraction * result.scale[k];
    }
    return result;
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "j1.transport.policy"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "j1.transport.policy"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::PrecisionUnresolved, "j1.transport.policy"));
}
} // namespace uvlas::io
