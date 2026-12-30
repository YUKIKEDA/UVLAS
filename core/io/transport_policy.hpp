#pragma once

#include "aero/wake.hpp"
#include "io/static_policy.hpp"

#include <cmath>

namespace uvlas::io {
namespace transport_detail {
inline double lower(const Rational& q) {
    if (q == 0)
        return 0.;
    double d = q.convert_to<double>();
    if (!std::isfinite(d))
        throw numeric::Code::PrecisionUnresolved;
    if (Rational(d) > q)
        d = std::nextafter(d, 0.);
    if (d <= 0)
        throw numeric::Code::PrecisionUnresolved;
    return d;
}
} // namespace transport_detail

// FD-10 specifies a velocity residual even for the first update. Multiply
// by exact h before rounding the trapezoidal position bound down.
[[nodiscard]] inline numeric::Result<aero::detail::TransportAllowance>
material_transport(const StaticNumerics& policy, const Rational& step) noexcept try {
    if (step <= 0)
        throw numeric::Code::InvalidInput;
    const auto criteria = transport_criteria(policy);
    if (!criteria)
        return std::unexpected(criteria.error());
    aero::detail::TransportAllowance result{};
    for (unsigned k = 0; k < 3; ++k) {
        result.trapezoid[k] = transport_detail::lower(step * criteria->tolerance[k]);
        result.bdf2[k] = transport_detail::lower(criteria->tolerance[k]);
    }
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "j1.transport.step"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "j1.transport.step"));
} catch (...) {
    return std::unexpected(
        numeric::Failure(numeric::Code::PrecisionUnresolved, "j1.transport.step"));
}
} // namespace uvlas::io
