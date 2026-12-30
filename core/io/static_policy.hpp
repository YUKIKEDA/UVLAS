#pragma once
#include "coupled/static_newton.hpp"
#include "io/static_numerics.hpp"

namespace uvlas::io {
// Bind the already validated case values to one caller's admission limits.
// No resource budget is inferred from a numerical tolerance.
[[nodiscard]] numeric::Result<coupled::j1::NewtonLimits>
apply_static_policy(const StaticNumerics&, coupled::j1::NewtonLimits) noexcept;
// Exact FD-10 scales, after SI conversion. The transport equation has a
// zero right-hand side, so the relative term grants no absolute allowance.
[[nodiscard]] numeric::Result<coupled::j1::TransportCriteria>
transport_criteria(const StaticNumerics&) noexcept;
} // namespace uvlas::io
