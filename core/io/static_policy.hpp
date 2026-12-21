#pragma once
#include "coupled/static_newton.hpp"
#include "io/static_numerics.hpp"

namespace uvlas::io {
// Bind the already validated case values to one caller's admission limits.
// No resource budget is inferred from a numerical tolerance.
[[nodiscard]] numeric::Result<coupled::j1::NewtonLimits>
apply_static_policy(const StaticNumerics&, coupled::j1::NewtonLimits) noexcept;
} // namespace uvlas::io
