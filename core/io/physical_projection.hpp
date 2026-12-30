#pragma once

#include "io/si_value.hpp"
#include "io/transport_policy.hpp"

#include <cmath>

namespace uvlas::io::projection_detail {
// Projection into a binary64 consumer has its own SI check even if the
// original quantity was admitted as a scaled two-word value.
inline double binary64(const ConvertedQuantity& q, ExactLimits each, bool tolerance = false,
                       const Rational* expected = nullptr) {
    auto value = [&](const SiRecipe& recipe) {
        auto result = recipe.materialize(each);
        if (!result)
            throw result.error();
        return std::move(*result);
    };
    const auto x = value(q.original);
    if (expected && *expected != x)
        throw numeric::Code::StaleGeneration;
    if (tolerance && x <= 0)
        throw numeric::Code::InvalidInput;
    const auto d = tolerance ? transport_detail::lower(x) : x.convert_to<double>();
    if (!std::isfinite(d) || (x != 0 && d == 0))
        throw numeric::Code::PrecisionUnresolved;
    const auto dimension = q.original.dimension();
    auto ok = check_si_error(dimension, x, x, abs(x - Rational(d)),
                             {dimension, value(q.scale), value(q.absolute), value(q.relative)},
                             each.bits);
    if (!ok)
        throw ok.error();
    return d;
}
} // namespace uvlas::io::projection_detail
