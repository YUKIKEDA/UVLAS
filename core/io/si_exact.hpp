#pragma once
#include "numeric/failure.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <array>
#include <cstdint>

namespace uvlas::io {
using Rational = boost::multiprecision::cpp_rational;

using Dimension = std::array<std::int16_t, 4>;
struct SiRequirement {
    Dimension dimension;
    Rational scale, absolute, relative;
};

// Compare the upper bound on SI error against the smallest allowed width
// over the entire enclosure. Input rationals have already been materialized.
[[nodiscard]] numeric::Result<void> check_si_error(Dimension dimension, const Rational& lower,
                                                   const Rational& upper,
                                                   const Rational& error_upper,
                                                   const SiRequirement& request,
                                                   std::uint64_t integer_bits) noexcept;

struct ScaledCenter {
    double high;
    double low;
    std::int64_t exponent;
};

// Zero-width conversion of an already materialized, reduced SI value. Never
// infer rationality from a floating-point approximation of an angular factor.
[[nodiscard]] numeric::Result<ScaledCenter> exact_center(const Rational& si,
                                                         std::uint64_t integer_bits) noexcept;
} // namespace uvlas::io
