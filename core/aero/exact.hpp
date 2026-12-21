#pragma once

#include "numeric/precision.hpp"

#include <boost/multiprecision/cpp_int.hpp>

#include <bit>
#include <cstdint>
#include <limits>

namespace uvlas::aero::detail {
// Coordinates are integers on the 2^-2148 grid. A product of two such
// coordinates and the sum of up to 2^64 products fit within 6413 bits.
using Integer = boost::multiprecision::number<boost::multiprecision::cpp_int_backend<
    8192, 8192, boost::multiprecision::signed_magnitude, boost::multiprecision::checked, void>>;
inline Integer decode(double value) {
    static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);
    const auto bits = std::bit_cast<std::uint64_t>(value);
    const auto exponent = static_cast<unsigned>((bits >> 52) & 2047);
    const auto leading = std::uint64_t{1} << 52;
    Integer magnitude = (bits & (leading - 1)) | (exponent == 0 ? 0 : leading);
    magnitude <<= (exponent == 0 ? 1074u : 1073u + exponent);
    return bits >> 63 ? -magnitude : magnitude;
}
inline Integer exact(numeric::WordPair value) {
    return decode(value.hi) + decode(value.lo);
}
} // namespace uvlas::aero::detail
