#pragma once

namespace uvlas::aero::detail::p1 {
// enclose() normalizes the endpoint mantissa and stores e + mantissa_bits.
inline constexpr int mantissa_bits = 256;
inline constexpr int exponent_limit = 1000000;
constexpr bool packed_exponent(int e) noexcept {
    return e >= mantissa_bits - exponent_limit && e <= mantissa_bits + exponent_limit;
}
} // namespace uvlas::aero::detail::p1
