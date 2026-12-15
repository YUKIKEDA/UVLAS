#pragma once

#include "pg_rank_storage.hpp"
#include "pg_reference_projection.hpp"

#include <cmath>

namespace uvlas::structure::detail {

/// Round an exact coefficient once, without materializing a rational for
/// each bisection point. Wider values keep the full exponent-range search.
[[nodiscard]] inline double pg_flat_round_word(ReferenceArithmetic& arithmetic,
                                               const ExactRational& value) {
    const auto width = std::max(value.numerator_bits(), value.denominator_bits());
    // The leading exponent is either the bit-count difference or one less.
    // Use the general search at both ends of the binary64 range. Aligning
    // either integer to 53 bits needs at most 53 extra bits, plus a carry.
    using Word = RankInteger<16384>;
    constexpr auto capacity = std::numeric_limits<Word>::digits;
    if (value.sign() == 0 || width > capacity - 54 ||
        value.numerator_bits() > value.denominator_bits() + 1022 ||
        value.denominator_bits() > value.numerator_bits() + 1021 ||
        width > arithmetic.leaf_limits.maximum_value_bits ||
        width + 54 > arithmetic.leaf_limits.maximum_work_bits) {
        const PgProjectionComparator exact{arithmetic, {}, 0};
        return pg_round_word(exact, value);
    }
    // Two copies, sign, four alignment steps, quotient and remainder,
    // doubling, two comparisons, parity, increment, conversion and scaling.
    arithmetic.charge(16);
    auto [n, d] = rank_fraction<Word>(value);
    if (n < 0)
        n = -n;
    int exponent =
        static_cast<int>(value.numerator_bits()) - static_cast<int>(value.denominator_bits()) - 52;
    if (exponent < 0)
        n <<= static_cast<unsigned>(-exponent);
    else
        d <<= static_cast<unsigned>(exponent);
    if (n < (d << 52)) {
        n <<= 1;
        --exponent;
    }
    Word quotient, remainder;
    boost::multiprecision::divide_qr(n, d, quotient, remainder);
    remainder <<= 1;
    if (remainder > d || (remainder == d && boost::multiprecision::bit_test(quotient, 0)))
        ++quotient;
    // 2^53 after a carry is also exactly representable.
    const double magnitude = std::ldexp(quotient.convert_to<double>(), exponent);
    return value.sign() < 0 ? -magnitude : magnitude;
}

} // namespace uvlas::structure::detail
