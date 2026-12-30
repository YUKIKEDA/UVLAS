#include "io/si_exact.hpp"

#include <bit>
#include <cstddef>
#include <limits>

namespace uvlas::io {
namespace {
using cpp_int = numeric::ExactInteger;
using boost::multiprecision::msb;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(double) == 8);

bool has_storage(const Rational& value) noexcept {
    const auto& raw = value.backend();
    return raw.num().size() != 0 && raw.denom().size() != 0 && !raw.denom().sign() &&
           raw.denom().limbs()[raw.denom().size() - 1U] != 0;
}

std::size_t leading_bit(const auto& storage) noexcept {
    const auto count = storage.size();
    return (count - 1U) * sizeof(*storage.limbs()) * 8U +
           static_cast<std::size_t>(std::bit_width(storage.limbs()[count - 1U])) - 1U;
}

// Encode an exact signed integer times 2^-shift, including subnormals.
// The caller has already checked the significand and exponent ranges.
double encode(const cpp_int& magnitude, std::size_t shift, bool negative) {
    if (magnitude == 0)
        return 0.0;
    const auto top = msb(magnitude);
    const auto sign = static_cast<std::uint64_t>(negative) << 63;
    if (shift > top + 1022U) {
        return std::bit_cast<double>(sign |
                                     (magnitude << (1074U - shift)).convert_to<std::uint64_t>());
    }
    const auto exponent = static_cast<std::uint64_t>(top + 1023U - shift);
    const auto word = magnitude.convert_to<std::uint64_t>() << (52U - top);
    return std::bit_cast<double>(sign | (exponent << 52) | (word & ((1ULL << 52) - 1)));
}
} // namespace

numeric::Result<void> check_si_error(Dimension dimension, const Rational& lower,
                                     const Rational& upper, const Rational& error_upper,
                                     const SiRequirement& request,
                                     std::uint64_t integer_bits) noexcept try {
    using numeric::Code;
    using numeric::Failure;
    // Products have at most 2b bits per component. Addition needs 4b+1
    // and the comparison with the supplied error bound needs at most 5b+1.
    for (const auto* value :
         {&lower, &upper, &error_upper, &request.scale, &request.absolute, &request.relative}) {
        if (!has_storage(*value))
            return std::unexpected(Failure(Code::InvalidInput, "si.error"));
        const auto& raw = value->backend();
        if (integer_bits < 6 || leading_bit(raw.denom()) >= (integer_bits - 1) / 5 ||
            (*value != 0 && leading_bit(raw.num()) >= (integer_bits - 1) / 5))
            return std::unexpected(Failure(Code::ResourceExceeded, "si.error"));
    }
    if (dimension != request.dimension || lower > upper || error_upper < 0 || request.scale <= 0 ||
        request.absolute < 0 || request.relative < 0)
        return std::unexpected(Failure(Code::InvalidInput, "si.error"));
    const Rational smallest = lower > 0 ? lower : upper < 0 ? Rational(-upper) : Rational(0);
    if (error_upper > request.absolute * request.scale + request.relative * smallest)
        return std::unexpected(Failure(Code::PrecisionUnresolved, "si.error"));
    return {};
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "si.error"));
}

numeric::Result<ScaledCenter> exact_center(const Rational& si,
                                           std::uint64_t integer_bits) noexcept {
    const auto resource_exceeded = numeric::Failure{numeric::Code::ResourceExceeded, "si.exact"};
    const auto precision_unresolved =
        numeric::Failure{numeric::Code::PrecisionUnresolved, "si.exact"};
    try {
        if (!has_storage(si))
            return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "si.exact"));
        if (integer_bits == 0)
            return std::unexpected(resource_exceeded);
        if (si == 0)
            return ScaledCenter{};
        const auto& raw = si.backend();
        const auto top = leading_bit(raw.num());
        const auto power = leading_bit(raw.denom());
        if (top >= integer_bits || power >= integer_bits || top > INT64_MAX || power > INT64_MAX)
            return std::unexpected(resource_exceeded);
        if (boost::multiprecision::lsb(denominator(si)) != power)
            return std::unexpected(precision_unresolved);
        const auto exponent = static_cast<std::int64_t>(top) - static_cast<std::int64_t>(power);
        const bool negative = si < 0;
        const cpp_int n = abs(numerator(si));
        if (top <= 52U)
            return ScaledCenter{encode(n, top, negative), 0, exponent};
        const auto drop = top - 52U;
        cpp_int high = n >> drop;
        cpp_int remainder = n - (high << drop);
        const cpp_int half = cpp_int(1) << (drop - 1U);
        const bool round_up = remainder > half || (remainder == half && bit_test(high, 0));
        if (round_up) {
            ++high;
            remainder = (cpp_int(1) << drop) - remainder;
        }
        const double hi = msb(high) == 53U ? (negative ? -2.0 : 2.0) : encode(high, 52, negative);
        if (remainder == 0)
            return ScaledCenter{hi, 0, exponent};
        const auto zeros = boost::multiprecision::lsb(remainder);
        if (msb(remainder) - zeros > 52U || top - zeros > 1074U)
            return std::unexpected(precision_unresolved);
        remainder >>= zeros;
        return ScaledCenter{hi, encode(remainder, top - zeros, negative != round_up), exponent};
    } catch (...) {
        return std::unexpected(resource_exceeded);
    }
}
} // namespace uvlas::io
