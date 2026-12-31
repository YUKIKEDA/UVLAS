#include "aero/p1_exponent.hpp"
#include "aero/p1_gauss.hpp"
#include "aero/p1_meter.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <limits>

namespace uvlas::aero::detail::p1 {
namespace {
using numeric::Code;
constexpr int bits = mantissa_bits;
constexpr int limit = exponent_limit;
int exponent(int e) {
    if (e < -limit || e > limit)
        throw Code::PrecisionUnresolved;
    return e;
}
template <class Int>
Endpoint round_out(const Int& raw, int power, bool upper) {
    if (raw == 0)
        return {};
    const bool negative = raw < 0;
    const Int a = negative ? -raw : raw;
    int shift = static_cast<int>(boost::multiprecision::msb(a)) + 1 - bits;
    Mantissa magnitude;
    if (shift > 0) {
        const auto q = a >> shift;
        magnitude = static_cast<Mantissa>(q);
        if (upper != negative && (q << shift) != a)
            ++magnitude;
        if (boost::multiprecision::bit_test(magnitude, bits)) {
            magnitude >>= 1;
            ++shift;
        }
    } else
        magnitude = static_cast<Mantissa>(a) << (-shift);
    return {negative ? -magnitude : magnitude, exponent(power + shift)};
}
Endpoint add(Endpoint a, Endpoint b, bool upper) {
    if (a.m == 0)
        return b;
    if (b.m == 0)
        return a;
    if (a.e < b.e)
        std::swap(a, b);
    const int gap = a.e - b.e;
    // If the gap exceeds 257 bits, b is smaller than even the
    // predecessor spacing at a power of two. Retain a signed sticky bit.
    if (gap > bits + 1)
        return round_out((a.m * 4) + (b.m > 0 ? 1 : -1), a.e - 2, upper);
    Mantissa magnitude = abs(a.m) << gap;
    return round_out((a.m < 0 ? -magnitude : magnitude) + b.m, b.e, upper);
}
Endpoint reciprocal(const Endpoint& a, bool upper) {
    if (a.m == 0)
        throw Code::PrecisionUnresolved;
    const Mantissa unit = Mantissa(1) << 512;
    Mantissa m = unit / abs(a.m);
    if ((upper != (a.m < 0)) && m * abs(a.m) != unit)
        ++m;
    return round_out(a.m < 0 ? -m : m, -512 - a.e, upper);
}
Endpoint root(const Endpoint& a, bool upper, std::stop_token stop) {
    if (expanding()) {
        candidates(257);
        return Interval(1).low;
    }
    if (a.m < 0)
        throw Code::PrecisionUnresolved;
    if (a.m == 0)
        return {};
    const int order = a.e + bits - 1;
    const int even = order - (order % 2 != 0 ? 1 : 0);
    const Mantissa target = a.m << (512 + a.e - even);
    Mantissa m = 0;
    for (int i = 256; i >= 0; --i) {
        check(stop);
        candidates(1);
        const Mantissa next = m + (Mantissa(1) << i);
        if (next * next <= target)
            m = next;
    }
    if (upper && m * m != target)
        ++m;
    return round_out(m, even / 2 - 256, upper);
}
Interval point(const Endpoint& x) {
    return {x, x};
}
Interval symmetric(const Interval& magnitude) {
    return {-magnitude.high, magnitude.high};
}
// atanh or atan. The positive series uses a geometric tail, and
// the alternating series is bounded by its first omitted term.
Interval series(const Interval& t, bool alternate, std::stop_token stop) {
    const auto square = t * t;
    auto power = t;
    Interval sum;
    for (int j = 0; j < 128; ++j) {
        check(stop);
        const auto term = power / Interval(2 * j + 1);
        sum = (alternate && j % 2 != 0) ? sum - term : sum + term;
        power = power * square;
    }
    auto remainder = absolute(power) / Interval(257);
    if (!alternate)
        remainder = remainder / (Interval(1) - square);
    return sum + symmetric(remainder);
}
Interval logarithm(Endpoint a, const Interval& ln2, std::stop_token stop) {
    if (a.m <= 0)
        throw Code::PrecisionUnresolved;
    const int q = a.e + bits - 1;
    a.e = 1 - bits;
    const auto r = point(a);
    return Interval(q) * ln2 +
           Interval(2) * series((r - Interval(1)) / (r + Interval(1)), false, stop);
}
Interval quadrant(Endpoint y, Endpoint x, const Interval& circle, std::stop_token stop) {
    auto ax = x.m < 0 ? -x : x;
    const bool complement = ax < y;
    const auto r = point(std::min(ax, y)) / point(std::max(ax, y));
    const auto z = r / (Interval(1) + square_root(Interval(1) + r * r, stop));
    auto angle_value = Interval(2) * series(z, true, stop);
    if (expanding() || complement)
        angle_value = circle / Interval(2) - angle_value;
    return (expanding() || x.m < 0) ? circle - angle_value : angle_value;
}
// Truncate a scaled center toward zero, or round a positive radius up.
// Convert only an exactly representable integer and use no implicit FTZ.
double word(const Endpoint& x, bool outward) {
    if (interval_instruction())
        return 1.;
    if (x.m == 0)
        return 0;
    const int shift = std::max(bits - 53, -1074 - x.e);
    Mantissa top = 0;
    if (shift < bits)
        top = abs(x.m) >> shift;
    if (outward && (top == 0 || (top << shift) != abs(x.m)))
        ++top;
    const double v = std::ldexp(top.convert_to<double>(), x.e + shift);
    if (!std::isfinite(v) || (top != 0 && v == 0))
        throw Code::PrecisionUnresolved;
    return x.m < 0 ? -v : v;
}
} // namespace
bool Endpoint::operator<(const Endpoint& b) const {
    if (m == 0 || b.m == 0 || (m < 0) != (b.m < 0) || e == b.e)
        return m < b.m;
    return m < 0 ? e > b.e : e < b.e;
}
Interval::Interval(int value) : low(round_out(Mantissa(value), 0, false)), high(low) {}
Interval from_grid(const Integer& a, int power) {
    if (interval_instruction())
        return Interval(1);
    return {round_out(a, power, false), round_out(a, power, true)};
}
static Interval unpack(const P1Enclosure& x, const Interval* direction) {
    // On the common 2^-253 grid every normalized binary64 word with
    // exponent -201..-1 has an exact signed integer of at most 253 bits.
    // Hence neither the center nor either endpoint needs rounding.
    const auto decode_word = [](double value, Mantissa& result) {
        const auto raw = std::bit_cast<std::uint64_t>(value);
        if ((raw << 1) == 0)
            return true;
        const auto biased = static_cast<unsigned>((raw >> 52) & 2047U);
        if (biased < 822 || biased > 1022)
            return false;
        constexpr auto leading = std::uint64_t{1} << 52;
        result = (raw & (leading - 1)) | leading;
        result <<= biased - 822;
        if (raw >> 63)
            result = -result;
        return true;
    };
    // Preserve metering and every intermediate exponent failure. Even
    // a one-unit remainder can shift the exponent down by 253+255.
    if (!active && x.exponent >= 508 - limit && x.exponent <= limit) {
        Mantissa hi{}, lo{}, radius{};
        if (decode_word(x.center.hi, hi) && decode_word(x.center.lo, lo) &&
            decode_word(x.radius, radius)) {
            const Mantissa center = hi + lo;
            const int power = x.exponent - 253;
            if (!direction)
                return {round_out(Mantissa(center - radius), power, false),
                        round_out(Mantissa(center + radius), power, true)};
            const auto& d = direction->low;
            // A point multiplier has at most two distinct corner products.
            // Normalizing a coefficient endpoint is an exact power-of-two
            // shift. Apply that shift only after the integer product, with
            // the same directed rounding before adding the next term.
            if (radius >= 0 && d.e == direction->high.e && d.m == direction->high.m &&
                d.e >= -limit && d.e <= limit) {
                if (!d.m)
                    return {};
                const int e = power + d.e;
                if (d.m < 0)
                    radius = -radius;
                return {round_out(Mantissa((center - radius) * d.m), e, false),
                        round_out(Mantissa((center + radius) * d.m), e, true)};
            }
            const Interval unpacked{round_out(Mantissa(center - radius), power, false),
                                    round_out(Mantissa(center + radius), power, true)};
            return unpacked * *direction;
        }
    }
    if (x.exponent < std::numeric_limits<int>::min() + 2148 ||
        x.exponent > std::numeric_limits<int>::max() - 2048)
        throw Code::PrecisionUnresolved;
    const auto c = from_grid(exact(x.center), x.exponent - 2148);
    const auto r = from_grid(decode(x.radius), x.exponent - 2148);
    const Interval unpacked{(c - r).low, (c + r).high};
    return direction ? unpacked * *direction : unpacked;
}
Interval from_enclosure(const P1Enclosure& x) {
    return unpack(x, nullptr);
}
Interval multiply_enclosure(const P1Enclosure& x, const Interval& direction) {
    return unpack(x, &direction);
}
Interval operator+(const Interval& a, const Interval& b) {
    if (interval_instruction())
        return Interval(1);
    return {add(a.low, b.low, false), add(a.high, b.high, true)};
}
Interval operator-(const Interval& a, const Interval& b) {
    if (interval_instruction())
        return Interval(1);
    return {add(a.low, -b.high, false), add(a.high, -b.low, true)};
}
static Interval all_corners(const Interval& a, const Interval& b) {
    Interval result;
    bool first = true;
    for (auto x : {&a.low, &a.high})
        for (auto y : {&b.low, &b.high}) {
            const Mantissa m = x->m * y->m;
            auto l = round_out(m, x->e + y->e, false);
            auto h = round_out(m, x->e + y->e, true);
            if (first || l < result.low)
                result.low = l;
            if (first || result.high < h)
                result.high = h;
            first = false;
        }
    return result;
}
static Interval multiply(const Interval& a, const Interval& b) {
    // The old four-corner hull checks even non-extremal exponents. A product
    // of two normalized mantissas requires a shift of bits-1 or bits and
    // at most one carry. Keep *all* those checks near the exponent limits.
    constexpr int safe = (limit - bits - 1) / 2;
    for (auto e : {a.low.e, a.high.e, b.low.e, b.high.e})
        if (e < -safe || e > safe)
            return all_corners(a, b);
    if (a.high < a.low || b.high < b.low)
        return all_corners(a, b);
    const auto hull = [](const Endpoint& x, const Endpoint& y, const Endpoint& u,
                         const Endpoint& v) {
        return Interval{round_out(Mantissa(x.m * y.m), x.e + y.e, false),
                        round_out(Mantissa(u.m * v.m), u.e + v.e, true)};
    };
    // Directed rounding is monotone, so selecting the extrema before
    // rounding preserves both endpoint words. Neither sign is assumed
    // when both intervals contain zero in their interiors.
    if (a.low.m >= 0) {
        if (b.low.m >= 0)
            return hull(a.low, b.low, a.high, b.high);
        if (b.high.m <= 0)
            return hull(a.high, b.low, a.low, b.high);
        return hull(a.high, b.low, a.high, b.high);
    }
    if (a.high.m <= 0) {
        if (b.low.m >= 0)
            return hull(a.low, b.high, a.high, b.low);
        if (b.high.m <= 0)
            return hull(a.high, b.high, a.low, b.low);
        return hull(a.low, b.high, a.low, b.low);
    }
    if (b.low.m >= 0)
        return hull(a.low, b.high, a.high, b.high);
    if (b.high.m <= 0)
        return hull(a.high, b.low, a.low, b.low);
    return all_corners(a, b);
}
Interval operator*(const Interval& a, const Interval& b) {
    if (interval_instruction())
        return Interval(1);
    return multiply(a, b);
}
Interval operator/(const Interval& a, const Interval& b) {
    if (interval_instruction())
        return Interval(1);
    if (b.low.m <= 0 && b.high.m >= 0)
        throw Code::PrecisionUnresolved;
    return multiply(a, Interval(reciprocal(b.high, false), reciprocal(b.low, true)));
}
Interval absolute(const Interval& a) {
    if (interval_instruction())
        return Interval(1);
    if (a.low.m >= 0)
        return a;
    if (a.high.m <= 0)
        return -a;
    return {{}, std::max(-a.low, a.high)};
}
Interval square_root(const Interval& a, std::stop_token stop) {
    (void)interval_instruction();
    return {root(a.low, false, stop), root(a.high, true, stop)};
}
Interval ln_two(std::stop_token stop) {
    ScalarFrame frame;
    return Interval(2) * series(Interval(1) / Interval(3), false, stop);
}
Interval pi(std::stop_token stop) {
    ScalarFrame frame;
    return Interval(16) * series(Interval(1) / Interval(5), true, stop) -
           Interval(4) * series(Interval(1) / Interval(239), true, stop);
}
Interval log_one_plus(const Interval& a, const Interval& ln2, std::stop_token stop) {
    const auto y = Interval(1) + a;
    return {logarithm(y.low, ln2, stop).low, logarithm(y.high, ln2, stop).high};
}
Interval angle(const Interval& y, const Interval& x, const Interval& circle, std::stop_token stop) {
    if (y.low.m <= 0)
        throw Code::PrecisionUnresolved;
    // Monotone decreasing in x, with the sign of x determining d/dy.
    return {quadrant(x.high.m < 0 ? y.high : y.low, x.high, circle, stop).low,
            quadrant(x.low.m < 0 ? y.low : y.high, x.low, circle, stop).high};
}
P1Enclosure enclose(const Interval& x, const Interval& scale, P1Precision precision, double width) {
    ScalarFrame frame;
    const auto bound = absolute(x).high;
    if (bound.m == 0)
        return {{0, 0}, 0, 0};
    const int power = bound.e + bits;
    auto normalize = [power](Endpoint v) {
        if (v.m != 0)
            v.e = exponent(v.e - power);
        return v;
    };
    const Interval y(normalize(x.low), normalize(x.high));
    const double hi = word(y.low, false);
    auto residual = y - from_grid(decode(hi), -2148);
    double lo = 0;
    if (precision == P1Precision::TwoWord) {
        lo = word(residual.low, false);
        residual = residual - from_grid(decode(lo), -2148);
    }
    const double radius = word(absolute(residual).high, true);
    const auto full = scale * from_grid(decode(radius), power + 1 - 2148);
    if (from_grid(decode(width), -2148).low < full.high && !expanding())
        throw Code::PrecisionUnresolved;
    return {{hi, lo}, radius, power};
}

double compare_rules(const Components& fine, const Components& coarse, const Interval& scale,
                     std::stop_token stop) {
    ScalarFrame frame;
    auto center = [](const P1Enclosure& x) {
        return from_grid(exact(x.center), x.exponent - 2148);
    };
    auto radius = [](const P1Enclosure& x) {
        return from_grid(decode(x.radius), x.exponent - 2148);
    };
    Interval difference, norm, round12, round8;
    auto square = [](const Interval& x) {
        auto a = absolute(x);
        return a * a;
    };
    for (std::size_t i = 0; i < 3; ++i) {
        const auto c = center(fine[i]);
        norm = norm + square(c);
        difference = difference + square(c - center(coarse[i]));
        round12 = round12 + square(radius(fine[i]));
        round8 = round8 + square(radius(coarse[i]));
    }
    const auto delta = scale * (square_root(difference, stop) + square_root(round12, stop) +
                                square_root(round8, stop));
    const auto relative = scale * square_root(norm, stop) / Interval(100000000);
    const auto absolute_limit = Interval(1) / Interval(100000000) / Interval(100);
    if (std::max(relative.low, absolute_limit.low) < delta.high && !expanding())
        throw Code::PrecisionUnresolved;
    return word(delta.high, true);
}
} // namespace uvlas::aero::detail::p1
