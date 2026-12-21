#include "io/si_interval.hpp"

#include <bit>
#include <limits>
#include <new>

namespace uvlas::io::interval_detail {
namespace {
using numeric::Code;
using namespace boost::multiprecision;
using Integer = number<cpp_int_backend<1024, 1024, signed_magnitude, checked, void>, et_off>;
using Wide = number<cpp_int_backend<128, 128, signed_magnitude, checked, void>, et_off>;
using Exponent = std::int64_t;
constexpr auto unresolved = Code::PrecisionUnresolved;

// Nonnegative magnitude m * 2^(e-255); nonzero m has exactly 256 bits.
// The sign is restored only when encoding the final center.
struct Bound {
    Integer m;
    Exponent e;
};
struct Range {
    Bound lo, hi;
};
Exponent checked_exponent(Wide e) {
    if (e < INT64_MIN || e > INT64_MAX)
        throw unresolved;
    return e.convert_to<Exponent>();
}
Bound pack(Integer m, Wide scale, bool up) {
    if (!m)
        return {};
    if (m < 0)
        throw unresolved;
    const auto top = msb(m);
    Wide e = scale + top;
    if (top < 255)
        m <<= 255 - top;
    if (top > 255) {
        const auto drop = top - 255;
        const bool bump = up && lsb(m) < drop;
        m >>= drop;
        if (bump)
            ++m;
        if (msb(m) > 255) {
            m >>= 1;
            ++e;
        }
    }
    return {m, checked_exponent(e)};
}
bool less(const Bound& a, const Bound& b) {
    if (!a.m || !b.m)
        return a.m < b.m;
    return a.e == b.e ? a.m < b.m : a.e < b.e;
}
Bound product(const Bound& a, const Bound& b, bool up) {
    return pack(a.m * b.m, Wide(a.e) + b.e - 510, up);
}
Bound quotient(const Bound& a, const Bound& b, bool up) {
    if (!b.m)
        throw unresolved;
    // Retain a guard bit and move any positive remainder outwards before packing.
    const Integer n = a.m << 257;
    Integer q = n / b.m;
    if (up && n % b.m != 0)
        ++q;
    return pack(q, Wide(a.e) - b.e - 257, up);
}
Bound sum(Bound a, Bound b, bool subtract, bool up) {
    if (subtract && less(a, b))
        throw unresolved;
    if (less(a, b))
        std::swap(a, b);
    if (!b.m)
        return a;
    const Wide gap = Wide(a.e) - b.e;
    if (gap > 512) {
        if (subtract && !up) {
            // At a binade boundary the preceding grid has half the spacing.
            return pack((a.m << 1) - (lsb(a.m) == 255 ? 1 : 2), Wide(a.e) - 256, false);
        }
        if (!subtract && up)
            return pack(a.m + 1, Wide(a.e) - 255, true);
        return a;
    }
    const Integer left = a.m << gap.convert_to<unsigned>();
    return pack(subtract ? left - b.m : left + b.m, Wide(b.e) - 255, up);
}
Range constant(unsigned x) {
    auto bound = pack(Integer(x), 0, false);
    return {bound, bound};
}
std::string_view mantissa(const SiRecipe& recipe) {
    auto token = recipe.source();
    return token.substr(0, token.find_first_of("Ee"));
}
ScaledValue encoded(double high, double low, double radius, Exponent e) {
    if ((std::bit_cast<std::uint64_t>(low) << 1) == 0)
        return {high, radius, e};
    return {numeric::WordPair{high, low}, radius, e};
}
Integer rounded(const Integer& value, bool upward) {
    if (!value || msb(value) <= 52)
        return value;
    const auto drop = msb(value) - 52;
    Integer high = value >> drop;
    const Integer rest = value - (high << drop);
    const Integer half = Integer(1) << (drop - 1);
    if (upward ? rest != 0 : (rest > half || (rest == half && bit_test(high, 0))))
        ++high;
    return high << drop;
}
// Every word below comes from one common grid at most 258 bits wide.
// The scaled words are normal, including the radius; no FP conversion is used.
double word(const Integer& value, std::size_t top, bool negative) {
    if (!value)
        return 0;
    const auto bit = msb(value);
    const auto offset = lsb(value);
    if (bit - offset > 52 || top > bit + 1022 || bit > top + 1023)
        throw unresolved;
    const auto digits = (value >> offset).convert_to<std::uint64_t>() << (52 - (bit - offset));
    const auto exponent = static_cast<std::uint64_t>(bit + 1023 - top);
    return std::bit_cast<double>((static_cast<std::uint64_t>(negative) << 63) | (exponent << 52) |
                                 (digits & ((1ULL << 52) - 1)));
}
class Arithmetic {
    std::uint64_t remaining_;
    std::stop_token cancel_;
    void charge() {
        if (cancel_.stop_requested())
            throw Code::Cancelled;
        if (!remaining_)
            throw Code::ResourceExceeded;
        --remaining_;
    }
    bool zero(const SiRecipe& recipe) {
        for (char c : mantissa(recipe)) {
            charge();
            if (c >= '1' && c <= '9')
                return false;
        }
        return true;
    }
    Range add(const Range& a, const Range& b) {
        charge();
        return {sum(a.lo, b.lo, false, false), sum(a.hi, b.hi, false, true)};
    }
    Range subtract(const Range& a, const Range& b) {
        charge();
        return {sum(a.lo, b.hi, true, false), sum(a.hi, b.lo, true, true)};
    }
    Range multiply(const Range& a, const Range& b) {
        charge();
        return {product(a.lo, b.lo, false), product(a.hi, b.hi, true)};
    }
    Range divide(const Range& a, const Range& b) {
        charge();
        return {quotient(a.lo, b.hi, false), quotient(a.hi, b.lo, true)};
    }
    Range power(Range base, Exponent exponent) {
        if (exponent < 0)
            base = divide(constant(1), base);
        auto n = exponent < 0 ? static_cast<std::uint64_t>(-(exponent + 1)) + 1
                              : static_cast<std::uint64_t>(exponent);
        auto result = constant(1);
        while (n) {
            charge();
            if (n & 1U)
                result = multiply(result, base);
            n >>= 1U;
            if (n)
                base = multiply(base, base);
        }
        return result;
    }
    Range arctan_inverse(unsigned n) {
        const auto square = constant(n * n);
        auto term = divide(constant(1), constant(n));
        Range series{};
        for (unsigned k = 0; k < 128; ++k) {
            charge();
            auto part = divide(term, constant(2 * k + 1));
            series = (k & 1U) ? subtract(series, part) : add(series, part);
            term = divide(term, square);
        }
        const auto upper = add(series, divide(term, constant(257)));
        return {series.lo, upper.hi};
    }
    Range pi() {
        auto first = multiply(constant(16), arctan_inverse(5));
        auto second = multiply(constant(4), arctan_inverse(239));
        return subtract(first, second);
    }
    Range decimal(std::string_view digits) {
        Range result{};
        for (char c : digits) {
            charge();
            if (c != '-' && c != '.')
                result =
                    add(multiply(result, constant(10)), constant(static_cast<unsigned>(c - '0')));
        }
        return result;
    }
    Range evaluate(const SiRecipe& recipe) {
        auto x = decimal(mantissa(recipe));
        if (!x.hi.m)
            return x;
        if (!recipe.divisor().empty())
            x = divide(x, decimal(recipe.divisor()));
        if (recipe.exponent())
            x = multiply(x, power(constant(10), recipe.exponent()));
        const auto ratios = recipe.unit_ratios();
        const auto dim = recipe.dimension();
        for (std::size_t i = 0; i < ratios.size(); ++i) {
            if (!dim[i] || ratios[i].numerator == ratios[i].denominator)
                continue;
            auto factor = divide(constant(ratios[i].numerator), constant(ratios[i].denominator));
            x = multiply(x, power(factor, dim[i]));
        }
        if (recipe.pi_power())
            x = multiply(x, power(pi(), recipe.pi_power()));
        return x;
    }

public:
    Arithmetic(std::uint64_t work, std::stop_token cancel) : remaining_(work), cancel_(cancel) {}
    ScaledValue convert(const SiRecipe& source, const SiRecipe& scale, const SiRecipe& absolute,
                        const SiRecipe& relative, ExactLimits exact) {
        charge();
        if (source.source().empty() || scale.source().empty() || absolute.source().empty() ||
            relative.source().empty() || scale.dimension() != source.dimension() ||
            absolute.dimension() != Dimension{} || relative.dimension() != Dimension{} ||
            scale.source().starts_with('-') || zero(scale) ||
            (absolute.source().starts_with('-') && !zero(absolute)) ||
            (relative.source().starts_with('-') && !zero(relative)))
            throw Code::InvalidInput;
        if (zero(source))
            return encoded(0, 0, 0, 0);
        if (zero(absolute) && zero(relative)) {
            if (source.pi_power())
                throw unresolved;
            auto rational = source.materialize(exact);
            if (!rational)
                throw rational.error();
            auto center = exact_center(*rational, exact.bits);
            if (!center)
                throw center.error();
            return encoded(center->high, center->low, 0, center->exponent);
        }
        const auto x = evaluate(source);
        auto bound = evaluate(absolute);
        if (bound.hi.m)
            bound = multiply(bound, evaluate(scale));
        if (!zero(relative))
            bound = add(bound, multiply(evaluate(relative), x));
        // Midpoint and both endpoints share the exact grid 2^(lo.e-256).
        const Wide delta = Wide(x.hi.e) - x.lo.e;
        if (!x.lo.m || delta < 0 || delta > 1)
            throw unresolved;
        const Integer upper = x.hi.m << delta.convert_to<unsigned>();
        const Integer middle = upper + x.lo.m;
        const Wide grid = Wide(x.lo.e) - 256;
        const bool negative = source.source().starts_with('-');
        charge();
        const Integer high = rounded(middle, false);
        const bool opposite = high > middle;
        for (bool two : {false, true}) {
            charge();
            const Integer low = two ? rounded(abs(middle - high), false) : Integer(0);
            const Integer center = opposite ? high - low : high + low;
            const auto top = msb(center);
            const auto e = checked_exponent(grid + top);
            const Integer left = abs(center - (x.lo.m << 1));
            const Integer right = abs(center - (upper << 1));
            const Integer radius = rounded(std::max(left, right), true);
            charge();
            if (!less(bound.lo, pack(radius, grid, true))) {
                return encoded(word(high, top, negative), word(low, top, opposite != negative),
                               word(radius, top, false), e);
            }
        }
        throw unresolved;
    }
};
} // namespace
numeric::Result<ScaledValue> certify(const SiRecipe& source, const SiRecipe& scale,
                                     const SiRecipe& absolute, const SiRecipe& relative,
                                     QuantityLimits limits, std::stop_token cancel) noexcept try {
    return Arithmetic{limits.work, cancel}.convert(source, scale, absolute, relative, limits.exact);
} catch (const numeric::Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "si.certify"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "si.certify"});
} catch (...) {
    return std::unexpected(numeric::Failure{unresolved, "si.certify"});
}
} // namespace uvlas::io::interval_detail
