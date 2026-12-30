#include "io/unit_recipe.hpp"

#include <algorithm>
#include <bit>
#include <limits>
#include <type_traits>
#include <utility>

namespace uvlas::io {
namespace {
using cpp_int = numeric::ExactInteger;
using numeric::Code;
using numeric::Failure;
using U = std::uint64_t;
constexpr U max_u = std::numeric_limits<U>::max();
constexpr auto invalid = Code::InvalidInput;
constexpr auto exhausted = Code::ResourceExceeded;
using Factor = UnitRatio;
constexpr Factor length[]{{1, 1}, {1, 1000}, {1, 100}, {1000, 1}, {127, 5000}, {381, 1250}};
constexpr Factor mass[]{{1, 1}, {1, 1000}, {1000, 1}, {45359237, 100000000}};
constexpr Factor time_scale[]{{1, 1}, {1, 1000}, {60, 1}};
constexpr Factor angle[]{{1, 1}, {1, 180}};

template <class E, std::size_t N>
Factor lookup(E id, const Factor (&table)[N]) {
    const auto i = static_cast<std::size_t>(id);
    if (i >= N)
        throw invalid;
    return table[i];
}
std::array<Factor, 4> factors(Units u) {
    return {lookup(u.length, length), lookup(u.mass, mass), lookup(u.time, time_scale),
            lookup(u.angle, angle)};
}
U magnitude(std::int64_t x) noexcept {
    return x < 0 ? static_cast<U>(-(x + 1)) + 1 : static_cast<U>(x);
}
bool digit(char c) noexcept {
    return c >= '0' && c <= '9';
}
std::size_t digits(std::string_view s, std::size_t i, bool canonical) {
    const auto begin = i;
    while (i < s.size() && digit(s[i]))
        ++i;
    if (begin == i || (canonical && i - begin > 1 && s[begin] == '0'))
        throw invalid;
    return i;
}
struct Decimal {
    std::size_t end;
    std::int64_t exponent;
};
Decimal parse(std::string_view s, TokenLimits limits) {
    const std::size_t start = s.starts_with('-') ? 1U : 0U;
    auto i = digits(s, start, true);
    const auto whole = i - start;
    U fraction = 0;
    if (i < s.size() && s[i] == '.') {
        const auto begin = i + 1;
        i = digits(s, begin, false);
        fraction = i - begin;
    }
    if (whole > limits.digits || fraction > limits.digits - whole)
        throw exhausted;
    const auto end = i;
    U e = 0;
    bool negative = false;
    if (i < s.size()) {
        if (s[i] != 'e' && s[i] != 'E')
            throw invalid;
        ++i;
        if (i < s.size() && (s[i] == '-' || s[i] == '+')) {
            negative = s[i] == '-';
            ++i;
        }
        if (digits(s, i, false) != s.size())
            throw invalid;
        if (s.size() - i > limits.exponent_digits)
            throw exhausted;
        for (; i < s.size(); ++i) {
            const auto d = static_cast<U>(s[i] - '0');
            if (e > (max_u - d) / 10)
                throw exhausted;
            e = e * 10 + d;
        }
    }
    // Normalize e-f without ever negating INT64_MIN.
    if (negative) {
        if (e > max_u - fraction)
            throw exhausted;
        e += fraction;
    } else if (e < fraction) {
        e = fraction - e;
        negative = true;
    } else
        e -= fraction;
    constexpr U max_positive = std::numeric_limits<std::int64_t>::max();
    if (e > limits.absolute_exponent || e > max_positive + static_cast<U>(negative))
        throw exhausted;
    if (e > max_positive)
        return {end, std::numeric_limits<std::int64_t>::min()};
    return {end, negative ? -static_cast<std::int64_t>(e) : static_cast<std::int64_t>(e)};
}
void validate_fraction(std::string_view n, std::string_view d, bool strict, TokenLimits limits) {
    const std::size_t start = n.starts_with('-') ? 1U : 0U;
    if (digits(n, start, strict) != n.size() || digits(d, 0, strict) != d.size() ||
        d.find_first_not_of('0') == std::string_view::npos)
        throw invalid;
    if (n.size() - start > limits.digits || d.size() > limits.digits)
        throw exhausted;
}

struct Budget {
    U bits, work;
    void reserve(U count, U per_unit) {
        if (per_unit && count > bits / per_unit)
            throw exhausted;
        bits -= count * per_unit;
    }
    void charge(U count) {
        if (count > work)
            throw exhausted;
        work -= count;
    }
    void plan(unsigned base, U exponent) {
        if (base == 1 || exponent == 0)
            return;
        reserve(exponent, static_cast<U>(std::bit_width(base - 1U)));
        charge(2U * static_cast<U>(std::bit_width(exponent)));
    }
};
cpp_int integer(std::string_view s) {
    cpp_int result = 0;
    for (char c : s)
        if (digit(c)) {
            result *= 10;
            result += static_cast<unsigned>(c - '0');
        }
    return result;
}
void multiply(cpp_int& result, unsigned base, U exponent) {
    if (base == 1 || exponent == 0)
        return;
    cpp_int factor = base;
    while (exponent) {
        if (exponent & 1U)
            result *= factor;
        exponent >>= 1;
        if (exponent)
            factor *= factor;
    }
}
} // namespace

numeric::Result<int> requirement_sign(SiLiteral token, TokenLimits limits) noexcept try {
    std::string_view mantissa;
    if (const auto* decimal = std::get_if<DecimalLiteral>(&token)) {
        const auto text = decimal->spelling;
        if (text.size() > limits.bytes)
            throw exhausted;
        mantissa = text.substr(0, parse(text, limits).end);
    } else {
        const auto fraction = std::get<RequirementFraction>(token);
        if (fraction.numerator.size() > limits.bytes ||
            fraction.denominator.size() > limits.bytes - fraction.numerator.size())
            throw exhausted;
        validate_fraction(fraction.numerator, fraction.denominator, true, limits);
        mantissa = fraction.numerator;
    }
    if (mantissa.find_first_of("123456789") == std::string_view::npos)
        return 0;
    return mantissa.starts_with('-') ? -1 : 1;
} catch (Code reason) {
    return std::unexpected(Failure(reason, "si.sign"));
} catch (...) {
    return std::unexpected(Failure(invalid, "si.sign"));
}

SiRecipe::SiRecipe(SiRecipe&& other) noexcept
    : units_(other.units_),
      dimension_(other.dimension_),
      source_(std::move(other.source_)),
      divisor_(std::move(other.divisor_)),
      exponent_(other.exponent_),
      mantissa_end_(std::exchange(other.mantissa_end_, 0)) {}

numeric::Result<SiRecipe> SiRecipe::make(Literal token, Units units, Dimension dimension,
                                         TokenLimits limits) noexcept {
    return from_literal(token, units, dimension, limits);
}

numeric::Result<SiRecipe> SiRecipe::requirement(SiLiteral token, Dimension dimension,
                                                TokenLimits limits) noexcept {
    return from_literal(token, {Length::metre, Mass::kilogram, Time::second, Angle::radian},
                        dimension, limits);
}

template <class Token>
numeric::Result<SiRecipe> SiRecipe::from_literal(Token token, Units units, Dimension dimension,
                                                 TokenLimits limits) noexcept try {
    (void)factors(units);
    SiRecipe out(units, dimension);
    std::visit(
        [&](auto input) {
            if constexpr (std::is_same_v<decltype(input), DecimalLiteral>) {
                if (input.spelling.size() > limits.bytes)
                    throw exhausted;
                const auto parsed = parse(input.spelling, limits);
                out.exponent_ = parsed.exponent;
                out.mantissa_end_ = parsed.end;
                out.source_ = input.spelling;
            } else {
                if (input.numerator.size() > limits.bytes ||
                    input.denominator.size() > limits.bytes - input.numerator.size())
                    throw exhausted;
                validate_fraction(input.numerator, input.denominator,
                                  std::is_same_v<decltype(input), RequirementFraction>, limits);
                out.source_ = input.numerator;
                out.divisor_ = input.denominator;
                out.mantissa_end_ = out.source_.size();
            }
        },
        token);
    return out;
} catch (Code reason) {
    return std::unexpected(Failure(reason, "si.recipe"));
} catch (...) {
    return std::unexpected(Failure(exhausted, "si.recipe"));
}

std::array<UnitRatio, 4> SiRecipe::unit_ratios() const noexcept {
    // Construction validates every enumeration before retaining it.
    return factors(units_);
}
std::int16_t SiRecipe::pi_power() const noexcept {
    return units_.angle == Angle::degree ? dimension_[3] : std::int16_t{0};
}
numeric::Result<Rational> SiRecipe::materialize(ExactLimits limits) const noexcept try {
    if (!mantissa_end_ || source_.size() < mantissa_end_)
        throw invalid;
    const auto mantissa = std::string_view(source_).substr(0, mantissa_end_);
    Budget budget{limits.bits, limits.work};
    budget.charge(mantissa.size());
    budget.reserve(1, 1);
    if (mantissa.find_first_not_of("-0.") == std::string_view::npos)
        return Rational(0);
    if (pi_power() != 0)
        throw Code::PrecisionUnsupported;
    // Bound the combined numerator and denominator before constructing
    // either integer. This also bounds every intermediate uncut product.
    budget.charge(divisor_.size());
    budget.reserve(mantissa.size(), 4);
    budget.reserve(divisor_.size(), 4);
    budget.plan(10, magnitude(exponent_));
    const auto f = factors(units_);
    for (std::size_t i = 0; i < f.size(); ++i) {
        budget.plan(f[i].numerator, magnitude(dimension_[i]));
        budget.plan(f[i].denominator, magnitude(dimension_[i]));
    }
    cpp_int n = integer(mantissa);
    cpp_int d = divisor_.empty() ? cpp_int(1) : integer(divisor_);
    multiply(exponent_ < 0 ? d : n, 10, magnitude(exponent_));
    for (std::size_t i = 0; i < f.size(); ++i) {
        const auto e = dimension_[i];
        multiply(e < 0 ? d : n, f[i].numerator, magnitude(e));
        multiply(e < 0 ? n : d, f[i].denominator, magnitude(e));
    }
    if (mantissa.front() == '-')
        n = -n;
    return Rational(n, d);
} catch (Code reason) {
    return std::unexpected(Failure(reason, "si.materialize"));
} catch (...) {
    return std::unexpected(Failure(exhausted, "si.materialize"));
}
} // namespace uvlas::io
