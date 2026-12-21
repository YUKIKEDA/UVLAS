#pragma once
#include "io/si_exact.hpp"

#include <string>
#include <string_view>
#include <variant>

namespace uvlas::io {
enum class Length : std::uint8_t { metre, millimetre, centimetre, kilometre, inch, foot };
enum class Mass : std::uint8_t { kilogram, gram, tonne, pound };
enum class Time : std::uint8_t { second, millisecond, minute };
enum class Angle : std::uint8_t { radian, degree };
struct Units {
    Length length;
    Mass mass;
    Time time;
    Angle angle;
};

struct DecimalLiteral {
    std::string_view spelling;
};
struct CaseFraction {
    std::string_view numerator, denominator;
};
struct RequirementFraction {
    std::string_view numerator, denominator;
};
using Literal = std::variant<DecimalLiteral, CaseFraction>;
using SiLiteral = std::variant<DecimalLiteral, RequirementFraction>;

struct TokenLimits {
    std::uint64_t bytes, digits, exponent_digits, absolute_exponent;
};
struct ExactLimits {
    std::uint64_t bits, work;
};

/// Validate SI grammar and return the mathematical sign without constructing large powers.
[[nodiscard]] numeric::Result<int> requirement_sign(SiLiteral token, TokenLimits limits) noexcept;

struct UnitRatio {
    unsigned numerator, denominator;
};
// Retain the original spelling and dimensions independently of the source
// document. A degree factor is symbolic even for negative powers.
class SiRecipe final {
public:
    SiRecipe(const SiRecipe&) = delete;
    SiRecipe& operator=(const SiRecipe&) = delete;
    SiRecipe(SiRecipe&&) noexcept;
    SiRecipe& operator=(SiRecipe&&) = delete;
    [[nodiscard]] static numeric::Result<SiRecipe> make(Literal, Units, Dimension,
                                                        TokenLimits) noexcept;
    // SI requirement rows are already in SI. They never accept root units.
    [[nodiscard]] static numeric::Result<SiRecipe> requirement(SiLiteral, Dimension,
                                                               TokenLimits) noexcept;
    [[nodiscard]] numeric::Result<Rational> materialize(ExactLimits) const noexcept;
    [[nodiscard]] std::array<UnitRatio, 4> unit_ratios() const noexcept;
    [[nodiscard]] std::int16_t pi_power() const noexcept;
    [[nodiscard]] Dimension dimension() const noexcept {
        return dimension_;
    }
    [[nodiscard]] Units units() const noexcept {
        return units_;
    }
    [[nodiscard]] std::string_view source() const& noexcept {
        return source_;
    }
    std::string_view source() const&& = delete;
    [[nodiscard]] std::string_view divisor() const& noexcept {
        return divisor_;
    }
    std::string_view divisor() const&& = delete;
    [[nodiscard]] std::int64_t exponent() const noexcept {
        return exponent_;
    }

private:
    template <class Token>
    static numeric::Result<SiRecipe> from_literal(Token, Units, Dimension, TokenLimits) noexcept;
    SiRecipe(Units units, Dimension dimension) noexcept : units_(units), dimension_(dimension) {}
    Units units_;
    Dimension dimension_;
    std::string source_, divisor_;
    std::int64_t exponent_{};
    std::size_t mantissa_end_{};
};
} // namespace uvlas::io
