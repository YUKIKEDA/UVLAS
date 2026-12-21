#include "io/unit_recipe.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <utility>

namespace {
using namespace uvlas::io;
using boost::multiprecision::cpp_int;
using uvlas::numeric::Code;
constexpr Units si{Length::metre, Mass::kilogram, Time::second, Angle::radian};
constexpr TokenLimits tokens{512, 256, 20, UINT64_MAX};
constexpr ExactLimits exact{4096, 4096};

SiRecipe read(Literal literal, Dimension dim = {}, Units units = si) {
    return SiRecipe::make(literal, units, dim, tokens).value();
}
Code failure(const auto& result) {
    REQUIRE_FALSE(result.has_value());
    return result.error().code;
}
TEST_CASE("Root unit products and inverse dimensions preserve the SI value", "[FD-01][IO4-01]") {
    // Independent decimal definitions from FD-01, expressed per micrometre and microsecond.
    constexpr unsigned lengths[]{1000000, 1000, 10000, 1000000000, 25400, 304800};
    constexpr unsigned long long masses[]{100000000, 100000, 100000000000ULL, 45359237};
    constexpr unsigned times[]{1000000, 1000, 60000000};
    for (unsigned i = 0; i < std::size(lengths); ++i)
        for (unsigned j = 0; j < std::size(masses); ++j)
            for (unsigned k = 0; k < std::size(times); ++k) {
                const Units u{static_cast<Length>(i), static_cast<Mass>(j), static_cast<Time>(k),
                              Angle::radian};
                const Rational l(lengths[i], 1000000), m(masses[j], 100000000),
                    t(times[k], 1000000);
                const auto pressure = read(DecimalLiteral{"-1.25e+1"}, {-1, 1, -2, 0}, u);
                CHECK(pressure.materialize(exact).value() == Rational(-25, 2) * m / l / t / t);
                const auto moment = read(CaseFraction{"002", "003"}, {2, 1, -2, -1}, u);
                CHECK(moment.materialize(exact).value() == Rational(2, 3) * m * l * l / t / t);
            }
    auto u = si;
    u.length = Length::millimetre;
    const auto mm = read(DecimalLiteral{"500"}, {1, 0, 0, 0}, u).materialize(exact).value();
    CHECK(exact_center(mm, 2).value().exponent == -1);
    u.length = Length::inch;
    const auto inch = read(DecimalLiteral{"1.20"}, {1, 0, 0, 0}, u).materialize(exact).value();
    CHECK(inch == Rational(381, 12500));
    CHECK(failure(exact_center(inch, 64)) == Code::PrecisionUnresolved);
    u.time = static_cast<Time>(255);
    CHECK(failure(SiRecipe::make(DecimalLiteral{"1"}, u, {}, tokens)) == Code::InvalidInput);
}
TEST_CASE("The symbolic pi power cannot become a rational surrogate", "[FD-01][IO4-01]") {
    auto u = si;
    u.angle = Angle::degree;
    for (std::int16_t a : std::array<std::int16_t, 5>{1, -1, -2, INT16_MIN, INT16_MAX}) {
        const auto angle = read(DecimalLiteral{"180"}, {0, 0, 0, a}, u);
        CHECK(angle.pi_power() == a);
        CHECK(failure(angle.materialize(exact)) == Code::PrecisionUnsupported);
        const auto zero = read(DecimalLiteral{"-0.00E+00"}, {0, 0, 0, a}, u);
        CHECK(zero.source() == "-0.00E+00");
        CHECK(zero.materialize(exact).value() == 0);
    }
    CHECK(read(DecimalLiteral{"180"}, {}, u).materialize(exact).value() == 180);
    const auto requirement = SiRecipe::requirement(DecimalLiteral{"180"}, {0, 0, 0, 1}, tokens);
    REQUIRE(requirement);
    CHECK(requirement->pi_power() == 0);
    CHECK(requirement->materialize(exact).value() == 180);
    const auto inverse = read(DecimalLiteral{"1"}, {INT16_MIN, 0, 0, 0}, si);
    CHECK(inverse.materialize(exact).value() == 1);
}
TEST_CASE("Decimal and fraction snapshots retain syntax and all digits", "[FD-01][IO4-01]") {
    std::string input = "1.000000000000000000000000000001";
    auto decimal = read(DecimalLiteral{input});
    input.clear();
    CHECK(decimal.source() == "1.000000000000000000000000000001");
    CHECK(decimal.exponent() == -30);
    CHECK(decimal.materialize(exact).value() ==
          1 + Rational(1, cpp_int("1000000000000000000000000000000")));
    CHECK(read(DecimalLiteral{"1e-400"}).materialize(exact).value() ==
          Rational(1, cpp_int("1" + std::string(400, '0'))));
    auto original = read(CaseFraction{"-001", "002"});
    const auto moved = std::move(original);
    CHECK(moved.source() == "-001");
    CHECK(moved.divisor() == "002");
    CHECK(moved.materialize(exact).value() == Rational(-1, 2));
    CHECK(failure(original.materialize(exact)) == Code::InvalidInput);
    for (auto s : {"", " 1", "-", "1 ", "+1", ".2", "00", "-01", "1.", "1e", "5e+-4", "1.0e2.",
                   "NaN", "0x10"})
        CHECK(failure(SiRecipe::make(DecimalLiteral{s}, si, {}, tokens)) == Code::InvalidInput);
    for (auto f : {RequirementFraction{"01", "2"}, RequirementFraction{"-01", "2"},
                   RequirementFraction{"1", "02"}, RequirementFraction{"1", "-1"},
                   RequirementFraction{"1", "0"}, RequirementFraction{"1.2", "1"}})
        CHECK(failure(SiRecipe::requirement(f, {}, tokens)) == Code::InvalidInput);
    CHECK_FALSE(SiRecipe::make(CaseFraction{"1", "000"}, si, {}, tokens));
    CHECK(SiRecipe::requirement(RequirementFraction{"-1", "2"}, {}, tokens)
              .value()
              .materialize(exact)
              .value() == Rational(-1, 2));
}
TEST_CASE("Digit, byte, exponent, integer and work bounds fail before expansion",
          "[IO4-01][N4-02]") {
    const auto accept = [](TokenLimits cap) {
        return SiRecipe::make(DecimalLiteral{"1.2e-02"}, si, {}, cap);
    };
    CHECK(accept({7, 2, 2, 3}));
    for (auto limits : {TokenLimits{6, 2, 2, 3}, TokenLimits{7, 1, 2, 3}, TokenLimits{7, 2, 1, 3},
                        TokenLimits{7, 2, 2, 2}})
        CHECK(failure(accept(limits)) == Code::ResourceExceeded);
    const auto tiny = read(DecimalLiteral{"1.0e-9223372036854775807"});
    CHECK(tiny.exponent() == INT64_MIN);
    CHECK(failure(tiny.materialize(exact)) == Code::ResourceExceeded);
    for (auto s : {"1.0e-9223372036854775808", "1e9223372036854775808", "1e18446744073709551616"})
        CHECK(failure(SiRecipe::make(DecimalLiteral{s}, si, {}, tokens)) == Code::ResourceExceeded);
    const auto power = read(DecimalLiteral{"2e3"});
    CHECK(power.materialize({17, 5}).value() == 2000);
    CHECK(failure(power.materialize({16, 5})) == Code::ResourceExceeded);
    CHECK(failure(power.materialize({17, 4})) == Code::ResourceExceeded);
}
} // namespace
