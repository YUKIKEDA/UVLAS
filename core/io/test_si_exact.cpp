#include "io/si_exact.hpp"

#include <catch2/catch_test_macros.hpp>

#include <limits>
#include <utility>

namespace {
using namespace uvlas::io;
using boost::multiprecision::cpp_int;
using uvlas::numeric::Code;
TEST_CASE("SI zero width requires an exact dyadic result", "[IO4-01][FD-01]") {
    const auto mm = exact_center(Rational(500, 1000), 2);
    REQUIRE(mm);
    CHECK(mm->high == 1);
    CHECK(mm->low == 0);
    CHECK(mm->exponent == -1);
    const auto km = exact_center(Rational(1, 10) * 1000, 7);
    REQUIRE(km);
    CHECK(km->high == 1.5625);
    CHECK(km->exponent == 6);
    const auto inches = exact_center(Rational(120, 100) * Rational(127, 5000), 64);
    REQUIRE_FALSE(inches);
    CHECK(inches.error().code == Code::PrecisionUnresolved);
    const auto zero = exact_center(0, 1);
    REQUIRE(zero);
    CHECK(zero->high == 0);
    CHECK(zero->low == 0);
    CHECK(zero->exponent == 0);
    const auto capped = exact_center(Rational(500, 1000), 1);
    REQUIRE_FALSE(capped);
    CHECK(capped.error().code == Code::ResourceExceeded);
}
TEST_CASE("Scaled exact residual survives ties, carry and subnormal boundaries",
          "[IO4-01][N4-06]") {
    for (int sign : {-1, 1}) {
        for (unsigned gap : {53U, 54U, 105U, 1074U}) {
            const cpp_int base = cpp_int(1) << gap;
            for (int delta : {-1, 1, 3}) {
                const Rational target = sign * (base + delta);
                const auto c = exact_center(target, 1100);
                REQUIRE(c);
                const Rational recovered = (Rational(c->high) + Rational(c->low)) *
                                           (cpp_int(1) << static_cast<unsigned>(c->exponent));
                CHECK(recovered == target);
                if (gap == 53 && delta == 1)
                    CHECK(c->high == sign);
                if (gap == 53 && delta == 3)
                    CHECK(c->high == sign * 0x1.0000000000002p0);
                if (gap == 1074 && delta == 1)
                    CHECK(c->low == sign * std::numeric_limits<double>::denorm_min());
            }
        }
    }
    for (const Rational& lost : {Rational((cpp_int(1) << 1075) + 1),
                                 Rational((cpp_int(1) << 120) + (cpp_int(1) << 55) + 1)}) {
        const auto c = exact_center(lost, 1100);
        REQUIRE_FALSE(c);
        CHECK(c.error().code == Code::PrecisionUnresolved);
    }
}
TEST_CASE("SI error uses the lower allowance across both signs", "[IO4-01][FD-01]") {
    const Dimension length{1, 0, 0, 0};
    const SiRequirement request{length, 2, Rational(1, 4), Rational(1, 8)};
    for (int sign : {-1, 1}) {
        const Rational lower = sign == 1 ? 4 : -6;
        const Rational upper = sign == 1 ? 6 : -4;
        CHECK(check_si_error(length, lower, upper, 1, request, 21));
        const auto beyond = check_si_error(length, lower, upper, Rational(17, 16), request, 64);
        REQUIRE_FALSE(beyond);
        CHECK(beyond.error().code == Code::PrecisionUnresolved);
    }
    CHECK(check_si_error(length, -1, 2, Rational(1, 2), request, 21));
    CHECK_FALSE(check_si_error(length, -1, 2, Rational(9, 16), request, 64));
    CHECK_FALSE(check_si_error(length, 4, 6, 1, request, 20));
    CHECK_FALSE(check_si_error({}, 4, 6, 1, request, 64));
    CHECK_FALSE(check_si_error(length, 6, 4, 1, request, 64));
    CHECK_FALSE(check_si_error(length, 4, 6, -1, request, 64));
    for (const SiRequirement& invalid :
         {SiRequirement{length, 0, 1, 1}, SiRequirement{length, 1, -1, 1},
          SiRequirement{length, 1, 1, -1}})
        CHECK_FALSE(check_si_error(length, 4, 6, 0, invalid, 64));
}
TEST_CASE("A transferred large integer never leaves a dangling SI input", "[IO4-01]") {
    for (bool denominator : {false, true}) {
        const cpp_int large = cpp_int(1) << 200;
        Rational source = denominator ? Rational(1, large) : Rational(large);
        const Rational owner = std::move(source);
        REQUIRE(exact_center(owner, 201));
        // Only backends with detached storage expose this moved-from state.
        if (source.backend().num().size() == 0 || source.backend().denom().size() == 0) {
            const auto moved = exact_center(source, 201);
            REQUIRE_FALSE(moved);
            CHECK(moved.error().code == Code::InvalidInput);
            CHECK_FALSE(check_si_error({}, source, owner, 0, SiRequirement{{}, 1, 0, 0}, 2048));
        }
    }
}
} // namespace
