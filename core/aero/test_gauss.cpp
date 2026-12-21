#include "aero/p1_gauss.hpp"

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <limits>
#include <utility>

namespace {
using namespace uvlas::aero::detail;
using namespace uvlas::aero::detail::p1;
using boost::multiprecision::cpp_int;
using boost::multiprecision::cpp_rational;
cpp_rational rational(const Endpoint& x) {
    REQUIRE(x.e < 0);
    REQUIRE(boost::multiprecision::msb(x.m) == 255);
    return cpp_rational(cpp_int(x.m), cpp_int(1) << (-x.e));
}
struct Evaluation {
    int variations;
    cpp_int polynomial, previous;
};
// P_0 through P_n form a Sturm chain in reverse degree order. At a
// zero of an interior polynomial its neighbors have opposite signs,
// and at a zero of P_n, P_{n-1} has the sign of P'_n. Multiply P_k by
// k! denominator^k, a positive factor, so all signs are exact.
Evaluation sturm(int n, const cpp_int& numerator, const cpp_int& denominator) {
    cpp_int previous = 1, current = numerator;
    int variations = 0, sign = 1;
    auto count = [&](const cpp_int& value) {
        if (value == 0)
            return;
        int next = value > 0 ? 1 : -1;
        if (sign != next)
            ++variations;
        sign = next;
    };
    count(current);
    for (int k = 2; k <= n; ++k) {
        cpp_int value = (2 * k - 1) * numerator * current -
                        (k - 1) * (k - 1) * denominator * denominator * previous;
        previous = current;
        current = value;
        count(current);
    }
    return {variations, current, previous};
}
void certify(int n, const Node& node) {
    const auto& x = node.coordinate;
    REQUIRE(x.low.e == x.high.e);
    REQUIRE(x.low.m + 1 == x.high.m);
    cpp_int den = cpp_int(1) << (-x.low.e);
    cpp_int z = 2 * cpp_int(x.low.m) - den;
    const auto left = sturm(n, z, den), right = sturm(n, z + 2, den);
    REQUIRE(left.variations - right.variations == 1);
    REQUIRE(left.polynomial != 0);
    REQUIRE(right.polynomial != 0);
    // Narrow once more for an independent proof that the rounded weight
    // interval contains (1-z^2)/(n P_{n-1}(z))^2. The shift halves the
    // standard [-1,1] weight. On [-1,1], the recurrence bounds the sum of
    // absolute coefficients of P_k by 3^k, hence |P'_k| <= k*3^k < 10^7.
    for (int i = 0; i < 64; ++i) {
        den *= 2;
        z *= 2;
        if (sturm(n, z + 2, den).variations == left.variations)
            z += 2;
    }
    const auto lower = sturm(n, z, den);
    cpp_int factor = 1;
    for (int k = 1; k < n; ++k)
        factor *= den * k;
    const cpp_rational p(abs(lower.previous), factor);
    const cpp_rational tolerance(20000000, den);
    REQUIRE(p > tolerance);
    const auto a = cpp_rational(abs(z), den), b = cpp_rational(abs(z + 2), den);
    const cpp_rational lo = std::min(a, b), hi = std::max(a, b);
    REQUIRE(rational(node.weight.low) * n * n * (p + tolerance) * (p + tolerance) <= 1 - hi * hi);
    REQUIRE(rational(node.weight.high) * n * n * (p - tolerance) * (p - tolerance) >= 1 - lo * lo);
}
template <std::size_t N>
void check_table(std::span<const Node, N> table) {
    std::array<cpp_rational, 2 * N> lower{}, upper{};
    cpp_rational last = 0;
    for (const auto& node : table) {
        const auto a = rational(node.coordinate.low), b = rational(node.coordinate.high);
        REQUIRE(a > last);
        REQUIRE(b < 1);
        last = b;
        certify(static_cast<int>(N), node);
        cpp_rational lo = rational(node.weight.low), hi = rational(node.weight.high);
        REQUIRE(lo > 0);
        for (std::size_t k = 0; k < 2 * N; ++k) {
            lower[k] += lo;
            upper[k] += hi;
            lo *= a;
            hi *= b;
        }
    }
    for (std::size_t k = 0; k < 2 * N; ++k) {
        CAPTURE(N, k);
        REQUIRE(lower[k] * (k + 1) <= 1);
        REQUIRE(upper[k] * (k + 1) >= 1);
    }
}
TEST_CASE("P1 dyadic Gauss intervals isolate all roots, weights and moments", "[AE-03][UI-D06]") {
    check_table(gauss8());
    check_table(gauss12());
}
TEST_CASE("P1 per-column diagnostic checks errors and both rounding radii", "[AE-03][UI-D06]") {
    Components fine{}, coarse{};
    const Interval unit(1);
    coarse[0].center.hi = 9e-11;
    REQUIRE(compare_rules(fine, coarse, unit, {}) >= 9e-11);
    coarse[1].center.hi = 9e-11;
    REQUIRE_THROWS_AS(compare_rules(fine, coarse, unit, {}), uvlas::numeric::Code);
    coarse[1].center.hi = 0;
    fine[0].radius = 6e-12;
    coarse[1].radius = 6e-12;
    REQUIRE_THROWS_AS(compare_rules(fine, coarse, unit, {}), uvlas::numeric::Code);
    fine[0].center.hi = 1;
    coarse[0].center.hi = 1 + 9e-9;
    REQUIRE_NOTHROW(compare_rules(fine, coarse, unit, {}));
    coarse[0].center.hi = 1 + 1.1e-8;
    REQUIRE_THROWS_AS(compare_rules(fine, coarse, unit, {}), uvlas::numeric::Code);
}
} // namespace
