#include "aero/induction.hpp"
#include "aero/p1_interval.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
using Real = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<60>,
                                           boost::multiprecision::et_off>;
using C = boost::multiprecision::number<
    boost::multiprecision::complex_adaptor<boost::multiprecision::cpp_dec_float<60>>,
    boost::multiprecision::et_off>;
using Vec = std::array<C, 3>;
using Values = std::array<Vec, 3>;
constexpr P1Accuracy tight{P1Precision::TwoWord, 1e-29, 1e-29};
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
NearTriangle sample() {
    return {xyz(.25, .375, .125), {xyz(0, 0, 0), xyz(1, .125, .25), xyz(.125, .75, -.125)}, {2, 0}};
}
Real value(WordPair w) {
    return Real(w.hi) + w.lo;
}
Real center(P1Enclosure x) {
    return ldexp(value(x.center), x.exponent);
}
Real error(P1Enclosure x) {
    return ldexp(Real(x.radius), x.exponent);
}
const Real step = ldexp(Real(1), -115);

// Duffy area integral of the regularized doublet. No line or solid-angle
// evaluations. The oriented area vector carries both J and normal changes.
template <unsigned N>
Values reference(const NearTriangle& t, std::size_t column) {
    using Rule = boost::math::quadrature::gauss<Real, N>;
    static_assert(N % 2 == 0);
    auto perturb = [&](WordPair w, std::size_t i) {
        return C(value(w), i == column ? step : Real(0));
    };
    Vec p, e, f, area;
    Values x;
    for (std::size_t j = 0; j < 3; ++j) {
        p[j] = perturb(t.query[j], j);
        for (std::size_t i = 0; i < 3; ++i)
            x[i][j] = perturb(t.vertices[i][j], 3 + 3 * i + j);
        e[j] = x[1][j] - x[0][j];
        f[j] = x[2][j] - x[0][j];
    }
    for (std::size_t j = 0; j < 3; ++j) {
        auto a = (j + 1) % 3, b = (j + 2) % 3;
        area[j] = e[a] * f[b] - e[b] * f[a];
    }
    C eps = perturb(t.radius, 12), core2 = eps * eps;
    Values out{};
    for (unsigned i = 0; i < N; ++i) {
        const Real u = (1 + (i < N / 2 ? -1 : 1) * Rule::abscissa()[i % (N / 2)]) / 2;
        for (unsigned j = 0; j < N; ++j) {
            const Real v = (1 + (j < N / 2 ? -1 : 1) * Rule::abscissa()[j % (N / 2)]) / 2;
            const std::array<Real, 3> beta{(1 - u) * (1 - v), u, (1 - u) * v};
            const Real weight = (1 - u) * Rule::weights()[i % (N / 2)] *
                                Rule::weights()[j % (N / 2)] /
                                (16 * boost::math::constants::pi<Real>());
            C square{}, normal{};
            Vec r = p;
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; b < 3; ++b)
                    r[a] -= x[b][a] * beta[b];
                square += r[a] * r[a];
                normal += r[a] * area[a];
            }
            const C den = square + core2;
            const C factor = weight / (den * den * sqrt(den));
            for (std::size_t a = 0; a < 3; ++a) {
                C component =
                    factor * ((square - Real(2) * core2) * area[a] - Real(3) * normal * r[a]);
                for (std::size_t k = 0; k < 3; ++k)
                    out[k][a] += beta[k] * component;
            }
        }
    }
    return out;
}
void compare(P1Enclosure x, const Real& coarse, const Real& fine) {
    const auto delta = abs(fine - center(x));
    CAPTURE(coarse, fine, delta, error(x));
    REQUIRE(abs(coarse - fine) < Real("1e-52"));
    REQUIRE(delta < 1e-10);
    REQUIRE(delta <= error(x));
}
TEST_CASE("P1 all 126 near-field components enclose independent area and complex-step values",
          "[AE-03][UI-D02][UI-D04]") {
    auto t = sample();
    SECTION("projection inside") {}
    SECTION("projection beyond endpoints") {
        t.query = xyz(-.5, .2, .125);
    }
    auto result = finite_core_near(t, tight);
    REQUIRE(result);
    for (std::size_t j = 0; j < 13; ++j) {
        auto low = reference<32>(t, j), high = reference<42>(t, j);
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t a = 0; a < 3; ++a) {
                CAPTURE(k, a, j);
                if (j == 0)
                    compare(result->basis[k][a], low[k][a].real(), high[k][a].real());
                compare(result->jacobian[k][a][j], low[k][a].imag() / step,
                        high[k][a].imag() / step);
            }
    }
    REQUIRE(abs(center(result->jacobian[0][2][12])) > 1e-4);
}
TEST_CASE("P1 arithmetic on the facet, edge and vertex retains sheet and radius derivative",
          "[AE-03][UI-D03]") {
    auto t = sample();
    t.vertices = {xyz(0, 0, 0), xyz(1, 0, 0), xyz(0, 1, 0)};
    t.radius = {.08, 0};
    for (auto q : {xyz(.25, .25, 0), xyz(.5, 0, 0), xyz(0, 0, 0)}) {
        t.query = q;
        auto result = finite_core_near(t, tight);
        REQUIRE(result);
        REQUIRE(abs(center(result->basis[0][2])) > .01);
        REQUIRE(abs(center(result->jacobian[0][2][12])) > .01);
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t a = 0; a < 3; ++a)
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto& row = result->jacobian[k][a];
                    REQUIRE(abs(center(row[j]) + center(row[j + 3]) + center(row[j + 6]) +
                                center(row[j + 9])) < 1e-28);
                }
        auto flipped = t;
        std::swap(flipped.vertices[1], flipped.vertices[2]);
        auto reverse = finite_core_near(flipped, tight);
        REQUIRE(reverse);
        for (std::size_t k = 0; k < 3; ++k) {
            REQUIRE(abs(center(result->basis[k][2]) + center(reverse->basis[(3 - k) % 3][2])) <
                    1e-28);
        }
    }
}
void rejected(const uvlas::numeric::Result<NearResult>& result, Code expected) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == expected);
}
void check_scale(const P1Enclosure& a, const P1Enclosure& b, int delta) {
    REQUIRE(a.center.hi == b.center.hi);
    REQUIRE(a.center.lo == b.center.lo);
    REQUIRE(a.radius == b.radius);
    REQUIRE(a.exponent + delta == b.exponent);
}
TEST_CASE("P1 exact low-word differences and scale survive extreme origins", "[AE-03][UI-D06]") {
    auto base = finite_core_near(sample(), tight);
    REQUIRE(base);
    for (int power : {-900, 0, 900}) {
        auto t = sample();
        auto move = [&](Position& q) {
            for (auto& v : q)
                v = {0x1p1000, std::ldexp(v.hi, power)};
        };
        move(t.query);
        for (auto& x : t.vertices)
            move(x);
        t.radius.hi = std::ldexp(t.radius.hi, power);
        auto shifted = finite_core_near(t, tight);
        REQUIRE(shifted);
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t a = 0; a < 3; ++a) {
                check_scale(shifted->basis[k][a], base->basis[k][a], power);
                for (std::size_t j = 0; j < 13; ++j)
                    check_scale(shifted->jacobian[k][a][j], base->jacobian[k][a][j], 2 * power);
            }
        for (auto& x : t.vertices)
            for (auto& v : x)
                v.lo = 0;
        rejected(finite_core_near(t, tight), Code::GeometryInvalid);
    }
}
TEST_CASE("P1 refuses invalid inputs and unresolved precision", "[AE-03][UI-D06]") {
    auto t = sample();
    std::stop_source source;
    source.request_stop();
    rejected(finite_core_near(t, tight, source.get_token()), Code::Cancelled);
    rejected(finite_core_near(t, {P1Precision::TwoWord, 0, 1}), Code::PrecisionUnresolved);
    rejected(finite_core_near(t, {P1Precision::Binary64, 1, 0}), Code::PrecisionUnresolved);
    const auto binary = finite_core_near(t, {P1Precision::Binary64, 1e-12, 1e-12});
    REQUIRE(binary);
    REQUIRE(binary->basis[0][0].center.lo == 0);
    t.radius = {0, 0};
    rejected(finite_core_near(t, tight), Code::InvalidInput);
    t.query[0].lo = std::numeric_limits<double>::infinity();
    t.radius.hi = 1;
    rejected(finite_core_near(t, tight), Code::Nonfinite);
}

TEST_CASE("P1 interval primitives include exact boundaries and control cancellation",
          "[AE-03][UI-D06]") {
    using namespace p1;
    const auto zero = Interval(), one = Interval(1);
    const auto two = Interval(2);
    const auto square = square_root(Interval(4), {});
    REQUIRE_FALSE(square.low < two.high);
    REQUIRE_FALSE(two.low < square.high);
    const auto r = square_root(two, {});
    REQUIRE((r * r).low < two.low);
    REQUIRE(two.high < (r * r).high);
    const auto tiny = from_grid(Integer(1), -1600);
    const auto plus = one + tiny, minus = one - tiny;
    REQUIRE(one.high < plus.high);
    REQUIRE(minus.low < one.low);
    const auto ln2 = ln_two({});
    const auto small = log_one_plus(tiny, ln2, {});
    REQUIRE(zero.high < small.high);
    const auto straddle = log_one_plus({minus.low, plus.high}, ln2, {});
    REQUIRE(straddle.low < ln2.low);
    REQUIRE(ln2.high < straddle.high);
    const auto circle = pi({});
    const auto mid = angle(one, zero, circle, {});
    const auto crossing = angle(one, {-tiny.high, tiny.high}, circle, {});
    REQUIRE_FALSE(mid.low < crossing.low);
    REQUIRE_FALSE(crossing.high < mid.high);
    REQUIRE(angle(one, one, circle, {}).high < mid.low);
    REQUIRE(mid.high < angle(one, -one, circle, {}).low);
    const auto exact = enclose(one, one, P1Precision::TwoWord, 0);
    REQUIRE(exact.radius == 0);
    const auto widened = enclose(plus, one, P1Precision::Binary64, 1);
    REQUIRE(widened.radius > 0);
    const auto allowed = std::ldexp(widened.radius, widened.exponent + 1);
    REQUIRE_NOTHROW(enclose(plus, one, P1Precision::Binary64, allowed));
    REQUIRE_THROWS_AS(enclose(plus, one, P1Precision::Binary64, std::nextafter(allowed, 0.0)),
                      Code);
}
} // namespace
