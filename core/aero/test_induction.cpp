#include "aero/induction.hpp"
#include "aero/p1_interval.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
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
struct P1Triangle {
    Position query;
    std::array<Position, 3> vertices;
    WordPair radius;
};
uvlas::numeric::Result<P1Result> run_kernel(const P1Triangle& t, P1Accuracy accuracy,
                                            std::stop_token stop = {},
                                            std::optional<Source> source = std::nullopt) {
    std::vector<Point> points;
    std::vector<Edge> edges;
    Triangle tri{{0}, {}, {}};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& x = t.vertices[i];
        points.push_back({{i}, {0}, 0, x, x});
        edges.push_back({{i}, {i}, {(i + 1) % 3}});
        tri.vertices[i] = {i};
        tri.boundary[i] = {{i}, 1};
    }
    const std::array faces{Face{{0}, Bound{}, tri}};
    auto mesh = Topology::build({points, edges, faces, {}});
    if (!mesh)
        return std::unexpected(mesh.error());
    auto contact = Contact::check(*mesh, {10, 10});
    if (!contact)
        return std::unexpected(contact.error().failure);
    return evaluate_p1({*contact, {0}, source.value_or(FreePoint{t.query}), {0}, t.radius},
                       accuracy, stop);
}
P1Triangle sample() {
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
Values reference(const P1Triangle& t, std::size_t column) {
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
    auto result = run_kernel(t, tight);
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
        auto result = run_kernel(t, tight, {}, SourceFace{{0}, q[0], q[1]});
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
        auto reverse = run_kernel(flipped, tight, {}, SourceFace{{0}, q[1], q[0]});
        REQUIRE(reverse);
        for (std::size_t k = 0; k < 3; ++k) {
            REQUIRE(abs(center(result->basis[k][2]) + center(reverse->basis[(3 - k) % 3][2])) <
                    1e-28);
        }
    }
}
void rejected(const uvlas::numeric::Result<P1Result>& result, Code expected) {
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
    auto source = sample();
    SECTION("analytic") {}
    SECTION("far") {
        source.query = xyz(.125, .25, 9);
    }
    auto base = run_kernel(source, tight);
    REQUIRE(base);
    for (int power : {-900, 0, 900}) {
        auto t = source;
        auto move = [&](Position& q) {
            for (auto& v : q)
                v = {0x1p1000, std::ldexp(v.hi, power)};
        };
        move(t.query);
        for (auto& x : t.vertices)
            move(x);
        t.radius.hi = std::ldexp(t.radius.hi, power);
        auto shifted = run_kernel(t, tight);
        REQUIRE(shifted);
        REQUIRE(shifted->branch == base->branch);
        if (base->difference) {
            REQUIRE(shifted->difference);
            REQUIRE(shifted->difference->basis == base->difference->basis);
            REQUIRE(shifted->difference->jacobian == base->difference->jacobian);
        }
        for (std::size_t k = 0; k < 3; ++k)
            for (std::size_t a = 0; a < 3; ++a) {
                check_scale(shifted->basis[k][a], base->basis[k][a], power);
                for (std::size_t j = 0; j < 13; ++j)
                    check_scale(shifted->jacobian[k][a][j], base->jacobian[k][a][j], 2 * power);
            }
        for (auto& x : t.vertices)
            for (auto& v : x)
                v.lo = 0;
        rejected(run_kernel(t, tight), Code::GeometryInvalid);
    }
}
TEST_CASE("P1 refuses invalid inputs and unresolved precision", "[AE-03][UI-D06]") {
    auto t = sample();
    std::stop_source source;
    source.request_stop();
    rejected(run_kernel(t, tight, source.get_token()), Code::Cancelled);
    rejected(run_kernel(t, {P1Precision::TwoWord, 0, 1}), Code::PrecisionUnresolved);
    rejected(run_kernel(t, {P1Precision::Binary64, 1, 0}), Code::PrecisionUnresolved);
    const auto binary = run_kernel(t, {P1Precision::Binary64, 1e-12, 1e-12});
    REQUIRE(binary);
    REQUIRE(binary->basis[0][0].center.lo == 0);
    t.radius = {-1, 0};
    rejected(run_kernel(t, tight), Code::InvalidInput);
    t.query[0].lo = std::numeric_limits<double>::infinity();
    t.radius.hi = 1;
    rejected(run_kernel(t, tight), Code::Nonfinite);
}

TEST_CASE("P1 coefficient unpacking preserves the wide grid and exponent failures",
          "[AE-03][UI-D06][N4-07]") {
    using namespace p1;
    auto original = [](const P1Enclosure& x) {
        const auto c = from_grid(exact(x.center), x.exponent - 2148);
        const auto r = from_grid(decode(x.radius), x.exponent - 2148);
        return Interval{(c - r).low, (c + r).high};
    };
    for (int e : {-999492, -999491, 0, 999999, 1000000})
        for (double hi : {0., -.5, .75, -0x1.fffffffffffffp-1, 1.})
            for (double lo : {0., -hi, 0x1p-201, -0x1p-202, 0x1p-55})
                for (double width : {0., 0x1p-201, 0x1p-110, 0x1.fffffffffffffp-1}) {
                    const P1Enclosure x{{hi, lo}, width, e};
                    CAPTURE(hi, lo, width, e);
                    const auto expected = original(x);
                    const auto actual = from_enclosure(x);
                    REQUIRE(actual.low.m == expected.low.m);
                    REQUIRE(actual.high.m == expected.high.m);
                    REQUIRE(actual.low.e == expected.low.e);
                    REQUIRE(actual.high.e == expected.high.e);
                }
    for (const auto x :
         {P1Enclosure{{.5, 0}, 0x1p-201, -999545}, P1Enclosure{{.5, 0}, 0, 1000257}}) {
        REQUIRE_THROWS_AS(original(x), Code);
        REQUIRE_THROWS_AS(from_enclosure(x), Code);
    }
}

TEST_CASE("Point directions preserve both endpoint words and all exponent checks",
          "[AE-03][UI-D06][N4-07]") {
    using namespace p1;
    const Integer edge = (Integer(1) << 256) - 1;
    const Interval mixed{from_grid(-edge, -256).low, from_grid(edge, -256).high};
    for (int power : {-999492, 0, 1000000})
        for (double hi : {-.75, 0., .75, 1.})
            for (double lo : {-hi, 0x1p-201, -0x1p-202, 0x1p-54})
                for (double radius : {0., 0x1p-120, .75}) {
                    const P1Enclosure x{{hi, lo}, radius, power};
                    for (const auto& d : {Interval(0), Interval(1), Interval(-1),
                                          from_grid(edge, -256), from_grid(-edge, -256), mixed}) {
                        CAPTURE(power, hi, lo, radius);
                        const auto expected = from_enclosure(x) * d;
                        const auto actual = multiply_enclosure(x, d);
                        REQUIRE(actual.low.m == expected.low.m);
                        REQUIRE(actual.high.m == expected.high.m);
                        REQUIRE(actual.low.e == expected.low.e);
                        REQUIRE(actual.high.e == expected.high.e);
                    }
                }
    const auto failed = [](const P1Enclosure& x, const Interval& d) {
        REQUIRE_THROWS_AS(from_enclosure(x) * d, Code);
        REQUIRE_THROWS_AS(multiply_enclosure(x, d), Code);
    };
    failed({{.5, 0}, 0x1p-201, -999545}, Interval(0));
    failed({{.5, 0}, 0, -999492}, from_grid(1, -300));
    failed({{.5, 0}, 0, 1000000}, from_grid(-1, 300));
}

TEST_CASE("P1 interval products round the exact four-corner hull for every sign pair",
          "[AE-03][UI-D06]") {
    using namespace p1;
    // Each input is an exact integer on the 2^-256 grid. The products
    // below are exact integers on the 2^-512 grid, including both zeros.
    const Integer edge = (Integer(1) << 256) - 1, mid = (Integer(1) << 255) + 1,
                  small = (Integer(1) << 149) + 3;
    const std::array<Integer, 7> grid{-edge, -mid, -small, 0, small, mid, edge};
    auto verify = [](const Endpoint& actual, Integer value, bool upper) {
        if (value == 0) {
            REQUIRE(actual.m == 0);
            REQUIRE(actual.e == 0);
            return;
        }
        const Integer positive = abs(value);
        const auto discard = boost::multiprecision::msb(positive) - 255;
        const Integer unit = Integer(1) << discard;
        Integer rounded = value / unit;
        if (value % unit != 0)
            rounded += upper ? (value > 0 ? 1 : 0) : (value < 0 ? -1 : 0);
        REQUIRE(actual.m != 0);
        REQUIRE(boost::multiprecision::msb(abs(actual.m)) == 255);
        REQUIRE(actual.e >= -512);
        REQUIRE((Integer(actual.m) * (Integer(1) << (actual.e + 512))) == rounded * unit);
    };
    for (const auto& a : grid)
        for (const auto& b : grid) {
            if (b < a)
                continue;
            const Interval x{from_grid(a, -256).low, from_grid(b, -256).high};
            for (const auto& c : grid)
                for (const auto& d : grid) {
                    if (d < c)
                        continue;
                    const Interval y{from_grid(c, -256).low, from_grid(d, -256).high};
                    const auto product = x * y;
                    const std::array<Integer, 4> corners{a * c, a * d, b * c, b * d};
                    verify(product.low, std::ranges::min(corners), false);
                    verify(product.high, std::ranges::max(corners), true);
                }
        }
    // The tiny products are not extrema, but the original arithmetic
    // contract still requires a failure on their out-of-range exponents.
    const auto tiny = from_grid(Integer(1), -600000);
    const Interval x{tiny.low, Interval(1).high}, y{-tiny.high, tiny.high};
    try {
        (void)(x * y);
        FAIL("Ignored a non-extremal exponent underflow");
    } catch (Code reason) {
        REQUIRE(reason == Code::PrecisionUnresolved);
    }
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
void check_delta(P1Enclosure x, const Real& fixed, const Real& integrated) {
    const Real difference = abs(fixed - center(x));
    CAPTURE(fixed, integrated, difference, error(x));
    REQUIRE(difference <= error(x));
    REQUIRE(abs(center(x) - integrated) < Real("1e-10"));
}
TEST_CASE("P1 Gauss12 encloses all discrete values separately from quadrature differences",
          "[AE-03][UI-D02][UI-D04][UI-D06]") {
    const P1Triangle t{
        xyz(.375, .625, 20.125), {xyz(0, 0, 0), xyz(3, 0, 0), xyz(0, 4, 0)}, {.125, 0}};
    auto result = run_kernel(t, tight);
    REQUIRE(result);
    REQUIRE(result->branch == P1Branch::Gauss12);
    REQUIRE(result->difference);
    for (std::size_t j = 0; j < 13; ++j) {
        const auto low = reference<8>(t, j), fixed = reference<12>(t, j),
                   area = reference<32>(t, j);
        for (std::size_t i = 0; i < 3; ++i) {
            Real square_basis = 0, square_jacobian = 0;
            for (std::size_t a = 0; a < 3; ++a) {
                CAPTURE(i, j, a);
                if (j == 0)
                    check_delta(result->basis[i][a], fixed[i][a].real(), area[i][a].real());
                check_delta(result->jacobian[i][a][j], fixed[i][a].imag() / step,
                            area[i][a].imag() / step);
                const Real dv = fixed[i][a].real() - low[i][a].real();
                const Real dj = (fixed[i][a].imag() - low[i][a].imag()) / step;
                square_basis += dv * dv;
                square_jacobian += dj * dj;
            }
            const auto& diagnostics = *result->difference;
            REQUIRE(5 * sqrt(square_basis) <= diagnostics.basis[i]);
            REQUIRE(25 * sqrt(square_jacobian) <= diagnostics.jacobian[i][j]);
            REQUIRE(diagnostics.basis[i] <= 1e-10);
            REQUIRE(diagnostics.jacobian[i][j] <= 1e-10);
        }
    }
}
TEST_CASE("P1 nearest face, edge and vertex use exact distance at four longest edges",
          "[AE-03][UI-D06]") {
    P1Triangle t{xyz(.375, .625, 20), {xyz(0, 0, 0), xyz(3, 0, 0), xyz(0, 4, 0)}, {.125, 0}};
    const auto equal = run_kernel(t, tight);
    REQUIRE(equal);
    REQUIRE(equal->branch == P1Branch::Analytic);
    REQUIRE_FALSE(equal->difference);
    t.query[2].lo = -0x1p-60;
    const auto below = run_kernel(t, tight);
    REQUIRE(below);
    REQUIRE(below->branch == P1Branch::Analytic);
    t.query[2].lo = 0x1p-60;
    const auto above = run_kernel(t, tight);
    REQUIRE(above);
    REQUIRE(above->branch == P1Branch::Gauss12);
    for (std::size_t j = 0; j < 13; ++j) {
        const auto area = reference<32>(t, j);
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t a = 0; a < 3; ++a) {
                if (j == 0)
                    REQUIRE(abs(center(above->basis[i][a]) - area[i][a].real()) < 1e-10);
                REQUIRE(abs(center(above->jacobian[i][a][j]) - area[i][a].imag() / step) < 1e-10);
                REQUIRE(abs(center(equal->jacobian[i][a][j]) - area[i][a].imag() / step) < 1e-10);
            }
    }
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t a = 0; a < 3; ++a) {
            REQUIRE(abs(center(below->basis[i][a]) - center(above->basis[i][a])) < 1e-10);
            for (std::size_t j = 0; j < 13; ++j)
                REQUIRE(abs(center(below->jacobian[i][a][j]) - center(above->jacobian[i][a][j])) <
                        1e-10);
        }
    // Outside the projected face. Distances 12,16,20 form a right triangle.
    for (auto q : {xyz(1, -12, 16), xyz(-12, 0, 16)}) {
        t.query = q;
        auto on = run_kernel(t, tight);
        REQUIRE(on);
        REQUIRE(on->branch == P1Branch::Analytic);
        t.query[2].hi = std::nextafter(16., 17.);
        auto far = run_kernel(t, tight);
        REQUIRE(far);
        REQUIRE(far->branch == P1Branch::Gauss12);
    }
}
TEST_CASE("Ideal P1 normal derivative survives exterior limit and collinear extension",
          "[AE-03][UI-D02][UI-D04]") {
    P1Triangle t{xyz(3, 3, 0), {xyz(0, 0, 0), xyz(2, 0, 0), xyz(0, 2, 0)}, {0, 0}};
    for (auto q : {xyz(3, 3, 0), xyz(3, 0, 0), xyz(.25, .5, 2), xyz(.5, .25, -2), xyz(1, 2, 20)}) {
        t.query = q;
        const auto result = run_kernel(t, tight);
        REQUIRE(result);
        REQUIRE(result->incidence == Incidence::Detached);
        REQUIRE(result->branch == (q[2].hi == 20 ? P1Branch::Gauss12 : P1Branch::Analytic));
        if (q[2].hi == 0) {
            REQUIRE(center(result->basis[0][0]) == 0);
            REQUIRE(abs(center(result->jacobian[0][0][2])) > 1e-5);
        }
        for (std::size_t j = 0; j < 13; ++j) {
            const auto reference_low = reference<24>(t, j);
            const auto reference_high = reference<32>(t, j);
            for (std::size_t k = 0; k < 3; ++k)
                for (std::size_t a = 0; a < 3; ++a) {
                    CAPTURE(q[0].hi, q[1].hi, q[2].hi, k, a, j);
                    if (j == 0)
                        REQUIRE(abs(center(result->basis[k][a]) - reference_high[k][a].real()) <
                                1e-10);
                    REQUIRE(abs((reference_low[k][a].imag() - reference_high[k][a].imag()) / step) <
                            1e-11);
                    REQUIRE(abs(center(result->jacobian[k][a][j]) -
                                reference_high[k][a].imag() / step) < 1e-10);
                    if (j == 12) {
                        REQUIRE(center(result->jacobian[k][a][j]) == 0);
                        REQUIRE(error(result->jacobian[k][a][j]) == 0);
                    }
                }
        }
    }
}
} // namespace
