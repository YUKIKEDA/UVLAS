#include "aero/scatter.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cmath>
#include <limits>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
constexpr ScatterAccuracy accuracy{
    {P1Precision::TwoWord, 1e-28, 1e-28}, 1e-26, 1e-26, 1e-26, 1e-26, 1e-26};
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
ComplexWords z(double x, double y) {
    return {{x, 0}, {y, 0}};
}
using Triple = std::array<SignedStrength, 3>;
constexpr SignedStrength left{{0}, 1}, right{{1}, 1}, last{{2}, -1}, separate{{3}, 1};
struct Patch {
    std::array<Position, 5> nodes{xyz(0, 0, 0), xyz(0, 1, 0), xyz(1, 1, .25), xyz(1, 0, 0),
                                  xyz(3, .5, .125)};
    std::array<FaceTrace, 2> faces{FaceTrace{{10}, WakeColumns{left, right}},
                                   FaceTrace{{11}, Triple{right, right, last}}};
    std::array<Motion, 5> motions{Motion{{0}, xyz(1, 0, -2)}, Motion{{1}, xyz(.5, .25, 1)},
                                  Motion{{2}, xyz(1, -1, .5)}, Motion{{3}, xyz(0, -.5, .25)},
                                  Motion{{4}, xyz(1, .5, -1)}};
    std::array<Strength, 4> strengths{Strength{{0}, {{1, 0x1p-60}, {.25, 0}}, z(.5, -1)},
                                      Strength{{1}, z(2, -1), {{3, -0x1p-61}, {.125, 0}}},
                                      Strength{{2}, z(-1, 2), z(.125, -.5)},
                                      Strength{{3}, z(2, -1), z(0, 1)}};
    Contact::Owner owner;
    Patch() {
        std::vector<Point> points;
        for (std::size_t i = 0; i < 5; ++i)
            points.push_back({{i}, {0}, 0, nodes[i], nodes[i]});
        const std::array<Edge, 8> edges{{{{0}, {0}, {1}},
                                         {{1}, {1}, {2}},
                                         {{2}, {2}, {3}},
                                         {{3}, {3}, {0}},
                                         {{4}, {0}, {2}},
                                         {{5}, {3}, {2}, EdgeId{2}},
                                         {{6}, {3}, {4}},
                                         {{7}, {4}, {2}}}};
        const Quad q{{FacetId{0}, FacetId{1}},
                     {PointId{0}, PointId{1}, PointId{2}, PointId{3}},
                     {DirectedEdge{{0}, 1}, DirectedEdge{{1}, 1}, DirectedEdge{{2}, 1},
                      DirectedEdge{{3}, 1}},
                     {{4}, 1}};
        const Triangle t{{2},
                         {PointId{2}, PointId{3}, PointId{4}},
                         {DirectedEdge{{5}, -1}, DirectedEdge{{6}, 1}, DirectedEdge{{7}, 1}}};
        const std::array shapes{Face{{10}, Wake{{0}}, q}, Face{{11}, Wake{{1}}, t}};
        auto mesh = Topology::build({points, edges, shapes, {}});
        REQUIRE(mesh);
        auto check = Contact::check(*mesh, {100, 100});
        REQUIRE(check);
        owner = *check;
    }
    ScatterInput input() const {
        return {owner,
                {5},
                SourceFace{{0}, {.25, 0}, {.125, 0}},
                {3, 0},
                faces,
                strengths,
                motions,
                std::nullopt,
                WordPair{.25, 0},
                {z(1, .25), z(.5, -.5), z(-2, 1)}};
    }
};
using Real = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<60>,
                                           boost::multiprecision::et_off>;
using C = boost::multiprecision::number<
    boost::multiprecision::complex_adaptor<boost::multiprecision::cpp_dec_float<60>>,
    boost::multiprecision::et_off>;
using V = std::array<C, 3>;
Real number(WordPair p) {
    return Real(p.hi) + p.lo;
}
Real number(P1Enclosure p) {
    return ldexp(number(p.center), p.exponent);
}
C number(ComplexEnclosure p) {
    return {number(p.real), number(p.imag)};
}
C number(ComplexWords p) {
    return {number(p.real), number(p.imag)};
}
Real dual(const C& a, const C& b) {
    return a.real() * b.real() + a.imag() * b.imag();
}
const Real step = ldexp(Real(1), -92);
// Independent derivative of the entire doublet surface integral. The two
// complex-step channels represent physical real and imaginary strengths.
template <unsigned N>
std::array<V, 2> integral(const Patch& p, bool split) {
    using Rule = boost::math::quadrature::gauss<Real, N>;
    std::array<V, 5> x;
    V q;
    for (std::size_t a = 0; a < 3; ++a) {
        for (std::size_t i = 0; i < 5; ++i)
            x[i][a] = C(number(p.nodes[i][a]), step * number(p.motions[i].direction[a]));
        q[a] = Real(".625") * x[0][a] + Real(".25") * x[2][a] + Real(".125") * x[1][a];
    }
    const C radius(3, step / 4), eps2 = radius * radius;
    std::array<V, 2> result{};
    const std::array<std::array<std::size_t, 3>, 3> triangles{{{0, 2, 1}, {0, 3, 2}, {2, 3, 4}}};
    for (const auto& indices : triangles) {
        V a, b, area;
        std::array<std::array<C, 2>, 3> strength;
        for (std::size_t i = 0; i < 3; ++i) {
            a[i] = x[indices[1]][i] - x[indices[0]][i];
            b[i] = x[indices[2]][i] - x[indices[0]][i];
            auto index = indices[i];
            const auto& mu = p.strengths[index < 2                       ? 0
                                         : index == 4                    ? 2
                                         : split && i == 0 && index == 2 ? 3
                                                                         : 1];
            const Real sign = index == 4 ? -1 : 1;
            strength[i][0] = sign * C(number(mu.value.real), number(mu.direction.real) * step);
            strength[i][1] = sign * C(number(mu.value.imag), number(mu.direction.imag) * step);
        }
        for (std::size_t i = 0; i < 3; ++i)
            area[i] = a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3];
        for (unsigned i = 0; i < N; ++i) {
            const Real u = (1 + (i < N / 2 ? -1 : 1) * Rule::abscissa()[i % (N / 2)]) / 2;
            for (unsigned j = 0; j < N; ++j) {
                const Real v = (1 + (j < N / 2 ? -1 : 1) * Rule::abscissa()[j % (N / 2)]) / 2;
                const Real w = (1 - u) * Rule::weights()[i % (N / 2)] *
                               Rule::weights()[j % (N / 2)] /
                               (16 * boost::math::constants::pi<Real>());
                V r;
                C rr{}, rn{};
                for (std::size_t k = 0; k < 3; ++k) {
                    r[k] = q[k] - x[indices[0]][k] - u * a[k] - (1 - u) * v * b[k];
                    rr += r[k] * r[k];
                    rn += r[k] * area[k];
                }
                const C d = rr + eps2;
                const C factor = w / (d * d * sqrt(d));
                for (std::size_t channel = 0; channel < 2; ++channel) {
                    const C value = (1 - u) * (1 - v) * strength[0][channel] +
                                    u * strength[1][channel] + (1 - u) * v * strength[2][channel];
                    for (std::size_t k = 0; k < 3; ++k)
                        result[channel][k] +=
                            factor * value *
                            ((rr - Real(2) * eps2) * area[k] - Real(3) * rn * r[k]);
                }
            }
        }
    }
    return result;
}
void transpose(const ScatterInput& input, const ScatterResult& result) {
    Real lhs = 0, rhs = 0;
    for (std::size_t i = 0; i < 3; ++i)
        lhs += dual(number(input.dual[i]), number(result.jvp[i]));
    for (const auto& out : result.points)
        for (std::size_t i = 0; i < 3; ++i)
            rhs += number(out.gradient[i]) * number(input.motions[out.id.value].direction[i]);
    for (const auto& out : result.strengths)
        rhs += dual(number(out.gradient), number(input.strengths[out.id.value].direction));
    if (result.free_gradient)
        for (std::size_t i = 0; i < 3; ++i)
            rhs += number((*result.free_gradient)[i]) * number((*input.free_direction)[i]);
    if (auto dr = std::get_if<WordPair>(&input.radius_direction))
        rhs += number(result.radius_gradient) * number(*dr);
    REQUIRE(abs(lhs - rhs) < Real("1e-28"));
}
TEST_CASE("W-P1 shared induction agrees with an independently differentiated surface integral",
          "[AE-03][UI-D01][UI-D04][UI-D05]") {
    Patch patch;
    auto request = patch.input();
    auto common = scatter_p1(request, accuracy);
    REQUIRE(common);
    REQUIRE(common->facets.size() == 3);
    REQUIRE(common->facets[0].cancelled[0]);
    REQUIRE(common->facets[1].cancelled[2]);
    REQUIRE(common->facets[1].cancelled[1]);
    REQUIRE(common->facets[2].cancelled[0]);
    transpose(request, *common);
    std::get<Triple>(patch.faces[1].columns)[0] = separate;
    auto distinct = scatter_p1(request, accuracy);
    REQUIRE(distinct);
    REQUIRE_FALSE(distinct->facets[1].cancelled[1]);
    REQUIRE_FALSE(distinct->facets[2].cancelled[0]);
    transpose(request, *distinct);
    REQUIRE(abs(number(common->jvp[2]) - number(distinct->jvp[2])) > Real("1e-6"));
    for (bool split : {false, true}) {
        auto coarse = integral<24>(patch, split), fine = integral<32>(patch, split);
        const auto& result = split ? *distinct : *common;
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t channel = 0; channel < 2; ++channel) {
                CAPTURE(i, channel, split);
                const auto& c = coarse[channel][i];
                const auto& f = fine[channel][i];
                REQUIRE(abs(c.real() - f.real()) < Real("1e-24"));
                REQUIRE(abs((c.imag() - f.imag()) / step) < Real("1e-24"));
                const auto v = number(result.velocity[i]), j = number(result.jvp[i]);
                REQUIRE(abs((channel ? v.imag() : v.real()) - f.real()) < Real("1e-25"));
                REQUIRE(abs((channel ? j.imag() : j.real()) - f.imag() / step) < Real("1e-25"));
            }
    }
}
TEST_CASE("Mixed analytic and Gauss neighbors retain the explicit boundary line",
          "[AE-03][UI-D05][UI-D06]") {
    Patch patch;
    auto input = patch.input();
    input.source = FreePoint{xyz(1, .5, 6.5)};
    input.free_direction = xyz(.5, -.25, 1);
    auto cost = plan_scatter_induction(input);
    REQUIRE(cost);
    CHECK(*cost == plan_p1(0, 3).value());
    auto exact = accuracy;
    exact.local.budget = P1Limits{*cost, Admission::Estimate};
    auto shortfall = exact;
    --shortfall.local.budget->capacity.steps;
    const auto failure = scatter_p1(input, shortfall);
    REQUIRE_FALSE(failure);
    CHECK(failure.error().code == Code::ResourceExceeded);
    auto result = scatter_p1(input, exact);
    REQUIRE(result);
    CHECK(result->usage.reservation == *cost);
    CHECK(result->usage.steps <= cost->steps);
    CHECK(result->usage.gauss_calls == 2);
    CHECK(result->usage.analytic_calls == 1);
    REQUIRE(result->free_gradient.has_value());
    REQUIRE(result->facets[0].branch == P1Branch::Gauss12);
    REQUIRE(result->facets[1].difference);
    REQUIRE(result->facets[2].branch == P1Branch::Analytic);
    REQUIRE_FALSE(result->facets[2].cancelled[0]);
    transpose(input, *result);
}
TEST_CASE("All material occurrences move together and the physical adjoint is real",
          "[AE-03][UI-D03][UI-D04]") {
    Patch patch;
    auto input = patch.input();
    input.radius_direction = FixedRadius{};
    for (auto& strength : patch.strengths) {
        strength.value.imag = {0, 0};
        strength.direction = {};
    }
    for (auto& motion : patch.motions)
        motion.direction = xyz(.25, 1, -2);
    for (auto source :
         {Source{SourceVertex{{2}}}, Source{SourceEdge{{5}, {.25, 0}}}, input.source}) {
        input.source = source;
        auto result = scatter_p1(input, accuracy);
        REQUIRE(result);
        REQUIRE_FALSE(result->free_gradient);
        transpose(input, *result);
        for (std::size_t i = 0; i < 3; ++i) {
            REQUIRE(number(result->velocity[i]).imag() == 0);
            REQUIRE(abs(number(result->jvp[i])) < Real("1e-28"));
            Real sum = 0;
            for (const auto& p : result->points)
                sum += number(p.gradient[i]);
            REQUIRE(abs(sum) < Real("1e-28"));
        }
    }
}
TEST_CASE("Shared scatter rejects missing owners, mixed query directions and invalid columns",
          "[AE-03][UI-D05][UI-D06]") {
    Patch patch;
    auto input = patch.input();
    auto reject = [&](const ScatterInput& bad, Code code) {
        auto result = scatter_p1(bad, accuracy);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    auto bad = input;
    bad.free_direction = xyz(0, 0, 0);
    reject(bad, Code::InvalidInput);
    bad = input;
    bad.strengths = bad.strengths.first(2);
    reject(bad, Code::InvalidInput);
    bad = input;
    bad.motions = bad.motions.first(4);
    reject(bad, Code::InvalidInput);
    bad = input;
    bad.dual[0].imag.lo = std::numeric_limits<double>::infinity();
    reject(bad, Code::Nonfinite);
    bad = input;
    bad.radius = {0, 0};
    reject(bad, Code::GeometryInvalid);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = scatter_p1(input, accuracy, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    std::get<Triple>(patch.faces[1].columns)[0].sign = -1;
    auto opposite = scatter_p1(input, accuracy);
    REQUIRE(opposite);
    REQUIRE_FALSE(opposite->facets[2].cancelled[0]);
    transpose(input, *opposite);
    std::get<Triple>(patch.faces[1].columns)[0].sign = 0;
    reject(input, Code::InvalidInput);
}
TEST_CASE("Empty contact snapshot returns the exact zero action", "[AE-03][UI-D04]") {
    auto mesh = Topology::build({});
    REQUIRE(mesh);
    auto snapshot = Contact::check(*mesh, {0, 0});
    REQUIRE(snapshot);
    ScatterInput input{*snapshot, {0},        FreePoint{xyz(0, 0, 0)}, {0, 0}, {}, {},
                       {},        Position{}, FixedRadius{},           {}};
    auto zero = scatter_p1(input, {{P1Precision::Binary64, 0, 0}, 0, 0, 0, 0, 0});
    REQUIRE(zero);
    REQUIRE(zero->facets.empty());
    for (const auto& v : zero->velocity) {
        REQUIRE(number(v) == C{});
        REQUIRE(v.real.radius == 0);
        REQUIRE(v.imag.radius == 0);
    }
}

TEST_CASE("The transpose covers the free point, four quad owners and radius independently",
          "[AE-03][UI-D04]") {
    Patch patch;
    for (auto& motion : patch.motions)
        motion.direction = {};
    for (auto& strength : patch.strengths)
        strength.direction = {};
    for (std::size_t i = 0; i < 16; ++i) {
        CAPTURE(i);
        auto input = patch.input();
        input.source = FreePoint{xyz(.25, .125, .5)};
        input.free_direction = Position{};
        input.radius_direction = FixedRadius{};
        if (i < 3)
            (*input.free_direction)[i] = {1, 0};
        else if (i < 15)
            patch.motions[(i - 3) / 3].direction[i % 3] = {1, 0};
        else
            input.radius_direction = WordPair{1, 0};
        auto result = scatter_p1(input, accuracy);
        REQUIRE(result);
        transpose(input, *result);
        for (auto& motion : patch.motions)
            motion.direction = {};
    }
}
void same_bits(double a, double b) {
    REQUIRE(std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b));
}
void same(const P1Enclosure& a, const P1Enclosure& b) {
    same_bits(a.center.hi, b.center.hi);
    same_bits(a.center.lo, b.center.lo);
    same_bits(a.radius, b.radius);
    REQUIRE(a.exponent == b.exponent);
}
void same(const ComplexEnclosure& a, const ComplexEnclosure& b) {
    same(a.real, b.real);
    same(a.imag, b.imag);
}
void same(const FacetReport& a, const FacetReport& b) {
    REQUIRE(a.id == b.id);
    REQUIRE(a.branch == b.branch);
    REQUIRE(a.cancelled == b.cancelled);
    REQUIRE(a.midpoint_excluded == b.midpoint_excluded);
    REQUIRE(a.difference.has_value() == b.difference.has_value());
    if (a.difference)
        for (unsigned i = 0; i < 3; ++i) {
            same_bits(a.difference->basis[i], b.difference->basis[i]);
            for (unsigned j = 0; j < 13; ++j)
                same_bits(a.difference->jacobian[i][j], b.difference->jacobian[i][j]);
        }
}
void compare_axes(ScatterInput in, ScatterAccuracy limits) {
    const auto all = scatter_p1_axes(in, limits);
    REQUIRE(all);
    for (unsigned axis = 0; axis < 3; ++axis) {
        CAPTURE(axis);
        in.dual = {};
        in.dual[axis].real = {1, 0};
        const auto single = scatter_p1(in, limits);
        REQUIRE(single);
        transpose(in, *single);
        const auto& duals = all->dual[axis];
        same(duals.radius_gradient, single->radius_gradient);
        REQUIRE(duals.free_gradient.has_value() == single->free_gradient.has_value());
        for (unsigned i = 0; i < 3; ++i) {
            same(all->velocity[i], single->velocity[i]);
            same(all->jvp[i], single->jvp[i]);
            if (duals.free_gradient)
                same((*duals.free_gradient)[i], (*single->free_gradient)[i]);
        }
        REQUIRE(duals.points.size() == single->points.size());
        for (std::size_t i = 0; i < duals.points.size(); ++i) {
            REQUIRE(duals.points[i].id == single->points[i].id);
            for (unsigned j = 0; j < 3; ++j)
                same(duals.points[i].gradient[j], single->points[i].gradient[j]);
        }
        REQUIRE(duals.strengths.size() == single->strengths.size());
        for (std::size_t i = 0; i < duals.strengths.size(); ++i) {
            REQUIRE(duals.strengths[i].id == single->strengths[i].id);
            same(duals.strengths[i].gradient, single->strengths[i].gradient);
        }
        REQUIRE(all->facets.size() == single->facets.size());
        for (std::size_t i = 0; i < all->facets.size(); ++i)
            same(all->facets[i], single->facets[i]);
        REQUIRE(all->usage.reservation == single->usage.reservation);
        REQUIRE(all->usage.steps == single->usage.steps);
        REQUIRE(all->usage.gauss_calls == single->usage.gauss_calls);
        REQUIRE(all->usage.analytic_calls == single->usage.analytic_calls);
        REQUIRE(all->usage.contour_calls == single->usage.contour_calls);
    }
}
TEST_CASE("One P1 pass matches three Cartesian transposes including diagnostics and widths",
          "[AE-03][UI-D04][UI-D05][UW-D06]") {
    Patch patch;
    auto input = patch.input();
    compare_axes(input, accuracy);
    input.source = FreePoint{xyz(1, .5, 6.5)};
    input.free_direction = xyz(.5, -.25, 1);
    compare_axes(input, accuracy);
    patch.faces[0].columns = ConstantWakeColumn{right};
    const auto plan = plan_scatter_induction(input);
    REQUIRE(plan);
    auto tight = accuracy;
    tight.local.budget = P1Limits{*plan, Admission::Estimate};
    compare_axes(input, tight);
    const auto rejected = [&](Code reason, const std::stop_token& stop = {}) {
        const auto shared = scatter_p1_axes(input, tight, stop);
        REQUIRE_FALSE(shared);
        REQUIRE(shared.error().code == reason);
        for (unsigned axis = 0; axis < 3; ++axis) {
            input.dual = {};
            input.dual[axis].real = {1, 0};
            const auto one = scatter_p1(input, tight, stop);
            REQUIRE_FALSE(one);
            REQUIRE(one.error().code == shared.error().code);
            REQUIRE(one.error().operation == shared.error().operation);
        }
    };
    std::stop_source stop;
    stop.request_stop();
    rejected(Code::Cancelled, stop.get_token());
    --tight.local.budget->capacity.steps;
    rejected(Code::ResourceExceeded);
    ++tight.local.budget->capacity.steps;
    tight.velocity = 0;
    rejected(Code::PrecisionUnresolved);
    tight = accuracy;
    input.free_direction.reset();
    rejected(Code::InvalidInput);
}
} // namespace
