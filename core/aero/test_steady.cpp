#include "aero/steady.hpp"

#include <boost/math/quadrature/gauss.hpp>
#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <limits>
#include <numbers>
#include <set>

namespace {
using namespace uvlas::aero;
using namespace uvlas::aero::detail;
using uvlas::numeric::Code;
using uvlas::numeric::WordPair;
using Pair = std::array<double, 2>;
using Vec = std::array<double, 3>;
constexpr SteadyLimits limits{
    4,
    {10000, 10000},
    {{P1Precision::TwoWord, 1e-26, 1e-26}, 1e-23, 1e-23, 1e-23, 1e-23, 1e-23},
    1e-13,
    10,
    1e-20};
constexpr std::array<WordPair, 2> prescribed{{{1, 0}, {-2, 0}}};
constexpr Vec origin{.125, -.25, .5}, motion{.25, .125, .25};
Position xyz(Vec x) {
    return {{{x[0], 0}, {x[1], 0}, {x[2], 0}}};
}
SteadyPlate plate() {
    return {1,
            2,
            1,
            2,
            2,
            1.25,
            {.75, 0},
            xyz({8, .25, 1}),
            xyz(motion),
            xyz(origin),
            SteadyWakeClosure{}};
}
double value(const P1Enclosure& e) {
    return std::ldexp(e.center.hi + e.center.lo, e.exponent);
}
void compare(const EnclosedVector& actual, Vec expected, double tolerance = 1.e-10) {
    for (std::size_t a = 0; a < 3; ++a) {
        CAPTURE(a, expected[a], value(actual[a]));
        CHECK(std::abs(value(actual[a]) - expected[a]) < tolerance);
    }
}
// Integrate the regularized doublet directly on four unsplit rectangles.
// No contour, orientation table, triangle, scattering or Jacobian is shared.
template <unsigned N>
Vec area(Vec q, Pair g, Pair tail, bool dz = false) {
    using Rule = boost::math::quadrature::gauss<double, N>;
    auto node = [](unsigned i) {
        return .5 + .5 * (i < N / 2 ? -1. : 1.) * Rule::abscissa()[i % (N / 2)];
    };
    Vec v{};
    for (std::size_t j = 0; j < 2; ++j)
        for (bool wake : {false, true}) {
            const double width = wake ? 2. : .75;
            for (unsigned k = 0; k < N; ++k)
                for (unsigned l = 0; l < N; ++l) {
                    const double u = node(k);
                    const double mu = wake ? (1 - u) * g[j] + u * tail[j] : g[j];
                    const double x = q[0] - ((wake ? 1. : .25) + u * width);
                    const double y = q[1] - (static_cast<double>(j) - 1. + node(l));
                    const double z = q[2], rr = x * x + y * y + z * z, d = rr + .75 * .75;
                    const double w = mu * width * Rule::weights()[k % (N / 2)] *
                                     Rule::weights()[l % (N / 2)] /
                                     (16 * std::numbers::pi * d * d * std::sqrt(d));
                    const Vec num{-3 * z * x, -3 * z * y, rr - 2 * .75 * .75 - 3 * z * z};
                    const Vec derivative{-3 * x, -3 * y, -4 * z};
                    for (std::size_t a = 0; a < 3; ++a)
                        v[a] += w * (dz ? derivative[a] - 5 * z / d * num[a] : num[a]);
                }
        }
    return v;
}
Vec oracle(Vec q, Pair g, Pair tail) {
    const auto fine = area<48>(q, g, tail), coarse = area<32>(q, g, tail);
    for (std::size_t i = 0; i < 3; ++i)
        REQUIRE(std::abs(fine[i] - coarse[i]) < 2e-13);
    return fine;
}
Vec product(Vec a, Vec b) {
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}
void check_plate(bool history) {
    auto p = plate();
    if (history)
        p.wake = PrescribedTail{prescribed};
    auto answer = solve_plate(p, limits);
    if (!answer)
        FAIL("steady failure " << static_cast<int>(answer.error().code) << " "
                               << answer.error().operation.data());
    const auto& out = *answer;
    auto velocity = [history](Vec q, Pair g) { return oracle(q, g, history ? Pair{1, -2} : g); };
    Pair a{}, b{}, r{};
    for (std::size_t j = 0; j < 2; ++j) {
        Vec q{.75, static_cast<double>(j) - .5, 0};
        const double h = velocity(q, {})[2];
        a[j] = velocity(q, {1, 0})[2] - h;
        b[j] = velocity(q, {0, 1})[2] - h;
        r[j] = -.75 - h;
    }
    double det = a[0] * b[1] - a[1] * b[0];
    Pair g{(r[0] * b[1] - r[1] * b[0]) / det, (r[1] * a[0] - r[0] * a[1]) / det};
    REQUIRE(out.circulation.size() == 2);
    REQUIRE(out.residual.size() == 2);
    for (std::size_t j = 0; j < 2; ++j) {
        CHECK(std::abs(g[j] - out.circulation[j]) < 1.e-11);
        CHECK(std::abs(value(out.residual[j])) < 1.e-13);
    }
    if (history)
        CHECK(std::abs(g[0] - g[1]) > .01);
    Vec total{}, moment{};
    std::array<Vec, 6> nodes{};
    std::set<std::pair<std::size_t, std::size_t>> seen;
    REQUIRE(out.loads.size() == 5);
    for (const auto& load : out.loads) {
        const std::size_t i = load.first.value, k = load.last.value;
        CAPTURE(i, k);
        REQUIRE(seen.emplace(i, k).second);
        const bool front = k == i + 1 && i < 2;
        REQUIRE((front || (i < 3 && k == i + 3)));
        const Vec ell = front ? Vec{0, 1, 0} : Vec{.75, 0, 0};
        const Vec mid{front ? .25 : .625, static_cast<double>(i) - (front ? .5 : 1.), 0};
        const double gamma = front ? g[i] : i == 2 ? g[1] : i == 0 ? -g[0] : g[0] - g[1];
        auto u = velocity(mid, g);
        compare(load.induced, u);
        auto force = product({7.75 + u[0], .125 + u[1], .75 + u[2]}, ell);
        Vec arm{};
        for (std::size_t d = 0; d < 3; ++d) {
            force[d] *= 1.25 * gamma;
            arm[d] = mid[d] - origin[d];
            total[d] += force[d];
            nodes[i][d] += force[d] / 2;
            nodes[k][d] += force[d] / 2;
        }
        compare(load.force, force);
        auto torque = product(arm, force);
        for (std::size_t d = 0; d < 3; ++d)
            moment[d] += torque[d];
    }
    compare(out.force, total);
    compare(out.moment, moment);
    REQUIRE(out.nodal_force.size() == 6);
    double work = 0;
    for (std::size_t i = 0; i < 6; ++i) {
        compare(out.nodal_force[i], nodes[i]);
        for (std::size_t d = 0; d < 3; ++d)
            work += motion[d] * nodes[i][d];
    }
    CHECK(std::abs(value(out.translation_power) - work) < 1.e-10);
}
TEST_CASE("Signed closure and known history match independent doublet panels and virtual work",
          "[AE-03][UI-D04][UW-D01][UW-D05]") {
    SECTION("closed wake") {
        check_plate(false);
    }
    SECTION("signed W-P1 leading trace with independent tail") {
        check_plate(true);
    }
}
TEST_CASE("Steady plate validates dimensions, resources and cancellation",
          "[AE-03][UI-D04][UW-D01][UW-D05]") {
    auto p = plate();
    p.spanwise = 1;
    p.wake = PrescribedTail{prescribed};
    auto result = solve_plate(p, limits);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == Code::InvalidInput);
    p = plate();
    p.chordwise = std::numeric_limits<std::size_t>::max();
    result = solve_plate(p, limits);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    result = solve_plate(plate(), limits, stop.get_token());
    REQUIRE_FALSE(result);
    CHECK(result.error().code == Code::Cancelled);
}
TEST_CASE("Contour cancellation and midpoint masks use physical edge and column identity",
          "[AE-03][UI-D03][UI-D04][UI-D05][UW-D05]") {
    const auto solved = solve_plate(plate(), limits);
    REQUIRE(solved);
    const auto& top = solved->geometry->topology();
    const auto view = top.input();
    const auto& first = std::get<Quad>(view.faces[0].shape);
    const auto shared = first.boundary[1].id;
    const std::array faces{
        FaceTrace{{0}, BoundColumn{{{0}, 1}}}, FaceTrace{{1}, BoundColumn{{{1}, 1}}},
        FaceTrace{{2}, ConstantWakeColumn{{{0}, 1}}}, FaceTrace{{3}, ConstantWakeColumn{{{1}, 1}}}};
    std::vector<Motion> movements;
    for (const auto& point : view.points)
        movements.push_back({point.id, {}});
    const std::array strengths{Strength{{0}, {{1, 0}, {}}, {{1, 0}, {}}},
                               Strength{{1}, {{1, 0}, {}}, {}}};
    ScatterInput input{solved->geometry,
                       {0},
                       SourceEdge{shared, {.5, 0}},
                       {.75, 0},
                       faces,
                       strengths,
                       movements,
                       std::nullopt,
                       FixedRadius{},
                       {},
                       shared};
    auto result = scatter_p1(input, limits.induction);
    REQUIRE(result);
    REQUIRE(result->facets.size() == 8);
    int omitted = 0, cancelled = 0;
    for (const auto& f : result->facets) {
        CHECK(f.branch == P1Branch::Contour);
        for (std::size_t j = 0; j < 3; ++j) {
            const auto id = top.facets()[f.id.value].geometry[j].id;
            CHECK(f.midpoint_excluded[j] == (id == shared));
            omitted += f.midpoint_excluded[j];
            cancelled += f.cancelled[j];
        }
    }
    CHECK(omitted == 2);
    // Four diagonals and two TE edges, counted from both sides.
    // Numerically equal neighboring columns are independent unknowns.
    CHECK(cancelled == 12);
    input.source = SourceEdge{shared, {.5, 0x1p-60}};
    CHECK_FALSE(scatter_p1(input, limits.induction));
    for (auto e : {first.diagonal.id, first.boundary[2].id,
                   std::get<Quad>(view.faces[2].shape).boundary[2].id}) {
        input.source = SourceEdge{e, {.5, 0}};
        input.load_midpoint = e;
        CHECK_FALSE(scatter_p1(input, limits.induction));
    }
    input.load_midpoint.reset();
    const Vec far{12., -6., 20.};
    input.source = FreePoint{xyz(far)};
    input.free_direction = xyz({0, 0, 1});
    input.dual[2].real.hi = 1.;
    result = scatter_p1(input, limits.induction);
    REQUIRE(result);
    auto reference = oracle(far, {1, 1}, {1, 1});
    const auto tangent = area<48>(far, {1, 1}, {1, 1}, true);
    const auto first_strip = oracle(far, {1, 0}, {1, 0});
    REQUIRE(result->free_gradient);
    CHECK(std::abs(value((*result->free_gradient)[2]) - tangent[2]) < 1e-17);
    REQUIRE(result->strengths.size() == 2);
    CHECK(std::abs(value(result->strengths[0].gradient.real) - first_strip[2]) < 1e-16);
    CHECK(std::abs(value(result->strengths[1].gradient.real) - (reference[2] - first_strip[2])) <
          1e-16);
    for (std::size_t a = 0; a < 3; ++a) {
        CHECK(std::abs(value(result->velocity[a].real) - reference[a]) < 1e-16);
        CHECK(std::abs(value(result->jvp[a].real) - first_strip[a] - tangent[a]) < 1e-16);
    }
    for (const auto& f : result->facets)
        CHECK(f.branch == P1Branch::Contour);
}
TEST_CASE("Two chordwise unknowns use distinct physical collocation positions",
          "[AE-03][UI-D04][UW-D01][UW-D05]") {
    auto p = plate();
    p.chordwise = 2;
    p.spanwise = 1;
    const auto answer = solve_plate(p, limits);
    REQUIRE(answer);
    REQUIRE(answer->circulation.size() == 2);
    // Integrate straight unit filaments directly, including the continuous
    // second contour extending to the end of the closed wake.
    using Rule = boost::math::quadrature::gauss<double, 48>;
    for (double x : {.375, .875}) {
        double residual = .75;
        for (std::size_t i = 0; i < 2; ++i) {
            const double left = i == 0 ? .125 : .625, right = i == 0 ? .625 : 3.;
            const auto integral = Rule::integrate(
                [&](double y) {
                    auto kernel = [&](double dx) {
                        return -dx / std::pow(dx * dx + y * y + .75 * .75, 1.5);
                    };
                    return kernel(x - left) - kernel(x - right);
                },
                -1., 1.);
            const auto sides = Rule::integrate(
                [&](double u) { return -2. / std::pow((x - u) * (x - u) + 1. + .75 * .75, 1.5); },
                left, right);
            residual += answer->circulation[i] * (integral + sides) / (4. * std::numbers::pi);
        }
        CHECK(std::abs(residual) < 1e-11);
    }
}
} // namespace
namespace {
TEST_CASE("Cold P1 reservation distinguishes closure and history for all plate actions",
          "[AE-03][UI-D06][N4-03][N4-08]") {
    auto p = plate();
    const auto closure = plan_plate_induction(p);
    REQUIRE(closure);
    const auto one = plan_p1(1, 0);
    const auto wake = plan_p1(0, 1);
    REQUIRE(one);
    REQUIRE(wake);
    CHECK(one->steps < wake->steps);
    CHECK(one->workspace_bytes < wake->workspace_bytes);
    // Two matrix, two residual and five load actions on 8 triangles.
    CHECK(closure->steps == 9 * 8 * one->steps);
    auto budget = limits;
    budget.induction.local.budget = P1Limits{*closure, Admission::Estimate};
    auto closed = solve_plate(p, budget);
    REQUIRE(closed);
    CHECK(closed->usage.contour_calls == 72);
    CHECK(closed->usage.analytic_calls == 0);
    CHECK(closed->usage.gauss_calls == 0);
    CHECK(closed->usage.steps > 0);
    CHECK(closed->usage.steps < closure->steps);
    p.wake = PrescribedTail{prescribed};
    auto failure = solve_plate(p, budget);
    REQUIRE_FALSE(failure);
    CHECK(failure.error().code == Code::ResourceExceeded);
    const auto history = plan_plate_induction(p);
    REQUIRE(history);
    CHECK(history->steps == 9 * 4 * (one->steps + wake->steps));
    CHECK(history->result_bytes == 9 * 8 * sizeof(P1Result));
    budget.induction.local.budget->capacity = *history;
    auto accepted = solve_plate(p, budget);
    REQUIRE(accepted);
    CHECK(accepted->usage.reservation == *history);
    CHECK(accepted->usage.contour_calls == 36);
    CHECK(accepted->usage.analytic_calls == 36);
    CHECK(accepted->usage.gauss_calls == 0);
    CHECK(accepted->usage.steps < history->steps);
    for (auto member : {&P1Cost::steps, &P1Cost::workspace_bytes, &P1Cost::result_bytes,
                        &P1Cost::boost_forecast}) {
        auto shortfall = budget;
        --(shortfall.induction.local.budget->capacity.*member);
        const auto rejected = solve_plate(p, shortfall);
        REQUIRE_FALSE(rejected);
        CHECK(rejected.error().code == Code::ResourceExceeded);
    }
    p.chordwise = std::numeric_limits<std::size_t>::max();
    auto overflow = plan_plate_induction(p);
    REQUIRE_FALSE(overflow);
    CHECK(overflow.error().code == Code::ResourceExceeded);
}
} // namespace
