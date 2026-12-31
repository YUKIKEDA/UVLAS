#include "aero/scatter.hpp"
#include "aero/scatter_replay.hpp"

#include <boost/math/constants/constants.hpp>
#include <boost/math/quadrature/gauss.hpp>
#include <boost/multiprecision/complex_adaptor.hpp>
#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cmath>
#include <limits>
#include <utility>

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
    explicit Patch(double tip = 3) {
        nodes[4] = xyz(tip, .5, .125);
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
TEST_CASE("Fixed vertex terms retain local P1 results and replay each new direction",
          "[AE-03][UI-D04][UI-D05][J1-D05]") {
    Patch patch;
    auto input = patch.input();
    input.source = SourceVertex{{2}};
    const auto cost = plan_scatter_induction(input);
    REQUIRE(cost);
    const auto reserved = plan_p1(0, 3, 2);
    REQUIRE(reserved);
    FixedScatterTerms table;
    table.prepare(*reserved, 3, 1);
    auto record = [&] { return FixedScatterTerms::Cursor(table).scatter(input, accuracy, {}); };
    auto replay = [&](ScatterAccuracy a = accuracy, std::stop_token stop = {}) {
        return FixedScatterTerms::Cursor(std::as_const(table)).scatter(input, a, stop);
    };
    const auto first = record();
    REQUIRE(first);
    REQUIRE(first->usage.steps > 0);
    patch.strengths[0].direction = z(2, -3);
    patch.motions[4].direction = xyz(1, -1, .125);
    auto same = [](const P1Enclosure& a, const P1Enclosure& b) {
        auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
        REQUIRE(bits(a.center.hi) == bits(b.center.hi));
        REQUIRE(bits(a.center.lo) == bits(b.center.lo));
        REQUIRE(bits(a.radius) == bits(b.radius));
        REQUIRE(a.exponent == b.exponent);
    };
    auto compare = [&](ScatterAccuracy a) {
        const auto fresh = scatter_p1(input, a);
        REQUIRE(fresh);
        const auto actual = replay(a);
        REQUIRE(actual);
        REQUIRE(actual->usage.reservation == fresh->usage.reservation);
        for (std::size_t k = 0; k < 3; ++k) {
            same(actual->velocity[k].real, fresh->velocity[k].real);
            same(actual->velocity[k].imag, fresh->velocity[k].imag);
            same(actual->jvp[k].real, fresh->jvp[k].real);
            same(actual->jvp[k].imag, fresh->jvp[k].imag);
        }
        transpose(input, *actual);
        return actual->usage.steps;
    };
    REQUIRE(compare(accuracy) == 0);
    const auto reused = replay();
    REQUIRE(reused);
    REQUIRE(number(first->jvp[2]) != number(reused->jvp[2]));
    auto limits = accuracy;
    limits.local.budget = P1Limits{*cost, Admission::Estimate};
    REQUIRE(compare(limits) == 0);
    --limits.local.budget->capacity.result_bytes;
    auto denied = replay(limits);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    REQUIRE_FALSE(replay(accuracy, stop.get_token()));
    auto changed = accuracy;
    changed.local.basis_width *= 2;
    REQUIRE(compare(changed) > 0);
    input.radius.lo = 0x1p-64;
    REQUIRE(compare(accuracy) > 0);
    input.radius.lo = 0;
    input.source = SourceVertex{{3}};
    REQUIRE(compare(accuracy) > 0);
    input.source = SourceVertex{{2}};
    std::get<Triple>(patch.faces[1].columns)[0] = separate;
    const auto partial = compare(accuracy);
    REQUIRE(partial > 0);
    const auto complete = scatter_p1(input, accuracy);
    REQUIRE(complete);
    REQUIRE(partial < complete->usage.steps);
    // A separate owner may contain identical coordinates.
    const Patch replacement;
    input.snapshot = replacement.owner;
    REQUIRE(compare(accuracy) == complete->usage.steps);
    input.snapshot = patch.owner;
    // The two owners may coexist and the current local result is live.
    const auto grant = 3 * FixedScatterTerms::entry_bytes();
    auto cap = *reserved;
    cap.workspace_bytes = 1;
    cap.result_bytes = 2 * grant + sizeof(P1Result);
    auto replay_steps = [&](std::uint64_t bytes) {
        table.prepare(cap, 3, 1, 0, 0, bytes);
        REQUIRE(record());
        const auto trial = replay();
        REQUIRE(trial);
        return trial->usage.steps;
    };
    REQUIRE(replay_steps(grant) == 0);
    REQUIRE(replay_steps(grant - 1) > 0);
    REQUIRE(replay_steps(0) == complete->usage.steps);
    --cap.result_bytes;
    REQUIRE(replay_steps(grant) > 0);
    // An incomplete table must still charge any missing terms.
    table.prepare(*cost, 3, 1);
    REQUIRE(record());
    REQUIRE(compare(accuracy) > 0);
}

TEST_CASE("A bounded replay table retains far pairs ahead of earlier near pairs",
          "[AE-03][UI-D04][UI-D05][UI-D06][J1-D05]") {
    Patch patch(9);
    auto input = patch.input();
    const auto allowance = plan_p1(0, 3, 2);
    REQUIRE(allowance);
    auto match = [](const P1Enclosure& a, const P1Enclosure& b) {
        auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
        REQUIRE(bits(a.center.hi) == bits(b.center.hi));
        REQUIRE(bits(a.center.lo) == bits(b.center.lo));
        REQUIRE(bits(a.radius) == bits(b.radius));
        REQUIRE(a.exponent == b.exponent);
    };
    for (std::size_t slots : {0U, 1U, 2U, 4U}) {
        CAPTURE(slots);
        auto budget = *allowance;
        // Leave one P1Result live. The space for one extra result covers
        // all metadata but cannot hold another complete entry.
        budget.result_bytes = (slots + 2) * sizeof(P1Result);
        FixedScatterTerms table;
        table.prepare(budget, 3, 2);
        FixedScatterTerms::Cursor save(table);
        input.source = SourceVertex{{2}};
        const auto first = save.scatter(input, accuracy, {});
        REQUIRE(first);
        REQUIRE(first->usage.gauss_calls == 0);
        input.source = SourceVertex{{4}};
        const auto second = save.scatter(input, accuracy, {});
        REQUIRE(second);
        REQUIRE(second->usage.gauss_calls == 2);
        patch.strengths[0].direction = z(-2, 3);
        patch.motions[4].direction = xyz(.5, .125, -1);
        FixedScatterTerms::Cursor read(std::as_const(table));
        for (auto vertex : {2U, 4U}) {
            input.source = SourceVertex{{vertex}};
            const auto replay = read.scatter(input, accuracy, {});
            const auto cold = scatter_p1(input, accuracy);
            REQUIRE(replay);
            REQUIRE(cold);
            REQUIRE(replay->usage.reservation == cold->usage.reservation);
            if (vertex == 2) {
                REQUIRE(replay->usage.analytic_calls == (slots == 4 ? 1 : 3));
            } else {
                REQUIRE(replay->usage.gauss_calls == 2 - std::min<std::size_t>(slots, 2));
                REQUIRE(replay->usage.analytic_calls == 1);
            }
            for (std::size_t j = 0; j < 3; ++j) {
                match(replay->velocity[j].real, cold->velocity[j].real);
                match(replay->velocity[j].imag, cold->velocity[j].imag);
                match(replay->jvp[j].real, cold->jvp[j].real);
                match(replay->jvp[j].imag, cold->jvp[j].imag);
            }
            transpose(input, *replay);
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
TEST_CASE("Real forward scatter agrees bitwise with the complex adjoint path",
          "[AE-03][UI-D04][UI-D05][J1-D05]") {
    Patch patch(9);
    auto input = patch.input();
    for (auto& strength : patch.strengths) {
        strength.value.imag = {};
        strength.direction.imag = {};
    }
    auto same = [](const P1Enclosure& a, const P1Enclosure& b) {
        auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
        REQUIRE(bits(a.center.hi) == bits(b.center.hi));
        REQUIRE(bits(a.center.lo) == bits(b.center.lo));
        REQUIRE(bits(a.radius) == bits(b.radius));
        REQUIRE(a.exponent == b.exponent);
    };
    for (auto vertex : {2U, 4U}) {
        input.source = SourceVertex{{vertex}};
        input.dual[0] = z(1., -1.);
        const auto complex = scatter_p1(input, accuracy);
        REQUIRE(complex);
        input.dual = {};
        const auto direct = scatter_p1(input, accuracy);
        REQUIRE(direct);
        REQUIRE(direct->usage.reservation == complex->usage.reservation);
        REQUIRE(direct->usage.steps == complex->usage.steps);
        for (std::size_t j = 0; j < 3; ++j) {
            same(direct->velocity[j].real, complex->velocity[j].real);
            same(direct->velocity[j].imag, complex->velocity[j].imag);
            same(direct->jvp[j].real, complex->jvp[j].real);
            same(direct->jvp[j].imag, complex->jvp[j].imag);
        }
        for (const auto& g : direct->points)
            for (const auto& y : g.gradient)
                same(y, {});
        for (const auto& g : direct->strengths) {
            same(g.gradient.real, {});
            same(g.gradient.imag, {});
        }
        same(direct->radius_gradient, {});
        transpose(input, *direct);
    }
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
} // namespace
