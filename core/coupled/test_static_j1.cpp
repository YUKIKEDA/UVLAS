#include "coupled/static_j1.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::cantilever_test;
namespace j1 = uvlas::coupled::j1;
using uvlas::aero::Position;
using uvlas::aero::detail::Admission;
using uvlas::aero::detail::P1Enclosure;
Position xyz(double x, double y, double z) {
    return {{{x, 0}, {y, 0}, {z, 0}}};
}
j1::Conditions conditions(int angle) {
    const double theta = angle * std::numbers::pi / 180.;
    return {{1, 2, 87, 4, 5},
            1,
            2,
            Q(1, 2),
            {0, -8, 0},
            xyz(0, -8 * std::cos(theta), 8 * std::sin(theta)),
            {},
            {.01, 0},
            1.25};
}
const Q width = Q(1) / (boost::multiprecision::cpp_int(1) << 80);
const j1::Limits limits{plan,
                        {500'000'000, 8192},
                        200'000'000,
                        10'000'000,
                        {width, width, width, width},
                        {1000000, 1000000},
                        {{128ULL << 20, 16ULL << 20, 2000, 10'000'000, 2'000'000, 40'000'000},
                         Admission::Estimate,
                         1e-9,
                         20.,
                         1e-6}};
double center(const P1Enclosure& x) {
    return std::ldexp(x.center.hi + x.center.lo, x.exponent);
}
auto run(const Plate& p, const PgValues& q, const j1::Conditions& a,
         const j1::Limits& budget = limits, const std::stop_token& stop = {}) {
    const auto r = p.free(q);
    return j1::evaluate(p.trial(), {p.chart.data().id, r}, a, budget, stop);
}
TEST_CASE(
    "Static J1 uses the same supported PG plate for circulation, full load and free virtual work",
    "[J1-D02][J1-D04][UW-D06]") {
    const auto p = make_plate(Q(1, 8));
    const auto zero = take(run(p, p.reference, conditions(0)));
    REQUIRE(zero.wing.rows.size() == 2);
    for (const auto& item : zero.wing.rows)
        REQUIRE(item.circulation == 0);
    for (const auto& f : zero.dual.free_force)
        REQUIRE(f == PgTriple{});
    const auto plus = take(run(p, p.reference, conditions(1)));
    const auto minus = take(run(p, p.reference, conditions(-1)));
    const double lift = center(plus.wing.force[2]);
    REQUIRE(lift > 0);
    REQUIRE(std::abs(lift + center(minus.wing.force[2])) < 1e-10);
    for (const auto& row : plus.wing.rows)
        REQUIRE(std::abs(center(row.residual)) < 1e-10);
    // Virtual displacement dz=x vanishes across the complete fixed root.
    // Its load work is -My for the undeformed midsurface z=0.
    PgValues direction(p.reference.size());
    p.mode(direction, 0, 2);
    auto free = p.free(direction);
    Q work{}, radius{};
    for (std::size_t i = 0; i < free.size(); ++i) {
        work += free[i][2] * plus.dual.free_force[i][2];
        radius += abs(free[i][2]) * plus.free_width[i][2];
    }
    REQUIRE(std::abs(work.convert_to<double>() - center(plus.wing.moment[1])) < 1e-10);
    REQUIRE(radius > 0);
    REQUIRE(radius < Q(1, 100000));
}
TEST_CASE("Prescribed age row follows the trial trailing edge through rejection and retry",
          "[J1-D04][N4-08]") {
    const auto p = make_plate(Q(1, 8));
    auto q = p.reference;
    p.mode(q, 0, 2, Q(1, 32));
    auto a = conditions(1);
    auto first = take(run(p, q, a));
    REQUIRE(first.structure_action.position == q);
    const auto points = first.wing.mapping->topology().input().points;
    REQUIRE(points.size() == 9);
    for (unsigned j = 0; j < 3; ++j) {
        const auto& te = points[3 + j].current;
        const auto& tail = points[6 + j].current;
        REQUIRE(te[2].hi == static_cast<double>(j) / 64);
        REQUIRE(tail[2].hi == te[2].hi);
        REQUIRE(tail[1].hi == te[1].hi - 4);
    }
    auto code = [](const auto& result) {
        REQUIRE_FALSE(result);
        return result.error().code;
    };
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(code(run(p, q, a, limits, stop.get_token())) == Code::Cancelled);
    auto small = limits;
    small.actions = 1;
    REQUIRE(code(run(p, q, a, small)) == Code::ResourceExceeded);
    auto wrong = a;
    wrong.transport = {};
    REQUIRE_FALSE(run(p, q, wrong));
    const auto again = take(run(p, q, a));
    REQUIRE(first.residual == again.residual);
    REQUIRE(first.free_width == again.free_width);
    REQUIRE(first.dual.free_force == again.dual.free_force);
}

TEST_CASE("Static J1 Schur action agrees with both explicit blocks and perturbed wing solves",
          "[J1-D02][J1-D04][UW-D06]") {
    namespace ad = uvlas::aero::detail;
    const auto p = make_plate(Q(1, 8));
    const auto a = conditions(1);
    auto q = p.reference;
    p.mode(q, 0, 2, Q(1, 32));
    PgValues dq(q.size());
    p.mode(dq, 0, 0, Q(1, 4));
    p.mode(dq, 0, 2, Q(1, 2));
    p.mode(dq, 0, 1, Q(1, 8));
    const auto r = p.free(q), dr = p.free(dq);
    const auto id = p.chart.data().id;
    const j1::TangentLimits budget{
        limits,
        {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
        20,
        1e-15};
    const PgValues no(dr.size());
    auto action = [&](const PgValues& d, ad::CirculationMode mode) {
        return j1::linearize(p.trial(), {id, r}, {{id, d}, mode}, a, budget);
    };
    auto implicit = take(action(dr, ad::EliminateCirculation{}));
    const auto base = take(run(p, q, a));
    REQUIRE(implicit.value.residual == base.residual);
    auto explicit_column = [&](const PgValues& d, double x, double y) {
        std::array<ad::CirculationVariation, 2> g{{{{0}, {x, 0}}, {{1}, {y, 0}}}};
        return take(action(d, std::span<const ad::CirculationVariation>(g)));
    };
    auto fixed = explicit_column(dr, 0, 0);
    auto col0 = explicit_column(no, 1, 0);
    auto col1 = explicit_column(no, 0, 1);
    auto f = [](const auto& value, unsigned i) { return center(value.rows.at(i).residual); };
    const auto det = f(col0, 0) * f(col1, 1) - f(col0, 1) * f(col1, 0);
    REQUIRE(std::abs(det) > 1e-6);
    const double x = (f(fixed, 1) * f(col1, 0) - f(fixed, 0) * f(col1, 1)) / det;
    const double y = (f(fixed, 0) * f(col0, 1) - f(fixed, 1) * f(col0, 0)) / det;
    REQUIRE(std::abs(x) + std::abs(y) > 1e-6);
    REQUIRE(std::abs(x - implicit.rows[0].circulation.hi) < 1e-10);
    REQUIRE(std::abs(y - implicit.rows[1].circulation.hi) < 1e-10);
    for (unsigned i = 0; i < 2; ++i)
        REQUIRE(std::abs(f(implicit, i)) < 1e-10);
    const Q step(1, 65536);
    auto side = [&](const Q& h) {
        auto trial = q;
        for (std::size_t i = 0; i < q.size(); ++i)
            for (unsigned j = 0; j < 3; ++j)
                trial[i][j] += h * dq[i][j];
        return take(run(p, trial, a));
    };
    const auto plus = side(step), minus = side(-step);
    const auto& elastic = implicit.value.structure_action.linearized.dual.free_force;
    double missing = 0;
    for (std::size_t i = 0; i < dr.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const auto derivative = [&](const j1::Linearization& t) {
                return t.derivative.dual.free_force[i][j].convert_to<double>();
            };
            const double d = derivative(implicit);
            const double predicted =
                derivative(fixed) + x * derivative(col0) + y * derivative(col1);
            const double fd =
                Q((plus.dual.free_force[i][j] - minus.dual.free_force[i][j]) / (2 * step))
                    .convert_to<double>();
            REQUIRE(std::abs(d - predicted) < 1e-10 * (1 + std::abs(d)));
            REQUIRE(std::abs(d - fd) < 1e-7 * (1 + std::abs(d)));
            missing = std::max(missing, std::abs(d - elastic[i][j].convert_to<double>()));
        }
    REQUIRE(missing > 1e-4);
    for (std::size_t i = 0; i < implicit.derivative.dual.lambda.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const double d = implicit.derivative.dual.lambda[i][j].convert_to<double>();
            const double fd = Q((plus.dual.lambda[i][j] - minus.dual.lambda[i][j]) / (2 * step))
                                  .convert_to<double>();
            REQUIRE(std::abs(d - fd) < 1e-7 * (1 + std::abs(d)));
        }
    REQUIRE_FALSE(action({}, ad::EliminateCirculation{}));
    const auto retry = take(action(dr, ad::EliminateCirculation{}));
    REQUIRE(implicit.derivative.dual.free_force == retry.derivative.dual.free_force);
}
} // namespace
