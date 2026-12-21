#include "coupled/static_j1.hpp"
#include "structure/pg_test_cantilever.hpp"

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
} // namespace
