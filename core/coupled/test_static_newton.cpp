#include "coupled/static_newton.hpp"
#include "coupled/test_j1_plate.hpp"

namespace {
namespace ad = uvlas::aero::detail;
j1::NewtonLimits settings() {
    return {{limits,
             {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
             20,
             1e-12},
            {64ULL << 20},
            {10000, 1000000, 6000000000ULL, 2000000000, 16384},
            {36, 9},
            {37, 10},
            cap,
            10,
            1,
            1e-10,
            1e-11,
            1e-10};
}
TEST_CASE("Static Newton solves zero and opposite incidence with the same full support",
          "[J1-D02][J1-D04][N4-04]") {
    const auto p = make_plate(Q(1, 8));
    auto trial = p.trial();
    trial.material.young = 10000000;
    const auto seed = p.free(p.reference);
    const auto id = p.chart.data().id;
    auto cfg = settings();
    std::stop_source stopped;
    stopped.request_stop();
    const auto cancel = j1::solve(trial, {id, seed}, conditions(1), cfg, stopped.get_token());
    REQUIRE_FALSE(cancel);
    REQUIRE(cancel.error().code == Code::Cancelled);
    auto bad = cfg;
    bad.iterations = 31;
    REQUIRE_FALSE(j1::solve(trial, {id, seed}, conditions(1), bad));
    auto low = cfg;
    low.primary.thickness_points = 8;
    REQUIRE_FALSE(j1::solve(trial, {id, seed}, conditions(0), low));
    auto limited = cfg;
    limited.krylov.actions = 1;
    auto exhausted = j1::solve(trial, {id, seed}, conditions(1), limited);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
    auto incomplete = seed;
    incomplete.pop_back();
    REQUIRE_FALSE(j1::solve(trial, {id, incomplete}, conditions(1), cfg));
    const auto zero = take(j1::solve(trial, {id, seed}, conditions(0), cfg));
    REQUIRE(zero.history.size() == 1);
    REQUIRE(zero.free == seed);
    double first_lift = 0, first_tip = 0;
    for (int angle : {1, -1}) {
        CAPTURE(angle);
        const auto result = take(j1::solve(trial, {id, seed}, conditions(angle), cfg));
        const auto& state = result.solution;
        const auto& last = result.history.back();
        REQUIRE(result.history.size() > 1);
        REQUIRE(last.force <= 1e-9);
        REQUIRE(last.change <= 1e-11);
        REQUIRE(last.observation <= 1e-10);
        const auto& constraints = p.chart.equations();
        const auto& system = constraints.data();
        const auto support = take(constraints.transpose({system.id, state.dual.lambda}, cap));
        const auto gaps = take(constraints.residual({system.id, state.position}, cap));
        for (const auto& gap : gaps)
            REQUIRE(gap == PgTriple{});
        for (const auto& row : state.wing.rows)
            REQUIRE(std::abs(center(row.residual)) < 1e-10);
        double lift = center(state.wing.force[2]);
        const auto points = state.wing.mapping->topology().input().points;
        const double tip = points[5].current[2].hi;
        CAPTURE(lift, tip, last.force, last.change, last.observation);
        REQUIRE(angle * lift > 0);
        REQUIRE(angle * tip > 0);
        for (unsigned k = 0; k < 3; ++k) {
            Q force = 0;
            for (std::size_t i = 0; i < support.size(); ++i)
                force += p.translation[i] * support[i][k];
            REQUIRE(std::abs(force.convert_to<double>() + center(state.wing.force[k])) < 1e-8);
        }
        if (angle == 1) {
            first_lift = lift;
            first_tip = tip;
        } else {
            REQUIRE(std::abs(first_lift + lift) < 1e-9);
            REQUIRE(std::abs(first_tip + tip) < 1e-11);
        }
    }
    REQUIRE(seed == p.free(p.reference));
}
} // namespace
