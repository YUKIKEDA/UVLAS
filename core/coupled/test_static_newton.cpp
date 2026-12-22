#include "coupled/inherited_flow.hpp"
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
void inherit(const PlateTrial& trial, const j1::Equilibrium& eq, int angle) {
    auto change = [&](const PgPolynomialField& d, const PgPolynomialField& v) {
        return std::array{take(initial_increment(trial.patch, d, v, cap))};
    };
    auto check = [&](const auto& values, const j1::Limits& local, std::stop_token token = {}) {
        return j1::inherit_prescribed(trial, eq, eq.conditions.key.trial + 1, values, {}, local,
                                      token);
    };
    const auto same = change({}, {});
    auto bounded = limits;
    bounded.wing.capacity.dense_work = 0;
    const auto result = take(check(same, bounded));
    const auto& base = eq.solution.wing;
    REQUIRE(result.flow.rows.size() == base.rows.size());
    REQUIRE(result.flow.usage.dense_work == 0);
    REQUIRE(result.flow.usage.queries == base.rows.size());
    REQUIRE(result.state.position == eq.solution.position);
    REQUIRE(result.wing.key.trial == eq.conditions.key.trial + 1);
    for (std::size_t i = 0; i < base.rows.size(); ++i) {
        REQUIRE(result.flow.rows[i].circulation == base.rows[i].circulation);
        REQUIRE(center(result.flow.rows[i].residual) == center(base.rows[i].residual));
        if (angle != 0)
            REQUIRE(base.rows[i].circulation != 0);
    }
    PgPolynomialField normal;
    normal.r.push_back({{2, 0}, {0, 0, Q(1, 64)}});
    const auto incompatible = check(change({}, normal), bounded);
    REQUIRE_FALSE(incompatible);
    REQUIRE(incompatible.error().code == Code::InvalidInput);
    REQUIRE(incompatible.error().id);
    REQUIRE(std::string_view(incompatible.error().operation.data()) == "j1.inherit.nonpenetration");
    if (angle != 0)
        return;
    // At span stations s=1/4 and 3/4 this gives normal velocities equal
    // to one ninth of the bound and exactly the bound, respectively.
    PgPolynomialField edge;
    edge.r.push_back({{2, 0}, {0, 0, eq.nonpenetration_scale * 16 / 900000000000LL}});
    const auto uncertain = check(change({}, edge), bounded);
    REQUIRE_FALSE(uncertain);
    REQUIRE(uncertain.error().code == Code::PrecisionUnresolved);
    REQUIRE(uncertain.error().id);
    REQUIRE(uncertain.error().id->value == 1);
    edge.r.front().value[2] *= Q(999, 1000);
    REQUIRE(check(change({}, edge), bounded));
    PgPolynomialField along;
    along.r.push_back({{2, 0}, {0, Q(1, 32), 0}});
    const auto motion = change(normal, along);
    const auto moved = take(check(motion, bounded));
    const auto raw = moved.wing.contact->topology().input();
    const auto old = base.geometry->topology().input();
    REQUIRE(raw.points.size() == 3 * (2 + eq.conditions.intervals));
    if (eq.conditions.intervals == 1) {
        REQUIRE_FALSE(moved.fixed_age);
    } else {
        REQUIRE(result.fixed_age);
        REQUIRE(moved.fixed_age);
        for (const auto& v : result.fixed_age->velocity)
            REQUIRE(v == PgTriple{});
        const auto& speed = moved.fixed_age->velocity;
        REQUIRE(speed.size() == 12);
        for (unsigned j = 0; j < 3; ++j) {
            const Q dz(j * j, 256);
            REQUIRE(speed[j][0] == 0);
            REQUIRE(speed[j][2] == 0);
            REQUIRE(abs(speed[j][1] - 2 * dz) <= moved.wing.error.speed);
            REQUIRE(moved.wing.error.speed <= width);
            REQUIRE(speed[3 + j] == PgTriple{0, 0, dz});
            REQUIRE(speed[6 + j] == PgTriple{0, 0, -dz});
            REQUIRE(speed[9 + j] == PgTriple{});
        }
    }
    for (std::size_t j = 0; j < 3; ++j) {
        REQUIRE(raw.points[3 + j].current[2].hi == static_cast<double>(j * j) / 256);
        REQUIRE(old.points[3 + j].current[2].hi == 0);
        REQUIRE(raw.points[6 + j].id == old.points[6 + j].id);
        for (unsigned k = 0; k < 3; ++k) {
            REQUIRE(raw.points[6 + j].current[k].hi == old.points[6 + j].current[k].hi);
            REQUIRE(raw.points[6 + j].current[k].lo == old.points[6 + j].current[k].lo);
        }
    }
    REQUIRE(moved.flow.rows.front().station.surface_velocity[1].hi == 1. / 512);
    auto bad = eq;
    bad.solution.wing.rows.front().circulation = 1;
    const auto wrong = j1::inherit_prescribed(trial, bad, 9, same, {}, bounded);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::InvalidInput);
    bad = eq;
    bad.solution.wing.rows.front().station.face.value = 99;
    const auto face = j1::inherit_prescribed(trial, bad, 9, same, {}, bounded);
    REQUIRE_FALSE(face);
    REQUIRE(face.error().code == Code::StaleGeneration);
    bad = eq;
    bad.chart[0] ^= 1;
    const auto generation = j1::inherit_prescribed(trial, bad, 9, same, {}, bounded);
    REQUIRE_FALSE(generation);
    REQUIRE(generation.error().code == Code::StaleGeneration);
    auto stale = trial;
    stale.material.young += 1;
    const auto mismatch = j1::inherit_prescribed(stale, eq, 9, same, {}, bounded);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::StaleGeneration);
    auto low = bounded;
    low.wing.capacity.queries = 1;
    const auto shortfall = check(motion, low);
    REQUIRE_FALSE(shortfall);
    REQUIRE(shortfall.error().code == Code::ResourceExceeded);
    std::stop_source stopped;
    stopped.request_stop();
    const auto cancelled = check(motion, bounded, stopped.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(take(check(motion, bounded)).state.position == moved.state.position);
}
TEST_CASE("Static Newton solves zero and opposite incidence with the same full support",
          "[J1-D02][J1-D04][N4-04][FD-08]") {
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
    inherit(trial, zero, 0);
    auto multi = conditions(0);
    multi.intervals = 3;
    const auto extended = take(j1::solve(trial, {id, seed}, multi, cfg));
    inherit(trial, extended, 0);
    double first_lift = 0, first_tip = 0;
    for (int angle : {1, -1}) {
        CAPTURE(angle);
        const auto result = take(j1::solve(trial, {id, seed}, conditions(angle), cfg));
        inherit(trial, result, angle);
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
