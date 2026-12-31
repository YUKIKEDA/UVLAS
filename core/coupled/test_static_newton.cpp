#include "aero/scatter_replay.hpp"
#include "coupled/free_age.hpp"
#include "coupled/inherited_flow.hpp"
#include "coupled/static_rank.hpp"
#include "coupled/test_j1_plate.hpp"

#include <iostream>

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
    const auto& a = eq.conditions;
    auto induction = settings().tangent;
    const auto balance = take(j1::free_age_balance(base, a, induction));
    REQUIRE(balance.velocity.size() == 3 * (a.intervals + 1));
    REQUIRE(balance.residual.size() == 3 * a.intervals);
    REQUIRE(balance.usage.steps > 0);
    if (!angle) {
        for (const auto& v : balance.velocity)
            REQUIRE(v == a.transport);
        for (const auto& r : balance.residual)
            REQUIRE(r == PgTriple{});
        auto wrong = a;
        wrong.step /= 2;
        const auto displaced = take(j1::free_age_balance(base, wrong, induction));
        for (const auto& r : displaced.residual)
            REQUIRE(r == a.transport);
        auto stale = a;
        ++stale.intervals;
        REQUIRE_FALSE(j1::free_age_balance(base, stale, induction));
        stale = a;
        ++stale.key.generation;
        REQUIRE_FALSE(j1::free_age_balance(base, stale, induction));
        std::stop_source cancel;
        cancel.request_stop();
        const auto stopped = j1::free_age_balance(base, a, induction, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        auto cost = balance.usage.reservation;
        --cost.steps;
        induction.induction.local.budget = ad::P1Limits{cost, ad::Admission::Estimate};
        const auto denied = j1::free_age_balance(base, a, induction);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
    } else {
        // Independently retain one strength per downstream face. Both traces
        // agree in value, but the wake may not be dropped from induction.
        REQUIRE(result.fixed_age);
        const auto& sheet = *result.fixed_age;
        const auto points = base.geometry->topology().input().points;
        for (std::size_t j = 0; j < balance.velocity.size(); ++j) {
            ad::ScatterInput query{base.geometry,
                                   {j},
                                   ad::SourceVertex{points[3 + j].id},
                                   base.radius,
                                   sheet.traces,
                                   sheet.strengths,
                                   sheet.motions,
                                   {},
                                   ad::FixedRadius{},
                                   {}};
            const auto field = take(ad::scatter_p1(query, induction.induction));
            for (unsigned k = 0; k < 3; ++k) {
                const auto speed =
                    center(field.velocity[k].real) + base.wind[k].hi + base.wind[k].lo;
                REQUIRE(std::abs(speed - balance.velocity[j][k].convert_to<double>()) < 1e-12);
                if (j < 3)
                    continue;
                const Q u = j < 6 ? Q((balance.velocity[j][k] + balance.velocity[j - 3][k]) / 2)
                                  : balance.velocity[j][k];
                REQUIRE(abs(balance.residual[j - 3][k] + u - a.transport[k]) <
                        Q(1, 1000000000000LL));
            }
        }
        REQUIRE(abs(balance.residual.front()[2]) > balance.width.front()[2]);
    }
    if (eq.conditions.intervals > 1) {
        REQUIRE(result.fixed_age);
        const auto& age = *result.fixed_age;
        REQUIRE(age.strengths.size() == 2 * (1 + eq.conditions.intervals));
        REQUIRE(age.traces.size() == age.strengths.size());
        REQUIRE(age.motions.size() == 3 * (2 + eq.conditions.intervals));
        for (const auto& edge : result.wing.contact->topology().trailing()) {
            const auto j = edge.bound_face.value;
            ad::SignedStrength prior{{j}, edge.transfer};
            for (unsigned r = 1; r <= eq.conditions.intervals; ++r) {
                const auto index = 2 * r + j;
                const auto& trace = std::get<ad::WakeColumns>(age.traces[index].columns);
                REQUIRE(trace.left == prior);
                REQUIRE(trace.right == ad::SignedStrength{{index}, 1});
                REQUIRE(age.strengths[index].id == trace.right.id);
                REQUIRE(age.strengths[index].value.real.hi ==
                        edge.transfer * base.rows[j].circulation);
                REQUIRE(age.strengths[index].direction.real.hi == 0);
                prior = trace.right;
            }
        }
        if (!angle) {
            const auto& station = result.wing.stations.front();
            auto strengths = age.strengths;
            strengths.front().direction.real = {1, 0};
            ad::ScatterInput input{result.wing.contact,
                                   {0},
                                   ad::FreePoint{station.location},
                                   eq.conditions.core_radius,
                                   age.traces,
                                   strengths,
                                   age.motions,
                                   Position{},
                                   ad::FixedRadius{},
                                   {}};
            input.station = ad::MappedStation{station.face, limits.wing.capacity.query_steps};
            input.dual[2].real = {1, 0};
            const auto response = take(ad::scatter_p1(input, settings().tangent.induction));
            const auto influence = center(response.jvp[2].real);
            REQUIRE(std::abs(influence) > 1e-4);
            REQUIRE(std::abs(influence - center(response.strengths.front().gradient.real)) < 1e-12);
            // A steady strength perturbation would also move every old row.
            // The initial coefficient must not include these free columns.
            for (std::size_t r = 2; r < strengths.size(); r += 2)
                strengths[r].direction.real = {
                    static_cast<double>(std::get<ad::WakeColumns>(age.traces[2].columns).left.sign),
                    0};
            const auto steady = take(ad::scatter_p1(input, settings().tangent.induction));
            REQUIRE(std::abs(influence - center(steady.jvp[2].real)) > 1e-5);
        }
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
        auto signed_flow = conditions(angle);
        signed_flow.intervals = 2;
        signed_flow.step /= 2;
        const auto result = take(j1::solve(trial, {id, seed}, signed_flow, cfg));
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
TEST_CASE("Free ages are absolute trial coordinates in both equilibrium blocks",
          "[J1-D04][UW-D06]") {
    const auto p = make_plate(Q(1, 8));
    const auto seed = p.free(p.reference);
    auto a = conditions(0);
    a.intervals = 3;
    const auto budget = settings().tangent;
    const PgChartInput state{p.chart.data().id, seed};
    const auto base = take(j1::evaluate(p.trial(), state, a, limits));
    const auto points = base.wing.mapping->topology().input().points;
    std::vector<j1::AgePoint> wake;
    for (std::size_t i = 6; i < points.size(); ++i)
        wake.push_back({{i}, points[i].current});
    auto run = [&] { return j1::evaluate_free(p.trial(), state, a, wake, budget); };
    const auto flat = take(run());
    REQUIRE(flat.value.residual == base.residual);
    for (const auto& r : flat.age.residual)
        REQUIRE(r == PgTriple{});
    wake[1].current[2].hi = 1. / 32;
    const auto shifted = take(run());
    PgValues expected(9);
    expected[1][2] = Q(1, 16);
    expected[4][2] = Q(-1, 8);
    expected[7][2] = Q(1, 32);
    REQUIRE(shifted.age.residual == expected);
    a.wind = conditions(1).wind;
    const auto inclined = take(run());
    const auto straight = take(j1::evaluate(p.trial(), state, a, limits));
    REQUIRE(inclined.value.wing.rows[0].circulation != straight.wing.rows[0].circulation);
    REQUIRE(inclined.value.dual.free_force != straight.dual.free_force);
    std::swap(wake[0], wake[1]);
    REQUIRE_FALSE(run());
    std::swap(wake[0], wake[1]);
    wake.pop_back();
    REQUIRE_FALSE(run());
    wake.clear();
    REQUIRE_FALSE(run());
}
TEST_CASE("Static age columns retain only spare P1 results and enforce cold limits",
          "[J1-D04][J1-D08][UW-D06]") {
    const auto p = make_plate(Q(1, 8));
    const auto seed = p.free(p.reference);
    auto a = conditions(1);
    a.intervals = 3;
    const auto base = take(j1::evaluate(p.trial(), {p.chart.data().id, seed}, a, limits));
    const auto& wing = base.wing;
    std::vector<ad::PointVariation> motion;
    for (const auto& x : wing.geometry->topology().input().points)
        motion.push_back({x.id, {}, {}});
    std::vector<ad::WingRowVariation> circulation;
    for (const auto& x : wing.rows)
        circulation.push_back({x.station.face, {}, {}, {}});
    auto cfg = settings().tangent;
    motion.back().location[2].hi = .25;
    circulation.front().circulation.hi = -.5;
    const auto cold = take(j1::detail::age_action(wing, a, cfg, motion, circulation, {}));
    const auto cost = cold.usage.reservation;
    const auto slots =
        (cost.result_bytes - sizeof(ad::P1Result)) / ad::FixedScatterTerms::entry_bytes();
    REQUIRE(slots > 1);
    const auto unit = ad::FixedScatterTerms::entry_bytes();
    for (const auto bytes : {unit - 1, unit, 2 * unit - 1, cost.result_bytes}) {
        CAPTURE(bytes);
        ad::FixedScatterTerms table;
        cfg.induction.local.budget = ad::P1Limits{cost, ad::Admission::Estimate};
        auto run = [&](std::optional<std::uint64_t> populate = {}) {
            return j1::detail::age_action(wing, a, cfg, motion, circulation, {}, {},
                                          {table, populate});
        };
        motion.back().location[2].hi = 0;
        circulation.front().circulation.hi = 0;
        const auto saved = take(run(bytes));
        REQUIRE(saved.usage.contour_calls == cold.usage.contour_calls);
        motion.back().location[2].hi = .25;
        circulation.front().circulation.hi = -.5;
        const auto hot = take(run());
        REQUIRE(hot.usage.reservation == cost);
        REQUIRE(hot.usage.contour_calls + std::min(slots, bytes / unit) ==
                cold.usage.contour_calls);
        REQUIRE(hot.residual == cold.residual);
        REQUIRE(hot.width == cold.width);
        REQUIRE(hot.velocity == cold.velocity);
        REQUIRE(hot.velocity_width == cold.velocity_width);
        for (auto field : {&ad::P1Cost::result_bytes, &ad::P1Cost::workspace_bytes,
                           &ad::P1Cost::steps, &ad::P1Cost::boost_forecast}) {
            auto small = cost;
            --(small.*field);
            cfg.induction.local.budget->capacity = small;
            const auto denied = run(),
                       raw = j1::detail::age_action(wing, a, cfg, motion, circulation, {});
            REQUIRE_FALSE(denied);
            REQUIRE_FALSE(raw);
            REQUIRE(denied.error().code == Code::ResourceExceeded);
            REQUIRE(denied.error().code == raw.error().code);
        }
    }
}
TEST_CASE("Free wake action moves sources, probes, plate and shed circulation together",
          "[J1-D04][UW-D06]") {
    const auto p = make_plate(Q(1, 8));
    const auto trial = p.trial();
    const auto seed = p.free(p.reference);
    const auto id = p.chart.data().id;
    auto a = conditions(1);
    a.intervals = 3;
    const auto budget = settings().tangent;
    const auto base = take(j1::evaluate(trial, {id, seed}, a, limits));
    const auto points = base.wing.mapping->topology().input().points;
    std::vector<j1::AgePoint> wake, change;
    for (std::size_t i = 6; i < points.size(); ++i) {
        wake.push_back({{i}, points[i].current});
        change.push_back({{i}, {}});
    }
    wake[1].current[2].hi = 1. / 32;
    change[1].current[2].hi = .5;
    change[5].current[0].hi = .25;
    PgValues dq(p.reference.size());
    p.mode(dq, 0, 2, Q(1, 8));
    const auto dr = p.free(dq);
    auto action = [&] {
        return j1::linearize_free(trial, {id, seed}, {{id, dr}, ad::EliminateCirculation{}}, a,
                                  wake, change, budget);
    };
    const auto result = take(action());
    const Q h(1, 65536);
    auto side = [&](const Q& step) {
        auto q = seed;
        auto w = wake;
        for (std::size_t i = 0; i < q.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                q[i][k] += step * dr[i][k];
        for (std::size_t i = 0; i < w.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                w[i].current[k].hi += step.convert_to<double>() * change[i].current[k].hi;
        return take(j1::evaluate_free(trial, {id, q}, a, w, budget));
    };
    const auto plus = side(h), minus = side(-h);
    auto check = [&](const PgValues& tangent, const PgValues& right, const PgValues& left) {
        REQUIRE(tangent.size() == right.size());
        REQUIRE(tangent.size() == left.size());
        for (std::size_t i = 0; i < tangent.size(); ++i)
            for (unsigned k = 0; k < 3; ++k) {
                CAPTURE(i, k);
                const double fd = Q((right[i][k] - left[i][k]) / (2 * h)).convert_to<double>();
                const double d = tangent[i][k].convert_to<double>();
                REQUIRE(std::abs(fd - d) < 1e-7 * (1 + std::abs(d)));
            }
    };
    check(result.transport_derivative.velocity, plus.age.velocity, minus.age.velocity);
    check(result.transport_derivative.residual, plus.age.residual, minus.age.residual);
    check(result.coupled.derivative.dual.free_force, plus.value.dual.free_force,
          minus.value.dual.free_force);
    std::swap(change[1], change[2]);
    REQUIRE_FALSE(action());
    change.pop_back();
    REQUIRE_FALSE(action());
}
TEST_CASE("Monolithic steady solve updates the plate and all free ages", "[J1-D02][J1-D04]") {
    const auto p = make_plate(Q(1, 8));
    auto trial = p.trial();
    trial.material.young = 10000000;
    const auto seed = p.free(p.reference);
    const PgChartInput input{p.chart.data().id, seed};
    auto a = conditions(0);
    a.intervals = 2;
    auto cfg = settings();
    const auto base = take(j1::evaluate(trial, input, a, limits));
    const auto points = base.wing.mapping->topology().input().points;
    std::vector<j1::AgePoint> wake;
    for (std::size_t i = 6; i < points.size(); ++i)
        wake.push_back({{i}, points[i].current});
    const Q velocity_limit(8, 10000000000LL);
    const j1::TransportCriteria scales{
        {8, 8, 8}, {velocity_limit, velocity_limit, velocity_limit}, {1, 1, 1}};
    auto strict = scales;
    strict.tolerance = {};
    const auto exact = take(j1::solve_free(trial, input, a, wake, strict, cfg));
    REQUIRE(exact.branch.history.size() == 1);
    strict.wake_position[1] = 0;
    REQUIRE_FALSE(j1::solve_free(trial, input, a, wake, strict, cfg));
    auto loose = scales;
    loose.tolerance[2] *= 2;
    REQUIRE_FALSE(j1::solve_free(trial, input, a, wake, loose, cfg));
    auto run = [&] { return j1::solve_free(trial, input, a, wake, scales, cfg); };
    REQUIRE_FALSE(j1::solve_free(trial, input, a, wake, {}, cfg));
    const auto flat = take(run());
    REQUIRE(flat.branch.history.size() == 1);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = j1::solve_free(trial, input, a, wake, scales, cfg, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == uvlas::numeric::Code::Cancelled);
    for (int angle : {1, -1}) {
        a.wind = conditions(angle).wind;
        auto loaded = take(run());
        REQUIRE(loaded.branch.history.size() > 1);
        REQUIRE(loaded.branch.free != seed);
        REQUIRE(loaded.wake[1].current[2].hi != 0);
        REQUIRE(loaded.wake[4].current[2].hi != 0);
        REQUIRE(wake[4].current[2].hi == 0);
        REQUIRE(loaded.branch.history.back().fraction == 1);
        REQUIRE(loaded.branch.history.back().change <= cfg.correction_relative);
        const auto actual = take(
            j1::evaluate_free(trial, {input.id, loaded.branch.free}, a, loaded.wake, cfg.tangent));
        REQUIRE(actual.age.residual == loaded.transport.residual);
        const auto fields = std::array{take(initial_increment(trial.patch, {}, {}, cap))};
        auto inherit_free = [&] {
            return j1::inherit_free_material(trial, loaded, a.key.trial + 1, fields, {}, limits);
        };
        const auto start = take(inherit_free());
        REQUIRE_FALSE(start.fixed_age);
        REQUIRE(start.state.position == loaded.branch.solution.position);
        for (std::size_t i = 0; i < start.flow.rows.size(); ++i)
            REQUIRE(start.flow.rows[i].circulation ==
                    loaded.branch.solution.wing.rows[i].circulation);
        const auto carried = start.wing.contact->topology().input().points.last(wake.size());
        for (std::size_t i = 0; i < wake.size(); ++i)
            for (unsigned k = 0; k < 3; ++k) {
                REQUIRE(carried[i].current[k].hi == loaded.wake[i].current[k].hi);
                REQUIRE(carried[i].current[k].lo == loaded.wake[i].current[k].lo);
            }
        loaded.wake[1].current[2].lo = 1;
        const auto stale = inherit_free();
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == uvlas::numeric::Code::StaleGeneration);
        for (std::size_t i = 0; i < actual.age.residual.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                REQUIRE(abs(actual.age.residual[i][k]) + actual.age.width[i][k] <=
                        scales.tolerance[k]);
        for (const auto& row : actual.value.dual.free_force)
            for (const auto& r : row)
                REQUIRE(abs(r) < Q(1, 1000000000));
    }
    REQUIRE(seed == p.free(p.reference));
}
TEST_CASE("Speed prediction moves the full free sheet before Newton correction",
          "[J1-D02][J1-D04][J1-D08]") {
    const auto p = make_plate(Q(1, 8));
    auto trial = p.trial();
    trial.material.young = 10000000;
    const auto seed = p.free(p.reference);
    const auto id = p.chart.data().id;
    const auto cfg = settings();
    const Q tol(8, 10000000000LL);
    const j1::TransportCriteria scales{{8, 8, 8}, {tol, tol, tol}, {1, 1, 1}};
    auto check = [&](int angle) {
        auto a = conditions(angle);
        a.intervals = 2;
        for (unsigned k = 0; k < 3; ++k)
            a.transport[k] = Q(a.wind[k].hi);
        auto scale = [&](double factor) {
            auto b = a;
            ++b.key.generation;
            for (unsigned k = 0; k < 3; ++k) {
                b.wind[k] = take(uvlas::numeric::two_product(a.wind[k].hi, factor));
                b.transport[k] = Q(b.wind[k].hi) + Q(b.wind[k].lo);
            }
            return b;
        };
        const auto target = scale(1.125);
        const auto wake = take(j1::seed_free(trial, {id, seed}, a, limits));
        const auto parent = take(j1::solve_free(trial, {id, seed}, a, wake, scales, cfg));
        const Q ratio(1, 8);
        auto run = [&](const j1::Conditions& next, const std::stop_token& stop = {}) {
            return j1::predict_free(trial, parent, next, ratio, scales, cfg, stop);
        };
        if (!angle) {
            std::stop_source cancel;
            cancel.request_stop();
            const auto result = run(target, cancel.get_token());
            REQUIRE_FALSE(result);
            REQUIRE(result.error().code == Code::Cancelled);
            auto bad = target;
            bad.key.generation = a.key.generation;
            REQUIRE_FALSE(run(bad));
            bad = target;
            bad.transport[1] += 1;
            REQUIRE_FALSE(run(bad));
            bad = target;
            bad.wind[0].hi = 1.;
            bad.transport[0] = 1;
            REQUIRE_FALSE(run(bad));
            bad = target;
            bad.density *= 2;
            REQUIRE_FALSE(run(bad));
            bad = target;
            bad.wind[0].hi = 0x1p-100;
            bad.transport[0] = Q(bad.wind[0].hi);
            REQUIRE_FALSE(run(bad));
            auto low = cfg;
            low.krylov.bytes = 1;
            const auto denied = j1::predict_free(trial, parent, target, ratio, scales, low);
            REQUIRE_FALSE(denied);
            REQUIRE(denied.error().code == Code::ResourceExceeded);
        }
        const auto predicted = take(run(target));
        REQUIRE(predicted.increment.actions > 0);
        REQUIRE(predicted.wake.size() == 6);
        REQUIRE(predicted.free.size() == seed.size());
        if (!angle) {
            REQUIRE(predicted.free == seed);
            for (std::size_t i = 0; i < 6; ++i) {
                const auto y = predicted.wake[i].current[1];
                const auto before = parent.wake[i].current[1];
                REQUIRE(abs(Q(y.hi) + Q(y.lo) - Q(before.hi) - Q(before.lo) + Q(i / 3 + 1, 2)) <
                        Q(1, 10000000000LL));
            }
        } else {
            REQUIRE(predicted.free != parent.branch.free);
            // At fixed geometry the force is quadratic and transport is
            // linear in speed. The symmetric difference here is exact
            // before solver rounding and needs no differencing step tuning.
            PgValues dq = predicted.free;
            for (std::size_t i = 0; i < dq.size(); ++i)
                for (unsigned k = 0; k < 3; ++k)
                    dq[i][k] -= parent.branch.free[i][k];
            auto dx = predicted.wake;
            for (std::size_t i = 0; i < dx.size(); ++i)
                for (unsigned k = 0; k < 3; ++k) {
                    const auto j = 3 * (dq.size() + i) + k;
                    dx[i].current[k] = {predicted.increment.value.at(j),
                                        predicted.increment.low.at(j)};
                }
            const PgChartInput base{id, parent.branch.free};
            const auto tangent =
                take(j1::linearize_free(trial, base, {{id, dq}, ad::EliminateCirculation{}}, a,
                                        parent.wake, dx, cfg.tangent));
            const auto plus =
                take(j1::evaluate_free(trial, base, target, parent.wake, cfg.tangent));
            const auto minus =
                take(j1::evaluate_free(trial, base, scale(.875), parent.wake, cfg.tangent));
            auto compare = [](const PgValues& action, const PgValues& high, const PgValues& low,
                              const Q& bound) {
                REQUIRE(action.size() == high.size());
                REQUIRE(action.size() == low.size());
                for (std::size_t i = 0; i < action.size(); ++i)
                    for (unsigned k = 0; k < 3; ++k) {
                        CAPTURE(i, k);
                        const Q residual = action[i][k] + (high[i][k] - low[i][k]) / 2;
                        REQUIRE(abs(residual) < bound);
                    }
            };
            compare(tangent.coupled.derivative.dual.free_force, plus.value.dual.free_force,
                    minus.value.dual.free_force, Q(1, 1000000000));
            compare(tangent.transport_derivative.residual, plus.age.residual, minus.age.residual,
                    tol);
        }
        const auto corrected =
            take(j1::solve_free(trial, {id, predicted.free}, target, predicted.wake, scales, cfg));
        REQUIRE(corrected.branch.conditions.key == target.key);
        REQUIRE(corrected.branch.history.back().force <= cfg.force_scale * cfg.force_relative);
        if (angle) {
            REQUIRE(corrected.branch.history.size() > 1);
            REQUIRE(corrected.branch.free != predicted.free);
            REQUIRE(corrected.branch.history.back().force < corrected.branch.history.front().force);
        }
        for (std::size_t i = 0; i < 6; ++i)
            for (unsigned k = 0; k < 3; ++k)
                REQUIRE(abs(corrected.transport.residual[i][k]) + corrected.transport.width[i][k] <=
                        tol);
    };
    SECTION("exact uniform sheet and unsupported changes") {
        check(0);
    }
    SECTION("inclined wing with two ages") {
        check(1);
    }
}
TEST_CASE("Loaded steady free sheet has regular original static columns",
          "[.static-rank][J1-D08][J1-D04]") {
    const auto p = make_plate(Q(1, 8));
    auto trial = p.trial();
    trial.material.young = 10000000;
    auto a = conditions(0);
    a.spanwise = 1;
    a.intervals = 2;
    // Exact Pythagorean triple. The SI speed is dyadic, but its
    // fixed-direction derivative needs more than two words.
    a.wind = xyz(0, -16383. / 8192, 256. / 8192);
    a.transport = {0, -2, 0};
    a.core_radius = {.75, 0};
    const auto cfg = settings();
    const auto values = p.free(p.reference);
    const PgChartInput seed{p.chart.data().id, values};
    const auto tail = take(j1::seed_free(trial, seed, a, limits));
    const Q tol(1, 1000000000000LL);
    const auto eq =
        take(j1::solve_free(trial, seed, a, tail, {{2, 2, 2}, {tol, tol, tol}, {1, 1, 1}}, cfg));
    REQUIRE(std::abs(eq.branch.solution.wing.rows.front().circulation) > 1e-4);
    const uvlas::numeric::ComparisonLimits budget{229, 64ULL << 20, 100000000, 131072};
    const Q speed(16385, 8192);
    REQUIRE(bool(Q(a.wind[1].hi) * a.wind[1].hi + Q(a.wind[2].hi) * a.wind[2].hi == speed * speed));
    const auto mismatch = j1::static_rank(trial, eq, 2, cfg, budget);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::InvalidInput);
    auto shortfall = budget;
    --shortfall.order;
    auto limited = j1::static_rank(trial, eq, speed, cfg, shortfall);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    auto changed = trial;
    changed.material.young += 1;
    auto stale = j1::static_rank(changed, eq, speed, cfg, budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    std::stop_source stop;
    stop.request_stop();
    auto cancelled = j1::static_rank(trial, eq, speed, cfg, budget, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    const auto result = take(j1::static_rank(trial, eq, speed, cfg, budget));
    REQUIRE(result.rank.kind == uvlas::numeric::BranchKind::Regular);
    REQUIRE(result.rank.state.lower == 229);
    REQUIRE(result.rank.augmented.lower == 229);
    REQUIRE(result.rank.contraction);
    REQUIRE(*result.rank.contraction < 1);
    REQUIRE(result.speed.size() == 229);
    // Only six age targets for one panel and two downstream rows.
    // Its cold P1 reservation suffices for each wing column separately,
    // but cannot hold both complete tables at once.
    auto capped = cfg;
    const auto facets = eq.branch.solution.wing.geometry->topology().facets().size();
    const auto cost = take(ad::plan_p1(facets, 0, 6));
    capped.tangent.induction.local.budget = ad::P1Limits{cost, ad::Admission::Estimate};
    auto column_budget = budget;
    column_budget.bytes = result.comparison_bytes;
    for (auto bytes : {column_budget.bytes, budget.bytes}) {
        CAPTURE(bytes);
        column_budget.bytes = bytes;
        const auto reference = take(j1::static_rank(trial, eq, speed, capped, column_budget));
        REQUIRE(reference.rank.contraction == result.rank.contraction);
        REQUIRE(reference.peak_width == result.peak_width);
        REQUIRE(reference.comparison_bytes == result.comparison_bytes);
        REQUIRE(reference.comparison_actions == result.comparison_actions);
        REQUIRE(reference.speed.size() == result.speed.size());
        for (std::size_t i = 0; i < result.speed.size(); ++i) {
            REQUIRE(reference.speed[i].center == result.speed[i].center);
            REQUIRE(reference.speed[i].radius == result.speed[i].radius);
        }
    }
    --capped.tangent.induction.local.budget->capacity.result_bytes;
    const auto denied = j1::static_rank(trial, eq, speed, capped, budget);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    // Independently check n dot (wind / U) without rounding a square root.
    const auto& st = eq.branch.solution.wing.rows.front().station;
    auto exact = [](uvlas::numeric::WordPair x) -> Q { return Q(x.hi) + Q(x.lo); };
    Q norm2{}, dot{};
    for (unsigned k = 0; k < 3; ++k) {
        const auto i = (k + 1) % 3, j = (k + 2) % 3;
        const Q area = exact(st.chord_tangent[i]) * exact(st.span_tangent[j]) -
                       exact(st.chord_tangent[j]) * exact(st.span_tangent[i]);
        norm2 += area * area;
        dot += area * exact(a.wind[k]) / speed;
    }
    const auto& row216 = result.speed.at(216);
    const Q lower = abs(row216.center) - row216.radius, upper = abs(row216.center) + row216.radius;
    REQUIRE(bool(dot * row216.center > 0));
    REQUIRE(lower > 0);
    REQUIRE(bool(lower * lower * norm2 <= dot * dot));
    REQUIRE(bool(upper * upper * norm2 >= dot * dot));
    for (std::size_t k = 217; k < 229; ++k) {
        const auto& row = result.speed[k];
        const auto w = a.wind[(k - 217) % 3];
        REQUIRE(bool(abs(row.center + (Q(w.hi) + Q(w.lo)) / speed) <= row.radius));
    }
    std::cout << "q=" << result.rank.contraction->convert_to<double>()
              << " bytes=" << result.comparison_bytes << " actions=" << result.comparison_actions
              << " widths=";
    for (const auto& w : result.peak_width)
        std::cout << w.convert_to<double>() << " ";
    std::cout << '\n';
}
} // namespace
