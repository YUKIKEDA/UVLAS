#include "coupled/material_parent.hpp"
#include "coupled/recovery_j1.hpp"
#include "coupled/test_j1_plate.hpp"
#include "coupled/transient_history_detail.hpp"
#include "coupled/transient_j1.hpp"
#include "coupled/transient_newton.hpp"
#include "structure/pg_history.hpp"

namespace {
namespace flow = uvlas::aero::detail;
namespace tr = uvlas::coupled::transfer;
using Parent = j1::TransientParent::Owner;
using uvlas::aero::Material;
using uvlas::numeric::WordPair;
const Q depth(1, 8);
const Plate& plate() {
    static const auto p = make_plate(depth);
    return p;
}
constexpr flow::GrowthLimits growth{
    6,
    {100000, 100000},
    {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
const j1::ForceCaps caps{Q(1, 100'000'000), Q(1, 100'000'000)};
const j1::TransientLimits budget{
    plan,
    {limits.reference, limits.bytes, limits.actions, limits.conversion, limits.contact},
    {growth, 4, 10000, 1e-12, 10., 1e-15},
    10.,
    caps,
    caps};
j1::TransientModel model(flow::Transport mode = flow::Transport::Free) {
    const auto key = conditions(0).key;
    return {{plate().trial(), 3, Q(1, 2)},
            {key, 1, 1},
            {{key.model}, 42, {.5, 0}, {.5, 0}, mode},
            1.25};
}
const Position wind = xyz(0, -2, 0);
Parent start(const j1::TransientModel& m) {
    const auto& p = plate();
    const PgValues zero(p.reference.size());
    const auto r = p.free(p.reference), u = p.free(zero);
    const auto id = p.chart.data().id;
    const std::array gamma{flow::BoundStrength{{0}, {}}};
    const std::array rates{flow::InitialRate{{0}, {}}};
    return take(j1::start_transient(
        m, {{{id, r}, {id, u}, {id, zero}}, {id, zero}, gamma, rates, wind}, budget));
}
PgValues mode(const Q& c, bool displacement = false) {
    const auto& p = plate();
    PgValues y(p.reference.size());
    if (displacement)
        y = p.reference;
    p.mode(y, 0, 2, c);
    return y;
}
Q dot(const PgValues& a, const PgValues& b) {
    REQUIRE(a.size() == b.size());
    Q sum = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            sum += a[i][k] * b[i][k];
    return sum;
}
struct Sample {
    Parent owner;
    tr::Key key;
    Q time;
    PgValues r, u, f, dr, du, df;
    std::vector<flow::MaterialPosition> x, dx;
    Position known;
    Sample(Parent parent, double t, bool rest = false)
        : owner(std::move(parent)),
          key(owner->grid().key),
          time(owner->current().time + Q(1, 2)),
          r(plate().free(mode(rest ? 0 : (1 + Q(t)) / 8, true))),
          u(plate().free(mode(rest ? 0 : (1 - Q(t)) / 4))),
          f(mode(rest ? 0 : (2 + Q(t)) / 16)),
          dr(plate().free(mode(Q(1, 8)))),
          du(plate().free(mode(-Q(1, 4)))),
          df(mode(Q(1, 16))),
          known(xyz(0, -2, t / 8)) {
        ++key.trial;
        const auto add = [&](Material id, Position pos) {
            pos[1].hi -= 1;
            pos[2].hi += t / 16;
            x.push_back({id, pos});
            dx.push_back({id, xyz(0, 0, 1. / 16)});
        };
        for (const auto& row : owner->wake()->rows())
            add(row.id, row.position);
        for (const auto& node : owner->wake()->front())
            add({node.id.point, owner->wake()->epoch()}, node.position);
    }
    j1::TransientInput input() const {
        const auto id = plate().chart.data().id;
        return {owner, key, time, {{id, r}, {id, u}, {id, f}}, x, known, {}};
    }
    j1::TransientDirection direction() const {
        const auto id = plate().chart.data().id;
        return {owner, key, {{id, dr}, {id, du}, {id, df}}, dx, xyz(0, 0, 1. / 8), {}};
    }
    j1::TransientAction run(const j1::TransientModel& m) const {
        return take(j1::transient_action(m, input(), direction(), budget));
    }
};
// Virtual displacement delta z=x on the deformed plate. Recover work at
// the individual edge midpoints and triangle centroids without using
// the PG load transpose or the assembled vertex distribution.
double work(const flow::UnsteadyTangent& a, bool tangent) {
    double y = 0;
    for (std::size_t i = 0; i < a.edges.size(); ++i) {
        const auto& edge = a.value.edges[i];
        y += center(edge.location[0]) * center(tangent ? a.edges[i].force[2] : edge.load.force[2]);
    }
    for (std::size_t i = 0; i < a.triangles.size(); ++i) {
        const auto& tri = a.value.triangles[i];
        y += center(tri.location[0]) * center(tangent ? a.triangles[i].force[2] : tri.force[2]);
    }
    return y;
}
void close(double a, double b, double tolerance = 1e-11) {
    REQUIRE(std::abs(a - b) < tolerance);
}
TEST_CASE("Only unconverged search rows may exceed the binary64 conversion allowance",
          "[J1-D04][J1-D05]") {
    using j1::step_detail::search_residual;
    const Q delta(1, 1LL << 54);
    const Q large = Q(8192) + delta;
    const Q allowance(1, 1LL << 43);
    for (int sign : {-1, 1}) {
        const double value = search_residual(sign * large, 0, 0x1p-40, .25);
        REQUIRE(value == sign * (8192 + 0x1p-39));
        REQUIRE_THROWS_AS(search_residual(sign * large, 2 * allowance, 0x1p-40, .25),
                          uvlas::numeric::Failure);
        const Q small = allowance * (1 - delta);
        REQUIRE_THROWS_AS(search_residual(sign * small, allowance, 0x1p-40, .25),
                          uvlas::numeric::Failure);
        REQUIRE(search_residual(sign * allowance, allowance, 0x1p-40, .25) == sign * 0x1p-43);
    }
}
TEST_CASE("PG free wake trial matches the original shear balance and simultaneous perturbation",
          "[pg][J1-D01][J1-D02][SH-D05]") {
    const auto m = model();
    const auto parent = start(m);
    const Sample x(parent, 0);
    const auto out = x.run(m);
    const auto& state = out.structure.value;
    const auto& delta = out.structure.derivative;
    const auto w = mode(1), rw = plate().free(w);
    const Q a(1, 8), v(1, 4);
    REQUIRE(state.kinematic == plate().free(mode(3 * a - v)));
    REQUIRE(delta.kinematic == plate().free(mode(3 * a + v)));
    REQUIRE(state.balance.acceleration == mode(3 * v));
    REQUIRE(delta.balance.acceleration == mode(-3 * v));
    // F=I+a e_z e_x^T with lambda=0, mu=6. Integrate x^2 over [0,1].
    const Q force = depth * (3 * v + 6 * a * (1 + a * a)) - dot(w, x.f);
    const Q slope = depth * (-3 * v + 6 * a * (1 + 3 * a * a)) - dot(w, x.df);
    REQUIRE(std::abs(work(out.flow, false)) > 1e-5);
    close(dot(rw, state.balance.dual.free_force).convert_to<double>(),
          force.convert_to<double>() - work(out.flow, false));
    close(dot(rw, delta.balance.dual.free_force).convert_to<double>(),
          slope.convert_to<double>() - work(out.flow, true));
    REQUIRE(out.parent == parent);
    REQUIRE(out.flow.value.parent == parent->wake());
    REQUIRE(out.candidate->wake() == out.flow.value.candidate);
    REQUIRE(out.candidate->current().position == x.r);
    REQUIRE(out.candidate->earlier().position == parent->current().position);
    REQUIRE(out.candidate->initial().empty());
    REQUIRE(parent->wake()->rows().empty());
    REQUIRE(parent->initial().size() == 1);
    REQUIRE(out.reduced_width.size() == rw.size());
    REQUIRE(out.derivative_width.size() == rw.size());
    REQUIRE_FALSE(out.candidate->wake()->transport_converged());
    const Sample invalid(out.candidate, 0);
    const auto rejected = j1::transient_action(m, invalid.input(), invalid.direction(), budget);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::NonlinearUnconverged);
    const double h = 1. / 65536;
    const auto plus = Sample(parent, h).run(m), minus = Sample(parent, -h).run(m);
    const auto check = [&](const PgValues& actual, const PgValues& high, const PgValues& low) {
        Q error = 0;
        for (std::size_t i = 0; i < actual.size(); ++i)
            for (unsigned k = 0; k < 3; ++k) {
                const Q gap = abs(actual[i][k] - (high[i][k] - low[i][k]) / (2 * Q(h)));
                if (gap > error)
                    error = gap;
            }
        REQUIRE(error < Q(1, 10000000));
    };
    const auto& high = plus.structure.value.balance;
    const auto& low = minus.structure.value.balance;
    check(delta.balance.original, high.original, low.original);
    check(delta.balance.dual.free_force, high.dual.free_force, low.dual.free_force);
    check(delta.balance.support, high.support, low.support);
    REQUIRE(out.flow.transport.size() == 2);
    for (std::size_t i = 0; i < 2; ++i)
        for (unsigned k = 0; k < 3; ++k) {
            const auto z = [&](const auto& state_trial) {
                const auto& row = state_trial.candidate->wake()->rows()[i];
                REQUIRE(row.id == out.flow.transport[i].id);
                return center(row.residual[k]);
            };
            close(center(out.flow.transport[i].residual[k]), (z(plus) - z(minus)) / (2 * h), 1e-8);
        }
    const auto dg = out.flow.rows.front().equation.circulation;
    close(dg.hi + dg.lo,
          (plus.flow.value.rows.front().equation.circulation -
           minus.flow.value.rows.front().equation.circulation) /
              (2 * h),
          1e-8);
}
TEST_CASE("A material parent requires a seeded sheet of the selected transport",
          "[pg][J1-D03][UW-D03]") {
    const auto m = model();
    const auto empty = start(m);
    const auto& p = plate();
    const auto id = p.chart.data().id;
    const auto zero = mode(0), r = p.free(p.reference), u = p.free(zero);
    const auto state =
        take(plate_start(m.plate, 0, {{id, r}, {id, u}, {id, zero}}, {id, zero}, budget.plate));
    const auto& bound = *empty->wake();
    const flow::BoundFrame frame{bound.geometry(), bound.circulation(),    wind, {0},
                                 m.growth.id,      m.growth.input_revision};
    std::vector<flow::MaterialPosition> rows;
    for (const auto& node : bound.front()) {
        auto point = node.position;
        point[1].hi -= 1;
        rows.push_back({{node.id.point, {0}}, point});
    }
    const auto wake = take(flow::WakeGrowth::start_free(m.growth, frame, 1, rows, growth));
    const auto seal = [&](const auto& owner, const auto& selected) {
        return j1::initial::material_parent(selected, owner, state, empty->initial(), budget, {});
    };
    const auto parent = take(seal(wake, m));
    REQUIRE(parent->wake() == wake);
    REQUIRE(parent->wake()->epoch().value == 0);
    REQUIRE(parent->wake()->material_epoch().value == 1);
    REQUIRE_FALSE(seal(empty->wake(), m));
    REQUIRE_FALSE(seal(wake, model(flow::Transport::Prescribed)));
    auto wrong = m;
    ++wrong.grid.key.model;
    ++wrong.growth.id.value;
    REQUIRE_FALSE(seal(wake, wrong));
}
TEST_CASE("An equilibrium advances the two clocks and replaces both auxiliary histories",
          "[pg][J1-D01][J1-D03][J1-D08]") {
    const auto m = model(flow::Transport::Prescribed);
    const auto parent = start(m);
    const auto first = Sample(parent, 0, true).run(m);
    REQUIRE(first.candidate->wake()->transport_converged());
    REQUIRE(first.structure.value.kinematic == plate().free(mode(0)));
    REQUIRE(first.structure.value.balance.original == mode(0));
    REQUIRE(first.candidate->earlier().origin == PlateOrigin::Physical);
    const auto next = Sample(first.candidate, 0, true).run(m);
    REQUIRE(next.candidate->current().time == 1);
    REQUIRE(next.candidate->earlier().time == Q(1, 2));
    REQUIRE(next.candidate->wake()->epoch().value == 2);
    REQUIRE(next.candidate->wake()->prior_circulation().size() == 1);
    REQUIRE(next.flow.value.initial.empty());
    REQUIRE(next.candidate->wake()->transport_converged());
    REQUIRE(next.structure.value.balance.original == mode(0));
    REQUIRE(next.candidate->wake()->rows().size() == 4);
    for (const auto& row : next.flow.transport) {
        REQUIRE(row.id.epoch.value < 2);
        // The first interval uses the trapezoid in metres, older
        // positions use a BDF2 derivative in m/s.
        close(center(row.residual[2]), row.id.epoch.value == 0 ? 1. / 16 : 1. / 32);
    }
}
TEST_CASE(
    "A restored PG stencil reproduces the next J1 structural action with current aerodynamic loads",
    "[pg][J1-D01][J1-D08][IO4-06]") {
    const auto m = model(flow::Transport::Prescribed);
    const auto parent = start(m);
    const auto first = Sample(parent, 0, true).run(m);
    const auto& candidate = *first.candidate;
    REQUIRE(candidate.wake()->transport_converged());
    REQUIRE(first.structure.value.balance.original == mode(0));
    constexpr HistoryLimits history_limits{10000000, cap, cap};
    const PlateHistoryKey step{
        {candidate.wake()->epoch().value}, candidate.current().time, PlatePhase::First};
    auto bytes = take(save_plate_history(m.plate, step, first.structure.value,
                                         {parent->current(), parent->earlier()}, history_limits));
    auto restored = take(restore_plate_history(m.plate, step, bytes, history_limits));
    REQUIRE(restored.current.position == candidate.current().position);
    REQUIRE(restored.previous.velocity == candidate.earlier().velocity);
    // Only the structure is restored here. The aerodynamic state and its
    // new loads are supplied by the live, independently advanced J1 trial.
    const Sample x(first.candidate, 0);
    const auto live = x.run(m);
    REQUIRE(std::abs(work(live.flow, false)) > 1e-5);
    auto total = x.f, change = x.df;
    for (std::size_t i = 0; i < total.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            total[i][j] += live.aerodynamic.value.force[i][j];
            change[i][j] += live.aerodynamic.derivative.force[i][j];
        }
    const auto id = plate().chart.data().id;
    auto replay =
        take(plate_bdf2(m.plate, x.time, {{id, x.r}, {id, x.u}, {id, total}},
                        {{id, x.dr}, {id, x.du}, {id, change}}, restored.next(), {}, plan));
    const auto compare = [](const uvlas::structure::shell::DynamicAction& a,
                            const uvlas::structure::shell::DynamicAction& b) {
        REQUIRE(a.position == b.position);
        REQUIRE(a.kinematic == b.kinematic);
        REQUIRE(a.balance.acceleration == b.balance.acceleration);
        REQUIRE(a.balance.inertia == b.balance.inertia);
        REQUIRE(a.balance.original == b.balance.original);
        REQUIRE(a.balance.dual.free_force == b.balance.dual.free_force);
        REQUIRE(a.balance.support == b.balance.support);
    };
    compare(replay.value, live.structure.value);
    compare(replay.derivative, live.structure.derivative);
}
TEST_CASE("Nonzero initial rates generate both Taylor values only for the first interval",
          "[pg][J1-D01][J1-D03]") {
    // Supplied compatible rates. This is a stencil check, not a solve
    // for the initial air loading or the cancelling external force.
    const auto m = model(flow::Transport::Prescribed);
    const auto& p = plate();
    const auto r = p.free(p.reference), u = p.free(mode(0)), a = mode(1);
    const auto id = p.chart.data().id;
    const auto f = take(plate_mass(p.trial(), 3, {id, a}, cap));
    const std::array gamma{flow::BoundStrength{{0}, {}}};
    std::array rates{flow::InitialRate{{0}, {.25, 0}}};
    const j1::InitialFrame initial{{{id, r}, {id, u}, {id, f}}, {id, a}, gamma, rates, wind};
    const auto parent = take(j1::start_transient(m, initial, budget));
    rates.front().face.value = 1;
    REQUIRE_FALSE(j1::start_transient(m, initial, budget));
    REQUIRE(parent->earlier().origin == PlateOrigin::Taylor);
    REQUIRE(parent->earlier().velocity == mode(-Q(1, 2)));
    const auto trial = Sample(parent, 0, true).run(m);
    REQUIRE(trial.structure.value.balance.acceleration == mode(-Q(1, 2)));
    close(center(trial.flow.value.rows.front().rate), -.125);
    const auto& row = trial.flow.rows.front();
    close(center(row.rate), 3 * (row.equation.circulation.hi + row.equation.circulation.lo));
    REQUIRE(trial.candidate->initial().empty());
}
TEST_CASE("A transient trial refuses unrelated parents or clocks and enforces both force budgets",
          "[pg][J1-D02][J1-D08][N4-08]") {
    auto m = model(flow::Transport::Prescribed);
    const auto parent = start(m);
    const Sample sample(parent, 0);
    auto x = sample.input();
    auto dx = sample.direction();
    auto local = budget;
    const auto expect = [&](Code reason) {
        const auto a = j1::transient_action(m, x, dx, local);
        REQUIRE_FALSE(a);
        REQUIRE(a.error().code == reason);
    };
    dx.parent = start(m);
    expect(Code::StaleGeneration);
    dx.parent = parent;
    ++dx.key.trial;
    expect(Code::StaleGeneration);
    dx.key = x.key;
    x.key = dx.key = parent->grid().key;
    expect(Code::StaleGeneration);
    x.key = dx.key = sample.key;
    ++m.grid.key.generation;
    expect(Code::StaleGeneration);
    --m.grid.key.generation;
    ++m.growth.input_revision;
    expect(Code::StaleGeneration);
    --m.growth.input_revision;
    m.growth.step.lo = 0x1p-80;
    expect(Code::StaleGeneration);
    m.growth.step.lo = 0;
    m.air_density *= 2;
    expect(Code::StaleGeneration);
    m.air_density /= 2;
    x.time += Q(1, boost::multiprecision::cpp_int(1) << 90);
    expect(Code::InvalidInput);
    x.time = sample.time;
    local.value.original = 0;
    expect(Code::PrecisionUnresolved);
    local = budget;
    local.derivative.reduced = 0;
    expect(Code::PrecisionUnresolved);
    local = budget;
    local.derivative.original = -1;
    expect(Code::InvalidInput);
    local = budget;
    local.plate.integration.actions = 1;
    expect(Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    const auto cancelled = j1::transient_action(m, x, dx, budget, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    const auto retry = sample.run(m);
    REQUIRE(retry.parent == parent);
    REQUIRE(retry.candidate->wake()->transport_converged());
    REQUIRE(parent->earlier().origin == PlateOrigin::Taylor);
    REQUIRE(parent->current().time == 0);
    REQUIRE(parent->wake()->epoch().value == 0);
    REQUIRE(parent->wake()->rows().empty());
    // One simultaneous positive error at the original columns.
    // The certified reduced radii must cover a direct transpose.
    const auto& p = plate();
    const auto projected =
        take(p.chart.transpose({p.chart.data().id, retry.aerodynamic.value.width}, cap));
    bool covered = true;
    for (std::size_t i = 0; i < retry.reduced_width.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            covered = covered && abs(projected.free_force[i][k]) <= retry.reduced_width[i][k];
    REQUIRE(covered);
}
TEST_CASE("A free wake and PG plate share one condensed Newton correction at each epoch",
          "[pg][J1-D01][J1-D02][J1-D08]") {
    const auto m = model();
    auto parent = start(m);
    j1::TransientControls controls{budget, {1ULL << 24, 32, 128}, 1e-10, .1, 6, 8};
    for (unsigned epoch = 0; epoch < 2; ++epoch) {
        Sample s(parent, 0, true);
        for (auto& p : s.x)
            p.position[1].hi += .125;
        const auto x = s.input();
        const j1::TransientSeed seed{parent, x.key,   x.structure.position, x.structure.load, s.x,
                                     x.wind, x.origin};
        std::stop_source source;
        source.request_stop();
        const auto stopped = j1::solve_transient(m, seed, controls, source.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        auto stale = seed;
        stale.key = parent->grid().key;
        const auto rejected = j1::solve_transient(m, stale, controls);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::StaleGeneration);
        auto small = controls;
        small.linear.actions = 1;
        const auto failed = j1::solve_transient(m, seed, small);
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == uvlas::numeric::Code::ResourceExceeded);
        REQUIRE(parent->wake()->epoch().value == epoch);
        const auto solved = take(j1::solve_transient(m, seed, controls));
        REQUIRE(solved.products > 1);
        REQUIRE_FALSE(solved.fractions.empty());
        REQUIRE(solved.free_position == s.r);
        REQUIRE(solved.free_velocity == s.u);
        REQUIRE(solved.endpoint.structure.value.kinematic == s.u);
        REQUIRE(solved.endpoint.candidate->wake()->transport_converged());
        for (const auto& row : solved.endpoint.candidate->wake()->rows()) {
            for (const auto& z : row.residual)
                REQUIRE(std::abs(center(z)) < 1e-12);
        }
        parent = solved.endpoint.candidate;
        REQUIRE(parent->wake()->epoch().value == epoch + 1);
    }
}
TEST_CASE("A normal gust moves the plate and the free wake in the same Newton solve",
          "[pg][J1-D01][J1-D02]") {
    const auto m = model();
    const auto parent = start(m);
    Sample s(parent, 0, true);
    const auto x = s.input();
    const j1::TransientSeed seed{
        parent, x.key, x.structure.position, x.structure.load, s.x, xyz(0, -2, 1e-5), x.origin};
    j1::TransientControls controls{budget, {1ULL << 24, 90, 100}, 1e-7, .25, 4, 6};
    controls.endpoint.projection = PgTraceLimits{10000, 1000000, 4000000000ULL, 2000000000, 16384};
    auto result = j1::solve_transient(m, seed, controls);
    if (!result) {
        INFO(result.error().operation.data());
        REQUIRE(result.has_value());
    }
    const auto& solved = *result;
    REQUIRE(solved.free_position != s.r);
    REQUIRE(solved.free_velocity != s.u);
    REQUIRE(solved.endpoint.structure.value.kinematic == s.u);
    REQUIRE(solved.endpoint.candidate->wake()->transport_converged());
    REQUIRE(solved.endpoint.flow.value.rows.front().equation.circulation != 0);
    bool balanced = true;
    const auto& forces = solved.endpoint.structure.value.balance.dual.free_force;
    for (std::size_t i = 0; i < forces.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            balanced = balanced && abs(forces[i][k]) + solved.endpoint.reduced_width.at(i)[k] <=
                                       Q(controls.force_tolerance);
    REQUIRE(balanced);
    const auto rows = solved.endpoint.candidate->wake()->rows();
    REQUIRE(std::ranges::any_of(rows, [](const auto& row) { return row.position[2].hi != 0; }));
    REQUIRE(parent->wake()->epoch().value == 0);
    REQUIRE(solved.endpoint.candidate->grid().key.trial > seed.key.trial);
    const j1::RecoveryLimits acceptance{controls.endpoint,           4096,      cap, 0,
                                        Q(controls.force_tolerance), Q(1, 1000)};
    const auto recovered = take(j1::recover_step(m, seed, solved, acceptance));
    REQUIRE(recovered.internal_width == solved.endpoint.structure.internal_width);
    REQUIRE(recovered.internal_width > 0);
    REQUIRE(recovered.candidate == solved.endpoint.candidate);
    REQUIRE(recovered.dh_v == solved.endpoint.structure.value.balance.acceleration);
    REQUIRE(recovered.a_bal != s.f);
    auto changed = m;
    changed.plate.trial.material.young *= 2;
    const auto wrong = j1::recover_step(changed, seed, solved, acceptance);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::StaleGeneration);
    REQUIRE_FALSE(solved.fractions.empty());
}
TEST_CASE("The projected trial encloses every original and reduced PG force and action",
          "[pg][J1-D01][J1-D02]") {
    const auto m = model();
    const Sample x(start(m), 0);
    const auto ref = x.run(m);
    auto bound = budget;
    bound.projection = PgTraceLimits{10000, 1000000, 4000000000ULL, 2000000000, 16384};
    j1::TransientPoint point;
    const auto projected =
        take(j1::transient_action(m, x.input(), x.direction(), bound, {}, &point));
    auto changed = x.input();
    auto direction = x.direction();
    ++changed.key.trial;
    direction.key = changed.key;
    const auto stale = j1::transient_action(m, changed, direction, bound, {}, &point);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    const auto replay = take(j1::transient_action(m, x.input(), x.direction(), bound, {}, &point));
    REQUIRE(replay.structure.derivative.balance.original ==
            projected.structure.derivative.balance.original);
    REQUIRE(replay.reduced_width == projected.reduced_width);
    REQUIRE(replay.derivative_width == projected.derivative_width);
    auto check = [](const uvlas::structure::shell::DynamicAction& original,
                    const uvlas::structure::shell::DynamicAction& trial, const Q& radius,
                    const PgValues& widths) {
        REQUIRE(radius > 0);
        bool enclosed = true;
        for (std::size_t i = 0; i < original.balance.original.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                enclosed = enclosed && abs(original.balance.original[i][k] -
                                           trial.balance.original.at(i)[k]) <= radius;
        REQUIRE(enclosed);
        for (std::size_t i = 0; i < widths.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                enclosed = enclosed && abs(original.balance.dual.free_force.at(i)[k] -
                                           trial.balance.dual.free_force.at(i)[k]) <= widths[i][k];
        REQUIRE(enclosed);
    };
    check(ref.structure.value, projected.structure.value, projected.structure.internal_width,
          projected.reduced_width);
    check(ref.structure.derivative, projected.structure.derivative,
          projected.structure.derivative_width, projected.derivative_width);
    bound.value.original = projected.structure.internal_width / 2;
    const auto rejected = j1::transient_action(m, x.input(), x.direction(), bound);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::PrecisionUnresolved);
}
} // namespace
