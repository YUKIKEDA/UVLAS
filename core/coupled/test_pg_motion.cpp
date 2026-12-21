#include "coupled/pg_motion.hpp"
#include "coupled/test_j1_plate.hpp"
#include "structure/pg_dynamics.hpp"

namespace {
namespace tr = uvlas::coupled::transfer;
namespace flow = uvlas::aero::detail;
using uvlas::numeric::WordPair;
const j1::MappingLimits budget{limits.reference, limits.bytes, limits.actions, limits.conversion,
                               limits.contact};
const tr::Key key = conditions(0).key;
const j1::PlateGrid planform{key, 1, 1};
constexpr flow::GrowthLimits growth{
    6,
    {100000, 100000},
    {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
    1e-18,
    1e-18,
    1e-18,
    1e-12,
    1e-12};
constexpr flow::UnsteadyLimits air{growth, 4, 10000, 1e-12, 10., 1e-15};
const Plate& example() {
    static const auto p = make_plate(Q(1, 8));
    return p;
}
Q words(WordPair a) {
    return Q(a.hi) + Q(a.lo);
}
void close_point(Position actual, PgTriple expected) {
    for (unsigned k = 0; k < 3; ++k)
        REQUIRE(abs(words(actual[k]) - expected[k]) <= width);
}
tr::Motion physical(const PgValues& q, const PgValues& v) {
    return {key, q, v, {1}};
}
TEST_CASE("Physical PG grid samples the affine field and its tangent without a wake strip",
          "[pg][J1-D01][J1-D02][SH-D05]") {
    const auto& p = example();
    auto q = p.reference;
    PgValues v(q.size()), dq(q.size()), dv(q.size());
    p.mode(q, 0, 2, Q(1, 4));
    p.mode(v, 1, 0, Q(1, 8));
    p.mode(v, 0, 2, Q(1, 16));
    p.mode(dq, 0, 1, Q(1, 32));
    p.mode(dq, 1, 2, Q(1, 64));
    p.mode(dv, 0, 0, -Q(1, 5));
    p.mode(dv, 1, 1, Q(1, 7));
    const auto map = take(
        j1::moving_wing(p.trial().patch, {key, 2, 3}, physical(q, v), physical(dq, dv), budget));
    const auto& top = map.value.contact->topology();
    const auto mesh = top.input();
    REQUIRE(mesh.points.size() == 12);
    REQUIRE(mesh.faces.size() == 6);
    REQUIRE(top.trailing().size() == 3);
    REQUIRE(map.value.stations.size() == 6);
    REQUIRE(map.stations.size() == 6);
    REQUIRE(map.bound.size() == 12);
    REQUIRE(map.dofs.size() == 3 * v.size());
    const auto jac = map.value.kinematics->motion();
    for (unsigned i = 0; i < 12; ++i) {
        const Q s(i % 4, 3), t = i >= 8 ? Q(0) : Q(7 - 4 * (i / 4), 8);
        close_point(mesh.points[i].current, {s, t, s / 4});
        close_point(mesh.points[i].reference, {s, t, 0});
        REQUIRE(map.bound[i].point == mesh.points[i].id);
        close_point(map.bound[i].location, {0, s / 32, t / 64});
        close_point(map.bound[i].explicit_rate, {});
        const PgTriple velocity{t / 8, 0, s / 16}, delta{-s / 5, t / 7, 0};
        for (unsigned k = 0; k < 3; ++k) {
            const auto row = 3 * i + k;
            Q a{}, b{};
            for (auto j = jac.offsets[row]; j < jac.offsets[row + 1]; ++j) {
                const auto& term = jac.jacobian[static_cast<std::size_t>(j)];
                const auto index = term.column.value;
                a += words(term.coefficient) * words(jac.dofs[index].velocity);
                b += words(term.coefficient) * words(map.dofs[index].velocity);
            }
            REQUIRE(abs(a - velocity[k]) <= map.value.error.speed);
            REQUIRE(abs(b - delta[k]) <= map.direction_error.speed);
        }
    }
    for (unsigned i = 0; i < 6; ++i) {
        const Q s(2 * (i % 3) + 1, 6), t(5 - 4 * (i / 3), 8);
        const auto& x = map.value.stations[i];
        const auto& d = map.stations[i];
        REQUIRE(x.face == mesh.faces[i].id);
        REQUIRE(x.face == d.face);
        close_point(x.location, {s, t, s / 4});
        close_point(x.chord_tangent, {0, -1, 0});
        close_point(x.span_tangent, {1, 0, Q(1, 4)});
        close_point(x.surface_velocity, {t / 8, 0, s / 16});
        close_point(d.location, {0, s / 32, t / 64});
        close_point(d.chord_tangent, {0, 0, -Q(1, 64)});
        close_point(d.span_tangent, {0, Q(1, 32), 0});
        close_point(d.surface_velocity, {-s / 5, t / 7, 0});
    }
}
struct Trial {
    PgValues q, v, dq, dv;
    j1::MovingWing map;
    flow::UnsteadyTangent result;
    j1::MovingForces loads;
};
Trial evaluate(const Plate& p, const Q& scale) {
    const auto n = p.reference.size();
    PgValues zero(n), dq(n), dv(n), v(n);
    auto q = p.reference;
    p.mode(dq, 0, 2, Q(1, 8));
    p.mode(dv, 0, 2, -Q(1, 4));
    p.mode(q, 0, 2, (1 + scale) / 8);
    p.mode(v, 0, 2, (1 - scale) / 4);
    auto map =
        take(j1::moving_wing(p.trial().patch, planform, physical(q, v), physical(dq, dv), budget));
    auto initial = take(j1::moving_wing(p.trial().patch, planform, physical(p.reference, zero),
                                        physical(zero, zero), budget));
    const flow::GrowthModel model{{key.model}, 42, {.5, 0}, {.5, 0}, flow::Transport::Prescribed};
    const std::array gamma{flow::BoundStrength{{0}, {}}};
    const auto wind = xyz(0, -2, 0);
    const auto parent = take(flow::WakeGrowth::start(
        model, {initial.value.contact, gamma, wind, {0}, model.id, model.input_revision}, growth));
    std::vector<flow::MaterialPosition> positions, delta;
    for (const auto& node : parent->front()) {
        const uvlas::aero::Material id{node.id.point, {0}};
        auto x = node.position;
        x[1].hi -= 1;
        positions.push_back({id, x});
        delta.push_back({id, {}});
    }
    const std::array rates{flow::InitialRate{{0}, {}}};
    const flow::UnsteadyInput input{parent,
                                    map.value.contact,
                                    map.value.kinematics,
                                    map.value.stations,
                                    positions,
                                    rates,
                                    {1},
                                    model.id,
                                    model.input_revision,
                                    wind,
                                    {},
                                    1.25};
    const flow::UnsteadyDirection d{parent,
                                    map.value.kinematics,
                                    flow::FixedHistory{},
                                    map.bound,
                                    map.dofs,
                                    {},
                                    map.stations,
                                    delta,
                                    rates,
                                    {},
                                    {},
                                    {},
                                    {},
                                    flow::EliminateCirculation{}};
    auto result = take(flow::linearize_unsteady(input, d, air, 10.));
    auto loads = take(j1::plate_forces(map, result, limits.actions));
    return {std::move(q),   std::move(v),      std::move(dq),   std::move(dv),
            std::move(map), std::move(result), std::move(loads)};
}
Q dot(const PgValues& a, const PgValues& b) {
    REQUIRE(a.size() == b.size());
    Q s = 0;
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            s += a[i][k] * b[i][k];
    return s;
}
TEST_CASE("Unsteady PG work and load tangent match a direct physical perturbation",
          "[pg][J1-D02][SH-D05]") {
    const auto& p = example();
    auto base = evaluate(p, 0);
    const auto& solution = base.result.value;
    REQUIRE(solution.candidate->transport_converged());
    REQUIRE(solution.edges.size() == 3);
    REQUIRE(solution.triangles.size() == 2);
    REQUIRE(std::abs(center(solution.power)) > 1e-5);
    const auto& f = base.loads.value.force;
    const auto& df = base.loads.derivative.force;
    REQUIRE(std::abs(dot(f, base.v).convert_to<double>() - center(solution.power)) < 1e-12);
    REQUIRE(std::abs((dot(df, base.v) + dot(f, base.dv)).convert_to<double>() -
                     center(base.result.power)) < 1e-12);
    for (unsigned k = 0; k < 3; ++k) {
        PgValues translation(f.size());
        p.mode(translation, 30, k);
        REQUIRE(std::abs(dot(f, translation).convert_to<double>() - center(solution.force[k])) <
                1e-12);
        REQUIRE(std::abs(dot(df, translation).convert_to<double>() - center(base.result.force[k])) <
                1e-12);
    }
    const Q h(1, 65536);
    const auto plus = evaluate(p, h), minus = evaluate(p, -h);
    Q discrepancy = 0;
    for (std::size_t i = 0; i < f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            const Q slope =
                (plus.loads.value.force[i][k] - minus.loads.value.force[i][k]) / (2 * h);
            const Q error = abs(slope - df[i][k]);
            if (error > discrepancy)
                discrepancy = error;
        }
    REQUIRE(discrepancy < Q(1, 100000000));
    REQUIRE_FALSE(j1::plate_forces(plus.map, base.result, limits.actions));
    const DynamicPlate model{p.trial(), 3, Q(1, 2)};
    const auto id = p.chart.data().id;
    const auto r = p.free(base.q), u = p.free(base.v), dr = p.free(base.dq), du = p.free(base.dv);
    const PgValues zero(f.size());
    const auto r0 = p.free(p.reference), u0 = p.free(zero);
    const auto start =
        take(plate_start(model, 0, {{id, r0}, {id, u0}, {id, zero}}, {id, zero}, plan));
    const auto action =
        take(plate_bdf2(model, Q(1, 2), {{id, r}, {id, u}, {id, f}}, {{id, dr}, {id, du}, {id, df}},
                        {start.initial, start.auxiliary}, {}, plan));
    REQUIRE(action.value.position == base.q);
    REQUIRE(action.value.endpoint.velocity == base.v);
    REQUIRE(action.derivative.position == base.dq);
    REQUIRE(action.derivative.endpoint.velocity == base.dv);
    const auto unloaded = take(plate_bdf2(model, Q(1, 2), {{id, r}, {id, u}, {id, zero}},
                                          {{id, dr}, {id, du}, {id, zero}},
                                          {start.initial, start.auxiliary}, {}, plan));
    REQUIRE(dot(du, unloaded.value.balance.dual.free_force) -
                dot(du, action.value.balance.dual.free_force) ==
            dot(base.dv, f));
    REQUIRE(dot(du, unloaded.derivative.balance.dual.free_force) -
                dot(du, action.derivative.balance.dual.free_force) ==
            dot(base.dv, df));
    const auto values = take(j1::plate_forces(base.map, solution, limits.actions));
    REQUIRE(values.force == f);
    REQUIRE(values.width == base.loads.value.width);
    REQUIRE_FALSE(j1::plate_forces(base.map, solution, 1));
    REQUIRE(base.map.value.error.coefficient > 0);
    Q sum = 0;
    for (const auto& vertex : solution.vertices)
        sum += abs(Q(center(vertex.force[2])));
    REQUIRE(sum > 0);
    REQUIRE(values.width[0][2] >= sum * base.map.value.error.coefficient / 2);
    const auto stored = base.result.generalized.front();
    base.result.generalized.front().force = {{1, 0}, 0, 15};
    auto altered = j1::plate_forces(base.map, base.result, limits.actions);
    REQUIRE_FALSE(altered);
    REQUIRE(altered.error().code == Code::PrecisionUnresolved);
    base.result.generalized.front() = stored;
    base.result.generalized.front().coordinate.value++;
    REQUIRE_FALSE(j1::plate_forces(base.map, base.result, limits.actions));
}
TEST_CASE("Moving grid rejects stale snapshots and insufficient conversion budgets",
          "[pg][J1-D08][N4-08]") {
    const auto& p = example();
    PgValues v(p.reference.size());
    p.mode(v, 0, 0, Q(1, 7));
    const auto state = physical(p.reference, v);
    auto delta = physical(v, v);
    const auto call = [&](const j1::MappingLimits& b, std::stop_token stop = {}) {
        return j1::moving_wing(p.trial().patch, planform, state, delta, b, stop);
    };
    delta.key.trial++;
    const auto stale = call(budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    delta = physical(v, v);
    delta.v = {};
    REQUIRE_FALSE(call(budget));
    delta = physical(v, v);
    auto tiny = budget;
    tiny.bytes = 1;
    const auto memory = call(tiny);
    REQUIRE_FALSE(memory);
    REQUIRE(memory.error().code == Code::ResourceExceeded);
    tiny = budget;
    tiny.actions = 1;
    REQUIRE_FALSE(call(tiny));
    tiny = budget;
    tiny.conversion.speed = 0;
    const auto rounded = call(tiny);
    REQUIRE_FALSE(rounded);
    REQUIRE(rounded.error().code == Code::PrecisionUnresolved);
    std::stop_source source;
    source.request_stop();
    const auto cancelled = call(budget, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    REQUIRE(call(budget));
}
} // namespace
