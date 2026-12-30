#include "coupled/measured_wing.hpp"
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
TEST_CASE("PG field bounds retain each rounded row of an affine physical wing",
          "[pg][J1-D05][N4-07]") {
    const auto& p = example();
    auto q = p.reference;
    PgValues v(q.size()), dq(q.size()), dv(q.size());
    p.mode(q, 0, 2, Q(2, 5));
    p.mode(q, 1, 2, -Q(1, 7));
    p.mode(v, 0, 0, Q(1, 3));
    p.mode(v, 1, 1, -Q(1, 11));
    p.mode(dq, 0, 1, -Q(1, 13));
    p.mode(dq, 1, 2, Q(1, 17));
    p.mode(dv, 0, 2, Q(1, 19));
    p.mode(dv, 1, 1, Q(1, 23));
    const j1::PlateGrid plan{key, 1, 2};
    const auto state = physical(q, v);
    auto direction = physical(dq, dv);
    auto run = [&](const j1::MappingLimits& cap, std::stop_token stop = {}) {
        return j1::mapping::measured_wing(p.trial().patch, plan, state, direction, cap, stop);
    };
    const auto plain = take(j1::moving_wing(p.trial().patch, plan, state, direction, budget));
    const auto fields = take(run(budget));
    REQUIRE(fields.motion.value.key == key);
    REQUIRE(fields.points.size() == 6);
    REQUIRE(fields.surface_velocity.size() == 6);
    REQUIRE(fields.stations.size() == 2);
    const auto jac = plain.value.kinematics->motion();
    auto real = [](const Position& a) -> PgTriple {
        return {words(a[0]), words(a[1]), words(a[2])};
    };
    auto check = [](const j1::mapping::Field& f, const PgTriple& expected,
                    const PgTriple& increment, const PgTriple& packed, const PgTriple& variation) {
        REQUIRE(f.value == packed);
        Q base{}, gap{}, norm{};
        for (unsigned k = 0; k < 3; ++k) {
            base += abs(expected[k] - packed[k]);
            gap += abs(increment[k] - variation[k]);
            norm += abs(increment[k]);
        }
        REQUIRE(f.gap == base);
        REQUIRE(f.direction_gap == gap);
        REQUIRE(f.direction == norm);
    };
    auto surface = [&](const Q& s, const Q& t, const auto& position, const auto& velocity,
                       const PgTriple& point, const PgTriple& speed, const PgTriple& dpoint,
                       const PgTriple& dspeed) {
        check(position, {s, t, 2 * s / 5 - t / 7}, {0, -s / 13, t / 17}, point, dpoint);
        check(velocity, {s / 3, -t / 11, 0}, {0, t / 23, s / 19}, speed, dspeed);
    };
    const auto points = plain.value.contact->topology().input().points;
    for (std::size_t i = 0; i < 6; ++i) {
        PgTriple speed{}, dspeed{};
        for (unsigned axis = 0; axis < 3; ++axis) {
            const auto row = i * 3 + axis;
            const auto exact =
                take(plain.value.kinematics->velocity(static_cast<uvlas::numeric::Index>(row)));
            using Z = boost::multiprecision::cpp_int;
            Z packed{};
            for (std::size_t k = 0; k < exact.limbs.size(); ++k)
                packed += Z(exact.limbs[k]) << (32 * (exact.first + k));
            speed[axis] = Q(exact.sign * packed, Z(1) << 4296);
            for (auto j = jac.offsets[row]; j < jac.offsets[row + 1]; ++j) {
                const auto& term = jac.jacobian[static_cast<std::size_t>(j)];
                dspeed[axis] +=
                    words(term.coefficient) * words(plain.dofs.at(term.column.value).velocity);
            }
        }
        surface(Q(i % 3, 2), i < 3 ? Q(3, 4) : Q(0), fields.points[i], fields.surface_velocity[i],
                real(points[i].current), speed, real(plain.bound.at(i).location), dspeed);
    }
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& f = fields.stations[i];
        const auto& a = plain.value.stations.at(i);
        const auto& b = plain.stations.at(i);
        surface(Q(2 * i + 1, 4), Q(1, 4), f.position, f.velocity, real(a.location),
                real(a.surface_velocity), real(b.location), real(b.surface_velocity));
        check(f.chord, {0, -1, Q(1, 7)}, {0, 0, -Q(1, 17)}, real(a.chord_tangent),
              real(b.chord_tangent));
        check(f.span, {1, 0, Q(2, 5)}, {0, -Q(1, 13), 0}, real(a.span_tangent),
              real(b.span_tangent));
        for (const auto* field : {&f.position, &f.velocity, &f.chord, &f.span}) {
            REQUIRE(field->gap > 0);
            REQUIRE(field->direction_gap > 0);
        }
    }
    // Continue with two physical wake rows, a shared load edge and
    // independent variations of bound and released circulation.
    auto nodes = fields.points;
    for (unsigned age : {2U, 1U})
        for (unsigned k = 0; k < 3; ++k)
            nodes.push_back({{Q(k, 2), -Q(3 * age, 2), Q(k, 5)}, Q(1, 31), 0, 0});
    const std::array<j1::mapping::Facet, 12> facets{{{true, {0, 4, 1}},
                                                     {true, {0, 3, 4}},
                                                     {true, {1, 5, 2}},
                                                     {true, {1, 4, 5}},
                                                     {false, {9, 7, 10}},
                                                     {false, {9, 6, 7}},
                                                     {false, {10, 8, 11}},
                                                     {false, {10, 7, 8}},
                                                     {false, {3, 10, 4}},
                                                     {false, {3, 9, 10}},
                                                     {false, {4, 11, 5}},
                                                     {false, {4, 10, 11}}}};
    const std::array<std::array<std::size_t, 2>, 5> edges{{{0, 1}, {1, 4}, {0, 3}, {1, 2}, {2, 5}}};
    const auto radii = take(j1::mapping::propagate({Q(1, 100),
                                                    Q(5, 4),
                                                    {0, -8, 0},
                                                    1,
                                                    Q(1, 3),
                                                    Q(1, 2),
                                                    nodes,
                                                    fields.surface_velocity,
                                                    fields.stations,
                                                    facets,
                                                    edges},
                                                   {2, 65536, 10000}));
    REQUIRE(radii.material_speed.size() == 6);
    REQUIRE(radii.normal_speed.size() == 2);
    REQUIRE(radii.vertex_force.size() == 6);
    for (const auto* values : {&radii.material_speed, &radii.normal_speed, &radii.vertex_force})
        for (const auto& radius : *values)
            REQUIRE(radius > 0);
    ++direction.key.trial;
    const auto stale = run(budget);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    direction = physical(dq, dv);
    std::stop_source stop;
    stop.request_stop();
    const auto stopped = run(budget, stop.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto tiny = budget;
    tiny.actions = 6 * 6 * q.size();
    const auto exhausted = run(tiny);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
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
