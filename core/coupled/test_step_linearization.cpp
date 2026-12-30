#include "aero/wake_history.hpp"
#include "coupled/advance_j1.hpp"
#include "coupled/force_assembly.hpp"
#include "coupled/history_vector.hpp"
#include "coupled/initial_j1.hpp"
#include "coupled/pg_grid.hpp"
#include "coupled/ritz_history.hpp"
#include "coupled/scaled_history.hpp"
#include "coupled/steady_parent.hpp"
#include "coupled/test_recovery_trial.hpp"
#include "structure/pg_stiffness.hpp"

#include <Eigen/Cholesky>
#include <catch2/generators/catch_generators.hpp>

#include <cmath>
#include <complex>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

namespace {
using Parent = j1::TransientParent::Owner;
using W = uvlas::numeric::WordPair;
double total(W x) {
    return x.hi + x.lo;
}
struct TestStep {
    Trial t;
    j1::AdvanceLimits controls{
        {budget.transient, {1ULL << 24, 90, 100}, 1e-8, .2, 5, 6}, 4096, cap, 1};
    explicit TestStep(flow::Transport transport) {
        t.model.growth.transport = transport;
        t.wind = xyz(0, -2, 0);
        controls.solve.endpoint.projection = cap;
    }
    Parent initial(double speed = 0, double rate = 0) const {
        j1::InitialLimits l{controls.solve.endpoint, {4096, 0}, {1, 1, 1, 1, 1, 1}, cap};
        // v_z = rate * x. Both collocation speed and normal wind are
        // rate / 2 at t=0, so the initial circulation is zero.
        auto v = t.zero;
        t.p.mode(v, 0, 2, Q(rate));
        const auto u = t.p.free(v);
        const j1::InitialForcing forcing{
            {{t.id, t.r}, {t.id, u}, {t.id, t.zero}}, xyz(speed, -2, rate / 2), xyz(0, 0, rate)};
        return take(j1::initialize_empty(t.model, forcing, l)).parent;
    }
    j1::StepVariation zero(Parent owner) const {
        const PlateHistory current{t.id, 0, t.u, t.zero, PlateOrigin::Physical};
        const PlateHistory earlier{t.id, -t.model.plate.step, t.u, t.zero, PlateOrigin::Taylor};
        return {owner, current, earlier, {{{0}, {}}}, {}, {{{0}, {}}}, {}, {}, {}};
    }
    j1::AdvanceInput forcing(Parent p) const {
        return {p, {t.id, t.zero}, t.wind, {}};
    }
    j1::StepLinearization apply(const j1::StepVariation& d) const {
        const auto guess = take(j1::predict_transient(t.model, forcing(d.owner), controls));
        const j1::TransientInput x{d.owner,
                                   guess.key,
                                   d.owner->current().time + t.model.plate.step,
                                   {{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}},
                                   guess.positions,
                                   t.wind,
                                   {}};
        return take(j1::apply_step_linearization(t.model, x, d, controls.solve));
    }
    Parent advance(Parent p) const {
        return take(j1::advance_transient(t.model, forcing(p), controls)).recovered.candidate;
    }
};
TEST_CASE("The free material stencil shifts a perturbed parent inflow through birth and BDF2",
          "[J1-D05][J1-D01][UW-D04]") {
    TestStep s(flow::Transport::Free);
    const auto p = s.initial();
    auto d = s.zero(p);
    d.wind = xyz(1, 0, 0);
    const auto a = s.apply(d);
    REQUIRE(a.maximum_scaled <= Q(s.controls.solve.linear_fraction));
    REQUIRE(a.next.initial.empty());
    REQUIRE(a.next.material.size() == 2);
    REQUIRE(std::abs(total(a.next.material.front().position[0]) - .25) < 1e-12);
    REQUIRE(a.next.released.size() == 1);
    REQUIRE(a.next.prior.size() == 1);
    REQUIRE(a.next.earlier.origin == PlateOrigin::Physical);
    REQUIRE(a.next.current.position == s.t.u);
    const auto b = s.apply(a.next);
    REQUIRE(b.next.material.size() == 4);
    REQUIRE(b.next.released.size() == 2);
    REQUIRE(b.next.current.velocity == s.t.zero);
    constexpr double epsilon = 0x1p-10;
    const auto direct = s.advance(s.advance(s.initial(epsilon)));
    for (std::size_t i = 0; i < 4; ++i) {
        const auto& r = b.next.material[i];
        const auto& base = b.next.owner->wake()->rows()[i];
        const auto& moved = direct->wake()->rows()[i];
        REQUIRE(r.id == base.id);
        REQUIRE(r.id == moved.id);
        REQUIRE(std::abs(total(r.position[0]) - (i < 2 ? 1. / 3 : 0)) < 1e-12);
        REQUIRE(std::abs(total(r.previous[0]) - (i < 2 ? .25 : 0)) < 1e-12);
        REQUIRE(std::abs((total(moved.position[0]) - total(base.position[0])) / epsilon -
                         total(r.position[0])) < 1e-11);
    }
    REQUIRE(p->wake()->rows().empty());
    REQUIRE(a.next.owner->wake()->rows().size() == 2);
}
TEST_CASE("Physical PG velocity crosses equilibrium while the released TE keeps the old motion",
          "[J1-D05][J1-D01][UW-D04]") {
    TestStep s(flow::Transport::Prescribed);
    const auto p = s.initial();
    auto d = s.zero(p);
    // h=1/2, displacement x/8 in the span direction at t=0 and
    // velocity -x/4. The displacement reaches zero at the endpoint:
    // no stiffness variation, zero acceleration, no normal motion.
    auto displacement = s.t.zero, earlier = s.t.zero;
    s.t.p.mode(displacement, 0, 0, Q(1, 8));
    s.t.p.mode(earlier, 0, 0, Q(1, 4));
    s.t.p.mode(d.current.velocity, 0, 0, Q(-1, 4));
    d.earlier.velocity = d.current.velocity;
    d.current.position = s.t.p.free(displacement);
    d.earlier.position = s.t.p.free(earlier);
    const auto a = s.apply(d);
    REQUIRE(a.next.current.position == s.t.u);
    REQUIRE(a.next.current.velocity == d.current.velocity);
    REQUIRE(a.next.current.velocity != s.t.zero);
    REQUIRE(a.next.earlier.position == d.current.position);
    REQUIRE(a.action.structure.derivative.balance.acceleration == s.t.zero);
    REQUIRE(a.next.material.size() == 2);
    double maximum = 0;
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& row = a.next.material[i];
        const auto& front = p->wake()->front()[i];
        REQUIRE(row.id.point == front.id.point);
        const double expected = total(front.position[0]) / 8;
        maximum = std::max(maximum, expected);
        REQUIRE(std::abs(total(row.position[0]) - expected) < 1e-12);
        REQUIRE(std::abs(total(row.previous[0]) - expected) < 1e-12);
    }
    REQUIRE(maximum == .125);
}
// Extended Release check: step_linearization "[.step-direct]"
TEST_CASE("A PG step propagates the added mass Taylor stencil and signed circulation",
          "[.step-direct][J1-D05][J1-D03][UW-D03]") {
    TestStep s(flow::Transport::Prescribed);
    const auto p = s.initial();
    auto d = s.zero(p);
    // With initially flat geometry and spanwise velocity gradient,
    // the changing normal is perpendicular to the chordwise flow.
    // This family has an exactly linear added-mass right-hand side.
    const auto unit = s.initial(0, 1);
    d.wind = xyz(0, 0, .5);
    d.current.velocity = unit->current().velocity;
    d.earlier.position = unit->earlier().position;
    for (std::size_t i = 0; i < d.earlier.position.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            d.earlier.position[i][k] -= p->earlier().position[i][k];
    d.earlier.velocity = unit->earlier().velocity;
    d.initial[0] = unit->initial().front();
    const auto a = s.apply(d);
    const double ga = total(a.next.circulation.front().delta);
    REQUIRE(std::abs(center(a.action.flow.rows.front().rate) -
                     (3 * ga - .5 * total(d.initial.front().rate))) < 1e-10);
    const auto b = s.apply(a.next);
    REQUIRE(a.next.current.position != s.t.u);
    REQUIRE(b.next.earlier.position == a.next.current.position);
    REQUIRE(b.next.earlier.velocity == a.next.current.velocity);
    REQUIRE(b.next.material.size() == 4);
    REQUIRE(b.next.released.size() == 2);
    const double gb = total(b.next.circulation.front().delta);
    REQUIRE(std::abs(ga) > 1e-6);
    REQUIRE(total(b.next.prior.front().delta) == ga);
    const auto& te = p->wake()->geometry()->topology().trailing().front();
    REQUIRE(total(b.next.released.back().mu) == te.transfer * ga);
    REQUIRE(std::abs(center(b.action.flow.rows.front().rate) - (3 * gb - 4 * ga)) < 1e-10);
    constexpr double epsilon = 0x1p-14;
    const auto plus = s.advance(s.advance(s.initial(0, epsilon)));
    const auto minus = s.advance(s.advance(s.initial(0, -epsilon)));
    const auto gamma = (total(plus->wake()->circulation().front().gamma) -
                        total(minus->wake()->circulation().front().gamma)) /
                       (2 * epsilon);
    CAPTURE(gamma, gb);
    REQUIRE(std::abs(gamma - gb) < 1e-4);
    auto compare = [&](const PgValues& tangent, const PgValues& high, const PgValues& low) {
        Q error = 0, scale = 0;
        for (std::size_t i = 0; i < tangent.size(); ++i)
            for (unsigned j = 0; j < 3; ++j) {
                const Q v = (high[i][j] - low[i][j]) / (2 * Q(epsilon));
                error = std::max(error, Q(abs(tangent[i][j] - v)));
                scale = std::max(scale, Q(abs(v)));
            }
        CAPTURE(error.convert_to<double>(), scale.convert_to<double>());
        REQUIRE(error < scale / 1000);
    };
    compare(b.next.current.position, plus->current().position, minus->current().position);
    compare(b.next.current.velocity, plus->current().velocity, minus->current().velocity);
}
TEST_CASE("A step tangent refuses stale or incomplete parents and unbalanced endpoints",
          "[J1-D05][N4-08]") {
    TestStep s(flow::Transport::Prescribed);
    const auto parent = s.initial();
    auto d = s.zero(parent);
    auto prediction = take(j1::predict_transient(s.t.model, s.forcing(parent), s.controls));
    auto& t = s.t;
    j1::TransientInput x{parent,
                         prediction.key,
                         Q(1, 2),
                         {{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}},
                         prediction.positions,
                         t.wind,
                         {}};
    auto reject = [&](Code reason, std::stop_token stop = {}) {
        auto r = j1::apply_step_linearization(t.model, x, d, s.controls.solve, stop);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == reason);
        REQUIRE(parent->wake()->epoch().value == 0);
    };
    std::stop_source source;
    source.request_stop();
    reject(Code::Cancelled, source.get_token());
    const auto key = x.key;
    x.key.trial = 0;
    reject(Code::StaleGeneration);
    x.key = key;
    auto& bytes = s.controls.solve.endpoint.plate.integration.bytes;
    const auto original = bytes;
    bytes = 1;
    reject(Code::ResourceExceeded);
    bytes = original;
    d.owner = t.parent;
    reject(Code::StaleGeneration);
    d.owner = parent;
    d.initial.clear();
    reject(Code::InvalidInput);
    d = s.zero(parent);
    d.circulation.front().face.value = 8;
    reject(Code::StaleGeneration);
    d = s.zero(parent);
    prediction.positions.front().position[1].hi -= .125;
    reject(Code::NonlinearUnconverged);
}
// This reference uses only primal circulation, velocity and load values.
// The old position of the surviving particle occurs only in its BDF2 row.
// Add that term here without editing the sealed parent or consuming any
// direction, correction or prediction from the tangent solve.
struct NonlinearResponse {
    Q position, velocity;
};
// A flat, unloaded plate supplies only an iteration matrix. Never use the
// coupled tangent or its preconditioner to predict the perturbed endpoint.
using FlatPlate = Eigen::LDLT<Eigen::MatrixXd>;
FlatPlate predictor(const Trial& t, const j1::TransientControls& c) {
    const auto& plate_limits = c.endpoint.plate;
    const auto plate = take(shell::PlateStiffness::prepare(t.model.plate.trial, 192, plate_limits));
    const auto k = take(plate.assemble({t.id, t.r}, plate_limits.integration));
    REQUIRE(k.order == 216);
    Eigen::MatrixXd matrix(k.order, k.order);
    for (unsigned j = 0; j < k.order; ++j)
        for (unsigned i = 0; i <= j; ++i) {
            const Q value = k.scale * k.tangent.at(j * (j + 1) / 2 + i);
            matrix(i, j) = matrix(j, i) = value.convert_to<double>();
        }
    FlatPlate factor(matrix);
    REQUIRE(factor.info() == Eigen::Success);
    return factor;
}
NonlinearResponse perturbed_step(const Trial& t, const j1::TransientInput& x,
                                 const j1::TransientControls& c, const FlatPlate& flat,
                                 const Q& increment) {
    const auto& model = t.model;
    const auto& e = c.endpoint;
    const auto& trial = model.plate.trial;
    const auto& chart = trial.chart;
    auto grid = model.grid;
    grid.key = x.key;
    const auto& parent = *x.parent;
    const auto& h = model.plate.step;
    std::vector<flow::MaterialPosition> positions(x.positions.begin(), x.positions.end());
    REQUIRE(positions.size() == 4);
    REQUIRE(positions[0].id == parent.wake()->rows()[2].id);
    const Q tolerance(1, 1000000000000000LL);
    Q gap{};
    auto r = parent.current().position;
    auto u = t.u;
    for (unsigned outer = 0; outer < 5; ++outer, ++grid.key.trial) {
        const auto q = take(chart.position({t.id, r}, e.plate.chart));
        const auto v = take(chart.tangent({t.id, u}, e.plate.chart));
        const auto motion = take(j1::moving_wing(trial.patch, grid, {grid.key, q, v, {1}},
                                                 {grid.key, t.zero, t.zero, {1}}, e.mapping));
        const auto& map = motion.value;
        for (unsigned i = 0;; ++i) {
            REQUIRE(i < 16);
            const auto air = take(flow::solve_unsteady({parent.wake(),
                                                        map.contact,
                                                        map.kinematics,
                                                        map.stations,
                                                        positions,
                                                        {},
                                                        {3},
                                                        model.growth.id,
                                                        model.growth.input_revision,
                                                        x.wind,
                                                        x.origin,
                                                        model.air_density,
                                                        flow::FixedAge{2}},
                                                       e.flow));
            const auto rows = air.candidate->rows();
            REQUIRE(rows.size() == positions.size());
            Q peak{};
            for (std::size_t j = 0; j < rows.size(); ++j) {
                const auto& row = rows[j];
                const bool bdf = j < 2;
                REQUIRE(row.id == positions[j].id);
                REQUIRE(row.stencil == (bdf ? flow::Stencil::Bdf2 : flow::Stencil::Birth));
                for (unsigned k = 0; k < 3; ++k) {
                    auto [residual, radius] = j1::grid::read(row.residual[k]);
                    if (!j && !k)
                        residual += increment / (2 * h);
                    const Q bound = abs(residual) + radius;
                    peak = std::max(peak, bound);
                    const auto value = row.position[k];
                    const Q correction = bdf ? Q(2 * h * residual / 3) : residual;
                    positions[j].position[k] =
                        j1::grid::pack(Q(value.hi) + Q(value.lo) - correction, gap, width);
                }
            }
            if (peak > tolerance)
                continue;
            REQUIRE_FALSE(air.candidate->transport_converged());
            REQUIRE(peak <= tolerance);
            // Accept only if every original reduced force and kinematic equation
            // still passes after reassembling the nonlinear pressure and inertia.
            const auto loads = take(j1::plate_forces(motion, air, e.mapping.actions));
            const std::stop_token stop;
            chart_detail::Work work{e.plate.integration, stop};
            const auto assembled = j1::force_detail::assemble(chart, x.structure.load, loads,
                                                              e.value, work, 0, &e.plate.chart);
            const auto plate = take(shell::plate_bdf2(
                model.plate, x.time, {{t.id, r}, {t.id, u}, {t.id, assembled.total}},
                {{t.id, t.u}, {t.id, t.u}, {t.id, t.zero}}, {parent.current(), parent.earlier()},
                {}, e.plate, stop, e.projection));
            const auto reduced =
                j1::force_detail::assemble(chart, x.structure.load, loads, e.value, work,
                                           plate.internal_width, &e.plate.chart);
            REQUIRE(plate.value.kinematic == t.u);
            Q force{};
            const auto& f = plate.value.balance.dual.free_force;
            for (std::size_t j = 0; j < f.size(); ++j)
                for (unsigned k = 0; k < 3; ++k) {
                    const Q bound = abs(f[j][k]) + reduced.width.at(j)[k];
                    force = std::max(force, bound);
                }
            if (force <= Q(c.force_tolerance)) {
                REQUIRE(outer > 0);
                REQUIRE(force.convert_to<double>() <= c.force_tolerance);
                const auto point = rows[0].position[0];
                return {Q(point.hi) + Q(point.lo), j1::grid::read(rows[0].velocity[0]).first};
            }
            Eigen::VectorXd rhs(216);
            for (unsigned j = 0; j < 216; ++j)
                rhs[j] = -f.at(j / 3)[j % 3].convert_to<double>();
            const Eigen::VectorXd correction = flat.solve(rhs);
            REQUIRE(correction.allFinite());
            for (unsigned j = 0; j < 216; ++j) {
                auto& value = r.at(j / 3)[j % 3];
                value += Q(correction[j]);
                u.at(j / 3)[j % 3] =
                    3 * (value - parent.current().position.at(j / 3)[j % 3]) / (2 * h);
            }
            break;
        }
    }
    FAIL("Nonlinear fixed-age reference did not converge");
}
template <class F>
void loaded_window(F run) {
    TestStep s(flow::Transport::Free);
    auto& t = s.t;
    auto& model = t.model;
    auto& c = s.controls.solve;
    auto& e = c.endpoint;
    model.plate.trial.material.young = 10000000;
    model.growth.radius = {.75, 0};
    t.wind = xyz(0, -2, .025);
    const j1::NewtonLimits cfg{{limits, e.flow.growth.scatter, 20, 1e-12},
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
    const j1::Conditions a{model.grid.key,      1,    1, model.plate.step, {0, -2, 0}, t.wind, {},
                           model.growth.radius, 1.25, 2};
    const auto& trial = model.plate.trial;
    const PgChartInput seed{t.id, t.r};
    const auto flat = take(j1::evaluate(trial, seed, a, limits));
    const auto points = flat.wing.geometry->topology().input().points;
    REQUIRE(points.size() == 8);
    std::vector<j1::AgePoint> tail;
    for (const auto& p : points.last(4))
        tail.push_back({p.id, p.current});
    const Q tol(1, 1000000000000LL);
    const auto eq =
        take(j1::solve_free(trial, seed, a, tail, {{2, 2, 2}, {tol, tol, tol}, {1, 1, 1}}, cfg));
    const auto gamma = eq.branch.solution.wing.rows.front().circulation;
    REQUIRE(std::abs(gamma) > 1e-4);
    REQUIRE(std::abs(center(eq.branch.solution.wing.force[2])) > 1e-4);
    model.grid.key.trial = eq.branch.conditions.key.trial + 1;
    e.plate.chart.integer_bits = 131072;
    e.plate.integration.integer_bits = 131072;
    e.plate.integration.bytes = 24ULL << 30;
    e.projection = e.plate.integration;
    e.flow.growth.material_points = 4;
    auto make = [&](std::stop_token stop = {}) {
        return j1::steady_free_parent(model, eq, cfg, e, stop);
    };
    std::stop_source cancelled;
    cancelled.request_stop();
    REQUIRE_FALSE(make(cancelled.get_token()));
    --e.flow.growth.material_points;
    REQUIRE_FALSE(make());
    ++e.flow.growth.material_points;
    model.growth.transport = flow::Transport::Prescribed;
    REQUIRE_FALSE(make());
    model.growth.transport = flow::Transport::Free;
    const auto parent = take(make());
    const auto& w = *parent->wake();
    REQUIRE(w.transport_converged());
    REQUIRE(w.epoch().value == 2);
    REQUIRE(w.rows().size() == 4);
    REQUIRE(w.rows()[0].stencil == flow::Stencil::Bdf2);
    REQUIRE(w.rows()[2].stencil == flow::Stencil::Birth);
    REQUIRE(w.rows()[0].previous);
    REQUIRE(w.rows()[0].parent[1].hi == eq.wake[0].current[1].hi);
    REQUIRE((*w.rows()[0].previous)[1].hi == w.front()[0].position[1].hi);
    const auto fixed = w.circulation().front().gamma.hi;
    REQUIRE(std::abs(fixed - gamma) < 1e-12);
    REQUIRE(w.prior_circulation().front().gamma.hi == fixed);
    const auto saved = flow::save_wake_history(w, {1}, {1ULL << 20, e.flow.growth});
    REQUIRE_FALSE(saved);
    REQUIRE(saved.error().code == Code::CheckpointIncompatible);
    REQUIRE_FALSE(w.trial({}, {}, e.flow.growth));
    std::vector<flow::MaterialPosition> positions;
    for (const auto& row : w.rows()) {
        auto id = row.id;
        ++id.epoch.value;
        positions.push_back({id, row.position});
    }
    auto key = parent->grid().key;
    ++key.trial;
    j1::TransientInput x{parent,
                         key,
                         parent->current().time + model.plate.step,
                         {{t.id, eq.branch.free}, {t.id, t.u}, {t.id, t.zero}},
                         positions,
                         t.wind,
                         {}};
    run(t, model, parent, x, c, a, e);
}
// Reconstruct signed differences at the four vertices and one station
// independently from the packed value and direction. The linear map is
// fixed. Its velocity must be replayed with the actual packed coefficients.
struct SampleGaps {
    PgTriple location{}, speed{}, chord{}, span{};
};
std::vector<SampleGaps> sample_gaps(const j1::grid::Mesh& mesh, const j1::MovingWing& motion,
                                    const PgValues& q, const PgValues& v, bool delta) {
    const auto jac = motion.value.kinematics->motion();
    const auto points = motion.value.contact->topology().input().points;
    const auto& widths = delta ? motion.direction_error : motion.value.error;
    const auto& stations = delta ? motion.stations : motion.value.stations;
    std::vector<SampleGaps> result;
    auto scalar = [](W a) -> Q { return Q(a.hi) + Q(a.lo); };
    auto real = [](const PgRadical& a) -> Q { return a.a + a.b; };
    REQUIRE(points.size() == 4);
    REQUIRE(stations.size() == 1);
    REQUIRE(mesh.sites.size() == 5);
    for (std::size_t i = 0; i < mesh.sites.size(); ++i) {
        const auto& site = mesh.sites[i];
        const auto& geo = mesh.rows.geometry.at(i);
        const bool vertex = site.kind == uvlas::coupled::transfer::Kind::Vertex;
        REQUIRE(geo.g == 1);
        SampleGaps gap;
        for (std::size_t j = 0; j < q.size(); ++j) {
            const auto& s = mesh.rows.shapes.at(i * q.size() + j);
            const Q w = real(s.value);
            Q dc{}, ds{};
            if (!vertex) {
                for (unsigned k = 0; k < 3; ++k) {
                    dc -= real(s.gradient[k]) * real(geo.jacobian[k][1]);
                    ds += real(s.gradient[k]) * real(geo.jacobian[k][0]);
                }
            }
            for (unsigned k = 0; k < 3; ++k) {
                gap.location[k] += w * q[j][k];
                gap.speed[k] += w * v[j][k];
                gap.chord[k] += dc * q[j][k];
                gap.span[k] += ds * q[j][k];
            }
        }
        const auto n = static_cast<std::size_t>(site.id);
        if (vertex) {
            REQUIRE(n < points.size());
            REQUIRE(points[n].id.value == site.id);
            REQUIRE(motion.bound.at(n).point == points[n].id);
        } else {
            REQUIRE(stations.front().face.value == site.id);
        }
        for (unsigned k = 0; k < 3; ++k) {
            if (vertex) {
                gap.location[k] -=
                    scalar(delta ? motion.bound.at(n).location[k] : points[n].current[k]);
                const auto row = 3 * n + k;
                for (auto j = jac.offsets[row]; j < jac.offsets[row + 1]; ++j) {
                    const auto& term = jac.jacobian[static_cast<std::size_t>(j)];
                    const auto column = term.column.value;
                    const auto velocity =
                        delta ? motion.dofs.at(column).velocity : jac.dofs[column].velocity;
                    gap.speed[k] -= scalar(term.coefficient) * scalar(velocity);
                }
            } else {
                const auto& st = stations.front();
                gap.location[k] -= scalar(st.location[k]);
                gap.speed[k] -= scalar(st.surface_velocity[k]);
                gap.chord[k] -= scalar(st.chord_tangent[k]);
                gap.span[k] -= scalar(st.span_tangent[k]);
            }
            REQUIRE(abs(gap.location[k]) <= widths.metres);
            REQUIRE(abs(gap.speed[k]) <= widths.speed);
            REQUIRE(abs(gap.chord[k]) <= widths.tangent);
            REQUIRE(abs(gap.span[k]) <= widths.tangent);
        }
        result.push_back(std::move(gap));
    }
    return result;
}
// Assemble uncondensed columns with the same two-word aerodynamic inputs
// used by the production tangent. Local widths below are conditional on
// those inputs. They do not certify the preceding map or a solved history.
struct OriginalColumn {
    std::vector<std::pair<Q, Q>> rows;
    uvlas::coupled::transfer::Widths base, direction;
    std::uint64_t steps;
    std::vector<SampleGaps> base_sites{}, direction_sites{};
};
OriginalColumn original_column(const Trial& t, const j1::TransientInput& x,
                               const j1::TransientLimits& e, shell::Bdf2Point& point,
                               unsigned column, double low = 0) {
    REQUIRE(column < 229);
    const W gamma{column == 216 ? 1. : 0., low};
    const auto& model = t.model;
    const auto& trial = model.plate.trial;
    const auto& chart = trial.chart;
    auto grid = model.grid;
    grid.key = x.key;
    auto dr = t.u, du = t.u;
    if (column < 216) {
        dr.at(column / 3)[column % 3] = 1;
        du.at(column / 3)[column % 3] = 3 / (2 * model.plate.step);
    }
    const auto q = take(chart.position(x.structure.position, e.plate.chart));
    const auto v = take(chart.tangent(x.structure.velocity, e.plate.chart));
    const auto dq = take(chart.tangent({t.id, dr}, e.plate.chart));
    const auto dv = take(chart.tangent({t.id, du}, e.plate.chart));
    const auto motion = take(
        j1::moving_wing(trial.patch, grid, {x.key, q, v, {1}}, {x.key, dq, dv, {1}}, e.mapping));
    const auto& m = motion.value;
    const auto& parent = *x.parent;
    std::vector<flow::MaterialPosition> d;
    for (const auto& p : x.positions)
        d.push_back({p.id, {}});
    if (column > 216)
        d.at((column - 217) / 3).position[(column - 217) % 3].hi = 1;
    const std::array given{
        flow::CirculationVariation{parent.wake()->circulation().front().face, gamma}};
    const flow::UnsteadyDirection direction{parent.wake(),
                                            m.kinematics,
                                            flow::FixedHistory{},
                                            motion.bound,
                                            motion.dofs,
                                            {},
                                            motion.stations,
                                            d,
                                            {},
                                            {},
                                            {},
                                            {},
                                            {},
                                            std::span<const flow::CirculationVariation>{given}};
    const auto air = take(flow::linearize_unsteady({parent.wake(),
                                                    m.contact,
                                                    m.kinematics,
                                                    m.stations,
                                                    x.positions,
                                                    {},
                                                    {3},
                                                    model.growth.id,
                                                    model.growth.input_revision,
                                                    x.wind,
                                                    x.origin,
                                                    model.air_density,
                                                    flow::FixedAge{2}},
                                                   direction, e.flow, e.tangent_residual_scale));
    const auto loads = take(j1::plate_forces(motion, air, e.mapping.actions));
    const std::stop_token stop;
    chart_detail::Work work{e.plate.integration, stop};
    const auto f = j1::force_detail::assemble(chart, x.structure.load, loads.value, e.value, work,
                                              0, &e.plate.chart);
    const auto df = j1::force_detail::assemble(chart, {t.id, t.zero}, loads.derivative,
                                               e.derivative, work, 0, &e.plate.chart);
    const auto state = take(shell::plate_bdf2(
        model.plate, x.time, {x.structure.position, x.structure.velocity, {t.id, f.total}},
        {{t.id, dr}, {t.id, du}, {t.id, df.total}}, {parent.current(), parent.earlier()}, {},
        e.plate, stop, e.projection, &point));
    const auto radius =
        j1::force_detail::assemble(chart, {t.id, t.zero}, loads.derivative, e.derivative, work,
                                   state.derivative_width, &e.plate.chart);
    REQUIRE(state.derivative.kinematic == t.u);
    OriginalColumn result{{}, m.error, motion.direction_error, air.value.usage.steps};
    const auto& force = state.derivative.balance.dual.free_force;
    for (std::size_t i = 0; i < force.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            result.rows.emplace_back(force[i][k], radius.width.at(i)[k]);
    REQUIRE(air.rows.size() == 1);
    result.rows.push_back(j1::grid::read(air.rows.front().equation.residual));
    for (const auto& r : air.transport)
        for (const auto& eq : r.residual)
            result.rows.push_back(j1::grid::read(eq));
    REQUIRE(result.rows.size() == 229);
    REQUIRE(result.steps > 0);
    REQUIRE(result.base.metres > 0);
    REQUIRE(result.base.tangent > 0);
    REQUIRE(result.base.coefficient > 0);
    j1::grid::Work mesh_work{e.mapping.actions, stop};
    const auto mesh = j1::grid::build(trial.patch, grid, 0, e.mapping, mesh_work);
    result.base_sites = sample_gaps(mesh, motion, q, v, false);
    result.direction_sites = sample_gaps(mesh, motion, dq, dv, true);
    if (column == 2) {
        REQUIRE(result.direction.metres > 0);
        REQUIRE(result.direction.speed > 0);
        REQUIRE(result.direction.tangent > 0);
        const auto& station = m.stations.front();
        auto scalar = [](W word) -> Q { return Q(word.hi) + Q(word.lo); };
        const Q gap = abs(result.direction_sites.at(4).speed[2]);
        REQUIRE(gap <= result.direction.speed);
        PgTriple area{};
        for (unsigned k = 0; k < 3; ++k) {
            const auto i = (k + 1) % 3, j = (k + 2) % 3;
            area[k] = scalar(station.chord_tangent[i]) * scalar(station.span_tangent[j]) -
                      scalar(station.chord_tangent[j]) * scalar(station.span_tangent[i]);
        }
        const Q norm2 = area[0] * area[0] + area[1] * area[1] + area[2] * area[2];
        REQUIRE(norm2 > 0);
        const Q projected2 = gap * gap * area[2] * area[2];
        const Q conditional = result.rows[216].second;
        // A nonzero contribution below the local width still needs to
        // be added. The aggregate speed bound, if assigned to this
        // component, admits a change beyond the entire local interval.
        REQUIRE(projected2 > 0);
        REQUIRE(projected2 < conditional * conditional * norm2);
        const auto& speed_bound = result.direction.speed;
        REQUIRE(speed_bound * speed_bound * area[2] * area[2] >
                4 * conditional * conditional * norm2);
    }
    return result;
}
// Same equilibrium and history as the residual. Export only the values
// required to bound PG input conversion, keeping both words exactly.
void export_mapping(const Trial& t, const j1::TransientInput& x, const j1::TransientLimits& e,
                    const j1::HistoryProduct& product) {
    auto exact = [](W z) -> Q { return Q(z.hi) + Q(z.lo); };
    const auto& trial = t.model.plate.trial;
    const auto& chart = trial.chart;
    auto grid = t.model.grid;
    grid.key = x.key;
    const std::stop_token stop;
    j1::grid::Work work{e.mapping.actions, stop};
    const auto mesh = j1::grid::build(trial.patch, grid, 0, e.mapping, work);
    const auto& step = product.step;
    const auto& flow_state = step.action.flow.value;
    const auto& wake = *flow_state.candidate;
    const auto& top = wake.geometry()->topology();
    const auto& next = step.next;
    REQUIRE(next.current.position.size() == 72);
    REQUIRE(next.material.size() == 4);
    REQUIRE(step.parent_mapping_error.metres == 0);
    REQUIRE(exact(wake.model().radius) == Q(3, 4));
    REQUIRE(exact(wake.model().step) == Q(1, 2));
    REQUIRE(t.model.air_density == 1.25);
    REQUIRE(flow_state.rows.size() == 1);
    REQUIRE(wake.circulation().size() == 1);
    const auto gamma = exact(wake.circulation().front().gamma);
    REQUIRE(gamma == exact(x.parent->wake()->circulation().front().gamma));
    REQUIRE(gamma == exact(x.parent->wake()->prior_circulation().front().gamma));
    for (const auto& strength : wake.strengths()) {
        REQUIRE(abs(exact(strength.value.real)) <= abs(gamma));
        REQUIRE(exact(strength.value.imag) == 0);
    }
    std::cout << "map gamma " << gamma << " " << exact(next.circulation.at(0).delta) << " "
              << product.conversion << "\n";
    auto vector = [&](const Position& v) {
        for (auto z : v)
            std::cout << " " << exact(z);
    };
    std::cout << "map wind";
    vector(x.wind);
    std::cout << "\n";
    const auto& station = flow_state.rows.front().equation.station;
    std::cout << "map station";
    vector(station.location);
    vector(station.chord_tangent);
    vector(station.span_tangent);
    vector(station.surface_velocity);
    std::cout << "\n";
    for (const auto& p : top.input().points) {
        std::cout << "map point " << p.id.value;
        vector(p.current);
        std::cout << "\n";
    }
    for (const auto& f : top.facets()) {
        std::cout << "map triangle "
                  << (std::holds_alternative<uvlas::aero::Bound>(f.role) ? 1 : 0);
        for (auto id : f.vertices)
            std::cout << " " << id.value;
        std::cout << "\n";
    }
    for (const auto& edge : flow_state.edges)
        std::cout << "map edge " << edge.load.first.value << " " << edge.load.last.value << "\n";
    for (std::size_t j = 0; j < 4; ++j) {
        const auto& row = wake.rows()[j];
        REQUIRE(row.stencil == (j < 2 ? flow::Stencil::Bdf2 : flow::Stencil::Birth));
        std::cout << "map material " << row.vertex.value;
        vector(next.material[j].position);
        std::cout << "\n";
    }
    const auto& state = next.current;
    const auto dq = take(chart.tangent({t.id, state.position}, e.plate.chart));
    const auto q = take(chart.position(x.structure.position, e.plate.chart));
    const auto v = take(chart.tangent(x.structure.velocity, e.plate.chart));
    REQUIRE(v == t.zero);
    const auto motion = take(j1::moving_wing(trial.patch, grid, {x.key, q, v, {1}},
                                             {x.key, dq, state.velocity, {1}}, e.mapping));
    for (const auto& site : sample_gaps(mesh, motion, dq, state.velocity, true)) {
        std::cout << "map gap";
        for (const auto& field : {site.location, site.speed, site.chord, site.span})
            for (const auto& z : field)
                std::cout << " " << z;
        std::cout << "\n";
    }
    for (std::size_t k = 0; k < t.u.size(); ++k) {
        for (unsigned axis = 0; axis < 3; ++axis)
            REQUIRE(state.velocity.at(chart.data().free_columns.at(k))[axis] ==
                    3 * state.position[k][axis]);
        std::cout << "map free";
        for (const auto& z : state.position[k])
            std::cout << " " << z;
        std::cout << "\n";
        auto basis = t.u;
        basis[k] = {1, 1, 1};
        const auto col = take(chart.tangent({t.id, basis}, e.plate.chart));
        std::cout << "map shape";
        for (std::size_t i = 0; i < mesh.sites.size(); ++i) {
            const auto& geo = mesh.rows.geometry.at(i);
            const auto real = [](const PgRadical& a) -> Q { return a.a + a.b; };
            Q location{}, dc{}, ds{};
            for (std::size_t j = 0; j < col.size(); ++j) {
                REQUIRE(col[j][0] == col[j][1]);
                REQUIRE(col[j][0] == col[j][2]);
                const auto& shape = mesh.rows.shapes.at(i * col.size() + j);
                location += real(shape.value) * col[j][0];
                if (i == 4)
                    for (unsigned a = 0; a < 3; ++a) {
                        dc -= real(shape.gradient[a]) * real(geo.jacobian[a][1]) * col[j][0];
                        ds += real(shape.gradient[a]) * real(geo.jacobian[a][0]) * col[j][0];
                    }
            }
            std::cout << " " << location;
            if (i == 4)
                std::cout << " " << dc << " " << ds;
        }
        std::cout << "\n";
    }
}
// Extended diagnostic only. Redirect stdout to preserve exact rationals.
TEST_CASE("Uncondensed fixed-window matrix with per-site input errors",
          "[.g4-matrix][J1-D04][J1-D05][UW-D04]") {
    SECTION("residual") {
        loaded_window([](const Trial& t, const auto& model, const auto&, const auto& x,
                         const auto& c, const auto&, const auto& e) {
            std::vector<W> values(892);
            values[881].hi = 0x1p-9;
            const auto product = take(j1::apply_history_vector(model, x, {2}, values, width, c));
            export_mapping(t, x, e, product);
            const auto rows = take(j1::history_residuals(model, product.step, e.plate.integration));
            REQUIRE(rows.size() == 445);
            for (const auto& row : rows) {
                if (row.equation != j1::HistoryEquation::KinematicSpeed)
                    std::cout << "residual " << row.output << " " << row.center << " " << row.radius
                              << "\n";
            }
            REQUIRE(std::cout.good());
        });
    }
    for (unsigned part = 0; part < 5; ++part) {
        DYNAMIC_SECTION("matrix-" << part) {
            loaded_window([part](const Trial& t, const auto&, const auto&, const auto& x,
                                 const auto&, const auto&, const auto& e) {
                shell::Bdf2Point point;
                for (unsigned j = part; j < 229; j += 5) {
                    const auto col = original_column(t, x, e, point, j);
                    REQUIRE(col.rows.size() == 229);
                    std::cout << "column " << j << " " << col.steps << "\n";
                    for (const auto& [c, w] : col.rows) {
                        REQUIRE(w >= 0);
                        std::cout << "entry " << j << " " << c << " " << w << "\n";
                    }
                    for (const auto* sites : {&col.base_sites, &col.direction_sites}) {
                        for (const auto& site : *sites) {
                            std::cout << "site " << j;
                            for (const auto& field :
                                 {site.location, site.speed, site.chord, site.span})
                                for (const auto& value : field)
                                    std::cout << " " << value;
                            std::cout << "\n";
                        }
                    }
                    std::cout.flush();
                    REQUIRE(std::cout.good());
                }
            });
        }
    }
}
TEST_CASE("Original fixed-window columns reproduce the condensed tangent at packed inputs",
          "[J1-D04][J1-D05][UW-D04]") {
    loaded_window([](const Trial& t, const auto& model, const auto& parent, const auto& x,
                     const auto&, const auto&, const auto& e) {
        shell::Bdf2Point point;
        const auto p = original_column(t, x, e, point, 2);
        const auto g = original_column(t, x, e, point, 216);
        const auto z = original_column(t, x, e, point, 219);
        REQUIRE(abs(p.rows[216].first) > p.rows[216].second);
        REQUIRE(abs(g.rows[216].first) > g.rows[216].second);
        REQUIRE(abs(z.rows[216].first) > z.rows[216].second);
        // A low-order circulation term must change the uncondensed
        // normal equation even when binary64 rounds it away.
        constexpr double low = 0x1p-60;
        const auto both = original_column(t, x, e, point, 216, low);
        const auto& [cg0, wg0] = g.rows[216];
        const auto& [cg1, wg1] = both.rows[216];
        REQUIRE(abs(cg1 - cg0) > wg1 + wg0);
        REQUIRE(abs(cg1 - (1 + Q(low)) * cg0) <= wg1 + (1 + Q(low)) * wg0);
        auto dr = t.u, du = t.u;
        dr.front()[2] = 1;
        du.front()[2] = 3 / (2 * model.plate.step);
        std::vector<flow::MaterialPosition> d;
        for (const auto& pos : x.positions)
            d.push_back({pos.id, {}});
        d.front().position[2].hi = 1;
        const j1::TransientDirection dx{parent, x.key, {{t.id, dr}, {t.id, du}, {t.id, t.zero}},
                                        d,      {},    {}};
        const auto a =
            take(j1::transient_action(model, x, dx, e, {}, nullptr, nullptr, flow::FixedAge{2}));
        const auto& eq = a.flow.rows.front().equation;
        const Q dg = Q(eq.circulation.hi) + Q(eq.circulation.lo);
        REQUIRE(dg != 0);
        std::size_t index{};
        auto compare = [&](const Q& value, const Q& radius) {
            CAPTURE(index);
            const auto& [cp, wp] = p.rows.at(index);
            const auto& [cg, wg] = g.rows.at(index);
            const auto& [cz, wz] = z.rows.at(index++);
            REQUIRE(wp >= 0);
            REQUIRE(wg >= 0);
            REQUIRE(wz >= 0);
            const Q allowed = wp + abs(dg) * wg + wz + radius;
            REQUIRE(abs(cp + cg * dg + cz - value) <= allowed);
            if (index == 217)
                REQUIRE(abs(cp + cz - value) > allowed);
        };
        const auto& force = a.structure.derivative.balance.dual.free_force;
        for (std::size_t i = 0; i < force.size(); ++i)
            for (unsigned k = 0; k < 3; ++k)
                compare(force[i][k], a.derivative_width.at(i)[k]);
        auto check = [&](const auto& r) {
            const auto [c, w] = j1::grid::read(r);
            compare(c, w);
        };
        check(eq.residual);
        for (const auto& r : a.flow.transport)
            for (const auto& v : r.residual)
                check(v);
        REQUIRE(index == 229);
    });
}
TEST_CASE("First real Arnoldi cycle rejects incomplete coverage at the loaded equilibrium",
          "[.][J1-D04][J1-D05][N4-07]") {
    loaded_window([](const auto& t, const auto& model, const auto& parent, const auto& x,
                     const auto& c, const auto&, const auto&) {
        namespace num = uvlas::numeric;
        const auto n = take(j1::history_dimension(model, parent));
        const auto material = 12 * t.r.size() + 2;
        const auto source = material + 15;
        std::vector<double> direction(n), diagonal(n, 1);
        direction[source] = 0x1p-7;
        diagonal[source] = .25;
        diagonal[material] = 2;
        const j1::HistoryScaling policy{diagonal, 3, width, width, width, cap};
        const num::EigenStamp stamp{x.key.model, x.key.trial, x.key.generation, 1, 2, 3, 4, 5};
        const j1::RitzHistory op({model, x, {2}, policy, c, stamp, nullptr}, 1e-12);
        const num::ArnoldiRequest request{stamp, 1, 3, 1, 1e-10, direction};
        num::ActionQuota quota{12, 0};
        auto found = num::largest_magnitude(op, request, {n, 2, 3, 1, 1 << 20, 1 << 22}, quota);
        CAPTURE(n, quota.used);
        REQUIRE_FALSE(found);
        const auto& d = found.error();
        CAPTURE(d.cause.operation.data(), static_cast<int>(d.cause.code), d.diagnostics.actions);
        REQUIRE(d.cause.code == Code::EigenCoverageUnresolved);
        REQUIRE(d.diagnostics.converged == 0);
        REQUIRE(d.diagnostics.actions == quota.used);
        REQUIRE(quota.used == 6);
    });
}
TEST_CASE("Loaded Ritz pair is reapplied to the full physical J1 history",
          "[.][J1-D04][J1-D05][N4-07]") {
    loaded_window([](const auto& t, const auto& model, const auto& parent, const auto& x,
                     const auto& c, const auto&, const auto&) {
        namespace num = uvlas::numeric;
        const auto n = take(j1::history_dimension(model, parent));
        const auto material = 12 * t.r.size() + 2;
        const auto source = material + 15;
        std::vector<double> direction(n), diagonal(n, 1);
        direction[source] = 0x1p-7;
        diagonal[source] = .25;
        diagonal[material] = 2;
        const j1::HistoryScaling policy{diagonal, 3, width, width, width, cap};
        const num::EigenStamp stamp{x.key.model, x.key.trial, x.key.generation, 1, 2, 3, 4, 5};
        const j1::RitzHistory op({model, x, {2}, policy, c, stamp, nullptr}, 1e-12);
        const num::ArnoldiRequest request{stamp, 1, 8, 6, 1e-10, direction};
        num::ActionQuota quota{64, 0};
        const auto found =
            num::largest_magnitude(op, request, {n, 2, 8, 6, 1 << 20, 1 << 22}, quota);
        CAPTURE(n, quota.used);
        REQUIRE(found.has_value());
        REQUIRE(found->candidates.size() == 2);
        const auto& a = found->candidates.front();
        const auto& b = found->candidates.back();
        REQUIRE(a.value.imag() != 0);
        REQUIRE(b.value == std::conj(a.value));
        REQUIRE(a.added_conjugate != b.added_conjugate);
        REQUIRE(a.vector.size() == n);
        REQUIRE(b.vector.size() == n);
        std::vector<W> real(n), imag(n);
        for (std::size_t i = 0; i < n; ++i) {
            REQUIRE(b.vector[i] == std::conj(a.vector[i]));
            real[i] = take(num::two_product(diagonal[i], a.vector[i].real()));
            imag[i] = take(num::two_product(diagonal[i], a.vector[i].imag()));
        }
        // P is real. One independent physical action per column checks both conjugates.
        j1::FixedAgeWorkspace fresh;
        const auto yr =
            take(j1::apply_history_vector(model, x, {2}, real, width, c, {}, nullptr, &fresh));
        const auto yi =
            take(j1::apply_history_vector(model, x, {2}, imag, width, c, {}, nullptr, &fresh));
        REQUIRE(yr.values.size() == n);
        REQUIRE(yi.values.size() == n);
        const auto unpack = [](W v) -> Q { return Q(v.hi) + Q(v.lo); };
        const Q u(a.value.real()), v(a.value.imag());
        Q peak = 0, scale = 0;
        std::size_t row = 0;
        for (std::size_t i = 0; i < n; ++i) {
            const Q r(a.vector[i].real()), s(a.vector[i].imag()), d = Q(diagonal[i]) * 3;
            const Q dr = unpack(yr.values[i]) / d - (u * r - v * s);
            const Q di = unpack(yi.values[i]) / d - (v * r + u * s);
            const Q square = dr * dr + di * di;
            if (square > peak) {
                peak = square;
                row = i;
            }
            const Q magnitude = r * r + s * s;
            if (magnitude > scale)
                scale = magnitude;
        }
        REQUIRE(scale > 0);
        const Q ratio = peak / scale;
        const double residual = std::sqrt(ratio.convert_to<double>());
        std::ostringstream report;
        report << std::setprecision(17) << "mu=" << a.value << " lambda=" << 3.0 * a.value
               << " row=" << row << " residual=" << residual;
        CAPTURE(report.str(), found->diagnostics.backend_iterations.value_or(0));
        // Observed residual only. This does not bound the physical action error.
        REQUIRE(std::isfinite(residual));
        REQUIRE(ratio <= Q(request.tolerance) * Q(request.tolerance));
    });
}
void check_history_bounds(const j1::HistoryProduct& product, std::size_t columns) {
    const std::size_t current = 6 * columns;
    const auto material = 2 * current + 2;
    const auto& errors = product.component_error;
    REQUIRE(errors.size() == material + 26);
    REQUIRE(errors.size() == product.values.size());
    std::size_t shifts{}, births{}, unresolved{};
    for (std::size_t i = 0; i < errors.size(); ++i) {
        CAPTURE(i);
        const bool old_position = i >= material && i < material + 24 && (i - material) % 6 >= 3;
        if (old_position && i >= material + 12) {
            ++births;
            REQUIRE(errors[i].has_value());
            const auto& gap = product.step.parent_mapping_error.metres;
            REQUIRE(Q(*errors[i]) >= gap);
            if (*errors[i] > 0)
                REQUIRE(Q(std::nextafter(*errors[i], 0.)) < gap);
        } else if ((i >= current && i < 2 * current) || i == material - 1 || old_position ||
                   i >= material + 24) {
            ++shifts;
            REQUIRE(errors[i] == 0.);
        } else {
            ++unresolved;
            REQUIRE_FALSE(errors[i].has_value());
        }
    }
    REQUIRE(shifts == current + 9);
    REQUIRE(births == 6);
    REQUIRE(unresolved == current + 13);
    const auto qualified = product.require_complete();
    REQUIRE_FALSE(qualified);
    REQUIRE(qualified.error().code == Code::PrecisionUnresolved);
}
void check_history_equations(const j1::HistoryProduct& product, const j1::TransientModel& model,
                             const j1::TransientControls& c) {
    using Kind = j1::HistoryEquation;
    const auto& step = product.step;
    const auto& a = step.action;
    auto row_cap = c.endpoint.plate.integration;
    row_cap.rows = 445;
    const auto rows = take(j1::history_residuals(model, step, row_cap));
    REQUIRE(rows.size() == 445);
    const auto& free = model.plate.trial.chart.data().free_columns;
    REQUIRE(free.size() == 72);
    const auto& balance = a.structure.derivative.balance;
    const auto& g = c.endpoint.flow.growth;
    Q scaled{};
    const auto score = [&](const j1::HistoryResidual& row, double scale) {
        scaled = std::max(scaled, Q((abs(row.center) + row.radius) / Q(scale)));
    };
    // Compare with the original two words and signed exponents, without
    // first adding in binary64 or using the implementation's decoder.
    const auto enclosure = [](const j1::HistoryResidual& row, const P1Enclosure& e) {
        Q unit = 1;
        for (int i = 0; i < e.exponent; ++i)
            unit *= 2;
        for (int i = 0; i > e.exponent; --i)
            unit /= 2;
        REQUIRE(row.center == unit * (Q(e.center.hi) + Q(e.center.lo)));
        REQUIRE(row.radius == unit * Q(e.radius));
    };
    for (std::size_t i = 0; i < rows.size(); ++i) {
        CAPTURE(i);
        const auto& r = rows[i];
        REQUIRE_FALSE(product.component_error.at(r.output).has_value());
        if (i < 216) {
            REQUIRE(r.equation == Kind::BalanceN);
            REQUIRE(r.output == i);
            const auto col = free[i / 3];
            REQUIRE(r.center == balance.original[col][i % 3] - balance.support[col][i % 3]);
            REQUIRE(r.radius == a.derivative_width[i / 3][i % 3]);
            score(r, c.force_tolerance);
        } else if (i < 432) {
            REQUIRE(r.output == i);
            REQUIRE(r.equation == Kind::KinematicSpeed);
            REQUIRE(r.center == 0);
            REQUIRE(r.radius == 0);
        } else if (i == 432) {
            REQUIRE(r.output == 864);
            REQUIRE(r.equation == Kind::NormalSpeed);
            enclosure(r, a.flow.rows.front().equation.residual);
            REQUIRE(abs(r.center) + r.radius <= Q(1e-11) * Q(c.endpoint.tangent_residual_scale));
        } else {
            const auto point = (i - 433) / 3, axis = (i - 433) % 3;
            REQUIRE(r.output == 866 + 6 * point + axis);
            REQUIRE(r.equation == (point < 2 ? Kind::Bdf2Speed : Kind::BirthDistance));
            enclosure(r, a.flow.transport[point].residual[axis]);
            score(r, point < 2 ? g.history_tolerance : g.birth_tolerance);
        }
    }
    REQUIRE(scaled == step.maximum_scaled);
    REQUIRE_FALSE(product.require_complete());
    const auto reject = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    for (const auto limit : {&PgTraceLimits::rows, &PgTraceLimits::integer_bits,
                             &PgTraceLimits::actions, &PgTraceLimits::bytes}) {
        auto small = row_cap;
        small.*limit = limit == &PgTraceLimits::rows ? 444 : 1;
        reject(j1::history_residuals(model, step, small), Code::ResourceExceeded);
    }
    std::stop_source cancel;
    cancel.request_stop();
    reject(j1::history_residuals(model, step, row_cap, cancel.get_token()), Code::Cancelled);
    auto altered = step;
    auto& equation = altered.action.flow.rows.front().equation;
    ++equation.face.value;
    reject(j1::history_residuals(model, altered, row_cap), Code::StaleGeneration);
    --equation.face.value;
    auto& transport = altered.action.flow.transport;
    std::swap(transport[0], transport[1]);
    reject(j1::history_residuals(model, altered, row_cap), Code::StaleGeneration);
    std::swap(transport[0], transport[1]);
    equation.residual = {{1., 0x1p-80}, 0x1p-88, -12};
    const auto mutated = take(j1::history_residuals(model, altered, row_cap));
    enclosure(mutated[432], equation.residual);
    equation.residual.radius = -1;
    reject(j1::history_residuals(model, altered, row_cap), Code::PrecisionUnresolved);
}
TEST_CASE("A loaded free age equilibrium holds its closed material window for one J1 step",
          "[J1-D04][J1-D05][UW-D04]") {
    loaded_window([](auto& t, const auto& model, const auto& parent, const auto& x, const auto& c,
                     const j1::Conditions& a, const auto& e) {
        // Perturb the previous position of the surviving material point.
        // At the new tail BDF2 contributes -1/3 times this increment plus
        // the response of the full induced velocity and structural solve.
        const auto material = 12 * t.r.size() + 2;
        std::vector<W> input(material + 4 * 6 + 2);
        REQUIRE(take(j1::history_dimension(model, parent)) == input.size());
        const Q epsilon(1, 512);
        const auto flat_plate = predictor(t, c);
        const auto plus = perturbed_step(t, x, c, flat_plate, epsilon / 512);
        const auto minus = perturbed_step(t, x, c, flat_plate, -epsilon / 512);
        const Q dx = (plus.position - minus.position) / (2 * epsilon);
        const Q dv = (plus.velocity - minus.velocity) / (2 * epsilon);
        REQUIRE(dx.convert_to<double>() < 0);
        REQUIRE(abs(dv).convert_to<double>() > 1e-12);
        // Use distinct scales on the surviving point and destination age.
        // Keep the source perturbation exactly 1/512 m in the BDF2 check.
        std::vector<double> diagonal(input.size(), 1);
        const auto source = material + 2 * 6 + 3;
        diagonal[source] = .25;
        diagonal[material] = 2;
        input[source].hi = 0x1p-7;
        const j1::HistoryScaling policy{diagonal, 3, width, width, width, cap};
        const auto mapped = take(j1::apply_scaled_history(model, x, {2}, input, policy, c));
        const auto& product = mapped.physical;
        REQUIRE(product.values.size() == 892);
        check_history_bounds(product, t.r.size());
        check_history_equations(product, model, c);
        REQUIRE(mapped.input_gap == 0);
        REQUIRE(mapped.output_gap <= width);
        REQUIRE(mapped.values.size() == input.size());
        const auto response = mapped.values[material];
        const auto native = product.values.at(material);
        REQUIRE(abs((Q(response.hi) + Q(response.lo)) * 6 - Q(native.hi) - Q(native.lo)) <=
                6 * width);
        // Compare in the scaled coordinate as well, using the original
        // physical error allowance transformed by the same diagonal.
        REQUIRE(abs(6 * (Q(response.hi) + Q(response.lo)) - dx) <= Q(1, 10000000000LL));
        uvlas::numeric::EigenStamp stamp{x.key.model, x.key.trial, x.key.generation, 1, 2, 3, 4, 5};
        const j1::HistoryView view{model, x, {2}, policy, c, stamp, nullptr};
        const j1::RitzHistory op(view, 1e-12);
        REQUIRE(op.order() == input.size());
        std::vector<double> direction(op.order()), candidate(op.order(), -9);
        direction[source] = input[source].hi;
        ++stamp.scales;
        const auto stale = op.apply(direction, candidate, {});
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
        --stamp.scales;
        std::stop_source cancel;
        cancel.request_stop();
        REQUIRE_FALSE(op.apply(direction, candidate, cancel.get_token()));
        REQUIRE_FALSE(op.apply({}, candidate, {}));
        direction.front() = std::numeric_limits<double>::infinity();
        REQUIRE_FALSE(op.apply(direction, candidate, {}));
        REQUIRE(std::ranges::all_of(candidate, [](double z) { return z == -9; }));
        direction.front() = 0;
        REQUIRE(op.apply(direction, candidate, {}));
        for (std::size_t i = 0; i < candidate.size(); ++i)
            REQUIRE(candidate[i] == total(mapped.values[i]));
        REQUIRE(std::abs(6 * candidate[material] - dx.convert_to<double>()) <= 1e-10);
        // A different vector changes only the RHS and derivative. Reuse
        // the same physical state and check every sign against the cold solve.
        direction[source] = -direction[source];
        REQUIRE(op.apply(direction, candidate, {}));
        for (std::size_t i = 0; i < candidate.size(); ++i)
            REQUIRE(candidate[i] == -total(mapped.values[i]));
        // Even an unchanged stamp cannot justify reusing a different PG load.
        t.zero.front()[0] = Q(1, 1LL << 40);
        const auto altered = op.apply(direction, candidate, {});
        t.zero.front()[0] = 0;
        REQUIRE_FALSE(altered);
        REQUIRE(altered.error().code == Code::StaleGeneration);
        for (std::size_t i = 0; i < candidate.size(); ++i)
            REQUIRE(candidate[i] == -total(mapped.values[i]));
        REQUIRE(product.values.size() == input.size());
        REQUIRE(product.conversion <= width);
        const auto& result = product.step;
        REQUIRE(result.products > 0);
        REQUIRE(result.maximum_scaled <= Q(c.linear_fraction));
        const auto x_next = total(product.values[material]);
        REQUIRE(product.values[material].hi == result.next.material[0].position[0].hi);
        REQUIRE(product.values[material].lo == result.next.material[0].position[0].lo);
        REQUIRE(total(product.values[material + 3]) == 0);
        const auto vx = center(result.action.flow.transport[0].velocity[0]);
        REQUIRE(x_next < 0);
        REQUIRE(std::abs(x_next - dx.convert_to<double>()) <= 1e-10);
        REQUIRE(std::abs(vx - dv.convert_to<double>()) <= 2e-10);
        REQUIRE(std::abs(vx) > e.flow.growth.history_tolerance);
        REQUIRE(std::abs((3 * x_next + 0x1p-9) / (2 * a.step.convert_to<double>()) - vx) <=
                e.flow.growth.history_tolerance * c.linear_fraction);
        REQUIRE(total(result.next.material[0].previous[0]) == 0);
        REQUIRE(result.next.owner == parent);
        REQUIRE(result.action.candidate->wake()->transport_converged());
        REQUIRE(result.action.candidate->wake()->circulation().front().gamma.hi ==
                parent->wake()->circulation().front().gamma.hi);
        REQUIRE(std::ranges::equal(result.action.candidate->current().position,
                                   x.structure.position.values));
        REQUIRE(result.action.candidate->wake()->bands().front().epoch.value == 1);
        REQUIRE(result.action.candidate->wake()->rows().size() == 4);
    });
}
TEST_CASE("Fixed age retires a complete strip and shifts material history by birth ID",
          "[J1-D04][J1-D05][UW-D04]") {
    const auto transport = GENERATE(flow::Transport::Prescribed, flow::Transport::Free);
    TestStep s(transport);
    const auto p = s.advance(s.advance(s.initial()));
    auto d = s.zero(p);
    d.current.time = p->current().time;
    d.earlier.time = p->earlier().time;
    d.earlier.origin = PlateOrigin::Physical;
    d.prior = d.circulation;
    d.initial.clear();
    std::vector<flow::MaterialPosition> positions;
    for (const auto& row : p->wake()->rows()) {
        d.material.push_back({row.id, {}, {}});
        auto id = row.id;
        ++id.epoch.value;
        positions.push_back({id, row.position});
    }
    for (const auto& band : p->wake()->bands())
        if (band.epoch != p->wake()->epoch())
            d.released.push_back({band.trailing, band.epoch, {}});
    REQUIRE(d.material.size() == 4);
    REQUIRE(d.released.size() == 2);
    auto& t = s.t;
    auto key = p->grid().key;
    ++key.trial;
    j1::TransientInput x{p,
                         key,
                         p->current().time + t.model.plate.step,
                         {{t.id, t.r}, {t.id, t.u}, {t.id, t.zero}},
                         positions,
                         t.wind,
                         {}};
    auto& c = s.controls.solve;
    c.endpoint.flow.growth.material_points = 4;
    auto apply = [&](const auto& v, std::uint64_t intervals = 2, std::stop_token token = {}) {
        return j1::apply_fixed_age_linearization(t.model, x, v, {intervals}, c, token);
    };
    // An arbitrary perturbation of the retired point cannot supply the
    // surviving BDF2 row. With prescribed transport even its strength has
    // no influence on the old TE velocity. Free transport still uses that TE.
    d.material[0].position[0].hi = 17;
    if (transport == flow::Transport::Prescribed)
        d.released[0].mu.hi = 1;
    d.material[2].position[0].hi = .875;
    d.material[2].previous[0].hi = .5;
    const auto first = take(apply(d));
    const auto& shifted = *first.action.candidate->wake();
    REQUIRE(shifted.shifted_window());
    REQUIRE(shifted.epoch().value == 3);
    REQUIRE(shifted.rows().size() == 4);
    REQUIRE(shifted.bands().size() == 3);
    REQUIRE(shifted.bands().front().epoch.value == 1);
    REQUIRE(shifted.rows()[0].id == d.material[2].id);
    REQUIRE(shifted.rows()[2].stencil == flow::Stencil::Birth);
    REQUIRE(first.next.owner == p);
    REQUIRE(first.next.material.size() == 4);
    REQUIRE(first.next.released.size() == 2);
    REQUIRE(first.next.material[0].id == d.material[0].id);
    REQUIRE(first.next.released[0].epoch == d.released[0].epoch);
    REQUIRE(total(first.next.released[0].mu) == 0);
    // At zero circulation the in-plane motion is passive:
    // delta X_new = (4 * 7/8 - 1/2) / 3, not a copied age slot.
    REQUIRE(std::abs(total(first.next.material[0].position[0]) - 1) < 1e-12);
    REQUIRE(total(first.next.material[0].previous[0]) == .875);
    // Independent coordinate count: two time levels of the free plate,
    // two scalar bound strengths, four material pairs and two detached bands.
    const auto plate = 12 * t.r.size();
    const auto material = plate + 2;
    const auto size = material + 24 + 2;
    REQUIRE(take(j1::history_dimension(t.model, p)) == size);
    std::vector<W> input(size);
    input[material].hi = 17;
    input[material + 12] = {.875, 0x1p-70};
    input[material + 15].hi = .5;
    if (transport == flow::Transport::Prescribed)
        input[size - 2].hi = 1;
    auto product = [&](const auto& values, std::stop_token token = {}) {
        return j1::apply_history_vector(t.model, x, {2}, values, width, c, token);
    };
    const auto mapped = take(product(input));
    REQUIRE(mapped.values.size() == size);
    REQUIRE(mapped.conversion <= width);
    REQUIRE(std::abs(total(mapped.values[material]) - 1) < 1e-12);
    REQUIRE(mapped.values[material + 3].hi == .875);
    REQUIRE(mapped.values[material + 3].lo == 0x1p-70);
    for (std::size_t i = 0; i < size; ++i)
        if (i != material && i != material + 3)
            REQUIRE(std::abs(total(mapped.values[i])) < 1e-12);
    const auto twice = take(product(mapped.values));
    for (auto word : twice.values)
        REQUIRE(std::abs(total(word)) < 1e-12);
    if (transport == flow::Transport::Prescribed) {
        // A diagonal similarity must use the scales of the *new* age
        // slots, not the source. h=1/2, lambda scale=3.
        std::vector<double> diagonal(size, 1);
        diagonal[material + 12] = 8;
        diagonal[material + 15] = .25;
        diagonal[material] = 2;
        diagonal[material + 3] = .5;
        std::vector<W> z(size);
        z[material + 12].hi = 7. / 64;
        z[material + 15].hi = 2;
        j1::HistoryScaling policy{diagonal, 3, width, width, width, cap};
        auto scaled = [&] { return j1::apply_scaled_history(t.model, x, {2}, z, policy, c); };
        const auto y = take(scaled());
        REQUIRE(y.input_gap == 0);
        REQUIRE(y.output_gap <= width);
        REQUIRE(std::abs(total(y.physical.values[material]) - 1) < 1e-12);
        REQUIRE(std::abs(total(y.values[material]) - 1. / 6) < 1e-12);
        const auto pair = y.values[material + 3];
        REQUIRE(abs(Q(pair.hi) + Q(pair.lo) - Q(7, 12)) <= width);
        policy.output_gap = 0;
        policy.multiplier = 0;
        REQUIRE_FALSE(scaled());
        policy.multiplier = 3;
        diagonal.back() = -1;
        REQUIRE_FALSE(scaled());
        diagonal.back() = 1;
        policy.workspace.bytes = 1;
        REQUIRE_FALSE(scaled());
        policy.workspace = cap;
        policy.input_gap = 0;
        diagonal[material + 12] = .1;
        z[material + 12].lo = 0x1p-95;
        const auto inexact = scaled();
        REQUIRE_FALSE(inexact);
        REQUIRE(inexact.error().code == Code::PrecisionUnresolved);
    }
    auto wrong = t.model;
    wrong.air_density *= 2;
    REQUIRE_FALSE(j1::history_dimension(wrong, p));
    // Exercise distinct structural, bound and detached inputs. The exact
    // history shift must not depend on the iterative current-step solution.
    std::vector<W> active(size);
    const auto n = 3 * t.r.size();
    active[0] = {0x1p-24, 0x1p-90};
    active[n + 1].hi = -0x1p-23;
    active[plate] = {0x1p-22, -0x1p-88};
    active[plate + 1].hi = -0x1p-21;
    active.back() = {0x1p-20, 0x1p-87};
    const auto advanced = take(product(active));
    check_history_bounds(advanced, t.r.size());
    check_history_equations(advanced, t.model, c);
    CAPTURE(advanced.step.parent_mapping_error.metres);
    REQUIRE(advanced.step.parent_mapping_error.metres > 0);
    const auto exact = [](W word) -> Q { return Q(word.hi) + Q(word.lo); };
    for (std::size_t i = 0; i < 2 * n; ++i)
        REQUIRE(exact(advanced.values[2 * n + i]) == exact(active[i]));
    REQUIRE(exact(advanced.values[plate + 1]) == exact(active[plate]));
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t k = 0; k < 3; ++k)
            REQUIRE(exact(advanced.values[material + 6 * i + 3 + k]) ==
                    exact(active[material + 6 * (i + 2) + k]));
    REQUIRE(exact(advanced.values[size - 2]) == exact(active.back()));
    const auto& edge = p->wake()->geometry()->topology().trailing().front();
    REQUIRE(exact(advanced.values.back()) == edge.transfer * exact(active[plate]));
    // Apply the rational PG rows directly, bypassing the two-word map,
    // to bound the previous position of each newly released point.
    const auto& trial = t.model.plate.trial;
    const auto& mapping = c.endpoint.mapping;
    const std::stop_token token;
    j1::grid::Work work{mapping.actions, token};
    const auto mesh = j1::grid::build(trial.patch, p->grid(), 0, mapping, work);
    const auto field = take(
        trial.chart.tangent({t.id, advanced.step.next.earlier.position}, c.endpoint.plate.chart));
    for (std::size_t i = 2; i < 4; ++i) {
        const auto id = advanced.step.next.material[i].id.point;
        const auto it = std::ranges::find_if(mesh.sites, [&](const auto& site) {
            return site.kind == uvlas::coupled::transfer::Kind::Vertex && site.id == id.value;
        });
        REQUIRE(it != mesh.sites.end());
        const auto site = static_cast<std::size_t>(it - mesh.sites.begin());
        REQUIRE(mesh.rows.geometry.at(site).g == 1);
        for (std::size_t k = 0; k < 3; ++k) {
            Q value{};
            for (std::size_t j = 0; j < field.size(); ++j) {
                const auto& basis = mesh.rows.shapes.at(site * field.size() + j).value;
                value += (basis.a + basis.b) * field[j][k];
            }
            const auto row = material + 6 * i + 3 + k;
            REQUIRE(abs(value - exact(advanced.values[row])) <=
                    Q(advanced.component_error.at(row).value()));
        }
    }
    std::stop_source cancelled;
    cancelled.request_stop();
    const auto interrupted = product(input, cancelled.get_token());
    REQUIRE_FALSE(interrupted);
    REQUIRE(interrupted.error().code == Code::Cancelled);
    input.back().lo = std::numeric_limits<double>::infinity();
    const auto nonfinite = product(input);
    REQUIRE_FALSE(nonfinite);
    REQUIRE(nonfinite.error().code == Code::InvalidInput);
    input.pop_back();
    const auto short_input = product(input);
    REQUIRE_FALSE(short_input);
    REQUIRE(short_input.error().code == Code::InvalidInput);
    const auto second = take(apply(first.next));
    REQUIRE(second.next.owner == p);
    for (const auto& row : second.next.material)
        for (unsigned axis = 0; axis < 3; ++axis) {
            REQUIRE(std::abs(total(row.position[axis])) < 1e-12);
            REQUIRE(std::abs(total(row.previous[axis])) < 1e-12);
        }
    auto saved = flow::save_wake_history(shifted, {1}, {1ULL << 20, c.endpoint.flow.growth});
    REQUIRE_FALSE(saved);
    REQUIRE(saved.error().code == Code::CheckpointIncompatible);
    REQUIRE_FALSE(shifted.trial({}, {}, c.endpoint.flow.growth));
    REQUIRE_FALSE(apply(d, 1));
    REQUIRE_FALSE(apply(d, 0));
    std::stop_source stop;
    stop.request_stop();
    REQUIRE_FALSE(apply(d, 2, stop.get_token()));
    d.wind = xyz(1, 0, 0);
    REQUIRE_FALSE(apply(d));
    d.wind = {};
    // Tiny in-plane drift passes transport tolerances but is not a fixed point.
    x.wind = xyz(0x1p-48, -2, 0);
    const auto drift = apply(d);
    REQUIRE_FALSE(drift);
    REQUIRE(drift.error().code == Code::NonlinearUnconverged);
    REQUIRE_FALSE(p->wake()->shifted_window());
}
} // namespace
