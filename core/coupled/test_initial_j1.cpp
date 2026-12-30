#include "coupled/advance_j1.hpp"
#include "coupled/fixed_start.hpp"
#include "coupled/material_history.hpp"
#include "coupled/pg_grid.hpp"
#include "io/stencil_chunks.hpp"
#include "structure/pg_test_cantilever.hpp"

#include <Eigen/Geometry>
#include <Eigen/LU>
#include <boost/math/quadrature/gauss.hpp>

#include <algorithm>
#include <cmath>
#include <numbers>

namespace {
using namespace uvlas::structure;
using namespace uvlas::structure::shell;
using namespace uvlas::structure::cantilever_test;
namespace flow = uvlas::aero::detail;
namespace j1 = uvlas::coupled::j1;
using VecD = Eigen::VectorXd;
using MatD = Eigen::MatrixXd;
using Idx = Eigen::Index;
const Q width = Q(1) / (boost::multiprecision::cpp_int(1) << 80);
const j1::ForceCaps caps{width, width};
const j1::InitialLimits limits{
    {plan,
     {{500'000'000, 8192},
      200'000'000,
      10'000'000,
      {width, width, width, width},
      {1000000, 1000000}},
     {{6,
       {100000, 100000},
       {{flow::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
       1e-18,
       1e-18,
       1e-18,
       1e-12,
       1e-12},
      4,
      10000,
      1e-12,
      10.,
      1e-15},
     10.,
     caps,
     caps},
    {4096, 0},
    {1, 1, 1, 1, 1, 1},
    cap};
const Plate& plate() {
    static const auto item = make_plate(Q(1, 8));
    return item;
}
struct Problem {
    const Plate& p = plate();
    PgValues r = p.free(p.reference), force = PgValues(p.reference.size()), u = p.free(force);
    j1::TransientModel model{{p.trial(), 3, Q(1, 2)},
                             {{1, 2, 87, 4, 5}, 1, 1},
                             {{1}, 42, {.5, 0}, {.75, 0}, flow::Transport::Free},
                             1.25};
    j1::InitialForcing input() const {
        const auto id = p.chart.data().id;
        return {{{id, r}, {id, u}, {id, force}},
                {{{0, 0}, {-2, 0}, {0, 0}}},
                {{{0, 0}, {0, 0}, {.25, 0}}}};
    }
};
// Independent surface integral for the bound rectangle of unit strength,
// regularized doublet with induction area +z. Its load uses the same
// oriented geometric split. No attached wake panel exists at t=0.
template <unsigned N>
double bound() {
    using G = boost::math::quadrature::gauss<double, N>;
    return G::integrate(
        [](double x) {
            return G::integrate(
                [&](double y) {
                    constexpr double core = .75 * .75;
                    const double rr = x * x + y * y;
                    return (rr - 2 * core) / (4 * std::numbers::pi * std::pow(rr + core, 2.5));
                },
                -.25, .5);
        },
        -.5, .5);
}
struct Reference {
    double rate;
    VecD acceleration, force, support;
};
std::array<double, 11> powers(double x) {
    std::array<double, 11> a{1};
    for (unsigned i = 1; i < a.size(); ++i)
        a[i] = a[i - 1] * x;
    return a;
}
template <unsigned Order>
Reference oracle(const Plate& p, double influence = bound<32>()) {
    using G = boost::math::quadrature::gauss<double, Order>;
    const auto n = static_cast<Idx>(p.reference.size());
    const auto rank = static_cast<Idx>(p.chart.data().pivots.size());
    const auto& basis = p.t.basis();
    REQUIRE(std::ranges::all_of(basis.rows, [](const auto& row) {
        return row.power.first <= 10 && row.power.second <= 10;
    }));
    // Product Gauss rule over each half-cell, using a separate through
    // thickness rule. Only vertical dofs couple to this flat startup.
    MatD values = MatD::Zero(4 * Order * Order * 3, n);
    MatD stations = MatD::Zero(5, n);
    constexpr std::array<double, 5> x{0, 1, 1, 0, .5}, y{.75, .75, 0, 0, .25};
    for (unsigned i = 0; i < p.reference.size(); ++i) {
        const auto terms = take(p.t.column(i));
        for (const auto& term : terms) {
            const auto& row = basis.rows.at(term.column);
            const auto [a, b] = row.power;
            const auto k = static_cast<unsigned>(row.field);
            const auto c = term.weight.convert_to<double>() / (k == 2 ? 2. : 1.);
            for (unsigned j = 0; j < 5; ++j) {
                if (k != 0 || row.s != (x[j] >= .5 ? 1u : 0u) || row.t != (y[j] >= .5 ? 1u : 0u))
                    continue;
                stations(j, i) +=
                    c * powers(x[j] * 4 - 2 * row.s - 1)[a] * powers(y[j] * 4 - 2 * row.t - 1)[b];
            }
            Idx at = 3 * Order * Order * (2 * row.s + row.t);
            for (unsigned j = 0; j < Order; ++j) {
                const auto u = G::abscissa()[j / 2] * (j % 2 ? -1 : 1);
                const auto ca = c * powers(u)[a];
                for (unsigned l = 0; l < Order; ++l) {
                    const auto v = G::abscissa()[l / 2] * (l % 2 ? -1 : 1);
                    const auto cb = ca * powers(v)[b];
                    for (int z = -1; z <= 1; ++z) {
                        const double weight =
                            G::weights()[j / 2] * G::weights()[l / 2] * (z ? 5. : 8.) / 9;
                        values(at++, i) +=
                            cb * powers(z * std::sqrt(.6) / 16)[k] * std::sqrt(3 * weight / 256);
                    }
                }
            }
        }
    }
    MatD a = MatD::Zero(n + rank, n + rank);
    a.topLeftCorner(n, n) = values.transpose() * values;
    for (Idx i = 0; i < rank; ++i) {
        const auto source = p.chart.data().pivots[static_cast<std::size_t>(i)].original;
        for (const auto& term : p.chart.equations().data().entries(source)) {
            a(n + i, term.column) = term.weight.convert_to<double>();
            a(term.column, n + i) = a(n + i, term.column);
        }
    }
    VecD pressure = VecD::Zero(n + rank);
    pressure.head(n) =
        1.25 * .125 *
        (2 * stations.row(0) + stations.row(1) + 2 * stations.row(2) + stations.row(3)).transpose();
    const VecD response = a.partialPivLu().solve(pressure);
    const double rate = -.25 / (influence - stations.row(4).dot(response.head(n)));
    const VecD reaction = -a.topRightCorner(n, rank) * response.tail(rank);
    return {rate, rate * response.head(n), rate * pressure.head(n), rate * reaction};
}
TEST_CASE("Empty wake solves the nonzero PG added mass problem and retains its acceleration",
          "[J1-D03][SH-D03][J1-D01]") {
    const Problem p;
    const auto output = take(j1::initialize_empty(p.model, p.input(), limits));
    const auto& history = *output.parent;
    REQUIRE(history.wake()->rows().empty());
    REQUIRE(history.initial().size() == 1);
    const auto rate = history.initial()[0].rate;
    REQUIRE(std::abs(rate.hi) > 1e-5);
    REQUIRE(std::abs(bound<32>() - bound<48>()) < 1e-14);
    const auto ref = oracle<12>(p.p);
    const auto check = oracle<14>(p.p);
    REQUIRE((ref.acceleration - check.acceleration).norm() < 1e-10);
    REQUIRE(std::abs(ref.rate - check.rate) < 1e-11);
    CAPTURE(rate.hi, ref.rate, ref.acceleration.norm());
    REQUIRE(std::abs(rate.hi + rate.lo - ref.rate) < 1e-10);
    REQUIRE(std::abs(rate.hi + .25 / bound<32>()) > 1e-3);
    const auto& balance = output.plate.balance;
    REQUIRE(history.earlier().origin == PlateOrigin::Taylor);
    REQUIRE(balance.dual.free_force == PgValues(p.r.size()));
    REQUIRE(balance.support == balance.original);
    for (Idx i = 0; i < ref.acceleration.size(); ++i) {
        const auto j = static_cast<std::size_t>(i);
        const Q a = balance.acceleration[j][2];
        REQUIRE(history.earlier().velocity[j][2] == -a / 2);
        REQUIRE(std::abs(a.convert_to<double>() - ref.acceleration[i]) < 1e-10);
        REQUIRE(std::abs(output.total_force[j][2].convert_to<double>() - ref.force[i]) < 1e-10);
        REQUIRE(std::abs(balance.support[j][2].convert_to<double>() - ref.support[i]) < 1e-10);
    }
    REQUIRE(output.usage.steps > 0);
    REQUIRE(output.flow_residual.size() == 1);
    REQUIRE(abs(output.flow_residual[0]) + output.flow_radius[0] < Q(1, 100000000000LL));
}
// Only the first age interval follows the attached circulation rate.
// Integrate its linear shape in the physical plane, without using scatter.
template <unsigned N>
double front() {
    using G = boost::math::quadrature::gauss<double, N>;
    return G::integrate(
        [](double x) {
            return G::integrate(
                [&](double y) {
                    constexpr double core = .75 * .75;
                    const double rr = x * x + y * y;
                    return (y + 1.25) * (rr - 2 * core) /
                           (4 * std::numbers::pi * std::pow(rr + core, 2.5));
                },
                -1.25, -.25);
        },
        -.5, .5);
}
j1::NewtonLimits steady_limits() {
    const auto& config = limits.transient.mapping;
    const j1::Limits steady{plan,
                            config.reference,
                            config.bytes,
                            config.actions,
                            config.conversion,
                            config.contact,
                            {{128ULL << 20, 16ULL << 20, 2000, 10000000, 2000000, 40000000},
                             flow::Admission::Estimate,
                             1e-9,
                             20.,
                             1e-6}};
    const j1::NewtonLimits cfg{{steady, limits.transient.flow.growth.scatter, 20, 1e-12},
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
    return cfg;
}
j1::InitialLimits loaded_budget(const j1::NewtonLimits& cfg) {
    auto loaded_limits = limits;
    // The deformed equilibrium needs wider exact KKT intermediates than the flat plate.
    loaded_limits.work.integer_bits = 131072;
    loaded_limits.transient.plate.chart = loaded_limits.work;
    loaded_limits.transient.plate.integration = loaded_limits.work;
    loaded_limits.scales.force = cfg.force_scale;
    const Q force_limit = Q(cfg.force_scale) / 10000000000LL;
    loaded_limits.transient.value = {force_limit, force_limit};
    return loaded_limits;
}
TEST_CASE("Prescribed material startup retains all rows through restart",
          "[J1-D03][IO4-06][J1-D01][J1-D08][UW-D03]") {
    Problem p;
    auto& model = p.model;
    model.growth.transport = flow::Transport::Prescribed;
    const auto& trial = model.plate.trial;
    const auto cfg = steady_limits();
    const auto& steady = cfg.tangent.value;
    const auto forcing = p.input();
    const auto increments = std::array{
        take(initial_increment(trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap))};
    const j1::Conditions a{model.grid.key,      1,    1, Q(1, 2), {0, -2, 0}, forcing.wind, {},
                           model.growth.radius, 1.25, 2};
    const auto eq = take(j1::solve(trial, forcing.structure.position, a, cfg));
    model.grid.key.trial = eq.conditions.key.trial + 1;
    auto initial = limits;
    initial.linear.max_transport_entries = 21;
    const auto result = take(j1::initialize_material(model, eq, increments, {},
                                                     forcing.structure.load, {}, steady, initial));
    REQUIRE(result.parent);
    const auto& seed = *result.parent->wake();
    REQUIRE(seed.epoch().value == 0);
    REQUIRE(seed.material_epoch().value == 2);
    REQUIRE(seed.rows().size() == 4);
    for (const auto& r : seed.rows()) {
        REQUIRE(r.stencil == flow::Stencil::Initial);
        REQUIRE_FALSE(r.previous);
    }
    j1::AdvanceLimits step{
        {limits.transient, {1ULL << 24, 90, 100}, 1e-7, .25, 4, 6}, 4096, cap, Q(1, 1000)};
    auto wind = forcing.wind;
    wind[1].hi = -3.;
    const j1::AdvanceInput request{result.parent, forcing.structure.load, wind, {}};
    auto& endpoint = step.solve.endpoint;
    endpoint.flow.growth.material_points = 5;
    auto denied = j1::advance_transient(model, request, step);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
    endpoint.flow.growth.material_points = 8;
    const auto first = take(j1::advance_transient(model, request, step));
    const auto parent = first.recovered.candidate;
    REQUIRE(parent->current().time == Q(1, 2));
    REQUIRE(parent->wake()->material_epoch().value == 3);
    REQUIRE(parent->wake()->rows().size() == 6);
    REQUIRE(result.detached.size() == 6);
    // Planar zero loading. Uniform prescribed convection moves every
    // point by -1 m in y, independently of the changed incident speed.
    for (std::size_t i = 0; i < 6; ++i) {
        const auto& row = parent->wake()->rows()[i];
        REQUIRE(row.id == result.detached[i].id);
        REQUIRE(row.stencil == (i < 4 ? flow::Stencil::Trapezoid : flow::Stencil::Birth));
        REQUIRE_FALSE(row.previous);
        for (std::size_t j = 0; j < 3; ++j) {
            auto point = result.detached[i].position[j];
            REQUIRE(row.position[j].hi == point.hi - (j == 1 ? 1. : 0.));
            REQUIRE(row.position[j].lo == point.lo);
        }
    }
    constexpr j1::ParentHistoryLimits blocks{{10'000'000, cap, cap}, 1'000'000};
    const auto archive =
        take(j1::save_transient_parent(model, first.step.endpoint, endpoint, blocks));
    const auto resumed = take(
        j1::restore_transient_parent(model, parent->grid().key, {1}, archive, endpoint, blocks));
    namespace io = uvlas::io;
    using ClockBudget = uvlas::numeric::ExecutionBudget;
    using Bytes = std::span<const unsigned char>;
    constexpr j1::EndpointHistoryLimits history{{blocks, 16'000'000}, 64'000'000, cap};
    constexpr io::StencilLimits stencil{history, {256, 10'000'000, 32'000'000, cap}};
    auto start = forcing;
    start.wind_rate = {};
    const auto source = std::make_shared<const j1::MaterialReplay>(
        j1::MaterialReplay{eq, {increments.front()}, {}, steady});
    const j1::EndpointPolicy policy{initial, {endpoint, 4096, cap, 0, 0, 0}, source};
    auto init =
        take(j1::save_material_history(model, start, result, *source, initial, history.start));
    const auto empty = j1::restore_initial_history(model, init, initial, history.start);
    REQUIRE_FALSE(empty);
    REQUIRE(empty.error().code == Code::CheckpointIncompatible);
    auto wrong = *source;
    wrong.equilibrium.conditions.transport[1] += width;
    auto incompatible = j1::restore_material_history(model, init, wrong, initial, history.start);
    REQUIRE_FALSE(incompatible);
    REQUIRE(incompatible.error().code == Code::StaleGeneration);
    auto damaged = init;
    damaged.back() ^= 1;
    auto corrupt = j1::restore_material_history(model, damaged, *source, initial, history.start);
    REQUIRE_FALSE(corrupt);
    REQUIRE(corrupt.error().code == Code::CheckpointCorrupt);
    auto short_size = history.start;
    short_size.bytes = init.size() - 1;
    auto limited = j1::restore_material_history(model, init, *source, initial, short_size);
    REQUIRE_FALSE(limited);
    REQUIRE(limited.error().code == Code::ResourceExceeded);
    auto changed = start;
    changed.wind_rate[2].lo = 0x1p-78;
    auto mismatch =
        j1::restore_material_history(model, init, *source, initial, history.start, {}, &changed);
    REQUIRE_FALSE(mismatch);
    REQUIRE(mismatch.error().code == Code::CheckpointIncompatible);
    const j1::EndpointForcing external{forcing.structure.load, wind, {}};
    auto image =
        take(j1::save_endpoint(model, Bytes(init), external, first.step.endpoint, policy, history));
    auto no_material = policy;
    no_material.material.reset();
    auto stale =
        j1::restore_endpoint(model, parent->grid().key, {1}, external, image, no_material, history);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::CheckpointIncompatible);
    const std::array samples{external, external};
    const io::J1RunView run{model, start, samples, policy, step};
    const auto ids = take(io::j1_fingerprints(run, cap));
    auto foreign = policy;
    foreign.material = std::make_shared<const j1::MaterialReplay>(wrong);
    auto other = take(io::j1_fingerprints({model, start, samples, foreign, step}, cap));
    REQUIRE(ids[0] != other[0]);
    constexpr uvlas::numeric::ExecutionRecord prior{{3600000000000ULL, 20}, {6000000000ULL, 2}};
    auto clock = take(ClockBudget::start(ClockBudget::Clock::now(), prior.limit, prior));
    auto chunks = take(io::j1_chunks(run, parent->grid().key, {1}, image, clock, stencil));
    auto restart =
        take(io::resume_j1_chunks(run, chunks, {ClockBudget::Clock::now(), prior.limit}, stencil));
    REQUIRE(restart.endpoint.current.digest == archive.digest);
    REQUIRE(restart.endpoint.action.parent->wake()->rows().size() == 4);
    REQUIRE(restart.endpoint.recovered.candidate != resumed);
    REQUIRE(restart.endpoint.recovered.a_bal == first.recovered.a_bal);
    REQUIRE(restart.endpoint.recovered.support == first.recovered.support);
    auto next = [&](const j1::TransientParent::Owner& state) {
        return take(j1::advance_transient(model, {state, forcing.structure.load, wind, {}}, step));
    };
    const auto second = next(restart.endpoint.recovered.candidate);
    const auto continuous = next(parent);
    const auto restart_archive =
        take(j1::save_transient_parent(model, second.step.endpoint, endpoint, blocks));
    const auto full_archive =
        take(j1::save_transient_parent(model, continuous.step.endpoint, endpoint, blocks));
    REQUIRE(restart_archive.wake == full_archive.wake);
    REQUIRE(restart_archive.plate == full_archive.plate);
    REQUIRE(restart_archive.digest == full_archive.digest);
    const auto end = second.recovered.candidate;
    auto subsequent = take(j1::save_endpoint(model, std::cref(restart.endpoint.current), external,
                                             second.step.endpoint, policy, history));
    auto later = take(
        j1::restore_endpoint(model, end->grid().key, {2}, external, subsequent, policy, history));
    REQUIRE(later.current.digest == full_archive.digest);
    auto stale_case =
        j1::restore_endpoint(model, end->grid().key, {2}, external, subsequent, foreign, history);
    REQUIRE_FALSE(stale_case);
    REQUIRE(stale_case.error().code == Code::CheckpointIncompatible);
    auto mixed = j1::save_endpoint(model, std::cref(restart.endpoint.current), external,
                                   second.step.endpoint, foreign, history);
    REQUIRE_FALSE(mixed);
    REQUIRE(mixed.error().code == Code::CheckpointIncompatible);
    REQUIRE(end->current().time == 1);
    REQUIRE(end->wake()->rows().size() == 8);
    for (std::size_t i = 0; i < 6; ++i) {
        const auto& row = end->wake()->rows()[i];
        REQUIRE(row.stencil == flow::Stencil::Bdf2);
        REQUIRE(row.previous);
        REQUIRE(row.position[1].hi == result.detached[i].position[1].hi - 2.);
    }
}
TEST_CASE("Material detachment keeps the bound added mass and all original PG reactions",
          "[J1-D03][SH-D03][UW-D03][IO4-06][J1-D08]") {
    Problem p;
    auto& model = p.model;
    model.growth.transport = flow::Transport::Prescribed;
    const auto& trial = model.plate.trial;
    const auto cfg = steady_limits();
    const auto& steady = cfg.tangent.value;
    const auto forcing = p.input();
    const auto increments = std::array{
        take(initial_increment(trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap))};
    const auto ref = oracle<12>(p.p);
    for (unsigned intervals : {1u, 2u}) {
        CAPTURE(intervals);
        const j1::Conditions a{
            model.grid.key,      1,    1,        Q(1, 2), {0, -2, 0}, forcing.wind, {},
            model.growth.radius, 1.25, intervals};
        const auto eq = take(j1::solve(trial, forcing.structure.position, a, cfg));
        model.grid.key.trial = eq.conditions.key.trial + 1;
        auto budget = limits;
        budget.linear.max_transport_entries = 7 * (intervals + 1);
        auto run = [&](std::stop_token stop = {}) {
            return j1::initialize_material(model, eq, increments, {}, forcing.structure.load,
                                           forcing.wind_rate, steady, budget, stop);
        };
        auto fails = [&](Code code, std::stop_token stop = {}) {
            const auto denied = run(stop);
            REQUIRE_FALSE(denied);
            REQUIRE(denied.error().code == code);
        };
        --budget.linear.max_transport_entries;
        fails(Code::ResourceExceeded);
        ++budget.linear.max_transport_entries;
        budget.transient.flow.growth.material_points = 2 * (intervals + 1) - 1;
        fails(Code::ResourceExceeded);
        ++budget.transient.flow.growth.material_points;
        model.growth.transport = flow::Transport::Free;
        fails(Code::InvalidInput);
        model.growth.transport = flow::Transport::Prescribed;
        std::stop_source cancel;
        cancel.request_stop();
        fails(Code::Cancelled, cancel.get_token());
        const auto result = take(run());
        REQUIRE_FALSE(result.inherited.fixed_age);
        REQUIRE(result.detached.size() == 2 * (intervals + 1));
        REQUIRE(result.frozen.size() == intervals + 1);
        REQUIRE(result.rates.size() == 1);
        if (intervals == 1) {
            const j1::MaterialReplay source{eq, {increments.front()}, {}, steady};
            constexpr j1::InitialHistoryLimits storage{{{10'000'000, cap, cap}, 1'000'000},
                                                       16'000'000};
            const auto bytes =
                take(j1::save_material_history(model, forcing, result, source, budget, storage));
            const auto resumed = take(
                j1::restore_material_history(model, bytes, source, budget, storage, {}, &forcing));
            REQUIRE(resumed.rates.front().rate.hi == result.rates.front().rate.hi);
            REQUIRE(resumed.rates.front().rate.lo == result.rates.front().rate.lo);
            REQUIRE(resumed.plate.balance.acceleration == result.plate.balance.acceleration);
            REQUIRE(resumed.plate.balance.support == result.plate.balance.support);
            auto wrong = result;
            wrong.frozen.front().strength.lo = 0x1p-80;
            const auto refused =
                j1::save_material_history(model, forcing, wrong, source, budget, storage);
            REQUIRE_FALSE(refused);
            REQUIRE(refused.error().code == Code::InvalidInput);
        }
        const auto rate = result.rates.front().rate.hi;
        REQUIRE(std::abs(rate - ref.rate) < 1e-10);
        REQUIRE(std::abs(rate - oracle<12>(p.p, bound<32>() + front<32>()).rate) > 1e-5);
        REQUIRE(abs(result.flow_residual[0]) + result.flow_radius[0] < Q(1, 100000000000LL));
        const auto& balance = result.plate.balance;
        REQUIRE(balance.dual.free_force == PgValues(p.r.size()));
        for (Idx i = 0; i < ref.acceleration.size(); ++i) {
            const auto j = static_cast<std::size_t>(i);
            REQUIRE(std::abs(balance.acceleration[j][2].convert_to<double>() -
                             ref.acceleration[i]) < 1e-10);
            REQUIRE(std::abs(result.total_force[j][2].convert_to<double>() - ref.force[i]) < 1e-10);
            REQUIRE(std::abs(balance.support[j][2].convert_to<double>() - ref.support[i]) < 1e-10);
        }
    }
}
// The uniform equilibrium wake translates with the prescribed velocity.
// The newborn flux cancels the lost upstream boundary exactly, leaving
// only the far end. Integrate that end directly without any JVP.
template <unsigned Order>
uvlas::aero::Position tail_cancellation(const flow::WingSolution& wing) {
    using Vec = Eigen::Vector3d;
    using Gauss = boost::math::quadrature::gauss<double, Order>;
    const auto points = wing.geometry->topology().input().points;
    REQUIRE(points.size() == 8);
    const auto vector = [](uvlas::aero::Position x) {
        return Vec{x[0].hi + x[0].lo, x[1].hi + x[1].lo, x[2].hi + x[2].lo};
    };
    const Vec a = vector(points[6].current), delta = vector(points[7].current) - a;
    const Vec area = Vec(0, -2, 0).cross(delta);
    const Vec target = vector(wing.rows[0].station.location);
    uvlas::aero::Position rate{};
    for (unsigned k = 0; k < 3; ++k) {
        const auto axis = static_cast<int>(k);
        rate[k].hi =
            -wing.rows[0].circulation *
            Gauss::integrate(
                [&](double x) {
                    const Vec r = target - a - x * delta;
                    constexpr double c = .75 * .75;
                    return ((r.squaredNorm() - 2 * c) * area[axis] - 3 * r[axis] * r.dot(area)) /
                           (4 * std::numbers::pi * std::pow(r.squaredNorm() + c, 2.5));
                },
                0., 1.);
    }
    return rate;
}
TEST_CASE("Free material startup carries the steady induced transport",
          "[J1-D02][J1-D03][J1-D04][UW-D04]") {
    Problem p;
    auto& model = p.model;
    model.growth.transport = flow::Transport::Free;
    model.plate.trial.material.young = 10000000;
    const auto cfg = steady_limits();
    const auto f = p.input();
    auto wind = f.wind;
    wind[2] = {.025, 0};
    const j1::Conditions a{model.grid.key,      1,    1, Q(1, 2), {0, -2, 0}, wind, {},
                           model.growth.radius, 1.25, 2};
    const auto plate = j1::evaluate(model.plate.trial, f.structure.position, a, cfg.tangent.value);
    REQUIRE(plate);
    const auto pts = plate->wing.mapping->topology().input().points;
    std::vector<j1::AgePoint> wake;
    for (std::size_t i = 4; i < pts.size(); ++i)
        wake.push_back({{i}, pts[i].current});
    const Q v(2, 10000000000LL);
    const auto eq = take(j1::solve_free(model.plate.trial, f.structure.position, a, wake,
                                        {{2, 2, 2}, {v, v, v}}, cfg));
    const auto increments = std::array{take(
        initial_increment(model.plate.trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap))};
    model.grid.key.trial = a.key.trial + 1;
    auto budget = loaded_budget(cfg);
    budget.linear.max_transport_entries = 21;
    auto run = [&] {
        return j1::initialize_free_material(model, eq, increments, {}, f.structure.load, {},
                                            cfg.tangent.value, budget);
    };
    const auto result = take(run());
    REQUIRE(result.parent->wake()->free_intervals() == 2);
    REQUIRE(result.detached.size() == 6);
    REQUIRE(result.frozen.size() == 3);
    REQUIRE(result.rates.size() == 1);
    REQUIRE(result.inherited.flow.rows[0].circulation ==
            eq.branch.solution.wing.rows[0].circulation);
    REQUIRE(std::abs(result.inherited.flow.rows[0].circulation) > 1e-4);
    const auto& line = *result.parent->wake();
    for (std::size_t i = 0; i < 6; ++i) {
        const auto& u =
            i < 2 ? line.front()[i].velocity : line.rows()[(2 - i / 2) * 2 + i % 2].velocity;
        for (unsigned k = 0; k < 3; ++k) {
            const auto [c, r] = j1::grid::read(u[k]);
            REQUIRE(abs(c - eq.transport.velocity[i][k]) <= r + eq.transport.velocity_width[i][k]);
        }
    }
    j1::AdvanceLimits step{{budget.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10},
                           4096,
                           budget.work,
                           Q(1, 1000)};
    auto& endpoint = step.solve.endpoint;
    endpoint.projection = budget.work;
    endpoint.projection->bytes = 24ULL << 30;
    endpoint.plate.integration.bytes = 24ULL << 30;
    const Q allowance = Q(step.solve.force_tolerance) * Q(step.solve.linear_fraction) / 8;
    endpoint.value.reduced = allowance;
    endpoint.derivative = {budget.transient.value.original, allowance};
    const auto first =
        j1::advance_transient(model, {result.parent, f.structure.load, wind, {}}, step);
    if (!first)
        FAIL(first.error().operation.data() << " code " << static_cast<int>(first.error().code));
    const auto& next = *first->recovered.candidate;
    REQUIRE(next.current().time == Q(1, 2));
    REQUIRE(next.wake()->material_epoch().value == 3);
    REQUIRE(next.wake()->rows().size() == 6);
    REQUIRE(next.wake()->transport_converged());
    for (std::size_t i = 0; i < 6; ++i) {
        REQUIRE(next.wake()->rows()[i].id == result.detached[i].id);
        REQUIRE(next.wake()->rows()[i].stencil ==
                (i < 4 ? flow::Stencil::Trapezoid : flow::Stencil::Birth));
    }
    model.growth.transport = flow::Transport::Prescribed;
    REQUIRE_FALSE(run());
}
TEST_CASE("The growing material wake keeps its far boundary and freezes the released strengths",
          "[J1-D03][SH-D03][UW-D03][UW-D04]") {
    Problem p;
    auto& model = p.model;
    model.growth.transport = flow::Transport::Prescribed;
    model.plate.trial.material.young = 10000000;
    const auto cfg = steady_limits();
    const auto forcing = p.input();
    auto wind = forcing.wind;
    wind[2] = {.025, 0};
    const j1::Conditions a{model.grid.key,      1,    1, Q(1, 2), {0, -2, 0}, wind, {},
                           model.growth.radius, 1.25, 2};
    const auto eq = take(j1::solve(model.plate.trial, forcing.structure.position, a, cfg));
    const auto& wing = eq.solution.wing;
    const auto gamma = wing.rows[0].circulation;
    REQUIRE(std::abs(gamma) > 1e-4);
    const auto cancellation = tail_cancellation<32>(wing);
    const auto check = tail_cancellation<48>(wing);
    for (unsigned k = 0; k < 3; ++k)
        REQUIRE(std::abs(cancellation[k].hi - check[k].hi) < 1e-14);
    REQUIRE(std::abs(cancellation[2].hi) > 1e-5);
    const auto increments = std::array{take(
        initial_increment(model.plate.trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap))};
    model.grid.key.trial = eq.conditions.key.trial + 1;
    auto budget = loaded_budget(cfg);
    budget.linear.max_transport_entries = 21;
    const auto result =
        take(j1::initialize_material(model, eq, increments, {}, forcing.structure.load,
                                     cancellation, cfg.tangent.value, budget));
    REQUIRE(result.detached.size() == 6);
    REQUIRE(result.frozen.size() == 3);
    const auto original = wing.geometry->topology().input().points;
    for (unsigned e = 0; e < 3; ++e) {
        const auto& row = result.frozen[e];
        REQUIRE(row.epoch.value == e);
        REQUIRE(row.strength.hi == gamma);
        REQUIRE(row.strength.lo == 0);
        for (unsigned j = 0; j < 2; ++j) {
            const auto& point = result.detached[2 * e + j];
            REQUIRE(point.id.epoch.value == e);
            REQUIRE(point.id.point.value == 2 + j);
            const auto& stored = original[6 - 2 * e + j].current;
            for (unsigned k = 0; k < 3; ++k) {
                REQUIRE(point.position[k].hi == stored[k].hi);
                REQUIRE(point.position[k].lo == stored[k].lo);
            }
        }
    }
    REQUIRE(result.inherited.flow.rows[0].circulation == gamma);
    CAPTURE(result.rates[0].rate.hi, cancellation[2].hi);
    REQUIRE(std::abs(result.rates[0].rate.hi) < 1e-8);
    Q support{};
    for (std::size_t i = 0; i < p.p.reference.size(); ++i)
        support += p.p.translation[i] * result.plate.balance.support[i][2];
    const auto& lift = wing.force[2];
    REQUIRE(std::abs(support.convert_to<double>() +
                     std::ldexp(lift.center.hi + lift.center.lo, lift.exponent)) < 1e-8);
}
TEST_CASE("Fixed-age startup includes the front trace exactly once in PG added mass",
          "[J1-D03][SH-D03][UW-D03]") {
    Problem p;
    auto& model = p.model;
    model.growth.transport = flow::Transport::Prescribed;
    const auto& trial = model.plate.trial;
    const auto cfg = steady_limits();
    const auto& steady = cfg.tangent.value;
    const auto forcing = p.input();
    j1::Conditions a{model.grid.key,      1,    1, Q(1, 2), {0, -2, 0}, forcing.wind, {},
                     model.growth.radius, 1.25, 2};
    const auto eq = take(j1::solve(trial, forcing.structure.position, a, cfg));
    model.grid.key.trial = eq.conditions.key.trial + 1;
    const auto increments = std::array{
        take(initial_increment(trial.patch, PgPolynomialField{}, PgPolynomialField{}, cap))};
    auto budget = limits;
    budget.linear.max_transport_entries = 14;
    auto run = [&](const auto& state) {
        return j1::initialize_fixed(model, state, increments, {}, forcing.structure.load,
                                    forcing.wind_rate, steady, budget);
    };
    const auto result = take(run(eq));
    REQUIRE(result.rates.size() == 1);
    REQUIRE(std::abs(front<32>() - front<48>()) < 1e-14);
    const auto ref = oracle<12>(p.p, bound<32>() + front<32>());
    const auto rate = result.rates.front().rate.hi;
    CAPTURE(rate, ref.rate, front<32>());
    REQUIRE(std::abs(rate - ref.rate) < 1e-10);
    REQUIRE(std::abs(rate - oracle<12>(p.p).rate) > 1e-5);
    REQUIRE(abs(result.flow_residual[0]) + result.flow_radius[0] < Q(1, 100000000000LL));
    const auto& balance = result.plate.balance;
    REQUIRE(balance.dual.free_force == PgValues(p.r.size()));
    for (Idx i = 0; i < ref.acceleration.size(); ++i) {
        const auto j = static_cast<std::size_t>(i);
        REQUIRE(std::abs(balance.acceleration[j][2].convert_to<double>() - ref.acceleration[i]) <
                1e-10);
        REQUIRE(std::abs(result.total_force[j][2].convert_to<double>() - ref.force[i]) < 1e-10);
        REQUIRE(std::abs(balance.support[j][2].convert_to<double>() - ref.support[i]) < 1e-10);
    }
    // With a nonzero inherited circulation, an unperturbed equilibrium
    // must retain its steady support loads without creating a startup gust.
    auto loaded_model = model;
    loaded_model.plate.trial.material.young = 10000000;
    auto loaded_flow = a;
    loaded_flow.wind[2] = {.025, 0};
    const auto loaded =
        take(j1::solve(loaded_model.plate.trial, forcing.structure.position, loaded_flow, cfg));
    REQUIRE(std::abs(loaded.solution.wing.rows[0].circulation) > 1e-4);
    loaded_model.grid.key.trial = loaded.conditions.key.trial + 1;
    auto loaded_limits = loaded_budget(cfg);
    loaded_limits.linear.max_transport_entries = budget.linear.max_transport_entries;
    const auto force_limit = loaded_limits.transient.value.reduced;
    loaded_limits.transient.value.reduced = 0;
    const auto insufficient = j1::initialize_fixed(
        loaded_model, loaded, increments, {}, forcing.structure.load, {}, steady, loaded_limits);
    REQUIRE_FALSE(insufficient);
    REQUIRE(insufficient.error().code == Code::PrecisionUnresolved);
    loaded_limits.transient.value.reduced = force_limit;
    auto steady_start = take(j1::initialize_fixed(
        loaded_model, loaded, increments, {}, forcing.structure.load, {}, steady, loaded_limits));
    REQUIRE(steady_start.inherited.flow.rows.front().circulation ==
            loaded.solution.wing.rows[0].circulation);
    CAPTURE(steady_start.rates[0].rate.hi);
    REQUIRE(std::abs(steady_start.rates[0].rate.hi) < 1e-8);
    Q support{};
    for (std::size_t i = 0; i < p.p.reference.size(); ++i)
        support += p.p.translation[i] * steady_start.plate.balance.support[i][2];
    const auto& lift = loaded.solution.wing.force[2];
    REQUIRE(std::abs(support.convert_to<double>() +
                     std::ldexp(lift.center.hi + lift.center.lo, lift.exponent)) < 1e-8);
    auto short_wake = eq;
    short_wake.conditions.intervals = 1;
    REQUIRE_FALSE(run(short_wake));
    budget.linear.max_transport_entries = 13;
    REQUIRE_FALSE(run(eq));
    budget.linear.max_transport_entries = 14;
    model.growth.transport = flow::Transport::Free;
    REQUIRE_FALSE(run(eq));
}
TEST_CASE("A moving PG normal cancels the imposed wind derivative while an axial load accelerates "
          "the plate",
          "[J1-D03][SH-D03]") {
    Problem problem;
    problem.model.growth.transport = flow::Transport::Prescribed;
    problem.model.grid.chordwise = 2;
    const auto& p = problem.p;
    const auto id = p.chart.data().id;
    PgValues v(p.reference.size()), a(v.size());
    p.mode(v, 0, 2, Q(1, 4));
    p.mode(a, 0, 0, 1);
    problem.u = p.free(v);
    problem.force = take(plate_mass(problem.model.plate.trial, 3, {id, a}, cap));
    auto input = problem.input();
    // n_dot = (-1/4,0,0), all stations have x=1/2. Their
    // velocity in z is 1/8. Thus R_a=0, B a + d=0 for both panels.
    input.wind[0] = {1, 0};
    input.wind[2] = {.125, 0};
    const auto result = take(j1::initialize_empty(problem.model, input, limits));
    REQUIRE(result.parent->initial().size() == 2);
    for (const auto& r : result.parent->initial())
        REQUIRE(std::abs(r.rate.hi + r.rate.lo) < 1e-11);
    REQUIRE(result.parent->current().velocity == v);
    for (std::size_t i = 0; i < a.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(abs(result.plate.balance.acceleration[i][k] - a[i][k]) < Q(1, 10000000000LL));
}
TEST_CASE("Normal forcing cancels the added mass response when acceleration follows the gust",
          "[J1-D03][SH-D03]") {
    Problem p;
    const auto id = p.p.chart.data().id;
    PgValues a(p.force.size());
    // At the collocation station x=1/2, the imposed 0.5*x normal
    // acceleration exactly follows the 0.25 m/s^2 wind derivative.
    p.p.mode(a, 0, 2, Q(1, 2));
    p.force = take(plate_mass(p.model.plate.trial, 3, {id, a}, cap));
    const auto result = take(j1::initialize_empty(p.model, p.input(), limits));
    const auto rate = result.parent->initial().front().rate;
    REQUIRE(std::abs(rate.hi + rate.lo) < 1e-11);
    for (std::size_t i = 0; i < a.size(); ++i)
        REQUIRE(abs(result.plate.balance.acceleration[i][2] - a[i][2]) < Q(1, 10000000000LL));
}
TEST_CASE("Empty PG initialization rejects incompatible flow, stale coordinates and missing work",
          "[J1-D03][N4-08]") {
    Problem p;
    auto input = p.input();
    auto settings = limits;
    const auto reject = [&](Code reason) {
        const auto result = j1::initialize_empty(p.model, input, settings);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == reason);
    };
    input.wind[2] = {.125, 0};
    reject(Code::InvalidInput);
    input.wind[2] = {0, 0};
    input.structure.velocity.id[0] ^= 1;
    reject(Code::StaleGeneration);
    input = p.input();
    settings.linear.max_unknowns = 1;
    reject(Code::ResourceExceeded);
    settings = limits;
    settings.transient.flow.growth.scatter.local.budget =
        flow::P1Limits{{}, flow::Admission::Estimate};
    reject(Code::ResourceExceeded);
    settings = limits;
    settings.scales.flow_rate = 0;
    reject(Code::InvalidInput);
    settings = limits;
    settings.work.bytes = 1;
    reject(Code::ResourceExceeded);
    std::stop_source source;
    source.request_stop();
    const auto cancelled = j1::initialize_empty(p.model, input, limits, source.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
} // namespace
