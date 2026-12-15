#include "case_pg_mixed_newton.hpp"

#include "case_pg_bare_j1.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_projection.hpp"

#include <bit>
#include <cmath>
#include <memory_resource>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace ae = aero::detail;
namespace ls = numerics::linear;
using core::FailureCode;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using Values = std::span<const double>;
using Field = pg::PgCartesianExactPosition;
using Buffer = core::PlannedBuffer<double>;
constexpr auto operation = core::Operation::AdvanceTrial;

template <class T>
auto allocate(core::ResourcePlan& plan, std::uint64_t count) {
    return partition_take(plan.allocate<T>(partition_index(count), operation));
}
template <class T>
struct Items {
    core::PlannedBuffer<std::byte> bytes;
    std::optional<std::pmr::monotonic_buffer_resource> arena;
    std::span<T> values;
    void prepare(std::size_t count, const T& seed, core::ResourcePlan& plan) {
        static_assert(std::is_trivially_destructible_v<T>);
        if (count == 0)
            return;
        bytes = allocate<std::byte>(plan, partition_mul(count, sizeof(T)));
        auto& storage =
            arena.emplace(bytes.values().data(), bytes.size(), std::pmr::null_memory_resource());
        auto* first = std::pmr::polymorphic_allocator<T>{&storage}.allocate(count);
        std::uninitialized_fill_n(first, count, seed);
        values = {first, count};
    }
};
double checked(double value) {
    if (!std::isfinite(value))
        partition_fail(FailureCode::PrecisionUnresolved);
    return value;
}
double read(const ae::ScalarWords& value) {
    if (const auto* one = std::get_if<ae::SingleWord>(&value))
        return checked(one->value);
    const auto pair = std::get<ae::DoubleWord>(value);
    return checked(pair.high + pair.low);
}
double center(const ae::ScaledEnclosure& x) {
    return checked(std::scalbn(read(x.center()), x.exponent()));
}
double radius(const ae::ScaledEnclosure& x) {
    return checked(std::scalbn(x.radius(), x.exponent()));
}
ae::ScalarWords word(const numerics::PrecisionBuffer<double>& buffer, std::size_t i) {
    const auto& storage = buffer.storage();
    if (const auto* one = std::get_if<numerics::Binary64<double>>(&storage))
        return ae::SingleWord{one->values.values()[i]};
    const auto& pair = std::get<numerics::TwoWord<double>>(storage);
    return ae::DoubleWord{pair.hi.values()[i], pair.lo.values()[i]};
}
NonpenetrationVector vector(double x = 0., double y = 0., double z = 0.) {
    return {ae::SingleWord{x}, ae::SingleWord{y}, ae::SingleWord{z}};
}
struct Action {
    DiscreteKnownLoads loads;
    FreeWakeTrial transport;
    core::PlannedBuffer<std::byte> storage;
    std::span<const DiscreteCollocation> rows;
};
struct Solver {
    const PgMixedStructure& model;
    const PgMixedStage& input;
    const PgMixedLimits& limits;
    PgMixedWorkspace& work;
    core::ResourcePlan& plan;
    pg::detail::ReferenceArithmetic& math;
    const CaseMixedAeroWake& wake;
    const pg::PgSparseChart& chart;
    std::size_t n, nw;
    pg::PgSparseChartIdentity id;
    std::uint64_t actions{};
    pg::ExactRational zero{};
    double project(const pg::ExactRational& x, double tolerance) {
        const pg::detail::PgProjectionComparator comparator{math, zero, 0};
        return pg::detail::pg_project_words(comparator, x,
                                            pg::detail::reference_binary64(math, tolerance),
                                            core::Precision::Binary64)
            .high;
    }
    Buffer lift(pg::PgSparseChartInput field, bool affine, double tolerance) {
        const auto& call = limits.structure.motion.chart_call;
        const auto lifted =
            partition_take(affine ? chart.lift(field, call, work.structure, plan)
                                  : chart.tangent(field, call, work.structure, plan));
        auto out = allocate<double>(plan, partition_mul(3, lifted.size()));
        std::size_t i = 0;
        for (const auto& p : lifted.values())
            for (const auto& value : p)
                out.values()[i++] = project(value, tolerance);
        return out;
    }
    struct State {
        Buffer position, velocity;
        PgAeroState state;
    };
    State state(pg::PgSparseChartInput position, pg::PgSparseChartInput velocity, bool affine,
                const ae::GeometryContext& context, ae::P1ActionStamp stamp) {
        auto p = lift(position, affine, limits.position_metres);
        auto v = lift(velocity, false, limits.velocity_metres_per_second);
        const PgAeroState view{input.map.source(),
                               context,
                               {core::Precision::Binary64, p.values(), {}},
                               {core::Precision::Binary64, v.values(), {}},
                               stamp};
        return {std::move(p), std::move(v), view};
    }
    auto stage(const PgAeroState& current, Values positions) {
        const auto& a = input.predictor;
        auto geometry = a.chart.geometry;
        geometry.current = ae::SinglePositions{positions};
        geometry.context = current.context;
        const PgAeroChart updated{a.chart.topology, geometry, a.chart.load_edges};
        const CaseMixedAeroAssembly assembly{updated,   a.surfaces,     a.clock, a.current_clock,
                                             a.address, a.clock_limits, &wake};
        return partition_take(evaluate_case_mixed_pg_aero_trial(
            input.source, input.map, current, assembly, input.prescribed, work.curves, input.aero,
            work.kinematics, work.coordinates, work.global, plan));
    }
    Action evaluate(const PgAeroTrial& trial, const PgAeroState& current,
                    const PgWakeDirection* delta) {
        math.cancel();
        if (actions >= limits.maximum_actions)
            partition_fail(FailureCode::ResourceExceeded);
        ++actions;
        const auto& a = input.predictor;
        const auto& h = input.history;
        const WakeTransportClock clock{a.clock, a.current_clock, a.address};
        const auto count = trial.collocation_count();
        if (!count)
            partition_fail(FailureCode::InvalidInput);
        Items<DiscreteCollocation> rows;
        rows.prepare(count, partition_take(trial.collocation(0)), plan);
        for (std::size_t i = 1; i < count; ++i)
            std::construct_at(&rows.values[i], partition_take(trial.collocation(i)));
        const auto& parent = h.parent.wake.source;
        const auto accepted = parent.history.parent;
        auto ambient = h.parent.flow;
        ambient.time = partition_take(trial.known_flow_time());
        DiscreteNonpenetrationInput data{partition_take(trial.contact()).get(),
                                         rows.values,
                                         h.panels,
                                         {accepted, {}},
                                         current.stamp,
                                         ambient.time.stamp,
                                         ambient.time.side};
        const auto transition = partition_take(
            derive_wake_strength_transition(input.source, clock, h.parent.wake, h.parent_loads,
                                            {data, wake.points}, wake.epoch, wake.limits, plan));
        data.history = {accepted, transition.history()};
        const auto* earlier = std::get_if<PgMixedEarlier>(&h.earlier);
        const auto& material = partition_take(trial.wake_material()).get();
        const auto history = partition_take(
            earlier
                ? FixedBdf2Circulation::prepare_free_wake(
                      clock, earlier->previous_transition, material,
                      partition_take(h.parent_loads.circulation()).get(),
                      earlier->older_circulation, accepted, wake.limits, plan)
                : FixedBdf2Circulation::prepare_bare_start(
                      clock, material,
                      std::get<std::reference_wrapper<const CasePgBareJ1State>>(h.earlier).get(),
                      wake.limits, plan));
        auto request = input.circulation;
        auto& context = request.scales.context;
        context.cache.geometry = current.context.current;
        context.time = current.context.time;
        context.trial = current.context.diagnostics.trial.value_or(core::TrialId{0});
        const auto generation = partition_add(input.stamp.generation, partition_mul(2, actions));
        request.rhs_generation = core::RhsGeneration{generation};
        request.retained_generation = core::NumericalGeneration{generation};
        auto spec = input.load;
        spec.stamp = current.stamp;
        spec.circulation = request.retained_generation;
        Items<EdgeMidpointVelocity> edges;
        if (trial.midpoint_count()) {
            edges.prepare(trial.midpoint_count(), partition_take(trial.midpoint(0)), plan);
            for (std::size_t i = 1; i < trial.midpoint_count(); ++i)
                edges.values[i] = partition_take(trial.midpoint(i));
        }
        spec.edges = edges.values;
        spec.rates = {};
        spec.fixed_bdf2 = &history;
        std::optional<DiscreteFreeWakeDirection> tangent;
        auto loads = [&] {
            if (delta) {
                tangent.emplace(partition_take(delta->wake()));
                auto linear = request;
                linear.rhs_generation = core::RhsGeneration{partition_add(generation, 1)};
                linear.retained_generation =
                    core::NumericalGeneration{partition_add(generation, 1)};
                return partition_take(solve_discrete_known_loads(
                    data, spec, ambient,
                    KnownLoadTangent{partition_take(delta->loads(spec.circulation)),
                                     tangent->flow_time, linear},
                    input.transport.velocity.action, request, work.shared, work.local, work.kernel,
                    plan));
            }
            return partition_take(solve_discrete_known_loads(
                data, spec, ambient, std::monostate{}, input.transport.velocity.action, request,
                work.shared, work.local, work.kernel, plan));
        }();
        const auto& solved = partition_take(loads.circulation()).get();
        const auto& gamma = partition_take(solved.solution()).get().values();
        for (std::size_t i = 0; i < count; ++i) {
            const auto face = partition_take(solved.row(i)).face;
            std::size_t matches = 0;
            for (const auto& quad : a.chart.geometry.quads)
                if (quad.face == face)
                    for (auto& row : rows.values)
                        if (std::ranges::find(quad.facets, row.facet) != quad.facets.end()) {
                            ++matches;
                            row.circulation = word(gamma, i);
                            if (delta)
                                row.circulation_direction =
                                    partition_take(loads.bound_tangent(i)).direction;
                        }
            if (matches != 1)
                partition_fail(FailureCode::InvalidInput);
        }
        Items<NonpenetrationVector> zeros;
        if (delta && clock.destination.step != 1) {
            // BDF2 acts only on material that survives this transition.
            // Births use trapezoidal transport and retired points have no row.
            const auto previous = h.parent.wake.material.size();
            const auto retired = transition.material().retired_count();
            if (retired > previous)
                partition_fail(FailureCode::StaleGeneration);
            zeros.prepare(previous - retired, vector(), plan);
        }
        auto transport = partition_take(evaluate_free_wake_trial(
            input.source, clock, h.parent,
            {{data, wake.points}, ambient, tangent ? &*tangent : nullptr},
            {earlier ? &earlier->older : nullptr, {zeros.values, zeros.values}}, wake.epoch, {},
            {h.parent_loads, loads}, input.transport, work.shared, work.local, work.kernel, plan));
        return {std::move(loads), std::move(transport), std::move(rows.bytes), rows.values};
    }

    Buffer solve(Values matrix, Values rhs, const PgAeroState& current, std::size_t order,
                 std::size_t columns, std::size_t forces) {
        const auto k = partition_index(order);
        auto context = input.circulation.scales.context;
        context.cache.geometry = current.context.current;
        context.time = current.context.time;
        context.trial = current.context.diagnostics.trial.value_or(core::TrialId{0});
        const auto generation =
            partition_add(partition_mul(2, current.stamp.generation), forces == 0 ? 0 : 1);
        context.cache.matrix = core::NumericalGeneration{generation};
        context.unknown_layout = core::ScopeId{generation};
        context.residual_layout = core::ScopeId{partition_add(generation, 1)};
        auto units = allocate<double>(plan, order);
        std::ranges::fill(units.values(), 1.);
        auto x = allocate<ls::UnitDimensions>(plan, order);
        auto r = allocate<ls::UnitDimensions>(plan, order);
        constexpr ls::UnitDimensions newtons{1, 1, -2, 0, 0, 0, 0}, metres{1, 0, 0, 0, 0, 0, 0},
            velocity{1, 0, -1, 0, 0, 0, 0};
        for (std::size_t i = 0; i < order; ++i) {
            x.values()[i] = i < forces ? newtons : metres;
            r.values()[i] = forces == 0 || i < forces ? newtons : velocity;
        }
        const ls::Scales scales{units.values(), units.values(), x.values(), r.values(), context};
        const auto dense =
            partition_take(numerics::DenseReal::copy({k, k, k}, matrix, plan, operation));
        auto right = partition_take(
            numerics::DenseReal::copy({k, partition_index(columns), k}, rhs, plan, operation));
        const auto source = partition_take(numerics::PrecisionBuffer<double>::binary64(
            std::move(right), core::NumericalGeneration{generation}));
        const ls::DenseOperator op{dense, context};
        auto prepared = partition_take(ls::DensePrepared::prepare(op, scales, limits.linear, plan));
        const ls::Precision<double> precision{
            ls::RetainedPrecision{core::NumericalGeneration{partition_add(generation, 1)}},
            {},
            limits.evaluator};
        const auto solved = partition_take(
            ls::solve_linear(op, ls::Rhs{source, context, core::RhsGeneration{generation}}, scales,
                             precision, limits.accuracy, limits.linear, prepared, plan));
        auto answer = allocate<double>(plan, rhs.size());
        for (std::size_t i = 0; i < rhs.size(); ++i)
            answer.values()[i] = read(word(solved.values(), i));
        return answer;
    }
    struct Transfer {
        PgAeroMotion map;
        Buffer columns;
    };
    Transfer transfer(const PgAeroTrial& trial, const PgAeroState& current) {
        auto unit = allocate<Field>(plan, n / 3);
        auto u = allocate<Field>(plan, n / 3);
        const auto apply = [&] {
            auto delta =
                state({id, unit.values()}, {id, u.values()}, false, current.context, current.stamp);
            return partition_take(
                trial.structural_direction(delta.state, input.aero, work.kinematics, plan));
        };
        auto base = apply();
        const auto count = base.vertices.size();
        if (!count)
            partition_fail(FailureCode::InvalidInput);
        const auto nf = partition_mul(count, 3);
        if (std::cmp_greater(partition_add(nf, nw), limits.linear.maximum_order) ||
            std::cmp_greater(partition_add(nf, 1), limits.linear.maximum_rhs_columns))
            partition_fail(FailureCode::ResourceExceeded);
        auto columns = allocate<double>(plan, partition_mul(n, partition_mul(count, 3)));
        std::ranges::fill(columns.values(), 0.);
        for (std::size_t i = 0; i < n / 3; ++i) {
            unit.values()[i][0] = math.constant("1");
            const auto motion = apply();
            unit.values()[i][0] = {};
            if (motion.vertices.size() != count)
                partition_fail(FailureCode::StaleGeneration);
            for (std::size_t j = 0; j < count; ++j) {
                const auto& item = motion.vertices.values()[j];
                const auto& owner = base.vertices.values()[j];
                if (!item || !owner || item->point != owner->point)
                    partition_fail(FailureCode::StaleGeneration);
                const auto value = read(item->displacement[0]);
                for (std::size_t k = 0; k < 3; ++k)
                    columns.values()[(3 * j + k) * n + 3 * i + k] = value;
            }
        }
        return {std::move(base), std::move(columns)};
    }
    struct Rows {
        Buffer value, error;
    };
    Rows sample(const Action& action, const Transfer& map, bool variation) {
        const auto vertices = map.map.vertices.values();
        const auto nf = partition_mul(3, vertices.size());
        const auto count = partition_add(nf, nw);
        auto values = allocate<double>(plan, count);
        auto errors = allocate<double>(plan, count);
        std::ranges::fill(values.values(), 0.);
        std::ranges::fill(errors.values(), 0.);
        for (std::size_t i = 0; i < action.loads.original_count(); ++i) {
            const auto item = partition_take(variation ? action.loads.original_direction(i)
                                                       : action.loads.original(i));
            for (std::size_t j = 0; j < vertices.size(); ++j) {
                const auto& vertex = vertices[j];
                if (!vertex)
                    partition_fail(FailureCode::StaleGeneration);
                if (vertex->point == item.canonical)
                    for (std::size_t k = 0; k < 3; ++k) {
                        values.values()[3 * j + k] += center(item.force[k]);
                        errors.values()[3 * j + k] += radius(item.force[k]);
                    }
            }
        }
        for (std::size_t i = 0; i < nw / 3; ++i) {
            const auto row = partition_take(action.transport.material_row(i));
            if (variation && !row.direction)
                partition_fail(FailureCode::InvalidInput);
            const auto& data = variation ? *row.direction : row.residual;
            for (std::size_t k = 0; k < 3; ++k) {
                values.values()[nf + 3 * i + k] = center(data[k]);
                errors.values()[nf + 3 * i + k] = radius(data[k]);
            }
        }
        return {std::move(values), std::move(errors)};
    }
    Rows derivative(const PgAeroTrial& trial, const PgAeroState& current, const Transfer& map,
                    Values delta, Values particles) {
        auto q = allocate<Field>(plan, n / 3);
        auto u = allocate<Field>(plan, n / 3);
        const auto h = math.sub(model.seconds, model.previous.seconds);
        const auto lead = math.div(math.constant("3"), math.add(h, h));
        if (!delta.empty())
            for (std::size_t i = 0; i < n; ++i) {
                q.values()[i / 3][i % 3] = pg::detail::reference_binary64(math, delta[i]);
                u.values()[i / 3][i % 3] = math.mul(lead, q.values()[i / 3][i % 3]);
            }
        auto direction =
            state({id, q.values()}, {id, u.values()}, false, current.context, current.stamp);
        Items<PgWakeIncrement> increments;
        increments.prepare(wake.points.size(),
                           {wake.points.front().release, wake.points.front().point, vector()},
                           plan);
        for (std::size_t i = 0; i < wake.points.size(); ++i)
            increments.values[i] = {
                wake.points[i].release, wake.points[i].point,
                vector(particles[3 * i], particles[3 * i + 1], particles[3 * i + 2])};
        const auto joint = partition_take(trial.coupled_direction(
            direction.state, increments.values, input.aero, work.kinematics, plan));
        return sample(evaluate(trial, current, &joint), map, true);
    }

    Values initial_positions() {
        const auto& geometry = input.predictor.chart.geometry;
        const auto* start = std::get_if<ae::SinglePositions>(&geometry.current);
        if (!start || start->words.size() != partition_mul(geometry.points.size(), 3) || !n ||
            !nw || model.predictor.identity != id || model.predictor.values.size() != n / 3 ||
            input.history.parent.direction ||
            partition_take(model.patch.bound.patch().info()).identity != input.map.source())
            partition_fail(FailureCode::InvalidInput);
        if (math.compare(model.seconds,
                         pg::detail::reference_binary64(math, geometry.context.time)) != 0)
            partition_fail(FailureCode::StaleGeneration);
        return start->words;
    }
    auto rate(pg::PgSparseChartInput position, pg::PgSparseChartInput zeros) {
        return partition_take(PgFlatBdf2Correction::solve(
            model.owner, {model.seconds, position, zeros}, model.previous, model.older, zeros,
            limits.projection, plan));
    }
    PgMixedPrediction predict() {
        const auto positions = initial_positions();
        const auto zeros = allocate<Field>(plan, n / 3);
        const auto rates = rate(model.predictor, {id, zeros.values()});
        auto context = input.predictor.chart.geometry.context;
        context.current = core::GeometryGeneration{input.stamp.generation};
        context.diagnostics.trial = core::TrialId{input.stamp.generation};
        const auto now =
            state(model.predictor, rates.step().delta_velocity, true, context, input.stamp);
        auto trial = stage(now.state, positions);
        auto air = evaluate(trial, now.state, nullptr);
        return {std::move(trial), std::move(air.loads), std::move(air.transport)};
    }
    PgMixedResult run() {
        const auto& geometry = input.predictor.chart.geometry;
        const auto start = initial_positions();
        auto positions = allocate<double>(plan, start.size());
        std::ranges::copy(start, positions.values().begin());
        auto indices = allocate<std::size_t>(plan, nw / 3);
        for (std::size_t j = 0; j < nw / 3; ++j) {
            const auto point = std::ranges::find(geometry.points, wake.points[j].point);
            if (point == geometry.points.end())
                partition_fail(FailureCode::InvalidInput);
            indices.values()[j] = static_cast<std::size_t>(point - geometry.points.begin());
        }
        auto history = allocate<PgMixedIteration>(plan, limits.maximum_iterations);
        auto q = allocate<Field>(plan, n / 3);
        for (std::size_t j = 0; j < n; ++j)
            q.values()[j / 3][j % 3] = math.copy(model.predictor.values[j / 3][j % 3]);
        auto zeros = allocate<Field>(plan, n / 3);
        auto u = allocate<Field>(plan, n / 3);
        std::optional<Transfer> map;
        Buffer old_gamma;
        for (std::size_t iteration = 0; iteration < history.size(); ++iteration) {
            math.cancel();
            auto& stats = history.values()[iteration];
            stats = {};
            auto context = geometry.context;
            auto stamp = input.stamp;
            stamp.generation = partition_add(stamp.generation, iteration);
            context.current = core::GeometryGeneration{stamp.generation};
            context.diagnostics.trial = core::TrialId{stamp.generation};
            const auto rates = rate({id, q.values()}, {id, zeros.values()});
            for (std::size_t j = 0; j < n; ++j)
                u.values()[j / 3][j % 3] =
                    math.copy(rates.step().delta_velocity.values[j / 3][j % 3]);
            const PgFlatMotionSample motion{model.seconds, {id, q.values()}, {id, u.values()}};
            const auto now = state(motion.position_metres, motion.velocity_metres_per_second, true,
                                   context, stamp);
            auto trial = stage(now.state, positions.values());
            if (!map)
                map.emplace(transfer(trial, now.state));
            auto air = evaluate(trial, now.state, nullptr);
            const auto& circulation = partition_take(air.loads.circulation()).get();
            const auto& gamma = partition_take(circulation.solution()).get().values();
            auto next_gamma = allocate<double>(plan, trial.collocation_count());
            if (iteration && old_gamma.size() != next_gamma.size())
                partition_fail(FailureCode::StaleGeneration);
            for (std::size_t j = 0; j < next_gamma.size(); ++j) {
                const auto row = partition_take(circulation.row(j));
                const auto& r = row.original_residual;
                stats.normal_velocity =
                    std::max(stats.normal_velocity, checked(std::abs(center(r)) + radius(r)));
                const auto value = read(word(gamma, j));
                next_gamma.values()[j] = value;
                if (iteration)
                    stats.circulation_change = std::max(
                        stats.circulation_change, checked(std::abs(value - old_gamma.values()[j])));
            }
            old_gamma = std::move(next_gamma);
            const auto base = sample(air, *map, false);
            const auto m = base.value.size();
            const auto nf = m - nw;
            for (std::size_t j = nf; j < m; ++j)
                stats.transport =
                    std::max(stats.transport,
                             checked(std::abs(base.value.values()[j]) + base.error.values()[j]));
            const auto system = partition_take(prepare_pg_flat_structural_step(
                model.owner, {&model.patch, 1}, motion, model.previous, model.older,
                core::NumericalGeneration{stamp.generation}, limits.structure, work.structure,
                plan));
            const auto& a = system.center();
            if (system.original_rhs().size() != n || a.column_offsets().size() != n + 1)
                partition_fail(FailureCode::StaleGeneration);
            auto matrix = allocate<double>(plan, partition_mul(n, n));
            std::ranges::fill(matrix.values(), 0.);
            for (std::size_t j = 0; j < n; ++j)
                for (auto p = a.column_offsets()[j]; p < a.column_offsets()[j + 1]; ++p) {
                    const auto k = static_cast<std::size_t>(p);
                    matrix.values()[j * n + static_cast<std::size_t>(a.row_indices()[k])] =
                        a.values()[k];
                }
            auto error_budget = allocate<double>(plan, n);
            auto rhs = allocate<double>(plan, partition_mul(n, partition_add(nf, 1)));
            const auto b = map->columns.values();
            std::ranges::copy(b, rhs.values().subspan(n).begin());
            for (std::size_t i = 0; i < n; ++i) {
                auto value = read(word(system.projected_rhs(), i));
                const auto& enclosure = system.original_rhs()[i];
                auto error =
                    std::max(std::abs(value - project(enclosure.lower, limits.force_newtons)),
                             std::abs(value - project(enclosure.upper, limits.force_newtons)));
                for (std::size_t j = 0; j < nf; ++j) {
                    value += b[j * n + i] * base.value.values()[j];
                    error += std::abs(b[j * n + i]) * base.error.values()[j];
                }
                stats.momentum = std::max(stats.momentum, checked(std::abs(value) + error));
                rhs.values()[i] = value;
                error_budget.values()[i] = checked(error);
            }
            if (iteration &&
                history.values()[iteration - 1].displacement <= limits.position_metres &&
                history.values()[iteration - 1].speed_change <= limits.velocity_metres_per_second &&
                stats.circulation_change <= limits.circulation_metres_squared_per_second &&
                stats.momentum <= limits.force_newtons &&
                stats.transport <= limits.velocity_metres_per_second &&
                stats.normal_velocity <= limits.velocity_metres_per_second) {
                auto particles = allocate<double>(plan, nw);
                for (std::size_t i = 0; i < nw; ++i)
                    particles.values()[i] = positions.values()[3 * indices.values()[i / 3] + i % 3];
                auto residual = allocate<double>(plan, n);
                for (std::size_t i = 0; i < n; ++i)
                    residual.values()[i] = -rhs.values()[i];
                const auto& material = air.transport.strength.material();
                if (material.size() != nw / 3 || input.history.panels.empty())
                    partition_fail(FailureCode::InvalidInput);
                PgMixedSavedEndpoint endpoint;
                endpoint.previous_stamp = input.history.parent.wake.source.trial_stamp;
                endpoint.parent = input.history.parent.wake.source.history.parent;
                endpoint.chart = id;
                endpoint.seconds = math.copy(model.seconds);
                const auto& previous = model.previous;
                endpoint.previous_seconds = math.copy(previous.seconds);
                endpoint.previous_position = allocate<Field>(plan, n / 3);
                endpoint.previous_velocity = allocate<Field>(plan, n / 3);
                for (std::size_t j = 0; j < n / 3; ++j) {
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        endpoint.previous_position.values()[j][axis] =
                            math.copy(previous.position_metres.values[j][axis]);
                        endpoint.previous_velocity.values()[j][axis] =
                            math.copy(previous.velocity_metres_per_second.values[j][axis]);
                    }
                }
                endpoint.row_storage = std::move(air.storage);
                endpoint.rows = air.rows;
                Items<DiscreteWakePanel> panels;
                panels.prepare(input.history.panels.size(), input.history.panels.front(), plan);
                std::ranges::copy(input.history.panels, panels.values.begin());
                endpoint.panels = panels.values;
                endpoint.panel_storage = std::move(panels.bytes);
                Items<WakeMaterialPoint> points, older;
                points.prepare(material.size(), wake.points.front(), plan);
                older.prepare(material.size(), wake.points.front(), plan);
                for (std::size_t j = 0; j < material.size(); ++j) {
                    const auto tracked = partition_take(material.row(j));
                    points.values[j] = tracked.current;
                    const auto key = tracked.current.release;
                    older.values[j] =
                        tracked.parent.value_or(WakeMaterialPoint{key, key.point, {}});
                }
                endpoint.points = points.values;
                endpoint.older = older.values;
                endpoint.point_storage = std::move(points.bytes);
                endpoint.older_storage = std::move(older.bytes);
                return {std::move(q),
                        std::move(u),
                        std::move(particles),
                        std::move(residual),
                        std::move(trial),
                        std::move(air.loads),
                        std::move(air.transport),
                        std::move(history),
                        iteration + 1,
                        actions,
                        std::move(endpoint)};
            }
            if (iteration + 1 == history.size())
                break;
            // P = A^{-1} [ -R + B f, B ]. Every independent displacement
            // participates in both the particular and the homogeneous responses.
            const auto response = solve(matrix.values(), rhs.values(), now.state, n, nf + 1, 0);
            const auto p = response.values();
            auto schur = allocate<double>(plan, partition_mul(m, m));
            auto target = allocate<double>(plan, m);
            auto particles = allocate<double>(plan, nw);
            std::ranges::fill(particles.values(), 0.);
            for (std::size_t j = 0; j <= m; ++j) {
                if (j > nf)
                    particles.values()[j - nf - 1] = 1.;
                const auto data =
                    derivative(trial, now.state, *map, j <= nf ? p.subspan(j * n, n) : Values{},
                               particles.values());
                if (j > nf)
                    particles.values()[j - nf - 1] = 0.;
                for (std::size_t i = 0; i < m; ++i) {
                    const auto value = data.value.values()[i];
                    if (j == 0)
                        target.values()[i] = i < nf ? value : -base.value.values()[i] - value;
                    else
                        schur.values()[(j - 1) * m + i] =
                            i < nf ? static_cast<double>(j - 1 == i) - value : value;
                }
            }
            const auto result = solve(schur.values(), target.values(), now.state, m, 1, nf);
            const auto dw = result.values().subspan(nf);
            auto dq = allocate<double>(plan, n);
            for (std::size_t i = 0; i < n; ++i) {
                auto value = p[i];
                for (std::size_t j = 0; j < nf; ++j)
                    value += p[(j + 1) * n + i] * result.values()[j];
                dq.values()[i] = checked(value);
            }
            // Reapply the original action to the combined direction before updating.
            const auto delta = derivative(trial, now.state, *map, dq.values(), dw);
            for (std::size_t j = 0; j < n; ++j)
                for (auto slot = a.column_offsets()[j]; slot < a.column_offsets()[j + 1]; ++slot) {
                    const auto k = static_cast<std::size_t>(slot);
                    error_budget.values()[static_cast<std::size_t>(a.row_indices()[k])] +=
                        std::abs(dq.values()[j]) * system.tangent_radii()[k];
                }
            for (std::size_t i = 0; i < n; ++i) {
                auto r = -rhs.values()[i];
                for (std::size_t j = 0; j < n; ++j)
                    r += matrix.values()[j * n + i] * dq.values()[j];
                for (std::size_t j = 0; j < nf; ++j) {
                    r -= b[j * n + i] * delta.value.values()[j];
                    error_budget.values()[i] += std::abs(b[j * n + i]) * delta.error.values()[j];
                }
                stats.linear_force =
                    std::max(stats.linear_force, checked(std::abs(r) + error_budget.values()[i]));
            }
            for (std::size_t j = nf; j < m; ++j)
                stats.linear_transport =
                    std::max(stats.linear_transport,
                             checked(std::abs(base.value.values()[j] + delta.value.values()[j]) +
                                     base.error.values()[j] + delta.error.values()[j]));
            if (stats.linear_force > limits.force_newtons ||
                stats.linear_transport > limits.velocity_metres_per_second)
                partition_fail(FailureCode::LinearUnconverged);
            for (std::size_t i = 0; i < n; ++i) {
                auto& x = q.values()[i / 3][i % 3];
                x = math.add(x, pg::detail::reference_binary64(math, dq.values()[i]));
                stats.displacement = std::max(stats.displacement, std::abs(dq.values()[i]));
            }
            const auto step = math.sub(model.seconds, model.previous.seconds);
            const auto rate = math.div(math.constant("3"), math.add(step, step));
            stats.speed_change =
                project(math.mul(rate, pg::detail::reference_binary64(math, stats.displacement)),
                        limits.velocity_metres_per_second);
            for (std::size_t i = 0; i < nw; ++i) {
                auto& x = positions.values()[3 * indices.values()[i / 3] + i % 3];
                x = checked(x + dw[i]);
                stats.displacement = std::max(stats.displacement, std::abs(dw[i]));
            }
        }
        partition_fail(FailureCode::NonlinearUnconverged);
    }
};
} // namespace
core::Result<PgMixedFollowing> PgMixedResult::following(const PgMixedHistory& previous,
                                                        std::uint64_t maximum_steps,
                                                        core::ResourcePlan& plan) const& noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgMixedFollowing> {
            try {
                if (saved.previous_position.size() != position.size() ||
                    saved.previous_velocity.size() != position.size() ||
                    !saved.row_storage.size() || !position.size() ||
                    velocity.size() != position.size() || previous.parent.direction)
                    partition_fail(FailureCode::InvalidInput);
                const auto& endpoint = saved;
                const auto& material = transport.strength.material();
                const auto& before = previous.parent.wake.source;
                const auto current = partition_take(loads.source());
                const auto prior = partition_take(previous.parent_loads.source());
                if (endpoint.previous_stamp != prior.stamp ||
                    material.binding().parent_geometry != prior.geometry ||
                    material.binding().current_geometry != current.geometry)
                    partition_fail(FailureCode::StaleGeneration);
                const auto used = partition_take(
                    previous.parent_loads.verify_wake_endpoint(before, maximum_steps, plan));
                if (used >= maximum_steps)
                    partition_fail(FailureCode::ResourceExceeded);
                auto flow = previous.parent.flow;
                flow.time = partition_take(stage.known_flow_time());
                const auto& contact = partition_take(stage.contact()).get();
                const DiscreteNonpenetrationInput source{
                    contact,         endpoint.rows,
                    endpoint.panels, {endpoint.parent, transport.strength.history()},
                    current.stamp,   flow.time.stamp,
                    flow.time.side};
                partition_take(loads.verify_wake_endpoint(source, maximum_steps - used, plan));
                const auto& prior_solution =
                    partition_take(previous.parent_loads.circulation()).get();
                return PgMixedFollowing{{endpoint.seconds,
                                         {endpoint.chart, position.values()},
                                         {endpoint.chart, velocity.values()}},
                                        {endpoint.previous_seconds,
                                         {endpoint.chart, endpoint.previous_position.values()},
                                         {endpoint.chart, endpoint.previous_velocity.values()}},
                                        source,
                                        flow,
                                        {contact, endpoint.points},
                                        {before.contact, endpoint.older,
                                         transport.trapezoid ? &*transport.trapezoid : nullptr},
                                        material,
                                        loads,
                                        prior_solution,
                                        partition_take(loads.total_force()),
                                        partition_take(loads.total_moment()),
                                        partition_take(loads.moment_origin())};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
namespace {
void verify_initial_circulation(const CasePgBareJ1System& state, const DiscreteKnownLoads& loads) {
    const auto& initial = partition_take(loads.circulation()).get();
    const auto& solution = partition_take(initial.solution()).get();
    const auto& gamma = solution.values();
    const auto retained = state.circulation();
    if (solution.certificate().context() != state.circulation_context() ||
        gamma.generation() != state.circulation_generation() || gamma.shape().columns != 1 ||
        !std::cmp_equal(gamma.shape().rows, retained.size()))
        partition_fail(FailureCode::StaleGeneration);
    const auto bits = [](double x) { return std::bit_cast<std::uint64_t>(x); };
    for (std::size_t i = 0; i < retained.size(); ++i) {
        const auto current = word(gamma, i);
        const auto& saved = retained[i].words;
        if (partition_take(initial.row(i)).face != retained[i].face ||
            current.index() != saved.index())
            partition_fail(FailureCode::StaleGeneration);
        if (const auto* one = std::get_if<ae::SingleWord>(&current)) {
            if (bits(one->value) != bits(std::get<ae::SingleWord>(saved).value))
                partition_fail(FailureCode::StaleGeneration);
        } else {
            const auto a = std::get<ae::DoubleWord>(current);
            const auto b = std::get<ae::DoubleWord>(saved);
            if (bits(a.high) != bits(b.high) || bits(a.low) != bits(b.low))
                partition_fail(FailureCode::StaleGeneration);
        }
    }
}
void reconcile_stencil(const PgMixedEarlier& history, const PgMixedStructure& model, std::size_t n,
                       pg::detail::ReferenceArithmetic& math) {
    if (!history.motion)
        return;
    const auto verify = [&](const PgFlatMotionSample& expected,
                            const PgFlatMotionSample& supplied) {
        if (math.compare(expected.seconds, supplied.seconds) != 0)
            partition_fail(FailureCode::StaleGeneration);
        const auto compare = [&](pg::PgSparseChartInput a, pg::PgSparseChartInput b) {
            if (a.identity != b.identity || a.values.size() != n || b.values.size() != n)
                partition_fail(FailureCode::StaleGeneration);
            for (std::size_t i = 0; i < n; ++i)
                for (std::size_t k = 0; k < 3; ++k)
                    if (math.compare(a.values[i][k], b.values[i][k]) != 0)
                        partition_fail(FailureCode::StaleGeneration);
        };
        compare(expected.position_metres, supplied.position_metres);
        compare(expected.velocity_metres_per_second, supplied.velocity_metres_per_second);
    };
    verify((*history.motion)[0], model.previous);
    verify((*history.motion)[1], model.older);
}
template <class Output>
core::Result<Output> advance(const PgMixedStructure& model, bool first, const PgMixedStage& input,
                             const PgMixedLimits& limits, PgMixedWorkspace& work,
                             core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Output> {
            try {
                if (first == std::holds_alternative<PgMixedEarlier>(input.history.earlier))
                    partition_fail(FailureCode::InvalidInput);
                if (!input.predictor.wake || !limits.maximum_iterations ||
                    !limits.maximum_actions || limits.linear.maximum_refinements > 5 ||
                    limits.linear.maximum_order < 0 || limits.linear.maximum_rhs_columns < 1)
                    partition_fail(FailureCode::InvalidInput);
                for (const auto cap :
                     {limits.force_newtons, limits.velocity_metres_per_second,
                      limits.position_metres, limits.circulation_metres_squared_per_second})
                    if (!std::isfinite(cap) || cap <= 0)
                        partition_fail(FailureCode::InvalidInput);
                pg::detail::ReferenceArithmetic math{limits.projection, plan};
                math.cancel();
                const auto& chart = model.owner.chart();
                const auto n = partition_mul(3, chart.free_columns().size());
                math.admit(
                    partition_add(pg::detail::reference_live_rationals, partition_mul(n, 17)));
                const auto& wake = *input.predictor.wake;
                if (std::cmp_greater(n, limits.linear.maximum_order) ||
                    std::cmp_greater(partition_mul(3, wake.points.size()),
                                     limits.linear.maximum_order))
                    partition_fail(FailureCode::ResourceExceeded);
                if (const auto* past = std::get_if<PgMixedEarlier>(&input.history.earlier))
                    reconcile_stencil(*past, model, n / 3, math);
                Solver solver{model,
                              input,
                              limits,
                              work,
                              plan,
                              math,
                              wake,
                              chart,
                              n,
                              partition_mul(3, wake.points.size()),
                              partition_take(chart.identity())};
                if constexpr (std::is_same_v<Output, PgMixedPrediction>)
                    return solver.predict();
                else
                    return solver.run();
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
} // namespace
core::Result<PgMixedResult> solve_pg_mixed_newton(const PgMixedStructure& model,
                                                  const PgMixedStage& input,
                                                  const PgMixedLimits& limits,
                                                  PgMixedWorkspace& work,
                                                  core::ResourcePlan& plan) noexcept {
    return advance<PgMixedResult>(model, false, input, limits, work, plan);
}
core::Result<PgMixedPrediction> predict_pg_mixed_step(const PgMixedStructure& model,
                                                      const PgMixedStage& input,
                                                      const PgMixedLimits& limits,
                                                      PgMixedWorkspace& work,
                                                      core::ResourcePlan& plan) noexcept {
    return advance<PgMixedPrediction>(model, false, input, limits, work, plan);
}

core::Result<PgMixedResult> solve_pg_mixed_first(const PgMixedFirstStructure& model,
                                                 const PgMixedStage& input,
                                                 const PgMixedLimits& limits,
                                                 PgMixedWorkspace& work,
                                                 core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<PgMixedResult> {
            try {
                const auto* solved = std::get_if<std::reference_wrapper<const CasePgBareJ1State>>(
                    &input.history.earlier);
                if (!solved || model.owner.motion() || !input.history.parent.wake.material.empty())
                    partition_fail(FailureCode::InvalidInput);
                const auto& startup = solved->get().initial();
                const auto& derivative = solved->get().derivatives();
                const auto& chart = model.owner.chart();
                const auto id = partition_take(chart.identity());
                const auto& address = input.predictor.address;
                const auto& intervals = input.predictor.clock.intervals;
                const auto parent = partition_take(input.history.parent_loads.source());
                if (startup.chart() != id || startup.patch() != input.map.source() ||
                    startup.origin().geometry != parent.geometry ||
                    startup.origin().stamp != parent.stamp ||
                    startup.origin().context != parent.context ||
                    startup.start_id() != input.history.parent.wake.source.history.parent ||
                    address.step != 1 || address.interval >= intervals.size() ||
                    !io::detail::same_identity(startup.case_identity(), model.owner.source()))
                    partition_fail(FailureCode::StaleGeneration);
                verify_initial_circulation(startup, input.history.parent_loads);
                const auto& interval =
                    intervals.values()[static_cast<std::size_t>(address.interval)];
                const auto free = chart.free_columns();
                pg::detail::ReferenceArithmetic math{limits.projection, plan};
                math.cancel();
                math.admit(partition_add(pg::detail::reference_live_rationals,
                                         partition_mul(12, free.size())));
                const auto now = math.add(interval.begin, interval.step);
                const auto older = math.sub(interval.begin, interval.step);
                const auto from_word = [&](double x) {
                    return pg::detail::reference_binary64(math, x);
                };
                const auto exact = [&](const pg::PgCartesianWords& values, std::size_t j) {
                    const auto high = from_word(values.high[j]);
                    return values.low.empty() ? math.copy(high)
                                              : math.add(high, from_word(values.low[j]));
                };
                auto q = allocate<Field>(plan, free.size()), v = allocate<Field>(plan, free.size());
                auto oq = allocate<Field>(plan, free.size()),
                     ov = allocate<Field>(plan, free.size());
                for (std::size_t k = 0; k < free.size(); ++k) {
                    const auto offset = partition_mul(3, static_cast<std::uint64_t>(free[k]));
                    if (partition_add(offset, 3) > derivative.layout.acceleration)
                        partition_fail(FailureCode::StaleGeneration);
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto j = offset + axis;
                        const auto a = word(derivative.solved.values(), j);
                        const auto acceleration =
                            std::holds_alternative<ae::SingleWord>(a)
                                ? from_word(read(a))
                                : math.add(from_word(std::get<ae::DoubleWord>(a).high),
                                           from_word(std::get<ae::DoubleWord>(a).low));
                        auto& p = q.values()[k][axis];
                        auto& u = v.values()[k][axis];
                        p = exact(startup.position(), j);
                        u = exact(startup.velocity(), j);
                        oq.values()[k][axis] = math.sub(p, math.mul(interval.step, u));
                        ov.values()[k][axis] = math.sub(u, math.mul(interval.step, acceleration));
                    }
                }
                return advance<PgMixedResult>({model.owner,
                                               model.patch,
                                               {interval.begin, {id, q.values()}, {id, v.values()}},
                                               {older, {id, oq.values()}, {id, ov.values()}},
                                               now,
                                               model.predictor},
                                              true, input, limits, work, plan);
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
} // namespace uvlas::coupling::detail
