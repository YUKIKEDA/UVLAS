#include "case_pg_flat_momentum.hpp"

#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
using pg::ExactRational;
using pg::PgCartesianExactPosition;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_mul;
using pg::detail::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;

template <class T>
auto allocate(std::uint64_t count, core::ResourcePlan& plan) {
    return partition_take(plan.allocate<T>(partition_index(count), operation));
}
void validate_field(const pg::PgSparseChartInput& input, const pg::PgSparseChartIdentity& id,
                    std::size_t count) {
    if (input.identity != id)
        partition_fail(core::FailureCode::StaleGeneration);
    if (input.values.size() != count)
        partition_fail(core::FailureCode::InvalidInput);
}

void validate_motion(const PgFlatMotionSample& now, const PgFlatMotionSample& last,
                     const PgFlatMotionSample& older, const pg::PgSparseChartInput& position,
                     const pg::PgSparseChartIdentity& id, std::size_t count) {
    for (const auto& input : {now.position_metres, now.velocity_metres_per_second,
                              last.position_metres, last.velocity_metres_per_second,
                              older.position_metres, older.velocity_metres_per_second, position})
        validate_field(input, id, count);
}

struct Formula {
    pg::detail::ReferenceArithmetic& math;
    ExactRational lead, inv;
    [[nodiscard]] ExactRational difference(const ExactRational& a, const ExactRational& b,
                                           const ExactRational& c) const {
        return math.add(math.mul(lead, math.sub(a, b)), math.mul(inv, math.sub(c, b)));
    }
};

Formula bdf2(pg::detail::ReferenceArithmetic& math, const PgFlatMotionSample& now,
             const PgFlatMotionSample& last, const PgFlatMotionSample& older) {
    const auto h = math.sub(now.seconds, last.seconds);
    if (h.sign() <= 0 || math.compare(h, math.sub(last.seconds, older.seconds)) != 0)
        partition_fail(core::FailureCode::InvalidInput);
    auto inv = math.div(math.constant("1"), math.add(h, h));
    return {math, math.mul(math.constant("3"), inv), std::move(inv)};
}
} // namespace

core::Result<PgFlatBdf2Correction> PgFlatBdf2Correction::solve(
    const CasePgChart& owner, const PgFlatMotionSample& current, const PgFlatMotionSample& previous,
    const PgFlatMotionSample& older, pg::PgSparseChartInput delta_position,
    const pg::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatBdf2Correction> {
            try {
                pg::detail::ReferenceArithmetic math{limits, plan};
                math.cancel();
                if (owner.motion() != nullptr)
                    partition_fail(core::FailureCode::Unsupported);
                const auto& chart = owner.chart();
                const auto count = chart.free_columns().size();
                validate_motion(current, previous, older, delta_position,
                                partition_take(chart.identity()), count);
                math.admit(
                    partition_add(pg::detail::reference_live_rationals, partition_mul(24, count)));
                const auto formula = bdf2(math, current, previous, older);
                auto velocity = allocate<PgCartesianExactPosition>(count, plan);
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t k = 0; k < 3; ++k) {
                        // With history held fixed, D_h(q + delta q) is the updated velocity.
                        const auto v =
                            formula.difference(math.add(current.position_metres.values[i][k],
                                                        delta_position.values[i][k]),
                                               previous.position_metres.values[i][k],
                                               older.position_metres.values[i][k]);
                        velocity.values()[i][k] =
                            math.sub(v, current.velocity_metres_per_second.values[i][k]);
                    }
                math.cancel();
                return PgFlatBdf2Correction{current, previous, older, delta_position,
                                            std::move(velocity)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<PgFlatMomentum>
evaluate_pg_flat_momentum(const CasePgChart& owner, std::span<const CasePgFlatTrialPatch> patches,
                          const PgFlatBdf2Step& step, const PgFlatMomentumLimits& limits,
                          core::Workspace& workspace, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatMomentum> {
            try {
                pg::detail::ReferenceArithmetic math{limits.assembly, plan};
                math.cancel();
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                const auto count = chart.free_columns().size();
                const auto& now = step.current;
                const auto& last = step.previous;
                const auto& older = step.older;
                validate_motion(now, last, older, step.delta_position, id, count);
                validate_field(step.delta_velocity, id, count);
                // Eight inputs and four outputs/scratch in free coordinates.
                // Original buffers include the two residual bounds per entry,
                // two mass actions and lifted placement, direction and rates.
                const auto native = partition_add(count, chart.pivots().size());
                const auto live = partition_add(
                    pg::detail::reference_live_rationals,
                    partition_add(partition_mul(36, count), partition_mul(30, native)));
                math.admit(live);
                const auto formula = bdf2(math, now, last, older);
                auto kinematic = allocate<PgCartesianExactPosition>(count, plan);
                auto delta_kinematic = allocate<PgCartesianExactPosition>(count, plan);
                auto acceleration = allocate<PgCartesianExactPosition>(count, plan);
                auto delta_acceleration = allocate<PgCartesianExactPosition>(count, plan);
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto& speed = now.velocity_metres_per_second.values[i][axis];
                        const auto& change = step.delta_velocity.values[i][axis];
                        kinematic.values()[i][axis] =
                            math.sub(formula.difference(now.position_metres.values[i][axis],
                                                        last.position_metres.values[i][axis],
                                                        older.position_metres.values[i][axis]),
                                     speed);
                        acceleration.values()[i][axis] = formula.difference(
                            speed, last.velocity_metres_per_second.values[i][axis],
                            older.velocity_metres_per_second.values[i][axis]);
                        delta_kinematic.values()[i][axis] = math.sub(
                            math.mul(formula.lead, step.delta_position.values[i][axis]), change);
                        delta_acceleration.values()[i][axis] = math.mul(formula.lead, change);
                    }
                auto chart_call = limits.chart_call;
                auto trial_limits = limits.trial;
                auto action = limits.action_call;
                for (auto* call : {&chart_call, &trial_limits.arithmetic,
                                   &trial_limits.constraint_call, &action}) {
                    call->cancellation = limits.assembly.cancellation;
                    math.reserve_nested_rationals(call->algebra, live);
                }
                const auto placement =
                    partition_take(chart.lift(now.position_metres, chart_call, workspace, plan));
                const auto trial = partition_take(CasePgFlatTrial::prepare(
                    owner, patches, {id, placement.values()}, trial_limits, workspace, plan));
                math.reserve_nested_rationals(chart_call.algebra, trial.retained_rationals());
                math.leaf_limits = math.limits.algebra;
                math.admit(partition_add(live, trial.retained_rationals()));
                const auto inertia = [&](const auto& rate) {
                    const auto physical = partition_take(
                        chart.tangent({id, rate.values()}, chart_call, workspace, plan));
                    return partition_take(
                        trial.original_mass_action({id, physical.values()}, action, plan));
                };
                const auto mass = inertia(acceleration);
                const auto delta_mass = inertia(delta_acceleration);
                const auto direction =
                    partition_take(chart.tangent(step.delta_position, chart_call, workspace, plan));
                auto elastic = partition_take(trial.apply({id, direction.values()}, action, plan));
                const auto force = trial.residual();
                if (force.values.size() != native || elastic.size() != native ||
                    mass.original_kg_metres.size() != native ||
                    delta_mass.original_kg_metres.size() != native)
                    partition_fail(core::FailureCode::StaleGeneration);
                auto residual = allocate<pg::PgShellCartesianEnclosure>(native, plan);
                for (std::size_t i = 0; i < native; ++i)
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto& load = force.values[i][axis];
                        const auto& value = mass.original_kg_metres.values()[i][axis];
                        residual.values()[i][axis] = {math.add(load.lower, value),
                                                      math.add(load.upper, value)};
                        auto& tangent = elastic.values()[i][axis];
                        tangent =
                            math.add(tangent, delta_mass.original_kg_metres.values()[i][axis]);
                    }
                auto dual = partition_take(
                    chart.transpose({id, elastic.values()}, chart_call, workspace, plan));
                math.cancel();
                std::optional<pg::PgPreparedPatchIdentity> single;
                if (patches.size() == 1)
                    single = partition_take(patches.front().bound.patch().info()).identity;
                return PgFlatMomentum{id,
                                      std::move(kinematic),
                                      std::move(delta_kinematic),
                                      std::move(residual),
                                      std::move(dual),
                                      std::move(elastic),
                                      patches.front().bound.source(),
                                      single,
                                      math.copy(now.seconds)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

core::Result<pg::detail::PgFlatSparseTangent>
assemble_pg_flat_bdf2_tangent(const CasePgFlatTrial& trial, const ExactRational& step_seconds,
                              const PgFlatEffectiveLimits& limits,
                              core::ResourcePlan& plan) noexcept {
    using Tangent = pg::detail::PgFlatSparseTangent;
    using Entry = pg::detail::PgFlatNativeStiffnessEntry;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Tangent> {
            try {
                pg::detail::ReferenceArithmetic math{limits.assembly, plan};
                math.cancel();
                if (step_seconds.sign() <= 0)
                    partition_fail(core::FailureCode::InvalidInput);
                const auto original = trial.residual();
                const auto count = original.values.size();
                if (count == 0)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto triangle = partition_mul(count, partition_add(count, 1)) / 2;
                const auto entries = partition_mul(3, triangle);
                if (entries > limits.maximum_entries)
                    partition_fail(core::FailureCode::ResourceExceeded);
                const auto scratch = partition_add(entries, partition_mul(6, count));
                math.admit(partition_add(pg::detail::reference_live_rationals,
                                         partition_add(scratch, trial.retained_rationals())));
                const auto scale =
                    math.square(math.div(math.constant("3"), math.add(step_seconds, step_seconds)));
                auto mass = allocate<Entry>(entries, plan);
                {
                    auto columns = allocate<PgCartesianExactPosition>(count, plan);
                    // The scalar consistent mass is repeated on x,y,z. A single
                    // action probes up to three distinct columns without mixing them.
                    for (std::size_t first = 0; first < count; first += 3) {
                        const auto width = std::min<std::size_t>(3, count - first);
                        for (std::size_t axis = 0; axis < width; ++axis)
                            columns.values()[first + axis][axis] = math.constant("1");
                        auto call = limits.assembly;
                        call.maximum_scalar_operations -= math.scalar_operations;
                        call.maximum_partition_visits -= math.partition_visits;
                        math.reserve_nested_rationals(call.algebra, entries);
                        const auto evaluated = partition_take(trial.original_mass_action(
                            {original.chart, columns.values()}, call, plan));
                        math.charge(evaluated.work.scalar_operations);
                        math.visit(evaluated.work.partition_visits);
                        for (std::size_t axis = 0; axis < width; ++axis) {
                            const auto j = first + axis;
                            columns.values()[j][axis] = {};
                            for (std::size_t i = 0; i < count; ++i) {
                                math.visit(1);
                                const auto hi = std::max(i, j), lo = std::min(i, j);
                                // Reserve three consecutive triangular columns per
                                // scalar column. The first axis holds the mass until checked.
                                const auto offset = 3 * (hi * (hi + 1) / 2) + lo;
                                const auto& value = evaluated.original_kg_metres.values()[i][axis];
                                auto& stored = mass.values()[offset].newtons_per_metre;
                                if (i >= j)
                                    stored = math.copy(value);
                                else if (math.compare(value, stored) != 0)
                                    partition_fail(core::FailureCode::PrecisionUnresolved);
                            }
                        }
                    }
                }
                std::size_t used = 0;
                for (std::size_t j = 0; j < count; ++j) {
                    const auto base = 3 * (j * (j + 1) / 2);
                    for (std::size_t i = 0; i <= j; ++i) {
                        const auto scaled =
                            math.mul(mass.values()[base + i].newtons_per_metre, scale);
                        if (scaled.sign() != 0)
                            for (std::size_t axis = 0; axis < 3; ++axis)
                                mass.values()[base + axis * (j + 1) + i] = {
                                    partition_index(3 * i + axis), partition_index(3 * j + axis),
                                    math.copy(scaled)};
                    }
                }
                for (auto& item : mass.values()) {
                    math.visit(1);
                    if (item.newtons_per_metre.sign() == 0)
                        continue;
                    if (&item != &mass.values()[used])
                        mass.values()[used] = std::move(item);
                    ++used;
                }
                auto elastic = limits.elastic_call;
                elastic.cancellation = limits.assembly.cancellation;
                math.reserve_nested_rationals(elastic.algebra, entries);
                auto matrix = partition_take(trial.assemble_native_tangent(
                    limits.maximum_entries, elastic, plan,
                    pg::detail::PgFlatTangentAssembly::BoundedDyadic));
                auto merge = limits.assembly;
                merge.maximum_scalar_operations -= math.scalar_operations;
                merge.maximum_partition_visits -= math.partition_visits;
                math.reserve_nested_rationals(
                    merge.algebra, partition_add(trial.retained_rationals(), entries - used));
                partition_take(matrix.append(0, partition_index(count), mass.values().first(used),
                                             merge, plan));
                return matrix;
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
core::Result<pg::detail::PgFlatReducedSystem> prepare_pg_flat_structural_step(
    const CasePgChart& owner, std::span<const CasePgFlatTrialPatch> patches,
    const PgFlatMotionSample& current, const PgFlatMotionSample& previous,
    const PgFlatMotionSample& older, core::NumericalGeneration rhs_generation,
    const PgFlatStructuralLimits& limits, core::Workspace& workspace,
    core::ResourcePlan& plan) noexcept {
    using System = pg::detail::PgFlatReducedSystem;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<System> {
            try {
                pg::detail::ReferenceArithmetic math{limits.motion.assembly, plan};
                math.cancel();
                if (owner.motion() != nullptr)
                    partition_fail(core::FailureCode::Unsupported);
                const auto& chart = owner.chart();
                const auto id = partition_take(chart.identity());
                const auto free = chart.free_columns().size();
                const auto native = partition_add(free, chart.pivots().size());
                const auto sources = partition_mul(18, free);
                const auto live = partition_add(partition_mul(21, free), partition_mul(15, native));
                math.admit(partition_add(pg::detail::reference_live_rationals, live));
                for (const auto* sample : {&current, &previous, &older}) {
                    validate_field(sample->position_metres, id, free);
                    validate_field(sample->velocity_metres_per_second, id, free);
                }
                const auto formula = bdf2(math, current, previous, older);
                auto cap = [&](pg::PgReferenceLimits& call, std::uint64_t held) {
                    call.cancellation = limits.motion.assembly.cancellation;
                    math.reserve_nested_rationals(call.algebra, held);
                };
                auto trial_limits = limits.motion.trial;
                cap(trial_limits.arithmetic, sources);
                cap(trial_limits.constraint_call, sources);
                auto chart_call = limits.motion.chart_call;
                cap(chart_call, sources);
                const auto trial = [&] {
                    const auto placement = partition_take(
                        chart.lift(current.position_metres, chart_call, workspace, plan));
                    return partition_take(CasePgFlatTrial::prepare(
                        owner, patches, {id, placement.values()}, trial_limits, workspace, plan));
                }();
                math.leaf_limits = math.limits.algebra;
                math.admit(partition_add(pg::detail::reference_live_rationals,
                                         partition_add(live, trial.retained_rationals())));
                auto residual = allocate<pg::PgShellCartesianEnclosure>(native, plan);
                {
                    // D_h u + a R_k = a D_h r + (-4 u_previous + u_older)/(2h).
                    // Do not difference historical positions in place of the accepted velocities.
                    auto acceleration = allocate<PgCartesianExactPosition>(free, plan);
                    for (std::size_t i = 0; i < free; ++i)
                        for (std::size_t k = 0; k < 3; ++k) {
                            const auto speed =
                                formula.difference(current.position_metres.values[i][k],
                                                   previous.position_metres.values[i][k],
                                                   older.position_metres.values[i][k]);
                            acceleration.values()[i][k] = formula.difference(
                                speed, previous.velocity_metres_per_second.values[i][k],
                                older.velocity_metres_per_second.values[i][k]);
                        }
                    auto lift = limits.motion.chart_call;
                    cap(lift, partition_add(live, trial.retained_rationals()));
                    const auto full = partition_take(
                        chart.tangent({id, acceleration.values()}, lift, workspace, plan));
                    auto mass = limits.motion.action_call;
                    cap(mass, partition_add(partition_mul(21, free), partition_mul(6, native)));
                    const auto inertia =
                        partition_take(trial.original_mass_action({id, full.values()}, mass, plan));
                    const auto force = trial.residual();
                    if (force.values.size() != native ||
                        inertia.original_kg_metres.size() != native)
                        partition_fail(core::FailureCode::StaleGeneration);
                    for (std::size_t i = 0; i < residual.size(); ++i)
                        for (std::size_t k = 0; k < 3; ++k) {
                            const auto& value = inertia.original_kg_metres.values()[i][k];
                            const auto& row = force.values[i][k];
                            residual.values()[i][k] = {math.add(value, row.lower),
                                                       math.add(value, row.upper)};
                        }
                }
                const auto retained = partition_add(sources, partition_mul(6, native));
                auto assembly = limits.effective;
                cap(assembly.assembly, retained);
                cap(assembly.elastic_call, retained);
                const auto step = math.sub(current.seconds, previous.seconds);
                const auto tangent =
                    partition_take(assemble_pg_flat_bdf2_tangent(trial, step, assembly, plan));
                auto reduction = limits.reduction;
                const auto held =
                    partition_add(retained, partition_add(trial.retained_rationals(),
                                                          tangent.retained_rational_slots()));
                for (auto* call :
                     {&reduction.assembly, &reduction.chart_call, &reduction.tangent_call})
                    cap(*call, held);
                return pg::detail::PgFlatReducedSystem::prepare(chart, {id, residual.values()},
                                                                tangent, rhs_generation, reduction,
                                                                workspace, plan);
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}
} // namespace uvlas::coupling::detail
