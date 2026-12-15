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
} // namespace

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
                for (const auto& input :
                     {now.position_metres, now.velocity_metres_per_second, last.position_metres,
                      last.velocity_metres_per_second, older.position_metres,
                      older.velocity_metres_per_second, step.delta_position, step.delta_velocity}) {
                    if (input.identity != id)
                        partition_fail(core::FailureCode::StaleGeneration);
                    if (input.values.size() != count)
                        partition_fail(core::FailureCode::InvalidInput);
                }
                // Eight inputs and four outputs/scratch in free coordinates.
                // Original buffers include the two residual bounds per entry,
                // two mass actions and lifted placement, direction and rates.
                const auto native = partition_add(count, chart.pivots().size());
                const auto live = partition_add(
                    pg::detail::reference_live_rationals,
                    partition_add(partition_mul(36, count), partition_mul(30, native)));
                math.admit(live);
                const auto h = math.sub(now.seconds, last.seconds);
                if (h.sign() <= 0 || math.compare(h, math.sub(last.seconds, older.seconds)) != 0)
                    partition_fail(core::FailureCode::InvalidInput);
                const auto inv = math.div(math.constant("1"), math.add(h, h));
                const auto lead = math.mul(math.constant("3"), inv);
                const auto difference = [&](const ExactRational& a, const ExactRational& b,
                                            const ExactRational& c) {
                    return math.add(math.mul(lead, math.sub(a, b)), math.mul(inv, math.sub(c, b)));
                };
                auto kinematic = allocate<PgCartesianExactPosition>(count, plan);
                auto delta_kinematic = allocate<PgCartesianExactPosition>(count, plan);
                auto acceleration = allocate<PgCartesianExactPosition>(count, plan);
                auto delta_acceleration = allocate<PgCartesianExactPosition>(count, plan);
                for (std::size_t i = 0; i < count; ++i)
                    for (std::size_t axis = 0; axis < 3; ++axis) {
                        const auto& speed = now.velocity_metres_per_second.values[i][axis];
                        const auto& change = step.delta_velocity.values[i][axis];
                        kinematic.values()[i][axis] =
                            math.sub(difference(now.position_metres.values[i][axis],
                                                last.position_metres.values[i][axis],
                                                older.position_metres.values[i][axis]),
                                     speed);
                        acceleration.values()[i][axis] =
                            difference(speed, last.velocity_metres_per_second.values[i][axis],
                                       older.velocity_metres_per_second.values[i][axis]);
                        delta_kinematic.values()[i][axis] =
                            math.sub(math.mul(lead, step.delta_position.values[i][axis]), change);
                        delta_acceleration.values()[i][axis] = math.mul(lead, change);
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

} // namespace uvlas::coupling::detail
