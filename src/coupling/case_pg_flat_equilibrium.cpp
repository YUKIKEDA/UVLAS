#include "case_pg_flat_equilibrium.hpp"

#include "case_pg_flat_displacement.hpp"
#include "case_pg_flat_reaction_observation.hpp"
#include "structure/pg_reference_arithmetic.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
namespace {
namespace ls = numerics::linear;
namespace pg = structure;
using core::FailureCode;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_index;
using pg::detail::partition_take;
constexpr auto operation = core::Operation::AdvanceTrial;
using Observation =
    std::variant<std::monostate, CasePgFlatDisplacement, CasePgFlatReactionObservation>;

core::PlannedBuffer<Observation>
prepare_observations(const io::SiCase& source, const CasePgChart& chart,
                     std::span<const CasePgFlatObservationLimit> observations,
                     const CasePgFlatEquilibriumLimits& limits, core::Workspace& workspace,
                     core::ResourcePlan& plan) {
    auto prepared =
        partition_take(plan.allocate<Observation>(partition_index(observations.size()), operation));
    for (std::size_t index = 0; index < observations.size(); ++index) {
        const auto& declaration = observations[index];
        if (declaration.kind == CasePgFlatObservationKind::Displacement) {
            prepared.values()[index] = partition_take(CasePgFlatDisplacement::prepare(
                source, chart, declaration.id, limits.trial.arithmetic, plan));
        } else {
            prepared.values()[index] = partition_take(CasePgFlatReactionObservation::prepare(
                source, chart, declaration.id, limits.reaction, workspace, plan));
        }
    }
    return prepared;
}

struct Observations {
    core::PlannedBuffer<CasePgFlatEquilibriumObservation> values;
    core::PlannedBuffer<CasePgFlatConvergenceObservation> views;
};

Observations recover_observations(const CasePgChart& chart, const CasePgFlatIterate& iterate,
                                  std::span<const Observation> prepared,
                                  const pg::PgReferenceLimits& limits, core::Workspace& workspace,
                                  core::ResourcePlan& plan) {
    const auto count = partition_index(prepared.size());
    auto values = partition_take(plan.allocate<CasePgFlatEquilibriumObservation>(count, operation));
    auto views = partition_take(plan.allocate<CasePgFlatConvergenceObservation>(count, operation));
    for (std::size_t index = 0; index < prepared.size(); ++index) {
        const auto& observer = prepared[index];
        auto& value = values.values()[index];
        if (const auto* displacement = std::get_if<CasePgFlatDisplacement>(&observer)) {
            auto observed =
                partition_take(displacement->recover(chart, iterate.placement(), limits, plan));
            value.id = observed.id;
            value.kind = CasePgFlatObservationKind::Displacement;
            std::move(observed.displacement_metres.begin(), observed.displacement_metres.end(),
                      value.values.begin());
            views.values()[index] = {value.id, std::span{value.values}.first(3)};
        } else {
            const auto* reaction = std::get_if<CasePgFlatReactionObservation>(&observer);
            if (!reaction)
                partition_fail(FailureCode::StaleGeneration);
            auto observed = partition_take(reaction->recover(
                chart, iterate.placement(), iterate.trial().residual(), limits, workspace, plan));
            value = {observed.id, CasePgFlatObservationKind::Reaction, std::move(observed.values)};
            views.values()[index] = {value.id, value.values};
        }
    }
    return {std::move(values), std::move(views)};
}

ls::Context linear_context(const CasePgFlatEquilibriumLinear& linear, std::uint64_t iteration) {
    auto context = linear.seed;
    context.trial = core::TrialId{partition_add(context.trial.value(), iteration)};
    context.cache.matrix =
        core::NumericalGeneration{partition_add(context.cache.matrix.value(), iteration)};
    context.cache.sparsity =
        core::SparsityGeneration{partition_add(context.cache.sparsity.value(), iteration)};
    return context;
}
} // namespace

core::Result<CasePgFlatEquilibriumOutcome> solve_case_pg_flat_equilibrium(
    const io::SiCase& source, const CasePgChart& owner,
    std::span<const CasePgFlatTrialPatch> inputs, const pg::ExactRational& force_reference,
    const CasePgFlatEquilibriumLinear& linear, const CasePgFlatEquilibriumLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEquilibriumOutcome> {
            try {
                if (linear.seed.time != 0 || force_reference.sign() < 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto& arithmetic = limits.trial.arithmetic;
                const auto policy = partition_take(
                    prepare_case_pg_flat_newton_policy(source, owner, arithmetic, plan));
                const auto convergence = partition_take(
                    CasePgFlatConvergence::prepare(source, policy, arithmetic, plan));
                const auto prepared = prepare_observations(
                    source, owner, convergence.observation_limits(), limits, workspace, plan);
                const auto& chart = owner.chart();
                auto reduction_limits = limits.reduction;
                reduction_limits.assembly.cancellation = arithmetic.cancellation;
                reduction_limits.chart_call.cancellation = arithmetic.cancellation;
                reduction_limits.tangent_call.cancellation = arithmetic.cancellation;
                auto current = partition_take(CasePgFlatIterate::reference(
                    source, owner, inputs, limits.trial, workspace, plan));
                auto trial_id = linear.seed.trial;
                std::optional<Observations> previous;
                std::optional<core::TrialId> previous_id;
                std::optional<CasePgFlatConvergenceReport> report;
                using Stage = CasePgFlatEquilibriumStage;
                auto stage = Stage::AssembleTangent;
                try {
                    for (std::uint64_t i = 0; i < policy.newton().maximum_iterations; ++i) {
                        stage = Stage::AssembleTangent;
                        if (arithmetic.cancellation.stop_requested())
                            partition_fail(FailureCode::Cancelled);
                        const auto context = linear_context(linear, i);
                        auto pattern = partition_take(current.trial().assemble_native_tangent(
                            limits.maximum_original_stiffness_entries, arithmetic, plan,
                            i == 0 ? pg::detail::PgFlatTangentAssembly::Exact
                                   : pg::detail::PgFlatTangentAssembly::BoundedDyadic));
                        stage = Stage::ReduceSystem;
                        auto reduced = partition_take(pg::detail::PgFlatReducedSystem::prepare(
                            chart, current.trial().residual(), pattern,
                            core::NumericalGeneration{
                                partition_add(linear.first_rhs_buffer.value(), i)},
                            reduction_limits, workspace, plan));
                        stage = Stage::SolveCorrection;
                        const ls::SparseOperator matrix{reduced.center(), context};
                        const ls::Rhs<double> rhs{
                            reduced.projected_rhs(), context,
                            core::RhsGeneration{partition_add(linear.first_rhs.value(), i)}};
                        const auto scales =
                            partition_take(policy.scales(policy.chart_identity(), context));
                        const ls::Precision<double> precision{
                            ls::RetainedPrecision{core::NumericalGeneration{
                                partition_add(linear.first_correction.value(), i)}},
                            {},
                            linear.evaluator};
                        const auto correction = partition_take(pg::detail::solve_pg_flat_correction(
                            {matrix, reduced.tangent_radii(), rhs, reduced.original_rhs(), scales},
                            precision,
                            policy.linear_accuracy(linear.residual, linear.backward_error),
                            policy.linear_limits(), arithmetic, plan));
                        stage = Stage::RecoverObservations;
                        auto physical = recover_observations(owner, current, prepared.values(),
                                                             arithmetic, workspace, plan);
                        const CasePgFlatConvergenceSamples current_sample{
                            policy.source(), policy.chart_identity(), trial_id,
                            physical.views.values()};
                        std::optional<CasePgFlatConvergenceSamples> previous_sample;
                        if (previous) {
                            previous_sample.emplace(policy.source(), policy.chart_identity(),
                                                    *previous_id, previous->views.values());
                        }
                        stage = Stage::EvaluateConvergence;
                        report = partition_take(convergence.evaluate(
                            policy, chart, current.placement(), reduced, force_reference,
                            correction, current_sample,
                            previous_sample ? &*previous_sample : nullptr, arithmetic,
                            limits.trial.constraint_call, workspace, plan));
                        if (report->converged()) {
                            return CasePgFlatEquilibriumAccepted{
                                trial_id,           std::move(current), std::move(physical.values),
                                std::move(*report), std::move(pattern), std::move(reduced)};
                        }
                        if (i + 1 == policy.newton().maximum_iterations)
                            break;
                        stage = Stage::AdvanceCandidate;
                        const auto next_id = core::TrialId{partition_add(trial_id.value(), 1)};
                        auto next = partition_take(current.advance(source, owner, inputs, reduced,
                                                                   correction, limits.trial,
                                                                   workspace, plan));
                        previous = std::move(physical);
                        previous_id = trial_id;
                        current = std::move(next);
                        trial_id = next_id;
                        report.reset();
                    }
                    stage = Stage::IterationLimit;
                    partition_fail(FailureCode::NonlinearUnconverged);
                } catch (const pg::detail::PartitionAbort& error) {
                    return CasePgFlatEquilibriumUnconverged{error.failure, stage, trial_id,
                                                            std::move(current), std::move(report)};
                }
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::coupling::detail
