#include "case_pg_flat_replay.hpp"

#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
core::Result<void> CasePgFlatReplayState::restore_rhs(numerics::PrecisionBuffer<double>&& rhs,
                                                      const std::stop_token& stop) & noexcept {
    if (restored_ || system_.center().rows() == 0)
        return std::unexpected(
            core::Failure{core::FailureCode::StaleGeneration, core::Operation::Recover});
    auto changed = std::move(system_).with_restored_rhs(std::move(rhs), stop);
    if (!changed)
        return std::unexpected(changed.error());
    system_ = std::move(*changed);
    restored_ = true;
    return {};
}

core::Result<CasePgFlatReplayState> CasePgFlatReplay::prepare(
    const io::SiCase& source, const CasePgRuleBinding& gram, const CasePgFlatReplayLimits& limits,
    core::NumericalGeneration generation, core::Workspace& workspace, core::ResourcePlan& plan,
    const CasePgFlatReplayBoundary* boundary) & noexcept {
    using structure::detail::partition_take;
    constexpr auto operation = core::Operation::Recover;
    if (seed_)
        return std::unexpected(core::Failure{core::FailureCode::StaleGeneration, operation, {}});
    if (boundary && !boundary->before_tangent)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation, {}});
    const auto& work = limits.trial.arithmetic;
    const auto stop = work.cancellation;
    auto result = core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatReplayState> {
            try {
                if (stop.stop_requested())
                    return std::unexpected(
                        core::Failure{core::FailureCode::Cancelled, operation, {}});
                chart_.emplace(partition_take(prepare_case_pg_chart(
                    source, {&gram, 1}, limits.chart, workspace, plan, stop)));
                const auto rules =
                    partition_take(CasePgFlatQuadrature::prepare(source, work, plan));
                auto traction = limits.traction;
                traction.reference.cancellation = stop;
                patch_.emplace(partition_take(CasePgFlatPreparedPatch::prepare(
                    source, *chart_, numerics::PatchId{gram.shell}, 1, rules, work, limits.accuracy,
                    traction, plan)));
                const std::array inputs{patch_->trial_input()};
                auto trial = limits.trial;
                trial.constraint_call.cancellation = stop;
                seed_.emplace(partition_take(
                    CasePgFlatIterate::reference(source, *chart_, inputs, trial, workspace, plan)));
                if (boundary) {
                    const auto admitted = boundary->before_tangent(boundary->state);
                    if (!admitted)
                        return std::unexpected(admitted.error());
                }
                const auto tangent = partition_take(seed_->trial().assemble_native_tangent(
                    limits.maximum_stiffness_entries, work, plan,
                    structure::detail::PgFlatTangentAssembly::Exact));
                auto reduction = limits.reduction;
                reduction.assembly.cancellation = stop;
                reduction.chart_call.cancellation = stop;
                reduction.tangent_call.cancellation = stop;
                auto system = partition_take(structure::detail::PgFlatReducedSystem::prepare(
                    chart_->chart(), seed_->trial().residual(), tangent, generation, reduction,
                    workspace, plan));
                auto width = partition_take(
                    limits.accuracy.maximum_force_width_newtons.clone(work.algebra, plan));
                return CasePgFlatReplayState{*chart_,           *patch_, *seed_,
                                             std::move(system), limits,  std::move(width)};
            } catch (const structure::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
    if (!result) {
        seed_.reset();
        patch_.reset();
        chart_.reset();
        result.error().operation = operation;
    }
    return result;
}
} // namespace uvlas::coupling::detail
