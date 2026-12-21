#include "flat_replay_profile.hpp"

#include "coupling/case_pg_flat_observation_csv.hpp"
#include "coupling/flat_external_mesh.hpp"
#include "structure/pg_rank_storage.hpp"

namespace uvlas::app {
namespace {
namespace cf = coupling::detail;
namespace pg = structure;
namespace rank = structure::detail;
// Host work ceilings. They never enlarge the Case ledger or replace a
// tolerance. Arithmetic still certifies each accepted basis and projection.
constexpr std::uint64_t steps = 1ULL << 46U;
constexpr std::uint64_t columns = rank::rank_max_columns;
constexpr auto order = 3 * columns;
constexpr auto pairs = order * order;
constexpr std::uint64_t operations = 1ULL << 32U;

cf::CasePgChartLimits chart_limits(const pg::PgReferenceLimits& work, std::uint64_t bytes) {
    const auto stop = work.cancellation;
    const auto& algebra = work.algebra;
    // The partition estimates the common denominator across all edge
    // occurrences before admission. Its bit ceiling must cover the whole
    // partition, independently of the subsequent pointwise arithmetic.
    auto partition = algebra;
    partition.maximum_value_bits = bytes;
    partition.maximum_work_bits = bytes;
    const cf::CasePgReferenceLimits geometry{
        {algebra, rank::rank_max_cells, stop},
        {algebra, rank::rank_max_candidates, bytes, bytes, stop},
        {partition, bytes, bytes, bytes, bytes, bytes, bytes, bytes, steps, steps, bytes, stop},
        work,
        operations,
        stop};
    auto factor = work;
    factor.algebra.maximum_value_bits = 65'536;
    factor.algebra.maximum_work_bits = 262'144;
    return {geometry,
            {bytes, steps, 128, stop},
            {768, 704},
            {factor, steps},
            {768, 192},
            {bytes, steps, stop},
            factor,
            {algebra, operations, cf::case_motion_frame_interval_scratch_bytes},
            {factor, bytes},
            {factor, 1, bytes, bytes, bytes},
            {factor, columns, columns, pairs},
            operations};
}
} // namespace

cf::CasePgFlatTrialLimits flat_replay_trial_limits(const core::ResourcePlan& plan,
                                                   const std::stop_token& stop) noexcept {
    const auto bytes = plan.byte_limit();
    const pg::ExactLimits algebra{bytes,
                                  bytes,
                                  bytes,
                                  32,
                                  32,
                                  16'384,
                                  65'536,
                                  pg::ExactEstimateAdmission{bytes},
                                  pg::ExactTimingMode::Disabled};
    const pg::PgReferenceLimits work{algebra, operations, operations, stop};
    return {work, work, bytes, operations};
}

cf::CasePgFlatEquilibriumLimits
flat_replay_equilibrium_limits(const core::ResourcePlan& plan,
                               const std::stop_token& stop) noexcept {
    const auto trial = flat_replay_trial_limits(plan, stop);
    const auto& work = trial.arithmetic;
    return {trial,
            {work, work, plan.byte_limit()},
            {work, work, work, order, pairs},
            order * (order + 1) / 2};
}

namespace {
template <class Value, class Action>
core::Result<Value> with_flat_profile(const io::SiCase& source, core::ResourcePlan& plan,
                                      const std::stop_token& stop, core::Operation operation,
                                      Action&& action) noexcept {
    using core::FailureCode;
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {}, [&]() -> core::Result<Value> {
            try {
                using pg::detail::partition_take;
                if (stop.stop_requested())
                    pg::detail::partition_fail(FailureCode::Cancelled);
                const auto root = partition_take(partition_take(source.source_case()).get().root());
                const auto bytes = plan.byte_limit();
                if (bytes > root.resources.record().maximum_memory_bytes.unsigned_value())
                    pg::detail::partition_fail(FailureCode::ResourceExceeded);
                const auto shells = root.model.record().shells;
                if (shells.size() != 1)
                    pg::detail::partition_fail(FailureCode::Unsupported);
                const auto shell = partition_take(shells.at(0)).record().id.unsigned_value();
                const auto equilibrium = flat_replay_equilibrium_limits(plan, stop);
                const auto& work = equilibrium.trial.arithmetic;
                const auto rules =
                    partition_take(cf::CasePgFlatQuadrature::prepare(source, work, plan));
                const auto primary = partition_take(rules.primary());
                const cf::CasePgRuleBinding binding{shell, primary.volume()};
                // No implicit force tolerance. Require the exact rational dead-load path.
                const pg::ExactRational zero;
                const cf::CasePgFlatReplayLimits limits{
                    chart_limits(work, bytes),
                    {128, zero, cf::CasePgLateralTractionSumMode::ExactFlatWhenRational},
                    {work, bytes, bytes, bytes, bytes, bytes},
                    equilibrium.trial,
                    equilibrium.reduction,
                    equilibrium.maximum_original_stiffness_entries};
                return std::forward<Action>(action)(binding, limits, equilibrium);
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace

core::Result<core::PlannedBuffer<char>>
run_static_beam(const io::SiCase& source, const io::detail::ReferencedCase& references,
                core::ResourcePlan& plan, const std::stop_token& stop,
                const StaticReference* retained) noexcept {
    const auto work = flat_replay_trial_limits(plan, stop);
    const auto limits = chart_limits(work.arithmetic, plan.byte_limit()).reference;
    if (retained) {
        if (!retained->beam)
            return std::unexpected(
                core::Failure{core::FailureCode::StaleGeneration, core::Operation::PrepareModel});
        return cf::run_beam_observations(source, *retained->beam, limits, plan);
    }
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto chain =
        cf::prepare_static_beam_chain(source, references, limits, workspace, plan, stop);
    if (!chain)
        return std::unexpected(chain.error());
    return cf::run_beam_observations(source, *chain, limits, plan);
}
core::Result<void> check_static_reference(StaticReference& model, const io::SiCase& source,
                                          const io::detail::ReferencedCase& references,
                                          core::Workspace& workspace, core::ResourcePlan& plan,
                                          const std::stop_token& stop) noexcept {
    const auto input = source.source_case();
    if (!input)
        return std::unexpected(input.error());
    const auto root = input->get().root();
    if (!root)
        return std::unexpected(root.error());
    if (root->model.record().beams.size()) {
        // Mesh and beam geometry use the reference limits. The larger PG Gram
        // factorization workspace is neither used nor charged for this path.
        const auto work = flat_replay_trial_limits(plan, stop);
        auto chain = cf::prepare_static_beam_chain(
            source, references, chart_limits(work.arithmetic, plan.byte_limit()).reference,
            workspace, plan, stop);
        if (!chain)
            return std::unexpected(chain.error());
        model.beam.emplace(std::move(*chain));
        return {};
    }
    return with_flat_profile<void>(
        source, plan, stop, core::Operation::PrepareModel,
        [&](const cf::CasePgRuleBinding& binding, const cf::CasePgFlatReplayLimits& limits,
            const cf::CasePgFlatEquilibriumLimits& equilibrium) {
            return model.flat.check_reference(source, binding, limits, equilibrium, workspace, plan,
                                              &references);
        });
}

core::Result<cf::CasePgFlatReplayState>
prepare_flat_replay(cf::CasePgFlatReplay& replay, const io::SiCase& source,
                    core::NumericalGeneration generation, core::Workspace& workspace,
                    core::ResourcePlan& plan, const std::stop_token& stop,
                    const cf::CasePgFlatReplayBoundary* boundary,
                    const io::detail::ReferencedCase* references) noexcept {
    return with_flat_profile<cf::CasePgFlatReplayState>(
        source, plan, stop, core::Operation::Recover,
        [&](const cf::CasePgRuleBinding& binding, const cf::CasePgFlatReplayLimits& limits,
            const cf::CasePgFlatEquilibriumLimits&) {
            return replay.prepare(source, binding, limits, generation, workspace, plan, boundary,
                                  references);
        });
}
} // namespace uvlas::app
