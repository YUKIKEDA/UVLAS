#include "recover_flat_rhs.hpp"

#include "coupling/checkpoint_execution_environment.hpp"
#include "coupling/checkpoint_flat_projected_rhs.hpp"
#include "schema_identity.hpp"

namespace uvlas::app {

core::Result<numerics::PrecisionBuffer<double>>
recover_flat_rhs(const FlatRhsRecoveryInput& input, io::SourceId manifest_source,
                 core::NumericalGeneration generation, const CaseCheckpointEnvelopeLimits& limits,
                 io::detail::CheckpointRuntimeImageLimits images, const std::stop_token& stop,
                 io::detail::CaseCheckpointDirectoryDiagnostic* diagnostic) noexcept {
    using Code = core::FailureCode;
    using Stage = io::detail::CaseCheckpointDirectoryStage;
    const auto fail = [](Code code) {
        return std::unexpected(core::Failure{code, core::Operation::Recover});
    };
    if (diagnostic)
        *diagnostic = {};
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    const auto& launch = input.launch;
    const auto& clock = launch.prepared.clock;
    if (!launch.memory || !clock.ready_for(launch.validated.identity, stop))
        return fail(Code::StaleGeneration);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    auto& plan = *launch.memory;
    const auto source = input.chart.static_source();
    const auto chart = input.chart.chart().identity();
    if (!source || !io::detail::same_identity(*source, launch.validated.identity) || !chart ||
        *chart != input.system.chart())
        return fail(Code::StaleGeneration);
    if (input.chart.patch_count() != 1)
        return fail(Code::InvalidInput);
    const auto patch = input.chart.patch(0);
    if (!patch)
        return fail(Code::InvalidInput);
    const auto gram = (*patch)->fixed_gram_execution();
    if (!gram)
        return fail(Code::InvalidInput);
    const auto loaded =
        read_case_checkpoint_envelope(launch.validated, launch.prepared.source, manifest_source,
                                      input.groups, limits, plan, stop, diagnostic);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (!loaded)
        return std::unexpected(loaded.error());

    const auto acquired = launch.validated.input.view();
    if (!acquired)
        return fail(Code::StaleGeneration);
    const auto root = acquired->schema.root();
    if (!root || !root->restart)
        return fail(Code::InvalidInput);
    const auto restart = root->restart->record();
    if (diagnostic)
        diagnostic->stage = Stage::Compatibility;
    // No authenticated V-STATE entry exists for cross-environment recovery.
    if (restart.compatibility.text() != "same_environment_bitwise" || restart.budget.size() != 0)
        return fail(Code::CheckpointIncompatible);
    const auto verified = coupling::detail::verify_checkpoint_execution_environment(
        *loaded, {.gram = &*gram}, images, limits.manifest.chunk, plan, stop);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (!verified)
        return std::unexpected(verified.error());

    if (diagnostic)
        diagnostic->stage = Stage::Envelope;
    auto result = coupling::detail::read_checkpoint_flat_projected_rhs(
        *loaded, input.system, generation, limits.manifest.chunk, plan, stop);
    if (const auto admitted = clock.admit(); !admitted)
        return std::unexpected(admitted.error());
    if (result && diagnostic)
        *diagnostic = {};
    return result;
}

} // namespace uvlas::app
