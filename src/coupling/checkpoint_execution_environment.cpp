#include "checkpoint_execution_environment.hpp"

#include <utility>

namespace uvlas::coupling::detail {
namespace cp = io::detail;

core::Result<CheckpointProcessEnvironment>
capture_checkpoint_process_environment(cp::CheckpointRuntimeImageLimits images,
                                       cp::CheckpointChunkLimits chunks, core::ResourcePlan& plan,
                                       const std::stop_token& stop) noexcept {
    auto caller = cp::encode_checkpoint_thread_controls(chunks, plan, stop);
    if (!caller)
        return std::unexpected(caller.error());
    auto build = cp::encode_checkpoint_build_record(chunks, plan, stop);
    if (!build)
        return std::unexpected(build.error());
    auto runtime = cp::encode_checkpoint_runtime_images(images, chunks, plan, stop);
    if (!runtime)
        return std::unexpected(runtime.error());
    return CheckpointProcessEnvironment{std::move(*build), std::move(*runtime), std::move(*caller)};
}

core::Result<void> verify_checkpoint_execution_environment(
    const cp::LoadedCheckpointDirectory& saved, CheckpointWorkerObservations workers,
    cp::CheckpointRuntimeImageLimits images, cp::CheckpointChunkLimits chunks,
    core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    constexpr auto operation = core::Operation::Recover;
    using Code = core::FailureCode;
    const auto fail = [](Code code) { return std::unexpected(core::Failure{code, operation}); };
    if (stop.stop_requested())
        return fail(Code::Cancelled);
    if (!workers.residual && !workers.gram && !workers.contour)
        return fail(Code::InvalidInput);

    // Reject saved participants without a corresponding live observation. The
    // typed verifiers below reject absent or malformed records for live participants.
    for (core::Index i = 0; i < saved.manifest.size(); ++i) {
        if (stop.stop_requested())
            return fail(Code::Cancelled);
        const auto entry = saved.manifest.at(i);
        if (!entry)
            return fail(Code::CheckpointCorrupt);
        if ((entry->name == cp::checkpoint_dense_residual_execution_name && !workers.residual) ||
            (entry->name == cp::checkpoint_pg_gram_execution_name && !workers.gram) ||
            (entry->name == checkpoint_closed_contour_execution_name && !workers.contour))
            return fail(Code::CheckpointIncompatible);
    }
    if (const auto caller = cp::verify_checkpoint_thread_controls(saved, plan, stop); !caller)
        return caller;
    if (workers.residual) {
        const auto result =
            cp::verify_checkpoint_dense_residual_execution(saved, *workers.residual, plan, stop);
        if (!result)
            return result;
    }
    if (workers.gram) {
        const auto result =
            cp::verify_checkpoint_pg_gram_execution(saved, *workers.gram, plan, stop);
        if (!result)
            return result;
    }
    if (workers.contour) {
        const auto result =
            verify_checkpoint_closed_contour_execution(saved, *workers.contour, plan, stop);
        if (!result)
            return result;
    }
    if (const auto build = cp::verify_checkpoint_build_record(saved, chunks, plan, stop); !build)
        return build;
    return cp::verify_checkpoint_runtime_images(saved, images, plan, stop);
}

} // namespace uvlas::coupling::detail
