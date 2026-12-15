#pragma once

#include "checkpoint_closed_contour_execution.hpp"
#include "io/checkpoint_build_record.hpp"
#include "io/checkpoint_dense_residual_execution.hpp"
#include "io/checkpoint_pg_gram_execution.hpp"
#include "io/checkpoint_runtime_images.hpp"
#include "io/checkpoint_thread_controls.hpp"

namespace uvlas::coupling::detail {

/// Three common environment records. The caller publishes these in the same
/// transaction as the observed worker records and physical checkpoint chunks.
struct CheckpointProcessEnvironment {
    io::detail::CheckpointChunk build;
    io::detail::CheckpointChunk images;
    io::detail::CheckpointChunk caller;
};

/// The execution owner supplies observations from every participating executor.
/// A null pointer means this executor did not participate, not "skip this check".
struct CheckpointWorkerObservations {
    const numerics::linear::DenseResidualExecution* residual = nullptr;
    const structure::PgDiscreteGramExecution* gram = nullptr;
    const ClosedContourExecution* contour = nullptr;
};

[[nodiscard]] core::Result<CheckpointProcessEnvironment>
capture_checkpoint_process_environment(io::detail::CheckpointRuntimeImageLimits,
                                       io::detail::CheckpointChunkLimits, core::ResourcePlan&,
                                       const std::stop_token&) noexcept;

/// Verify the common records and the exact set of participating worker types
/// against an authenticated container. This checks same-environment execution
/// conditions only, not physical state or cross-environment qualification.
[[nodiscard]] core::Result<void> verify_checkpoint_execution_environment(
    const io::detail::LoadedCheckpointDirectory&, CheckpointWorkerObservations,
    io::detail::CheckpointRuntimeImageLimits, io::detail::CheckpointChunkLimits,
    core::ResourcePlan&, const std::stop_token&) noexcept;

} // namespace uvlas::coupling::detail
