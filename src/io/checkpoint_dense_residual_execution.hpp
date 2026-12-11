#pragma once

#include "checkpoint_chunk.hpp"

#include <uvlas/numerics/dense_residual_execution.hpp>

namespace uvlas::io::detail {

struct LoadedCheckpointDirectory;

inline constexpr std::string_view checkpoint_dense_residual_execution_name =
    "environment-dense-residual";

/// Version 1 describes original dense residual evaluation in ascending RHS and
/// coefficient-column order, followed by the caller's ascending row reduction.
///
/// The rank-one u64 chunk has length 26. The first two words are version and
/// participating worker count. Four six-word slots follow in ascending row
/// order. Each spells the worker's half-open row range, then C rounding,
/// binary64 rounding, FTZ and DAZ as in environment-thread-fp. Unused slots
/// contain six zero words. IDs, addresses and scheduler completion order are excluded.
[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_dense_residual_execution(const numerics::linear::DenseResidualExecution&,
                                           CheckpointChunkLimits, core::ResourcePlan&,
                                           const std::stop_token&) noexcept;

/// Compare an authenticated record with a new observation from the real executor.
[[nodiscard]] core::Result<void>
verify_checkpoint_dense_residual_execution(const LoadedCheckpointDirectory&,
                                           const numerics::linear::DenseResidualExecution&,
                                           core::ResourcePlan&, const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
