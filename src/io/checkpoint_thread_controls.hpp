#pragma once

#include "checkpoint_chunk.hpp"

#include <string_view>

namespace uvlas::io::detail {

struct LoadedCheckpointDirectory;

/// Subrecord for the thread calling save/recover. Additional runtime provenance and
/// execution participants must be checked before admitting a bitwise restart.
inline constexpr std::string_view checkpoint_thread_controls_name = "environment-thread-fp";
inline constexpr core::Index checkpoint_thread_controls_words = 5;

/// Version 1 is a rank-one u64 chunk of length five, serialized by CheckpointChunk.
///
/// | Index | Value |
/// | 0 | Encoding version, 1 |
/// | 1 | Rounding reported by the C floating-point environment |
/// | 2 | Effective binary64 rounding |
/// | 3 | Flush-to-zero for outputs (0 or 1) |
/// | 4 | Denormals-are-zero for inputs (0 or 1) |
///
/// Rounding is 0 nearest, 1 downward, 2 upward, or 3 toward zero.
/// Unknown rounding cannot be written or accepted as compatibility evidence.
/// Capture on the thread whose environment is being saved.
[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_thread_controls(CheckpointChunkLimits, core::ResourcePlan&,
                                  const std::stop_token&) noexcept;

/// Compare the authenticated subrecord with a fresh observation on the recovering
/// thread before constructing a physical state. Missing or malformed data is corrupt.
/// An unrecognized encoding version or an environment mismatch is incompatible.
[[nodiscard]] core::Result<void> verify_checkpoint_thread_controls(const LoadedCheckpointDirectory&,
                                                                   core::ResourcePlan&,
                                                                   const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
