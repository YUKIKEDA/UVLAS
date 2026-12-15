#pragma once

#include "checkpoint_chunk.hpp"

#include <string_view>

namespace uvlas::io::detail {

struct LoadedCheckpointDirectory;

inline constexpr std::string_view checkpoint_build_record_name = "environment-build";
inline constexpr core::Index checkpoint_build_record_header_words = 2;

/// Version 1, rank-one u64. Word 0 is 1, word 1 is the UTF-8 byte count. The
/// remaining words pack the exact uvlas.build-info/1 producer bytes in order,
/// least significant byte first, with zero padding in the last word. The private
/// producer representation is part of this version. It includes all dependency
/// versions and repairs in addition to the fields in BuildInfo.
[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_build_record(CheckpointChunkLimits, core::ResourcePlan&,
                               const std::stop_token&) noexcept;

/// Compare the authenticated build subrecord against the live binary. Source
/// changes without an independent source identity cannot establish a match.
/// Other runtime, arithmetic and execution records require separate checks.
[[nodiscard]] core::Result<void> verify_checkpoint_build_record(const LoadedCheckpointDirectory&,
                                                                CheckpointChunkLimits,
                                                                core::ResourcePlan&,
                                                                const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
