#pragma once

#include "checkpoint_directory.hpp"

#include <array>
#include <uvlas/core/floating_point_environment.hpp>

namespace uvlas::io::detail {

using CheckpointFloatingPointWords = std::array<std::uint64_t, 4>;

[[nodiscard]] std::optional<CheckpointFloatingPointWords>
checkpoint_floating_point_words(const core::FloatingPointEnvironment&) noexcept;

[[nodiscard]] bool
    valid_checkpoint_floating_point_words(std::span<const std::uint64_t, 4>) noexcept;

/// Decode a named, authenticated, rank-one u64 record with the required word count.
[[nodiscard]] core::Result<core::PlannedBuffer<std::uint64_t>>
read_checkpoint_environment_record(const LoadedCheckpointDirectory&, std::string_view, core::Index,
                                   core::ResourcePlan&, const std::stop_token&) noexcept;

/// Decode a variable-length rank-one record, enforcing the cap before allocation.
[[nodiscard]] core::Result<core::PlannedBuffer<std::uint64_t>>
read_bounded_checkpoint_environment_record(const LoadedCheckpointDirectory&, std::string_view,
                                           core::Index maximum_words, core::ResourcePlan&,
                                           const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
