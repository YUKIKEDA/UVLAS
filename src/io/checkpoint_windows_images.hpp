#pragma once

#include "checkpoint_runtime_images.hpp"

#include <array>

namespace uvlas::io::detail {

struct CheckpointWindowsImageRole {
    SourceDigest digest;
    std::uint64_t provider_rva;
};

using CheckpointWindowsImageRoles = std::array<CheckpointWindowsImageRole, 5>;

/// Capture the actual x64 MSVC module containing each role address.
[[nodiscard]] core::Result<CheckpointWindowsImageRoles>
observe_checkpoint_windows_images(const void* uvlas_code, CheckpointRuntimeImageLimits,
                                  core::Operation, const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
