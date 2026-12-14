#pragma once

#include "io/checkpoint_directory.hpp"

namespace uvlas::coupling::detail {
struct ClosedContourExecution;

inline constexpr std::string_view checkpoint_closed_contour_execution_name =
    "environment-closed-contour";

/// Save observations from a completed steady closed-contour execution.
[[nodiscard]] core::Result<io::detail::CheckpointChunk>
encode_checkpoint_closed_contour_execution(const ClosedContourExecution&,
                                           io::detail::CheckpointChunkLimits, core::ResourcePlan&,
                                           const std::stop_token&) noexcept;

/// Compare each mathematical stage with the authenticated record before acceptance.
[[nodiscard]] core::Result<void>
verify_checkpoint_closed_contour_execution(const io::detail::LoadedCheckpointDirectory&,
                                           const ClosedContourExecution&, core::ResourcePlan&,
                                           const std::stop_token&) noexcept;

} // namespace uvlas::coupling::detail
