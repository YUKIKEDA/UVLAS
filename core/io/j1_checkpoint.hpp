#pragma once
#include "io/checkpoint_directory.hpp"
#include "io/stencil_chunks.hpp"

namespace uvlas::io {
struct J1CheckpointLimits {
    StencilLimits stencil;
    structure::PgTraceLimits fields;
    checkpoint_detail::DirectoryLimits directory;
};
// Fixed-step, host-selected parent. No fingerprints from a caller or persisted
// manifest are used as expected values. A specific selection never falls back.
[[nodiscard]] numeric::Result<checkpoint_detail::SavedDirectory>
save_j1_checkpoint(const std::filesystem::path& parent, std::uint64_t number, const J1RunView&,
                   coupled::transfer::Key, aero::ReleaseEpoch, std::span<const unsigned char> image,
                   const numeric::ExecutionBudget&, J1CheckpointLimits,
                   const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<RestartedJ1>
resume_j1_checkpoint(const std::filesystem::path& parent, checkpoint_detail::SavedDirectory,
                     const J1RunView&, ResumeBudget, J1CheckpointLimits,
                     const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
