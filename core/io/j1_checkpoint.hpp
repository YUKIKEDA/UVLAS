#pragma once
#include "io/checked_case.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/stencil_chunks.hpp"

namespace uvlas::io {
struct J1CheckpointLimits {
    StencilLimits stencil;
    structure::PgTraceLimits fields;
    checkpoint_detail::DirectoryLimits directory;
    const reference_detail::Handle* pinned = nullptr;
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
// Internal Case-selected restart. The caller supplies the prepared SI run.
// Its public mapping and cross-environment qualification remain separate.
struct CaseReplayLimits {
    StencilLimits stencil;
    structure::PgTraceLimits fields;
    checkpoint_detail::RestartLimits acquisition;
    QuantityLimits conversion;
    checkpoint_detail::RequirementLimits requirements;
};
[[nodiscard]] numeric::Result<RestartedJ1>
resume_j1_case(const CheckedCase&, const SiRows&, const J1RunView&,
               numeric::ExecutionBudget::Clock::time_point validated,
               std::optional<std::uint64_t> host_nanoseconds, CaseReplayLimits,
               std::optional<checkpoint_detail::RestartIssue>&,
               const std::stop_token& stop = {}) noexcept;
// Standalone replay requires the original file Case (including initial)
// and exactly one host-selected directory, never a Case restart declaration.
[[nodiscard]] numeric::Result<RestartedJ1>
resume_j1_standalone(const std::filesystem::path& checkpoint, const CheckedCase&, const SiRows&,
                     const J1RunView&, numeric::ExecutionBudget::Clock::time_point validated,
                     std::optional<std::uint64_t> host_nanoseconds, CaseReplayLimits,
                     const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
