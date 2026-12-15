#pragma once

#include "checkpoint_directory.hpp"
#include "reference_input.hpp"

namespace uvlas::io::detail {

inline constexpr std::string_view checkpoint_resume_budget_name = "resume-budget-v1";

inline constexpr std::uint64_t checkpoint_resume_budget_bytes = 4 * sizeof(std::uint64_t);

struct CheckpointResumeBudget {
    std::uint64_t wall_limit_ns;
    std::uint64_t elapsed_ns;
    std::uint64_t iteration_limit;
    std::uint64_t started_iterations;
    bool operator==(const CheckpointResumeBudget&) const = default;
};

[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_resume_budget(CheckpointResumeBudget, CheckpointChunkLimits, core::ResourcePlan&,
                                const std::stop_token&) noexcept;

/// Only for the physical codec version that requires resume-budget-v1.
/// Reject older versions by their version fingerprint before calling this reader.
[[nodiscard]] core::Result<CheckpointResumeBudget>
read_checkpoint_resume_budget(const LoadedCheckpointDirectory&, core::ResourcePlan&,
                              const std::stop_token&) noexcept;

/// Check syntax, hashes and physical codec once. Only the budget can be
/// decoded before preparation supplies all seven expected fingerprints.
class PendingCheckpoint {
public:
    [[nodiscard]] static core::Result<PendingCheckpoint>
    read(const std::filesystem::path&, SourceId, SourceDigest version,
         const CheckpointManifestLimits&, CheckpointDirectoryLimits, core::ResourcePlan&,
         const std::stop_token&) noexcept;
    [[nodiscard]] CheckpointResumeBudget budget() const noexcept {
        return budget_;
    }
    /// Retain the original directory across physical recovery and publication.
    [[nodiscard]] ReadRoot take_root() noexcept {
        return std::move(root_);
    }
    /// Inspect manifest metadata without releasing the authenticated payloads.
    [[nodiscard]] core::Index chunk_count() const noexcept {
        return saved_.manifest.size();
    }
    /// For numerical state, also validate the binary64 exponent bits in place.
    [[nodiscard]] core::Result<core::Index>
    required_finite_vector_length(std::string_view, CheckpointDtype,
                                  const std::stop_token&) const noexcept;
    [[nodiscard]] core::Result<LoadedCheckpointDirectory>
    release(const CheckpointFingerprints&, const std::stop_token&) && noexcept;

private:
    PendingCheckpoint(LoadedCheckpointDirectory&& saved, CheckpointFingerprints actual,
                      CheckpointResumeBudget budget, ReadRoot&& root) noexcept
        : saved_(std::move(saved)), actual_(actual), budget_(budget), root_(std::move(root)) {}
    LoadedCheckpointDirectory saved_;
    CheckpointFingerprints actual_;
    CheckpointResumeBudget budget_;
    ReadRoot root_;
};
} // namespace uvlas::io::detail
