#pragma once
#include "io/checkpoint_manifest.hpp"

#include <filesystem>
namespace uvlas::io {
class ReferenceInput;
namespace reference_detail {
class Handle;
}
} // namespace uvlas::io
namespace uvlas::io::checkpoint_detail {
// Container layer only. The owning solver derives fingerprints on both sides.
struct DirectoryLimits {
    ManifestLimits manifest;
    std::uint64_t entries, candidates, storage, transferred;
    // Sum of file lengths in one staging directory, excluding filesystem metadata.
    std::uint64_t temporary_bytes = UINT64_MAX;
};
struct SavedDirectory {
    std::uint64_t number;
    SourceDigest manifest;
};
struct LoadedDirectory {
    SavedDirectory saved;
    std::vector<CheckpointChunk> chunks;
};
// Case-selected container only. The compatibility policy and observation
// budgets still require numerical-environment validation before replay.
enum class Compatibility { SameEnvironmentBitwise, QualifiedCrossEnvironment };
struct CaseDirectory {
    LoadedDirectory directory;
    Compatibility compatibility;
    InputDocument::Identity source;
    // Return a view only from the same immutable Case that selected this directory.
    [[nodiscard]] numeric::Result<NodeView> budget_for(const ReferenceInput&) const noexcept;
};
struct RestartLimits {
    std::uint64_t original_bytes, normalized_bytes, components;
    DirectoryLimits directory;
};
struct RestartIssue {
    std::optional<std::int64_t> node;
};
[[nodiscard]] numeric::Result<CaseDirectory>
acquire_case(const ReferenceInput&, const Fingerprints&, RestartLimits,
             std::optional<RestartIssue>&, const std::stop_token& stop = {}) noexcept;
// Standalone resume selects one committed directory directly. It has no
// Case restart declaration, so the returned digest comes from this read.
[[nodiscard]] numeric::Result<LoadedDirectory>
acquire_selected(const std::filesystem::path&, const Fingerprints&, DirectoryLimits,
                 const std::stop_token& stop = {}) noexcept;
// A pinned parent supersedes the host path. Never reopen the Case root by name.
[[nodiscard]] numeric::Result<SavedDirectory>
commit(const std::filesystem::path& parent, std::uint64_t number, const Fingerprints&,
       std::span<const CheckpointChunk>, DirectoryLimits, const std::stop_token& stop = {},
       const reference_detail::Handle* pinned = nullptr) noexcept;
[[nodiscard]] numeric::Result<LoadedDirectory> acquire(const std::filesystem::path& parent,
                                                       SavedDirectory, const Fingerprints&,
                                                       DirectoryLimits,
                                                       const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<LoadedDirectory> latest(const std::filesystem::path& parent,
                                                      const Fingerprints&, DirectoryLimits,
                                                      const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io::checkpoint_detail
