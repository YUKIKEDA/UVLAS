#pragma once
#include "io/checkpoint_manifest.hpp"

#include <filesystem>
namespace uvlas::io::checkpoint_detail {
// Container layer only. The owning solver derives fingerprints on both sides.
struct DirectoryLimits {
    ManifestLimits manifest;
    std::uint64_t entries, candidates, storage, transferred;
};
struct SavedDirectory {
    std::uint64_t number;
    SourceDigest manifest;
};
struct LoadedDirectory {
    SavedDirectory saved;
    std::vector<CheckpointChunk> chunks;
};
// Host-selected parent, independent of the Case-relative root.
[[nodiscard]] numeric::Result<SavedDirectory> commit(const std::filesystem::path& parent,
                                                     std::uint64_t number, const Fingerprints&,
                                                     std::span<const CheckpointChunk>,
                                                     DirectoryLimits,
                                                     const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<LoadedDirectory> acquire(const std::filesystem::path& parent,
                                                       SavedDirectory, const Fingerprints&,
                                                       DirectoryLimits,
                                                       const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<LoadedDirectory> latest(const std::filesystem::path& parent,
                                                      const Fingerprints&, DirectoryLimits,
                                                      const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io::checkpoint_detail
