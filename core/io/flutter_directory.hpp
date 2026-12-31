#pragma once

#include "io/case_history.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/flutter_queue.hpp"

namespace uvlas::io {
// Call after queue submission. Parents use covered_branches order, including
// null slots for unvisited branches. Spectra may be in any order. The vector
// is scratch for publication: elements survive, references may not.
[[nodiscard]] numeric::Result<checkpoint_detail::SavedDirectory>
commit_flutter(const std::filesystem::path& parent, std::uint64_t number, const Fingerprints&,
               const FlutterSearch&, const FlutterQueue&, std::span<const CaseHistory::Parent>,
               std::vector<CheckpointChunk>& spectra, const numeric::ExecutionBudget&,
               structure::PgTraceLimits, checkpoint_detail::DirectoryLimits,
               const std::stop_token& = {},
               const reference_detail::Handle* pinned = nullptr) noexcept;

struct FlutterDirectory {
    checkpoint_detail::SavedDirectory saved;
    CheckpointChunk schedule;
    std::vector<CheckpointChunk> spectra, parents;
    numeric::ExecutionBudget budget;
};
// Only for a container acquired against these freshly prepared fingerprints.
// Recheck budget binding and the closed set of names before semantic replay.
// The owner must still verify the schedule, spectra and parent equilibria.
[[nodiscard]] numeric::Result<FlutterDirectory>
unpack_flutter(checkpoint_detail::LoadedDirectory&&, const Fingerprints&, ManifestLimits,
               numeric::ExecutionBudget::Clock::time_point validated,
               numeric::ExecutionLimit current, std::optional<std::uint64_t> host = {},
               const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<FlutterDirectory> acquire_flutter(
    const std::filesystem::path& selected, const Fingerprints&, checkpoint_detail::DirectoryLimits,
    numeric::ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
    std::optional<std::uint64_t> host = {}, const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
