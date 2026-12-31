#pragma once
#include "app/flutter.hpp"
#include "io/flutter_directory.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "io/flutter_refinement.hpp"
#include "io/reference_native.hpp"

namespace uvlas::app {
// Keep all accepted point records until the next atomic publication.
// The file owner pins the Case root; no fallback to the working directory.
struct FlutterArchive {
    using U = std::uint64_t;
    const io::CheckedCase& source;
    io::FlutterSearch search;
    io::Fingerprints ids;
    io::checkpoint_detail::DirectoryLimits limits;
    structure::PgTraceLimits trace;
    io::FlutterQueueLimits queue;
    std::string directory;
    U stride{}, retain{}, remaining{};
    bool resumed{};
    io::reference_detail::Handle handle;
    std::vector<io::CheckpointChunk> points, spectra;

    [[nodiscard]] numeric::Result<void> capture(const io::CaseHistory&, const io::ModeBinding&,
                                                const io::TrackedSpectrum&,
                                                const std::stop_token&) noexcept;
    [[nodiscard]] numeric::Result<void> publish(const io::FlutterQueue&, const io::FlutterTrack&,
                                                const io::FlutterProgress&,
                                                const std::stop_token&) noexcept;
};
struct FlutterSession {
    std::optional<io::SourceDigest> requirements;
    std::optional<FlutterArchive> archive;
    std::optional<io::FlutterDirectory> loaded;
    std::optional<RestoredSweep> restored;
    std::uint64_t storage_bytes{};
};
[[nodiscard]] numeric::Result<FlutterSession>
prepare_flutter_session(const io::CheckedCase&, const std::filesystem::path&,
                        const std::filesystem::path*, numeric::ExecutionBudget::Clock::time_point,
                        const std::stop_token& = {}) noexcept;
// A restored session need not have an output archive. Read the original
// Case and SI policy again and bind them to the accepted point.
struct FlutterComparisonInput {
    const io::CheckedCase& source;
    const std::filesystem::path& si;
    const FlutterSession& session;
};
[[nodiscard]] numeric::Result<io::StepComparison>
compare_restored_trials(FlutterComparisonInput coarse, FlutterComparisonInput fine,
                        std::uint64_t attempt, const std::stop_token& = {},
                        io::RefinementAxis = io::RefinementAxis::Step,
                        const numeric::RootGroup* selection = nullptr) noexcept;
[[nodiscard]] numeric::Result<io::LoadComparison>
compare_restored_loads(const io::StepComparison&, const FlutterSession& coarse,
                       const FlutterSession& fine, std::size_t pair,
                       const std::stop_token& = {}) noexcept;
// Both choices come from compare_restored_trials on adjacent levels.
// Use exactly one middle session, with its own remaining execution budget.
[[nodiscard]] numeric::Result<io::RefinementTrend>
compare_restored_trend(io::StepChoice first, io::StepChoice second, const FlutterSession& coarse,
                       const FlutterSession& middle, const FlutterSession& fine,
                       const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<io::RefinementEdge>
compare_restored_edge(io::StepChoice parent, io::StepChoice child, const FlutterSession& coarse,
                      const FlutterSession& fine, const std::stop_token& = {}) noexcept;
} // namespace uvlas::app
