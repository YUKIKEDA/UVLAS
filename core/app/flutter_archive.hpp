#pragma once
#include "app/flutter.hpp"
#include "io/flutter_directory.hpp"
#include "io/flutter_mode_chunk.hpp"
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
};
[[nodiscard]] numeric::Result<FlutterSession>
prepare_flutter_session(const io::CheckedCase&, const std::filesystem::path&,
                        const std::filesystem::path*, numeric::ExecutionBudget::Clock::time_point,
                        const std::stop_token& = {}) noexcept;
} // namespace uvlas::app
