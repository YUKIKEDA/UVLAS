#pragma once

#include "io/case_history.hpp"
#include "io/flutter_queue.hpp"
#include "io/flutter_track.hpp"
#include "numeric/arnoldi.hpp"

namespace uvlas::app {
// Diagnostic state only. A visit becomes accepted after queue submission.
struct FlutterStatus {
    std::optional<io::SourceDigest> requirements;
    std::optional<io::FlutterTrial> accepted, pending;
    struct ExtractionFailure {
        numeric::ArnoldiDiagnostics diagnostics;
        std::uint64_t forward_limit, iteration_limit;
    };
    std::optional<ExtractionFailure> extraction_failure;
    struct Rejection {
        std::size_t candidate;
        numeric::ResidualCheck bound;
    };
    std::optional<Rejection> residual;
    // Extraction can finish before queue submission. Only the prefix
    // through accepted is visible in the diagnostic output.
    std::optional<io::FlutterTrack> spectra;
    // Mechanical progress never certifies a speed interval.
    std::vector<io::FlutterRange> unresolved;
};
// Internal resume inputs. The owner verifies the state binding and
// supplies one physical parent slot per covered branch in Case order.
struct FlutterRestart {
    const io::CheckpointChunk& schedule;
    std::span<const io::FlutterTrial> spectra;
    std::span<const io::CaseHistory::Parent> anchors;
    const numeric::ExecutionBudget& budget;
    std::uint64_t chunk_bytes;
};
// Restore the physical part of a fingerprint- and budget-verified
// checkpoint. Inputs may arrive in manifest order, not trial order.
struct RestoredSweep {
    io::FlutterTrack track;
    std::vector<io::FlutterTrial> trials;
    std::vector<io::CaseHistory::Parent> parents;
};
[[nodiscard]] numeric::Result<RestoredSweep>
restore_sweep(const io::CheckedCase&, const std::filesystem::path& si,
              const io::CheckpointChunk& schedule, std::span<const io::CheckpointChunk> spectra,
              std::span<const io::CheckpointChunk> parents, const numeric::ExecutionBudget&,
              std::uint64_t chunk_bytes, const std::stop_token& = {},
              io::CaseHistory::AnchorSlot = io::CaseHistory::AnchorSlot::Branch) noexcept;
// Only the equilibrium is transferred. The search, branch, interval and
// queue trial are borrowed for the duration of the call.
struct FlutterVisitor {
    virtual ~FlutterVisitor() = default;
    // A checkpoint may be taken only after both the visit and queue
    // submission succeed. References are borrowed until this call returns.
    [[nodiscard]] virtual numeric::Result<void> accepted(const io::FlutterQueue&,
                                                         std::span<const io::CaseHistory::Parent>,
                                                         const io::FlutterProgress&,
                                                         const std::stop_token&) noexcept {
        return {};
    }
    [[nodiscard]] virtual numeric::Result<void>
    visit(const io::FlutterSearch&, const io::FlutterBranch&, const io::FlutterInterval&,
          const io::FlutterTrial& trial, io::CaseHistory::Owner,
          const std::stop_token&) noexcept = 0;
};
// Visit each connected interval from its lower endpoint, using the last
// corrected equilibrium of each branch for prediction. This does not
// certify coverage of the intervals or the existence of a flutter boundary.
[[nodiscard]] numeric::Result<void> visit_flutter(
    const io::CheckedCase&, const std::filesystem::path& si, FlutterVisitor&,
    const std::stop_token& = {}, FlutterStatus* = nullptr, const FlutterRestart* = nullptr,
    numeric::ExecutionBudget::Clock::time_point validated = numeric::ExecutionBudget::Clock::now(),
    std::optional<io::SourceDigest> expected_si = {}) noexcept;
// Return the owned mechanical sweep only after the queue has accepted
// every point. This has no authority to declare physical coverage.
[[nodiscard]] numeric::Result<io::FlutterTrack>
track_flutter(const io::CheckedCase&, const std::filesystem::path& si, const std::stop_token& = {},
              FlutterStatus* = nullptr, const std::filesystem::path* resume = nullptr,
              numeric::ExecutionBudget::Clock::time_point validated =
                  numeric::ExecutionBudget::Clock::now()) noexcept;
} // namespace uvlas::app
