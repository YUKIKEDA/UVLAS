#pragma once
#include "io/checkpoint_chunk.hpp"
#include "io/flutter_extraction.hpp"
#include "io/flutter_queue.hpp"

namespace uvlas::io {
// Borrow verified Case settings and journal coordinates. No history action
// or re-solve of a past equilibrium is needed to read a point.
struct ModeBinding {
    const FlutterTrial& trial;
    const FlutterArnoldi& policy;
    numeric::EigenStamp stamp;
    std::span<const double> diagonal;
    coupled::transfer::Key key;
    aero::Position origin;
};
[[nodiscard]] numeric::Result<CheckpointChunk>
mode_chunk(const ModeBinding&, std::span<const CheckedMode>, structure::PgTraceLimits,
           std::uint64_t chunk_bytes, const std::stop_token& = {}) noexcept;
// Restore previously checked evidence, never certify an untrusted spectrum.
// The caller checks compatibility fingerprints, journal and anchor.
[[nodiscard]] numeric::Result<std::vector<CheckedMode>>
restore_mode_chunk(const CheckpointChunk&, const ModeBinding&, std::size_t count,
                   structure::PgTraceLimits, std::uint64_t chunk_bytes,
                   const std::stop_token& = {}) noexcept;
// Unverified scheduler coordinates. Cross-check the full, ordered list
// with resume_flutter_queue before preparing any historical Case, then
// validate every payload with restore_regular_spectrum.
struct SpectrumIndex {
    FlutterTrial trial;
    std::size_t count;
};
[[nodiscard]] numeric::Result<SpectrumIndex>
inspect_regular_spectrum(const CheckpointChunk&, const FlutterSearch&, structure::PgTraceLimits,
                         std::uint64_t chunk_bytes, const std::stop_token& = {}) noexcept;
// The static comparison order is derived from the current fixed-window J1 Case.
[[nodiscard]] numeric::Result<std::size_t> regular_spectrum_order(const StaticInput&) noexcept;
struct RegularSpectrum {
    std::vector<CheckedMode> roots;
    CaseHistory::Regularity proof;
};
[[nodiscard]] numeric::Result<CheckpointChunk>
regular_spectrum_chunk(const ModeBinding&, std::span<const CheckedMode>,
                       const CaseHistory::Regularity&, std::size_t static_order,
                       structure::PgTraceLimits, std::uint64_t chunk_bytes,
                       const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<RegularSpectrum>
restore_regular_spectrum(const CheckpointChunk&, const ModeBinding&, std::size_t count,
                         std::size_t static_order, structure::PgTraceLimits,
                         std::uint64_t chunk_bytes, const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
