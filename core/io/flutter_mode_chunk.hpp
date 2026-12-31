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
} // namespace uvlas::io
