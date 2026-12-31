#pragma once
#include "io/critical_chunk.hpp"
#include "io/flutter_track.hpp"

namespace uvlas::io {
// Individual evidence must be supplied independently on each call.
// Neither the archive nor group-level correspondence qualifies a mode.
struct FlutterScanEvidence {
    FlutterTrack::Qualify qualify;
    FlutterTrack::Confirm confirm;
};
// One flutter_scan_v1_<seed attempt> per accepted chain. With no evidence
// every sign stays unresolved, even for roots away from the unit circle.
// Limits cover all chains together; chunk_bytes limits each encoded payload.
[[nodiscard]] numeric::Result<std::vector<CheckpointChunk>>
flutter_scan_chunks(const FlutterTrack&, FlutterQueueLimits, structure::PgTraceLimits,
                    std::uint64_t chunk_bytes, const std::stop_token& = {},
                    const FlutterScanEvidence& = {}) noexcept;
// Input blocks can arrive in any order. Require exactly one per seed and
// recheck rates, MAC groups, angles and independent qualifications.
// A mismatch in uncertainty is rejected even when signs have not changed.
// Results follow seed order. No acceptance or stability follows from replay.
[[nodiscard]] numeric::Result<std::vector<CriticalScan>>
restore_flutter_scan_chunks(std::span<const CheckpointChunk>, const FlutterTrack&,
                            FlutterQueueLimits, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                            const std::stop_token& = {}, const FlutterScanEvidence& = {}) noexcept;
} // namespace uvlas::io
