#pragma once
#include "io/critical_chunk.hpp"
#include "io/flutter_track.hpp"

namespace uvlas::io {
// One flutter_scan_v1_<seed attempt> per accepted chain. No independently
// qualified total uncertainty or link evidence is supplied. Every growth
// sign remains unresolved, including roots away from the unit circle.
// Limits cover all chains together; chunk_bytes limits each encoded payload.
[[nodiscard]] numeric::Result<std::vector<CheckpointChunk>>
flutter_scan_chunks(const FlutterTrack&, FlutterQueueLimits, structure::PgTraceLimits,
                    std::uint64_t chunk_bytes, const std::stop_token& = {}) noexcept;
// Input blocks can arrive in any order. Require exactly one per seed and
// recheck against all rates, MAC index sets and angles of the restored track.
// Results follow seed order. No acceptance or stability follows from replay.
[[nodiscard]] numeric::Result<std::vector<CriticalScan>>
restore_flutter_scan_chunks(std::span<const CheckpointChunk>, const FlutterTrack&,
                            FlutterQueueLimits, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                            const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
