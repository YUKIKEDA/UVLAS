#pragma once
#include "io/checkpoint_chunk.hpp"
#include "io/critical_intervals.hpp"
#include "structure/pg_trace.hpp"

namespace uvlas::io {
// Internal state of one nonempty accepted continuation chain. Compatibility,
// physical spectra, the queue and the rest of the restart belong to the caller.
// Limits on storage count logical scan buffers and the encoded block, not the
// caller's observations, allocator headers or temporary multiprecision scratch.
[[nodiscard]] numeric::Result<CheckpointChunk>
critical_chunk(std::span<const GrowthPoint>, const CriticalScan&, FlutterQueueLimits,
               structure::PgTraceLimits, std::uint64_t chunk_bytes,
               const std::stop_token& = {}) noexcept;
// Reconstruct the scan from separately checked spectra and verify every saved
// field against it. The snapshot must cover exactly these accepted points.
[[nodiscard]] numeric::Result<CriticalScan>
restore_critical_chunk(const CheckpointChunk&, std::span<const GrowthPoint> checked,
                       FlutterQueueLimits, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                       const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
