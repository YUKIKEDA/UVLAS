#pragma once
#include "io/checkpoint_chunk.hpp"
#include "io/flutter_queue.hpp"

namespace uvlas::io {
// Internal scheduler state only. The owner checks the seven compatibility
// fingerprints and restores the spectra before accepting a continuation.
[[nodiscard]] numeric::Result<CheckpointChunk>
flutter_queue_chunk(const FlutterQueue&, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                    const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<FlutterQueue>
resume_flutter_queue(const FlutterSearch&, FlutterQueueLimits,
                     std::span<const FlutterTrial> spectra, const CheckpointChunk&,
                     structure::PgTraceLimits, std::uint64_t chunk_bytes,
                     const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
