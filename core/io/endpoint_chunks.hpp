#pragma once
#include "coupled/recovery_j1.hpp"
#include "io/checkpoint_chunk.hpp"

namespace uvlas::io {
struct EndpointChunkLimits {
    std::uint64_t chunks, chunk_bytes, total_bytes;
    structure::PgTraceLimits work;
};

// Encode a checked recover_endpoint / recover_step result and the retained
// action from the same endpoint. Replay and acceptance precede this layer.
// Layout 1, j1_ prefix. World vectors are xyz. Quantity suffixes are SI
// (m_s2 = m/s^2, m2_s = m^2/s, n_mk = N*m^k by j1_lambda_m_power).
// P1 fields represent 2^exponent * (hi + lo +/- radius). Exact PG values
// have a final axis [negative, numerator, denominator, end] indexing
// j1_exact_limbs, least significant word first. Zero has an empty numerator.
// Quality 1 identifies discrete recovery, with no refinement certification.
// Only output chunks belong to this subset. Storage of the continuation
// stencil, segment, forcing and seven fingerprints is the caller's task.
[[nodiscard]] numeric::Result<std::vector<CheckpointChunk>>
endpoint_chunks(const coupled::j1::TransientModel&, const coupled::j1::TransientAction&,
                const coupled::j1::RecoveredEndpoint&, EndpointChunkLimits,
                const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<void>
check_endpoint_chunks(const coupled::j1::TransientModel&, const coupled::j1::TransientAction&,
                      const coupled::j1::RecoveredEndpoint&, std::span<const CheckpointChunk>,
                      EndpointChunkLimits, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
