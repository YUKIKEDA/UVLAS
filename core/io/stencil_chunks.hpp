#pragma once
#include "io/endpoint_chunks.hpp"
#include "io/execution_chunk.hpp"
#include "io/j1_fingerprints.hpp"
namespace uvlas::io {
struct StencilLimits {
    coupled::j1::EndpointHistoryLimits history;
    EndpointChunkLimits chunks;
};
struct RestartedJ1 {
    coupled::j1::ReplayedEndpoint endpoint;
    numeric::ExecutionBudget execution;
};
struct ResumeBudget {
    numeric::ExecutionBudget::Clock::time_point validated;
    numeric::ExecutionLimit current;
    std::optional<std::uint64_t> host_nanoseconds{};
};
// Produce all named chunks in sorted order, including the recovered
// outputs and the execution record bound to the canonical endpoint.
[[nodiscard]] numeric::Result<std::vector<CheckpointChunk>>
j1_chunks(const J1RunView&, coupled::transfer::Key, aero::ReleaseEpoch,
          std::span<const unsigned char> image, const numeric::ExecutionBudget&, StencilLimits,
          const std::stop_token& stop = {}) noexcept;
// Only after decode_j1_manifest and verify_chunks. Reconstruct the endpoint
// from the named chunks alone, then compare the derived layout and outputs.
[[nodiscard]] numeric::Result<RestartedJ1>
resume_j1_chunks(const J1RunView&, std::span<const CheckpointChunk>, ResumeBudget, StencilLimits,
                 const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
