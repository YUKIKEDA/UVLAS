#pragma once
#include "io/checkpoint_chunk.hpp"
#include "numeric/execution.hpp"

#include <span>
namespace uvlas::io {
struct ExecutionChunks {
    CheckpointChunk budget, binding;
};
// resume-budget-v1 is exactly four words. The independent binding is
// SHA-256 of the canonical endpoint followed by those 32 bytes.
// Times are nanoseconds. Host deadlines never replace the Case caps.
[[nodiscard]] numeric::Result<ExecutionChunks>
execution_chunk(std::span<const unsigned char> endpoint, const numeric::ExecutionBudget&,
                const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<numeric::ExecutionBudget> resume_execution(
    const CheckpointChunk&, const CheckpointChunk& binding, std::span<const unsigned char> endpoint,
    numeric::ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
    std::optional<std::uint64_t> host_nanoseconds = {}, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
