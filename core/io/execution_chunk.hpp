#pragma once
#include "io/checkpoint_chunk.hpp"
#include "numeric/execution.hpp"

#include <span>
namespace uvlas::io {
// Version 1, u64[9]: version, time and iteration caps, time and
// iterations spent, then the four words of the endpoint SHA-256.
// Times are nanoseconds. Host deadlines never replace the Case caps.
[[nodiscard]] numeric::Result<CheckpointChunk>
execution_chunk(std::span<const unsigned char> endpoint, const numeric::ExecutionBudget&,
                const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<numeric::ExecutionBudget> resume_execution(
    const CheckpointChunk&, std::span<const unsigned char> endpoint,
    numeric::ExecutionBudget::Clock::time_point validated, numeric::ExecutionLimit current,
    std::optional<std::uint64_t> host_nanoseconds = {}, const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
