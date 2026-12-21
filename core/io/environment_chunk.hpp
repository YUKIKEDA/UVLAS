#pragma once
#include "io/checkpoint_chunk.hpp"
#include "numeric/failure.hpp"

#include <stop_token>
namespace uvlas::io {
[[nodiscard]] numeric::Result<CheckpointChunk>
environment_chunk(std::uint64_t cap, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<void> check_environment(const CheckpointChunk& chunk,
                                                      const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
