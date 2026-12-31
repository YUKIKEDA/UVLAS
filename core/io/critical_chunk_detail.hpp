#pragma once
#include "io/critical_chunk.hpp"
#include "structure/pg_trace_detail.hpp"

#include <string_view>

namespace uvlas::io::critical_detail {
// The same v1 payload under either the standalone or the per-seed name.
// Caller owns the cumulative storage and operation limits and catches failures.
CheckpointChunk encode(std::string_view, std::span<const GrowthPoint>, FlutterQueueLimits,
                       structure::trace_detail::Work&, std::uint64_t, const CriticalScan* expected);
CriticalScan decode(std::string_view, const CheckpointChunk&, std::span<const GrowthPoint>,
                    FlutterQueueLimits, structure::trace_detail::Work&, std::uint64_t);
} // namespace uvlas::io::critical_detail
