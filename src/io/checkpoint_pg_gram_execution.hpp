#pragma once

#include "checkpoint_chunk.hpp"

#include <uvlas/structure/pg_discrete_gram.hpp>

namespace uvlas::io::detail {

struct LoadedCheckpointDirectory;
inline constexpr std::string_view checkpoint_pg_gram_execution_name = "environment-pg-gram";
inline constexpr core::Index checkpoint_pg_gram_execution_words = 3 + 4 * 7;

/// Version 1 records point order within each task and merge in task order.
/// The rank-one u64 payload contains version, task and lane counts, then four
/// seven-word slots. A slot contains point begin/end, lane, C rounding,
/// binary64 rounding, FTZ and DAZ. Unused slots are zero.
[[nodiscard]] core::Result<CheckpointChunk>
encode_checkpoint_pg_gram_execution(const structure::PgDiscreteGramExecution&,
                                    CheckpointChunkLimits, core::ResourcePlan&,
                                    const std::stop_token&) noexcept;

/// Compare the authenticated record with a freshly calculated structural Gram.
[[nodiscard]] core::Result<void>
verify_checkpoint_pg_gram_execution(const LoadedCheckpointDirectory&,
                                    const structure::PgDiscreteGramExecution&, core::ResourcePlan&,
                                    const std::stop_token&) noexcept;

} // namespace uvlas::io::detail
