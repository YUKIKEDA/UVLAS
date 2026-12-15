#include "checkpoint_resume_budget.hpp"

#include <array>

namespace uvlas::io::detail {
namespace {
using core::Failure;
using core::FailureCode;
constexpr std::array shape{core::Index{4}};

bool valid(const CheckpointResumeBudget& value) noexcept {
    return value.wall_limit_ns != 0 && value.elapsed_ns <= value.wall_limit_ns &&
           value.started_iterations <= value.iteration_limit;
}
} // namespace

core::Result<CheckpointChunk>
encode_checkpoint_resume_budget(CheckpointResumeBudget value, CheckpointChunkLimits limits,
                                core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    constexpr auto operation = core::Operation::SaveCheckpoint;
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    if (!valid(value))
        return std::unexpected(Failure{FailureCode::InvalidInput, operation});
    const std::array fields{value.wall_limit_ns, value.elapsed_ns, value.iteration_limit,
                            value.started_iterations};
    return CheckpointChunk::encode(shape, std::span<const std::uint64_t>{fields}, limits, plan,
                                   stop);
}

core::Result<CheckpointResumeBudget>
read_checkpoint_resume_budget(const LoadedCheckpointDirectory& checkpoint, core::ResourcePlan& plan,
                              const std::stop_token& stop) noexcept {
    constexpr auto operation = core::Operation::Recover;
    const auto corrupt = std::unexpected(Failure{FailureCode::CheckpointCorrupt, operation});
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    for (core::Index i = 0; i < checkpoint.manifest.size(); ++i) {
        if (stop.stop_requested())
            return std::unexpected(Failure{FailureCode::Cancelled, operation});
        const auto entry = checkpoint.manifest.at(i);
        if (!entry)
            return corrupt;
        if (entry->name != checkpoint_resume_budget_name)
            continue;
        const auto owned = checkpoint.payloads.at(i);
        if (!owned)
            return corrupt;
        const auto chunk = owned->get().view();
        const auto matches = [](const CheckpointChunkHeader& h) {
            return h.dtype == CheckpointDtype::U64 && h.shape.size() == 1 &&
                   h.shape.front() == shape.front() &&
                   h.byte_count == checkpoint_resume_budget_bytes;
        };
        if (!chunk || !matches(entry->header) || !matches(chunk->header) ||
            chunk->header.digest != entry->header.digest)
            return corrupt;
        const auto decoded = owned->get().decode(plan, stop);
        if (!decoded)
            return std::unexpected(decoded.error());
        const auto* words = std::get_if<core::PlannedBuffer<std::uint64_t>>(&*decoded);
        if (!words || words->size() != 4)
            return corrupt;
        const auto fields = words->values();
        const CheckpointResumeBudget value{fields[0], fields[1], fields[2], fields[3]};
        if (!valid(value))
            return corrupt;
        return value;
    }
    return corrupt;
}
} // namespace uvlas::io::detail
