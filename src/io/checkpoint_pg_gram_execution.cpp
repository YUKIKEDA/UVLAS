#include "checkpoint_pg_gram_execution.hpp"

#include "checkpoint_environment_record.hpp"

#include <algorithm>
#include <array>
#include <utility>

namespace uvlas::io::detail {
namespace {
using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;
using structure::PgDiscreteGramExecution;

constexpr std::uint64_t version = 1;
constexpr std::size_t header = 3;
constexpr std::size_t slot_count = 4;
constexpr std::size_t slot_width = 7;
constexpr core::Index field_count = header + slot_width * slot_count;
static_assert(PgDiscreteGramExecution::capacity == slot_count);
static_assert(field_count == checkpoint_pg_gram_execution_words);
constexpr std::array shape{field_count};
using Fields = std::array<std::uint64_t, field_count>;

[[nodiscard]] std::unexpected<Failure> fail(FailureCode code, Operation operation) noexcept {
    return std::unexpected(Failure{code, operation});
}

[[nodiscard]] bool well_formed(std::span<const std::uint64_t> fields) noexcept {
    const auto tasks = fields[1];
    const auto lanes = fields[2];
    if ((tasks != 1 && tasks != slot_count) || lanes == 0 || lanes > tasks ||
        (tasks == slot_count && lanes == 1)) {
        return false;
    }
    std::uint64_t first_point = 0;
    std::size_t offset = header;
    for (std::uint64_t task = 0; task < tasks; ++task) {
        const auto slot = fields.subspan(offset, slot_width);
        if (slot[0] != first_point || slot[1] <= first_point ||
            !std::in_range<core::Index>(slot[1]) || slot[2] != task % lanes ||
            !valid_checkpoint_floating_point_words(slot.subspan(3).first<4>())) {
            return false;
        }
        first_point = slot[1];
        offset += slot_width;
    }
    return std::ranges::all_of(fields.subspan(offset), [](auto value) { return value == 0; });
}

[[nodiscard]] Result<Fields> encode_fields(const PgDiscreteGramExecution& execution,
                                           Operation operation) noexcept {
    const auto tasks = execution.tasks();
    Fields fields{version, tasks.size(), execution.lanes()};
    std::size_t offset = header;
    for (const auto& task : tasks) {
        const auto controls = checkpoint_floating_point_words(task.controls);
        if (!controls || task.first_point < 0 || task.after_last_point < 0) {
            return fail(FailureCode::CheckpointIncompatible, operation);
        }
        fields[offset] = static_cast<std::uint64_t>(task.first_point);
        fields[offset + 1] = static_cast<std::uint64_t>(task.after_last_point);
        fields[offset + 2] = task.lane;
        std::ranges::copy(*controls, std::span{fields}.subspan(offset + 3, 4).begin());
        offset += slot_width;
    }
    if (!well_formed(fields)) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    return fields;
}
} // namespace

Result<CheckpointChunk>
encode_checkpoint_pg_gram_execution(const PgDiscreteGramExecution& execution,
                                    CheckpointChunkLimits limits, core::ResourcePlan& plan,
                                    const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::SaveCheckpoint;
    if (stop.stop_requested()) {
        return fail(FailureCode::Cancelled, operation);
    }
    const auto fields = encode_fields(execution, operation);
    if (!fields) {
        return std::unexpected(fields.error());
    }
    return CheckpointChunk::encode(shape, std::span<const std::uint64_t>{*fields}, limits, plan,
                                   stop);
}

Result<void> verify_checkpoint_pg_gram_execution(const LoadedCheckpointDirectory& checkpoint,
                                                 const PgDiscreteGramExecution& execution,
                                                 core::ResourcePlan& plan,
                                                 const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto recorded = read_checkpoint_environment_record(
        checkpoint, checkpoint_pg_gram_execution_name, field_count, plan, stop);
    if (!recorded) {
        return std::unexpected(recorded.error());
    }
    const auto fields = recorded->values();
    if (fields.front() != version) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    if (!well_formed(fields)) {
        return fail(FailureCode::CheckpointCorrupt, operation);
    }
    const auto live = encode_fields(execution, operation);
    if (!live) {
        return std::unexpected(live.error());
    }
    if (!std::ranges::equal(fields, *live)) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    return {};
}

} // namespace uvlas::io::detail
