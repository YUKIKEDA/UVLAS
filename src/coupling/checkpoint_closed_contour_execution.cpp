#include "checkpoint_closed_contour_execution.hpp"

#include "discrete_nonpenetration.hpp"
#include "io/checkpoint_environment_record.hpp"

#include <algorithm>
#include <array>
#include <utility>

namespace uvlas::coupling::detail {
namespace {
namespace ckpt = io::detail;
using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;

constexpr std::uint64_t version = 1;
constexpr std::size_t slots = 4;
constexpr std::size_t slot_width = 6;
constexpr std::size_t stage_width = 1 + slots * slot_width;
constexpr core::Index field_count = 1 + 3 * stage_width;
constexpr std::array shape{field_count};
using Fields = std::array<std::uint64_t, field_count>;
static_assert(ClosedContourStageExecution::capacity == slots);

[[nodiscard]] std::unexpected<Failure> fail(FailureCode code, Operation operation) noexcept {
    return std::unexpected(Failure{code, operation});
}

[[nodiscard]] bool valid_worker_ranges(std::span<const std::uint64_t> fields) noexcept {
    const auto count = fields.front();
    if (count == 0)
        return std::ranges::all_of(fields, [](auto field) { return field == 0; });
    if (count > slots)
        return false;
    const auto last = fields[2 + slot_width * (count - 1)];
    if (last < count || !std::in_range<core::Index>(last))
        return false;
    std::uint64_t first = 0;
    std::size_t offset = 1;
    for (std::uint64_t i = 0; i < count; ++i) {
        const auto worker = fields.subspan(offset, slot_width);
        const auto end = first + last / count + static_cast<std::uint64_t>(i < last % count);
        if (worker[0] != first || worker[1] != end ||
            !ckpt::valid_checkpoint_floating_point_words(worker.subspan(2).first<4>()))
            return false;
        first = end;
        offset += slot_width;
    }
    return std::ranges::all_of(fields.subspan(offset), [](auto field) { return field == 0; });
}

[[nodiscard]] bool well_formed(std::span<const std::uint64_t> fields) noexcept {
    const auto assembly = fields.subspan(1, stage_width);
    const auto residual = fields.subspan(1 + stage_width, stage_width);
    const auto midpoint = fields.subspan(1 + 2 * stage_width, stage_width);
    const auto rows = assembly.front();
    if (rows == 0 || rows != residual.front() || !valid_worker_ranges(assembly) ||
        !valid_worker_ranges(residual) || !valid_worker_ranges(midpoint))
        return false;
    // Both circulation stages must span the same canonical collocation rows.
    const auto end = 2 + slot_width * (rows - 1);
    return assembly[end] == residual[end];
}

[[nodiscard]] Result<Fields> encode_fields(const ClosedContourExecution& execution,
                                           Operation operation) noexcept {
    Fields fields{version};
    const std::array stages{execution.assembly.workers(), execution.native_residual.workers(),
                            execution.midpoint_induction.workers()};
    auto tail = std::span{fields}.subspan(1);
    for (const auto stage : stages) {
        tail.front() = stage.size();
        std::size_t offset = 1;
        for (const auto& worker : stage) {
            const auto controls = ckpt::checkpoint_floating_point_words(worker.controls);
            if (!controls)
                return fail(FailureCode::CheckpointIncompatible, operation);
            tail[offset] = worker.first;
            tail[offset + 1] = worker.after_last;
            std::ranges::copy(*controls, tail.subspan(offset + 2, 4).begin());
            offset += slot_width;
        }
        tail = tail.subspan(stage_width);
    }
    if (!well_formed(fields))
        return fail(FailureCode::CheckpointIncompatible, operation);
    return fields;
}
} // namespace

Result<ckpt::CheckpointChunk> encode_checkpoint_closed_contour_execution(
    const ClosedContourExecution& execution, ckpt::CheckpointChunkLimits limits,
    core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::SaveCheckpoint;
    if (stop.stop_requested())
        return fail(FailureCode::Cancelled, operation);
    const auto fields = encode_fields(execution, operation);
    if (!fields)
        return std::unexpected(fields.error());
    return ckpt::CheckpointChunk::encode(shape, std::span<const std::uint64_t>{*fields}, limits,
                                         plan, stop);
}

Result<void> verify_checkpoint_closed_contour_execution(
    const ckpt::LoadedCheckpointDirectory& checkpoint, const ClosedContourExecution& execution,
    core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto recorded = ckpt::read_checkpoint_environment_record(
        checkpoint, checkpoint_closed_contour_execution_name, field_count, plan, stop);
    if (!recorded)
        return std::unexpected(recorded.error());
    const auto fields = recorded->values();
    if (fields.front() != version)
        return fail(FailureCode::CheckpointIncompatible, operation);
    if (!well_formed(fields))
        return fail(FailureCode::CheckpointCorrupt, operation);
    const auto live = encode_fields(execution, operation);
    if (!live)
        return std::unexpected(live.error());
    if (!std::ranges::equal(fields, *live))
        return fail(FailureCode::CheckpointIncompatible, operation);
    return {};
}

} // namespace uvlas::coupling::detail
