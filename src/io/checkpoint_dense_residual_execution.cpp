#include "checkpoint_dense_residual_execution.hpp"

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
using numerics::linear::DenseResidualExecution;

constexpr std::uint64_t version = 1;
constexpr std::size_t worker_slots = 4;
constexpr std::size_t slot_width = 6;
constexpr core::Index field_count = 2 + slot_width * worker_slots;
static_assert(DenseResidualExecution::capacity <= worker_slots);
constexpr std::array shape{field_count};
using Fields = std::array<std::uint64_t, field_count>;

[[nodiscard]] std::unexpected<Failure> fail(FailureCode code, Operation operation) noexcept {
    return std::unexpected(Failure{code, operation});
}

[[nodiscard]] Result<Fields> encode_fields(const DenseResidualExecution& execution,
                                           Operation operation) noexcept {
    const auto workers = execution.workers();
    if (workers.empty()) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    Fields result{version, workers.size()};
    std::size_t offset = 2;
    for (const auto& worker : workers) {
        const auto controls = checkpoint_floating_point_words(worker.controls);
        if (!controls) {
            return fail(FailureCode::CheckpointIncompatible, operation);
        }
        result[offset] = static_cast<std::uint64_t>(worker.first_row);
        result[offset + 1] = static_cast<std::uint64_t>(worker.after_last_row);
        std::ranges::copy(*controls, std::span{result}.subspan(offset + 2, 4).begin());
        offset += slot_width;
    }
    return result;
}

[[nodiscard]] bool well_formed(std::span<const std::uint64_t> fields) noexcept {
    const auto count = fields[1];
    if (count == 0 || count > worker_slots) {
        return false;
    }
    std::uint64_t first_row = 0;
    std::size_t offset = 2;
    for (std::uint64_t worker = 0; worker < count; ++worker) {
        const auto slot = fields.subspan(offset, slot_width);
        if (slot[0] != first_row || slot[1] <= first_row || !std::in_range<core::Index>(slot[1]) ||
            !valid_checkpoint_floating_point_words(slot.subspan(2).first<4>())) {
            return false;
        }
        first_row = slot[1];
        offset += slot_width;
    }
    return std::ranges::all_of(fields.subspan(offset), [](auto part) { return part == 0; });
}
} // namespace

Result<CheckpointChunk>
encode_checkpoint_dense_residual_execution(const DenseResidualExecution& execution,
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

Result<void> verify_checkpoint_dense_residual_execution(const LoadedCheckpointDirectory& checkpoint,
                                                        const DenseResidualExecution& execution,
                                                        core::ResourcePlan& plan,
                                                        const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto recorded = read_checkpoint_environment_record(
        checkpoint, checkpoint_dense_residual_execution_name, field_count, plan, stop);
    if (!recorded) {
        return std::unexpected(recorded.error());
    }
    if (recorded->values().front() != version) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    if (!well_formed(recorded->values())) {
        return fail(FailureCode::CheckpointCorrupt, operation);
    }
    const auto live = encode_fields(execution, operation);
    if (!live) {
        return std::unexpected(live.error());
    }
    if (!std::ranges::equal(recorded->values(), *live)) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    return {};
}

} // namespace uvlas::io::detail
