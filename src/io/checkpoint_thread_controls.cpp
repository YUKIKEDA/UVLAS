#include "checkpoint_thread_controls.hpp"

#include "checkpoint_environment_record.hpp"

#include <algorithm>
#include <array>
#include <uvlas/core/floating_point_environment.hpp>

namespace uvlas::io::detail {
namespace {
using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;

constexpr std::uint64_t version = 1;
constexpr core::Index field_count = checkpoint_thread_controls_words;
constexpr std::array shape{field_count};
using Fields = std::array<std::uint64_t, field_count>;

[[nodiscard]] std::unexpected<Failure> fail(FailureCode code, Operation operation) noexcept {
    return std::unexpected(Failure{code, operation, {}});
}

[[nodiscard]] Result<Fields> observe_fields(Operation operation) noexcept {
    const auto encoded =
        checkpoint_floating_point_words(core::current_floating_point_environment());
    if (!encoded) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    Fields fields{version};
    std::ranges::copy(*encoded, fields.begin() + 1);
    return fields;
}
} // namespace

Result<CheckpointChunk> encode_checkpoint_thread_controls(CheckpointChunkLimits limits,
                                                          core::ResourcePlan& plan,
                                                          const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::SaveCheckpoint;
    if (stop.stop_requested()) {
        return fail(FailureCode::Cancelled, operation);
    }
    const auto fields = observe_fields(operation);
    if (!fields) {
        return std::unexpected(fields.error());
    }
    return CheckpointChunk::encode(shape, std::span<const std::uint64_t>{*fields}, limits, plan,
                                   stop);
}

Result<void> verify_checkpoint_thread_controls(const LoadedCheckpointDirectory& checkpoint,
                                               core::ResourcePlan& plan,
                                               const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto stored = read_checkpoint_environment_record(
        checkpoint, checkpoint_thread_controls_name, field_count, plan, stop);
    if (!stored) {
        return std::unexpected(stored.error());
    }
    const auto fields = stored->values();
    if (fields[0] != version) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    if (!valid_checkpoint_floating_point_words(fields.subspan(1).first<4>())) {
        return fail(FailureCode::CheckpointCorrupt, operation);
    }
    const auto current = observe_fields(operation);
    if (!current) {
        return std::unexpected(current.error());
    }
    if (!std::ranges::equal(fields, *current)) {
        return fail(FailureCode::CheckpointIncompatible, operation);
    }
    return {};
}

} // namespace uvlas::io::detail
