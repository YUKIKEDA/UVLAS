#include "checkpoint_build_record.hpp"

#include "checkpoint_environment_record.hpp"

#include <array>
#include <uvlas/core/build_info.hpp>

namespace uvlas::io::detail {
namespace {
using Code = core::FailureCode;
using Operation = core::Operation;
constexpr std::uint64_t version = 1;
constexpr std::size_t header_words = checkpoint_build_record_header_words;
constexpr std::size_t width = sizeof(std::uint64_t);

constexpr std::uint64_t word_count(std::uint64_t bytes) noexcept {
    return header_words + bytes / width + static_cast<std::uint64_t>(bytes % width != 0);
}

std::unexpected<core::Failure> fail(Code code, Operation operation) noexcept {
    return std::unexpected(core::Failure{code, operation});
}

} // namespace

core::Result<CheckpointChunk> encode_checkpoint_build_record(CheckpointChunkLimits limits,
                                                             core::ResourcePlan& plan,
                                                             const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::SaveCheckpoint;
    return core::guard_entry(
        operation, Code::InvalidInput, {}, [&]() -> core::Result<CheckpointChunk> {
            if (stop.stop_requested())
                return fail(Code::Cancelled, operation);
            // This temporary contains only the running binary's fixed build metadata.
            const auto text = build_info_json();
            const auto count = word_count(text.size());
            if (limits.maximum_rank < 1 || count > limits.maximum_payload_bytes / width)
                return fail(Code::ResourceExceeded, operation);
            const std::array shape{static_cast<core::Index>(count)};
            auto buffer = plan.allocate<std::uint64_t>(shape.front(), operation);
            if (!buffer)
                return std::unexpected(buffer.error());
            const auto words = buffer->values();
            words[0] = version;
            words[1] = text.size();
            for (std::size_t i = 0; i < text.size(); ++i) {
                const std::uint64_t byte = static_cast<unsigned char>(text[i]);
                words[header_words + i / width] |= byte << (8 * (i % width));
            }
            return CheckpointChunk::encode(shape, std::span<const std::uint64_t>{words}, limits,
                                           plan, stop);
        });
}

core::Result<void> verify_checkpoint_build_record(const LoadedCheckpointDirectory& checkpoint,
                                                  CheckpointChunkLimits limits,
                                                  core::ResourcePlan& plan,
                                                  const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    return core::guard_entry(
        operation, Code::CheckpointIncompatible, {}, [&]() -> core::Result<void> {
            if (stop.stop_requested())
                return fail(Code::Cancelled, operation);
            if (limits.maximum_rank < 1)
                return fail(Code::ResourceExceeded, operation);
            const auto stored = read_bounded_checkpoint_environment_record(
                checkpoint, checkpoint_build_record_name,
                static_cast<core::Index>(limits.maximum_payload_bytes / width), plan, stop);
            if (!stored)
                return std::unexpected(stored.error());
            const auto words = stored->values();
            if (words.size() < header_words)
                return fail(Code::CheckpointCorrupt, operation);
            if (words[0] != version)
                return fail(Code::CheckpointIncompatible, operation);
            const auto length = words[1];
            if (length == 0 || word_count(length) != words.size())
                return fail(Code::CheckpointCorrupt, operation);
            const auto remainder = length % width;
            if (remainder != 0 && (words.back() >> (8 * remainder)) != 0)
                return fail(Code::CheckpointCorrupt, operation);
            const auto live = build_info();
            if (live.uncommitted_changes || live.commit.empty() || live.commit == "unknown")
                return fail(Code::CheckpointIncompatible, operation);
            const auto text = build_info_json();
            if (length != text.size())
                return fail(Code::CheckpointIncompatible, operation);
            for (std::size_t i = 0; i < text.size(); ++i) {
                const auto byte = words[header_words + i / width] >> (8 * (i % width));
                if ((byte & 0xffU) != static_cast<unsigned char>(text[i]))
                    return fail(Code::CheckpointIncompatible, operation);
            }
            if (stop.stop_requested())
                return fail(Code::Cancelled, operation);
            return {};
        });
}

} // namespace uvlas::io::detail
