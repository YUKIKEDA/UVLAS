#include "checkpoint_environment_record.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::io::detail {
namespace {
[[nodiscard]] std::optional<std::uint64_t>
rounding_code(core::FloatingPointRounding mode) noexcept {
    using enum core::FloatingPointRounding;
    switch (mode) {
    case Nearest:
        return 0;
    case Downward:
        return 1;
    case Upward:
        return 2;
    case TowardZero:
        return 3;
    case Unknown:
        break;
    }
    return {};
}

} // namespace

std::optional<CheckpointFloatingPointWords>
checkpoint_floating_point_words(const core::FloatingPointEnvironment& live) noexcept {
    const auto c_rounding = rounding_code(live.c_rounding);
    const auto binary64_rounding = rounding_code(live.binary64_rounding);
    if (!c_rounding || !binary64_rounding) {
        return {};
    }
    return CheckpointFloatingPointWords{*c_rounding, *binary64_rounding, live.flush_to_zero,
                                        live.denormals_are_zero};
}

bool valid_checkpoint_floating_point_words(std::span<const std::uint64_t, 4> fields) noexcept {
    return fields[0] <= 3 && fields[1] <= 3 && fields[2] <= 1 && fields[3] <= 1;
}

namespace {
core::Result<core::PlannedBuffer<std::uint64_t>>
read_record(const LoadedCheckpointDirectory& checkpoint, std::string_view name,
            std::optional<core::Index> exact_words, core::Index maximum_words,
            core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    constexpr auto operation = core::Operation::Recover;
    const auto corrupt =
        std::unexpected(core::Failure{core::FailureCode::CheckpointCorrupt, operation});
    for (core::Index index = 0; index < checkpoint.manifest.size(); ++index) {
        if (stop.stop_requested()) {
            return std::unexpected(core::Failure{core::FailureCode::Cancelled, operation});
        }
        const auto entry = checkpoint.manifest.at(index);
        if (!entry) {
            return std::unexpected(entry.error());
        }
        if (entry->name != name) {
            continue;
        }
        const auto& header = entry->header;
        if (header.dtype != CheckpointDtype::U64 || header.shape.size() != 1 ||
            (exact_words && header.shape.front() != *exact_words)) {
            return corrupt;
        }
        if (header.shape.front() > maximum_words) {
            return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded, operation});
        }
        const auto chunk = checkpoint.payloads.at(index);
        if (!chunk) {
            return corrupt;
        }
        const auto stored = chunk->get().view();
        if (!stored || stored->header.dtype != header.dtype ||
            !std::ranges::equal(stored->header.shape, header.shape) ||
            stored->header.digest != header.digest) {
            return corrupt;
        }
        auto decoded = chunk->get().decode(plan, stop);
        if (!decoded) {
            return std::unexpected(decoded.error());
        }
        return std::get<core::PlannedBuffer<std::uint64_t>>(std::move(*decoded));
    }
    if (stop.stop_requested()) {
        return std::unexpected(core::Failure{core::FailureCode::Cancelled, operation});
    }
    return corrupt;
}

} // namespace

core::Result<core::PlannedBuffer<std::uint64_t>>
read_checkpoint_environment_record(const LoadedCheckpointDirectory& checkpoint,
                                   std::string_view name, core::Index words,
                                   core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    return read_record(checkpoint, name, words, words, plan, stop);
}

core::Result<core::PlannedBuffer<std::uint64_t>> read_bounded_checkpoint_environment_record(
    const LoadedCheckpointDirectory& checkpoint, std::string_view name, core::Index maximum_words,
    core::ResourcePlan& plan, const std::stop_token& stop) noexcept {
    return read_record(checkpoint, name, std::nullopt, maximum_words, plan, stop);
}

} // namespace uvlas::io::detail
