#include "checkpoint_flat_projected_rhs.hpp"

#include "structure/pg_flat_reduction.hpp"

#include <algorithm>
#include <array>

namespace uvlas::coupling::detail {
namespace cp = io::detail;
using core::Failure;
using core::FailureCode;
using core::Operation;
using core::Result;

namespace {

Result<CheckpointFlatProjectedRhs>
encode_projected_rhs(const structure::detail::PgFlatReducedSystem& system,
                     cp::CheckpointChunkLimits limits, core::ResourcePlan& plan,
                     Operation operation, const std::stop_token& stop) noexcept {
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});

    const auto& rhs = system.projected_rhs();
    const auto [rows, columns, stride] = rhs.shape();
    const auto* words = std::get_if<numerics::TwoWord<double>>(&rhs.storage());
    if (!words || rows <= 0 || rows % 3 != 0 || columns != 1 || stride < rows)
        return std::unexpected(Failure{FailureCode::InvalidInput, operation});

    const std::array shape{rows};
    const auto encode =
        [&](const numerics::DenseMatrix<double>& values) -> Result<cp::CheckpointChunk> {
        auto chunk = cp::CheckpointChunk::encode(
            shape, values.values().first(static_cast<std::size_t>(rows)), limits, plan, stop);
        if (!chunk) {
            auto failure = chunk.error();
            failure.operation = operation;
            return std::unexpected(failure);
        }
        return chunk;
    };
    auto high = encode(words->hi);
    if (!high)
        return std::unexpected(high.error());
    auto low = encode(words->lo);
    if (!low)
        return std::unexpected(low.error());
    return CheckpointFlatProjectedRhs{std::move(*high), std::move(*low)};
}

Result<std::reference_wrapper<const cp::CheckpointChunk>>
compare_plane(const cp::LoadedCheckpointDirectory& checkpoint, std::string_view name,
              const cp::CheckpointChunk& current, const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto corrupt = std::unexpected(Failure{FailureCode::CheckpointCorrupt, operation});
    const auto expected = current.view();
    if (!expected)
        return corrupt;
    for (core::Index i = 0; i < checkpoint.manifest.size(); ++i) {
        if (stop.stop_requested())
            return std::unexpected(Failure{FailureCode::Cancelled, operation});
        const auto entry = checkpoint.manifest.at(i);
        if (!entry)
            return std::unexpected(entry.error());
        if (entry->name != name)
            continue;
        const auto owned = checkpoint.payloads.at(i);
        if (!owned)
            return corrupt;
        const auto saved = owned->get().view();
        if (!saved || saved->header.dtype != cp::CheckpointDtype::F64 ||
            saved->header.shape.size() != 1 || saved->header.shape.front() <= 0 ||
            saved->header.shape.front() % 3 != 0 ||
            !std::ranges::equal(saved->header.shape, entry->header.shape) ||
            saved->header.dtype != entry->header.dtype ||
            saved->header.digest != entry->header.digest)
            return corrupt;

        if (const auto valid = owned->get().require_finite_f64(stop); !valid)
            return std::unexpected(valid.error());
        if (!std::ranges::equal(saved->header.shape, expected->header.shape) ||
            saved->header.digest != expected->header.digest)
            return std::unexpected(Failure{FailureCode::CheckpointIncompatible, operation});
        return *owned;
    }
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    return corrupt;
}

Result<numerics::DenseMatrix<double>> decode_plane(const cp::CheckpointChunk& chunk,
                                                   numerics::DenseShape shape,
                                                   core::ResourcePlan& plan,
                                                   const std::stop_token& stop) noexcept {
    auto decoded = chunk.decode(plan, stop);
    if (!decoded)
        return std::unexpected(decoded.error());
    const auto* values = std::get_if<core::PlannedBuffer<double>>(&*decoded);
    if (!values)
        return std::unexpected(Failure{FailureCode::CheckpointCorrupt, Operation::Recover});
    return numerics::DenseMatrix<double>::copy(shape, values->values(), plan, Operation::Recover);
}

using Planes = std::array<std::reference_wrapper<const cp::CheckpointChunk>, 2>;

Result<Planes> check_planes(const cp::LoadedCheckpointDirectory& checkpoint,
                            const structure::detail::PgFlatReducedSystem& system,
                            cp::CheckpointChunkLimits limits, core::ResourcePlan& plan,
                            const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    const auto expected = encode_projected_rhs(system, limits, plan, operation, stop);
    if (!expected)
        return std::unexpected(expected.error());
    const auto high =
        compare_plane(checkpoint, checkpoint_flat_projected_rhs_high_name, expected->high, stop);
    if (!high)
        return std::unexpected(high.error());
    const auto low =
        compare_plane(checkpoint, checkpoint_flat_projected_rhs_low_name, expected->low, stop);
    if (!low)
        return std::unexpected(low.error());

    return Planes{*high, *low};
}

} // namespace

Result<CheckpointFlatProjectedRhs>
encode_checkpoint_flat_projected_rhs(const structure::detail::PgFlatReducedSystem& system,
                                     cp::CheckpointChunkLimits limits, core::ResourcePlan& plan,
                                     const std::stop_token& stop) noexcept {
    return encode_projected_rhs(system, limits, plan, Operation::SaveCheckpoint, stop);
}

Result<numerics::PrecisionBuffer<double>>
read_checkpoint_flat_projected_rhs(const cp::LoadedCheckpointDirectory& checkpoint,
                                   const structure::detail::PgFlatReducedSystem& system,
                                   core::NumericalGeneration generation,
                                   cp::CheckpointChunkLimits limits, core::ResourcePlan& plan,
                                   const std::stop_token& stop) noexcept {
    constexpr auto operation = Operation::Recover;
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});
    if (generation == system.projected_rhs().generation())
        return std::unexpected(Failure{FailureCode::StaleGeneration, operation});

    const auto checked = check_planes(checkpoint, system, limits, plan, stop);
    if (!checked)
        return std::unexpected(checked.error());

    const auto rows = system.projected_rhs().shape().rows;
    const numerics::DenseShape shape{rows, 1, rows};
    auto restored_high = decode_plane(checked->front().get(), shape, plan, stop);
    if (!restored_high)
        return std::unexpected(restored_high.error());
    auto restored_low = decode_plane(checked->back().get(), shape, plan, stop);
    if (!restored_low)
        return std::unexpected(restored_low.error());
    if (stop.stop_requested())
        return std::unexpected(Failure{FailureCode::Cancelled, operation});

    auto restored = numerics::PrecisionBuffer<double>::two_word(
        std::move(*restored_high), std::move(*restored_low), generation);
    if (!restored) {
        auto failure = restored.error();
        failure.operation = operation;
        return std::unexpected(failure);
    }
    return restored;
}

} // namespace uvlas::coupling::detail
