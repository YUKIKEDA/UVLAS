#pragma once
#include "../structure/pg_partition_test_support.hpp"
#include "coupling/case_flat_checkpoint_groups.hpp"
#include "coupling/case_pg_flat_replay.hpp"
#include "io/source_digest.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <type_traits>
#include <vector>

namespace uvlas::test::flat_checkpoint {
using State = coupling::detail::CasePgFlatReplayState;
using Owner = coupling::detail::CaseFlatCheckpointGroups;
static_assert(!std::is_aggregate_v<State>);
static_assert(std::is_same_v<decltype(std::declval<State&>().system()),
                             const structure::detail::PgFlatReducedSystem&>);

// Reconstruct the non-rational records independently of the product hash writer.
inline void check_groups(const io::SiCase& source, const State& state) {
    constexpr auto op = core::Operation::Recover;
    namespace cp = io::detail;
    core::ResourcePlan memory{std::uint64_t{64} * 1024 * 1024};
    const auto cancelled =
        Owner::prepare(source, state, memory, op, partition_test::requested_stop_token());
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);
    CHECK(memory.allocated_bytes() == 0);
    core::ResourcePlan empty{0};
    const auto exhausted = Owner::prepare(source, state, empty, op, {});
    REQUIRE_FALSE(exhausted);
    CHECK(exhausted.error().code == core::FailureCode::ResourceExceeded);

    auto prepared = Owner::prepare(source, state, memory, op, {});
    INFO((prepared ? -1 : static_cast<int>(prepared.error().code)));
    REQUIRE(prepared);
    const auto original = cp::frame_checkpoint_fingerprints(prepared->groups(), {7, 4096}, op, {});
    const auto moved = std::move(*prepared);
    const auto absent = cp::frame_checkpoint_fingerprints(prepared->groups(), {7, 4096}, op, {});
    REQUIRE_FALSE(absent);
    CHECK(absent.error().code == core::FailureCode::InvalidInput);
    const auto groups = moved.groups();
    const auto transferred = cp::frame_checkpoint_fingerprints(groups, {7, 4096}, op, {});
    REQUIRE(original);
    REQUIRE(transferred);
    CHECK(*original == *transferred);
    const auto check = [&](std::size_t index, std::string_view key, const auto& write_fields) {
        std::vector<std::byte> bytes;
        const auto append = [&](const auto& data) {
            const auto view = std::as_bytes(std::span{data});
            bytes.insert(bytes.end(), view.begin(), view.end());
        };
        const auto u64 = [&](std::uint64_t value) {
            for (unsigned shift = 0; shift < 64; shift += 8)
                bytes.push_back(static_cast<std::byte>((value >> shift) & 255U));
        };
        append(key);
        write_fields(u64, append);
        auto expected = cp::source_digest(bytes);
        const auto& group = groups.at(index);
        REQUIRE(group.encoding_version == 1);
        REQUIRE(group.records.size() == 1);
        const auto& record = group.records.front();
        CHECK(record.key == key);
        REQUIRE(record.encoded_size == expected.bytes.size());
        cp::CheckpointFingerprintSink compare{
            &expected,
            [](void* src, std::span<const std::byte> data) noexcept -> core::Result<void> {
                if (!std::ranges::equal(data, static_cast<const io::SourceDigest*>(src)->bytes))
                    return std::unexpected(
                        core::Failure{core::FailureCode::InvalidInput, core::Operation::Recover});
                return {};
            }};
        REQUIRE(record.emit(record, compare));
    };
    const auto& chart = state.chart.chart();
    const auto layout = chart.original().layout();
    REQUIRE(layout.size() == 1);
    check(1, "pg-fixed-basis-v1", [&](const auto& word, const auto& append) {
        word(1);
        word(0);
        word(static_cast<std::uint64_t>(layout.front().count));
        append(layout.front().basis.bytes);
    });
    check(3, "pg-static-constraints-v1", [&](const auto& word, const auto& append) {
        append(state.system().chart().bytes);
        word(chart.free_columns().size());
        for (auto index : chart.free_columns())
            word(static_cast<std::uint64_t>(index));
    });
    check(6, "pg-flat-rhs-v2", [](const auto& word, const auto& append) {
        for (const std::string_view name : {"flat-rhs-hi-v2", "flat-rhs-lo-v2"}) {
            word(name.size());
            append(name);
        }
    });
}
} // namespace uvlas::test::flat_checkpoint
