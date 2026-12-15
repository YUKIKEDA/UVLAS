#include "checkpoint_closed_contour_test_support.hpp"

#include "coupling/checkpoint_closed_contour_execution.hpp"
#include "coupling/checkpoint_execution_environment.hpp"
#include "io/checkpoint_environment_record.hpp"
#include "io/source_digest.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <fstream>
#include <iostream>
#include <string_view>
#include <uvlas/core/build_info.hpp>
#include <vector>

namespace contour_checkpoint_test {
namespace {
using namespace uvlas;
namespace cf = coupling::detail;
namespace cp = io::detail;
namespace a = aero::detail;
using Words = std::vector<std::uint64_t>;

constexpr cp::CheckpointRuntimeImageLimits runtime_limits{512, 512ULL * 1024 * 1024};
const cp::CheckpointManifestLimits manifest_limits{
    {8192, 8, 256, 128, 64, 32, 4096, {io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
    {4, 1'000'000},
    8,
    2'000'000};
constexpr cp::CheckpointPublicationLimits publication_limits{8, 1'000'000, 2'000'000};
constexpr cp::CheckpointDirectoryLimits directory_limits{{1'000'000, 1'000'001, 32, 2'000'000}, 16};
constexpr cp::CheckpointFingerprints fingerprints{};
constexpr std::string_view physical_name = "verification-closed-contour-words";

template <class T>
T take(core::Result<T> result) {
    REQUIRE(result.has_value());
    return std::move(*result);
}

void append(Words& words, const a::ScaledEnclosure& bound) {
    const auto center = std::get<a::DoubleWord>(bound.center());
    words.push_back(std::bit_cast<std::uint64_t>(center.high));
    words.push_back(std::bit_cast<std::uint64_t>(center.low));
    words.push_back(std::bit_cast<std::uint64_t>(bound.radius()));
    words.push_back(static_cast<std::uint64_t>(bound.exponent()));
}

void append(Words& words, const cf::DiscreteLoadVector& bound) {
    for (const auto& value : bound)
        append(words, value);
}

Words physical_words(const cf::DiscreteCirculationLoads& loads) {
    const auto& primal = loads.primal();
    const auto& circulation =
        std::get<numerics::TwoWord<double>>(primal.solution().values().storage());
    const auto high_words = circulation.hi.values();
    REQUIRE(high_words.size() == 8);
    REQUIRE(loads.edge_count() == 18);
    Words words;
    for (std::size_t i = 0; i < high_words.size(); ++i) {
        words.push_back(std::bit_cast<std::uint64_t>(high_words[i]));
        words.push_back(std::bit_cast<std::uint64_t>(circulation.lo.values()[i]));
        const auto row = take(primal.row(i));
        words.push_back(row.face.value());
        append(words, row.original_residual);
    }
    for (std::size_t i = 0; i < loads.edge_count(); ++i) {
        const auto row = take(loads.edge(i));
        words.push_back(row.edge.value());
        append(words, row.force);
    }
    append(words, loads.total_force());
    append(words, loads.total_moment());
    return words;
}

void check_ranges(const cf::ClosedContourExecution& execution, std::size_t worker_count) {
    const auto compare = [worker_count](const cf::ClosedContourStageExecution& stage,
                                        std::span<const std::size_t> points) {
        const auto workers = stage.workers();
        REQUIRE(workers.size() == worker_count);
        for (std::size_t i = 0; i < workers.size(); ++i) {
            CAPTURE(i);
            CHECK(workers[i].first == points[i]);
            CHECK(workers[i].after_last == points[i + 1]);
            CHECK(workers[i].controls.supports_error_free_arithmetic());
        }
    };
    if (worker_count == 4) {
        constexpr std::array<std::size_t, 5> rows{0, 2, 4, 6, 8}, edges{0, 5, 10, 14, 18};
        compare(execution.assembly, rows);
        compare(execution.native_residual, rows);
        compare(execution.midpoint_induction, edges);
    } else {
        constexpr std::array<std::size_t, 2> rows{0, 8}, edges{0, 18};
        compare(execution.assembly, rows);
        compare(execution.native_residual, rows);
        compare(execution.midpoint_induction, edges);
    }
}

void save(const cf::DiscreteCirculationLoads& current) {
    const auto execution = current.primal().closed_contour_execution();
    check_ranges(execution, 4);
    const auto words = physical_words(current);
    core::ResourcePlan plan{20'000'000};
    const auto absent =
        cf::encode_checkpoint_closed_contour_execution({}, manifest_limits.chunk, plan, {});
    REQUIRE_FALSE(absent);
    CHECK(absent.error().code == core::FailureCode::CheckpointIncompatible);
    CHECK(plan.allocated_bytes() == 0);
    const std::array shape{static_cast<core::Index>(words.size())};
    const auto physical = take(cp::CheckpointChunk::encode(
        shape, std::span<const std::uint64_t>{words}, manifest_limits.chunk, plan, {}));
    const auto record = take(
        cf::encode_checkpoint_closed_contour_execution(execution, manifest_limits.chunk, plan, {}));
    const auto dense = current.primal().solution().dense_residual_execution();
    if (!dense) {
        FAIL("The accepted circulation solution has no residual worker observation");
        return;
    }
    const auto residual = take(
        cp::encode_checkpoint_dense_residual_execution(*dense, manifest_limits.chunk, plan, {}));
    const auto environment = take(cf::capture_checkpoint_process_environment(
        runtime_limits, manifest_limits.chunk, plan, {}));
    const auto publish = [&](std::uint64_t number, const cp::CheckpointChunk& controls) {
        const std::array chunks{
            cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, environment.build},
            cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, environment.images},
            cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, environment.caller},
            cp::NamedCheckpointChunk{cp::checkpoint_dense_residual_execution_name, residual},
            cp::NamedCheckpointChunk{physical_name, physical},
            cp::NamedCheckpointChunk{cf::checkpoint_closed_contour_execution_name, controls}};
        REQUIRE(cp::save_checkpoint_directory(".", number, chunks, fingerprints, manifest_limits,
                                              publication_limits, plan, {}));
    };
    publish(1, record);
    const auto decoded = take(record.decode(plan, {}));
    const auto source = std::get<core::PlannedBuffer<std::uint64_t>>(decoded).values();
    Words changed(source.begin(), source.end());
    constexpr std::size_t stage_width = 1 + 4 * 6;
    constexpr std::size_t first_residual_ftz = 1 + stage_width + 1 + 4;
    constexpr std::size_t first_midpoint_end = 1 + 2 * stage_width + 1 + 1;
    const std::array record_shape{static_cast<core::Index>(changed.size())};
    const auto publish_changed = [&](std::uint64_t number) {
        publish(number, take(cp::CheckpointChunk::encode(record_shape,
                                                         std::span<const std::uint64_t>{changed},
                                                         manifest_limits.chunk, plan, {})));
    };
    changed.at(first_residual_ftz) ^= 1;
    publish_changed(2);
    changed.at(first_residual_ftz) = source[first_residual_ftz];
    ++changed.at(first_midpoint_end);
    publish_changed(3);
    std::cout << "Saved three closed-contour stages, four workers and " << words.size()
              << " physical words\n";
}

void verify_record(const cf::ClosedContourExecution& execution,
                   const numerics::linear::DenseResidualExecution& dense, const Words& values,
                   const char* root, std::string_view digest,
                   std::optional<core::FailureCode> mismatch) {
    core::ResourcePlan plan{20'000'000};
    const auto binding = cp::decode_source_digest(digest);
    REQUIRE(binding.has_value());
    const auto checkpoint = take(cp::read_checkpoint_directory(
        root, io::SourceId{0}, fingerprints, manifest_limits, directory_limits, plan, {}, binding));
    const auto words = take(cp::read_checkpoint_environment_record(
        checkpoint, physical_name, static_cast<core::Index>(values.size()), plan, {}));
    REQUIRE(std::ranges::equal(words.values(), values));
    if (!mismatch) {
        const auto omitted = cf::verify_checkpoint_execution_environment(
            checkpoint, {.contour = &execution}, runtime_limits, manifest_limits.chunk, plan, {});
        REQUIRE_FALSE(omitted);
        CHECK(omitted.error().code == core::FailureCode::CheckpointIncompatible);
    }
    const auto status = cf::verify_checkpoint_execution_environment(
        checkpoint, {.residual = &dense, .contour = &execution}, runtime_limits,
        manifest_limits.chunk, plan, {});
    if (!mismatch && (build_info().uncommitted_changes || build_info().commit == "unknown"))
        mismatch = core::FailureCode::CheckpointIncompatible;
    if (mismatch) {
        REQUIRE_FALSE(status);
        CHECK(status.error().code == *mismatch);
    } else {
        REQUIRE(status);
    }
}

} // namespace

void Replay::verify(const cf::DiscreteCirculationLoads& current) const {
    if (mode == Mode::Save) {
        save(current);
        return;
    }
    const auto execution = current.primal().closed_contour_execution();
    const auto dense = current.primal().solution().dense_residual_execution();
    if (!dense) {
        FAIL("The accepted circulation solution has no residual worker observation");
        return;
    }
    check_ranges(execution, workers);
    const auto words = physical_words(current);
    if (mode == Mode::Parallel) {
        verify_record(execution, *dense, words, "checkpoint-1", manifest_sha256[0], std::nullopt);
        verify_record(execution, *dense, words, "checkpoint-2", manifest_sha256[1],
                      core::FailureCode::CheckpointIncompatible);
        verify_record(execution, *dense, words, "checkpoint-3", manifest_sha256[2],
                      core::FailureCode::CheckpointCorrupt);
        std::cout << "Closed-contour replay and authenticated residual FTZ and midpoint "
                     "range rejections passed\n";
    } else {
        verify_record(execution, *dense, words, "checkpoint-1", manifest_sha256[0],
                      core::FailureCode::CheckpointIncompatible);
        std::cout << "Identical closed-contour physical words with a different actual layout "
                     "rejected\n";
    }
}

Replay read_request() {
    std::ifstream request{"contour-checkpoint-request.txt"};
    std::string mode;
    REQUIRE(static_cast<bool>(request >> mode));
    if (mode == "save")
        return {4, Mode::Save, {}};
    REQUIRE((mode == "parallel" || mode == "serial"));
    std::array<std::string, 3> hashes;
    for (auto& hash : hashes)
        REQUIRE(static_cast<bool>(request >> hash));
    return mode == "parallel" ? Replay{4, Mode::Parallel, std::move(hashes)}
                              : Replay{1, Mode::Serial, std::move(hashes)};
}
} // namespace contour_checkpoint_test
