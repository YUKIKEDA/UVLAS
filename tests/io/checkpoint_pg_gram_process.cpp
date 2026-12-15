#include "../structure/pg_conditioning_test_support.hpp"
#include "checkpoint_directory.hpp"
#include "checkpoint_pg_gram_execution.hpp"
#include "coupling/checkpoint_execution_environment.hpp"
#include "source_digest.hpp"

#include <array>
#include <cfenv>
#include <filesystem>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <thread>
#include <uvlas/core/build_info.hpp>
#include <variant>

namespace {
using namespace uvlas;
namespace cp = io::detail;
namespace fixture = pg_conditioning_test;
using structure::PgDiscreteGram;

constexpr std::uint32_t output_bits = 32;
constexpr cp::CheckpointRuntimeImageLimits runtime_limits{512, 512ULL * 1024 * 1024};
const cp::CheckpointManifestLimits manifest_limits{
    {8192, 8, 256, 128, 64, 32, 4096, {io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
    {4, 2'000'000},
    8,
    2'000'000};
constexpr cp::CheckpointPublicationLimits publication_limits{8, 1'000'000, 2'000'000};
constexpr cp::CheckpointDirectoryLimits directory_limits{{1'000'000, 1'000'001, 32, 2'000'000}, 16};
constexpr cp::CheckpointFingerprints fingerprints{};
constexpr std::string_view endpoint_name = "verification-gram-endpoints";

void require(bool condition, std::string_view stage) {
    if (!condition)
        throw std::runtime_error(std::string{stage});
}

void configure_inherited_worker_controls() {
#if defined(__linux__) && defined(__x86_64__)
    // POSIX threads inherit their creator's environment. Set distinct controls
    // so a record populated with default values cannot satisfy this test.
    require(std::fesetround(FE_UPWARD) == 0, "could not set the caller rounding direction");
    constexpr unsigned int daz_mask = 0x0040U;
    _mm_setcsr(_mm_getcsr() | _MM_FLUSH_ZERO_ON | daz_mask);
#endif
}

PgDiscreteGram calculate(bool explicit_rule, core::ResourcePlan& plan) {
    partition_test::Fixture input;
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto length = input.r("2");
    auto basis = fixture::make_basis(input, length, workspace, plan);
    const auto reference = partition_test::take(basis.source());
    const auto volumes = partition_test::take(reference.partition.volumes());
    constexpr structure::PgDiscreteGramGrid grid{96, output_bits};
    auto arithmetic = fixture::query_limits();
    arithmetic.maximum_scalar_operations = fixture::steps;
    arithmetic.maximum_partition_visits = fixture::steps;
    const structure::PgDiscreteGramLimits limits{arithmetic, fixture::steps};
    const auto quarter = input.r("1", "4"), third = input.r("1", "3");
    const std::array positions{input.r("1", "8"), input.r("3", "8"), input.r("5", "8"),
                               input.r("7", "8")};
    const std::array depths{input.r("1", "6"), input.r("1", "2"), input.r("5", "6")};
    const std::array plane{structure::PgLineQuadratureNode{positions[0], quarter},
                           structure::PgLineQuadratureNode{positions[1], quarter},
                           structure::PgLineQuadratureNode{positions[2], quarter},
                           structure::PgLineQuadratureNode{positions[3], quarter}};
    const std::array depth{structure::PgLineQuadratureNode{depths[0], third},
                           structure::PgLineQuadratureNode{depths[1], third},
                           structure::PgLineQuadratureNode{depths[2], third}};
    if (!explicit_rule)
        return partition_test::take(PgDiscreteGram::prepare_product(
            std::move(basis), {plane, plane, depth}, grid, limits, workspace, plan));

    // Independently map the same positive rule to the unit triangle. The
    // explicit-rule entry evaluates it in the caller rather than in jobs.
    std::vector<structure::PgOwnedDiscreteVolumePoint> owned;
    for (std::size_t volume = 0; volume < volumes.size(); ++volume) {
        for (const auto& u : positions) {
            const fixture::Q side = 1 - fixture::q(u);
            for (const auto& transverse : positions) {
                const fixture::Q v = side * fixture::q(transverse);
                const fixture::Q weight = side / 48;
                for (const auto& z : depths)
                    owned.push_back(
                        {static_cast<core::Index>(volume),
                         fixture::rat(input, numerator(fixture::q(u)), denominator(fixture::q(u))),
                         fixture::rat(input, numerator(v), denominator(v)),
                         fixture::rat(input, numerator(fixture::q(z)), denominator(fixture::q(z))),
                         fixture::rat(input, numerator(weight), denominator(weight))});
            }
        }
    }
    std::vector<structure::PgDiscreteVolumePoint> points;
    points.reserve(owned.size());
    for (const auto& item : owned)
        points.push_back({{item.volume, item.u, item.v, item.depth}, item.weight});
    return partition_test::take(
        PgDiscreteGram::prepare(std::move(basis), points, grid, limits, workspace, plan));
}

std::vector<std::int64_t> endpoint_words(const PgDiscreteGram& gram) {
    const auto enclosure = partition_test::take(gram.enclosure());
    const fixture::I scale = fixture::I{1} << output_bits;
    std::vector<std::int64_t> result;
    result.reserve(2 * enclosure.upper_triangle.size());
    const auto emit = [&](const structure::ExactRational& endpoint) {
        const fixture::Q value = fixture::q(endpoint) * scale;
        const auto units = numerator(value);
        require(denominator(value) == 1 && units >= std::numeric_limits<std::int64_t>::min() &&
                    units <= std::numeric_limits<std::int64_t>::max(),
                "nonrepresentable exact Gram endpoint");
        result.push_back(units.convert_to<std::int64_t>());
    };
    for (const auto& entry : enclosure.upper_triangle) {
        emit(entry.lower);
        emit(entry.upper);
    }
    return result;
}

int save(const std::filesystem::path& path) {
    if (std::thread::hardware_concurrency() < 2) {
        std::cout << "Actual parallel Gram work is unavailable on this host\n";
        return 77;
    }
    core::ResourcePlan plan{fixture::profile};
    const auto gram = calculate(false, plan);
    const auto execution = gram.execution();
    require(execution.lanes() >= 2, "parallel Gram calculation fell back to the caller");
    require(gram.info().points >= 768 && execution.tasks().size() == 4 &&
                execution.tasks().back().after_last_point ==
                    static_cast<core::Index>(gram.info().points),
            "no complete four-task Gram observation");
#if defined(__linux__) && defined(__x86_64__)
    constexpr core::FloatingPointEnvironment expected{
        core::FloatingPointRounding::Upward, core::FloatingPointRounding::Upward, true, true};
    for (const auto& task : execution.tasks())
        require(task.controls == expected, "Gram worker did not report the inherited controls");
#endif
    const auto endpoints = endpoint_words(gram);
    const std::array dimensions{static_cast<core::Index>(endpoints.size() / 2), core::Index{2}};
    const auto values = partition_test::take(cp::CheckpointChunk::encode(
        dimensions, std::span<const std::int64_t>{endpoints}, manifest_limits.chunk, plan, {}));
    const auto workers = partition_test::take(
        cp::encode_checkpoint_pg_gram_execution(execution, manifest_limits.chunk, plan, {}));
    const auto environment =
        partition_test::take(coupling::detail::capture_checkpoint_process_environment(
            runtime_limits, manifest_limits.chunk, plan, {}));
    const auto publish = [&](std::uint64_t version, const cp::CheckpointChunk& controls) {
        const std::array chunks{
            cp::NamedCheckpointChunk{cp::checkpoint_build_record_name, environment.build},
            cp::NamedCheckpointChunk{cp::checkpoint_runtime_images_name, environment.images},
            cp::NamedCheckpointChunk{cp::checkpoint_thread_controls_name, environment.caller},
            cp::NamedCheckpointChunk{endpoint_name, values},
            cp::NamedCheckpointChunk{cp::checkpoint_pg_gram_execution_name, controls}};
        const auto saved = cp::save_checkpoint_directory(
            path, version, chunks, fingerprints, manifest_limits, publication_limits, plan, {});
        require(saved.has_value(), "checkpoint publication failed");
    };
    publish(1, workers);
    auto decoded = partition_test::take(workers.decode(plan, {}));
    const auto original = std::get<core::PlannedBuffer<std::uint64_t>>(std::move(decoded));
    const auto fields = original.values();
    constexpr std::size_t second_worker_ftz = 3 + 7 + 5;
    constexpr std::size_t second_worker_begin = 3 + 7;
    std::vector<std::uint64_t> changed(fields.begin(), fields.end());
    changed.at(second_worker_ftz) ^= 1;
    const std::array shape{static_cast<core::Index>(changed.size())};
    publish(2,
            partition_test::take(cp::CheckpointChunk::encode(
                shape, std::span<const std::uint64_t>{changed}, manifest_limits.chunk, plan, {})));
    changed.at(second_worker_ftz) = fields[second_worker_ftz];
    ++changed.at(second_worker_begin);
    publish(3,
            partition_test::take(cp::CheckpointChunk::encode(
                shape, std::span<const std::uint64_t>{changed}, manifest_limits.chunk, plan, {})));
    std::cout << "Saved " << execution.tasks().size() << " actual Gram tasks on "
              << execution.lanes() << " lanes and " << endpoints.size() << " exact endpoints\n";
    return 0;
}

void verify(const PgDiscreteGram& current, const std::filesystem::path& path,
            std::string_view digest, std::optional<core::FailureCode> mismatch,
            core::ResourcePlan& plan) {
    const auto manifest = cp::decode_source_digest(digest);
    require(manifest.has_value(), "invalid manifest SHA-256");
    const auto loaded = partition_test::take(
        cp::read_checkpoint_directory(path, io::SourceId{0}, fingerprints, manifest_limits,
                                      directory_limits, plan, {}, manifest));
    const auto endpoints = endpoint_words(current);
    const std::array shape{static_cast<core::Index>(endpoints.size() / 2), core::Index{2}};
    bool matched_endpoints = false;
    for (core::Index index = 0; index < loaded.manifest.size(); ++index) {
        const auto entry = partition_test::take(loaded.manifest.at(index));
        if (entry.name != endpoint_name)
            continue;
        require(entry.header.dtype == cp::CheckpointDtype::I64 &&
                    std::ranges::equal(entry.header.shape, shape),
                "wrong Gram endpoint form");
        const auto chunk = partition_test::take(loaded.payloads.at(index));
        const auto decoded = partition_test::take(chunk.get().decode(plan, {}));
        const auto* saved = std::get_if<core::PlannedBuffer<std::int64_t>>(&decoded);
        require(saved != nullptr && std::ranges::equal(saved->values(), endpoints),
                "separate process changed an exact Gram endpoint");
        matched_endpoints = true;
        break;
    }
    require(matched_endpoints, "missing Gram endpoints");
    const auto execution = current.execution();
    const auto result = coupling::detail::verify_checkpoint_execution_environment(
        loaded, {.gram = &execution}, runtime_limits, manifest_limits.chunk, plan, {});
    if (!mismatch && (build_info().uncommitted_changes || build_info().commit == "unknown"))
        mismatch = core::FailureCode::CheckpointIncompatible;
    if (mismatch)
        require(!result && result.error().code == *mismatch, "wrong Gram worker rejection");
    else
        require(result.has_value(), "same Gram worker environment was rejected");
}
} // namespace

int main(int argc, char** argv) {
    try {
        configure_inherited_worker_controls();
        const std::span args{argv, static_cast<std::size_t>(argc)};
        if (args.size() == 3 && std::string_view{args[1]} == "save")
            return save(args[2]);
        if (args.size() < 2)
            return 2;
        core::ResourcePlan plan{fixture::profile};
        const std::string_view mode{args[1]};
        if (args.size() == 8 && mode == "verify") {
            const auto current = calculate(false, plan);
            verify(current, args[2], args[3], std::nullopt, plan);
            verify(current, args[4], args[5], core::FailureCode::CheckpointIncompatible, plan);
            verify(current, args[6], args[7], core::FailureCode::CheckpointCorrupt, plan);
            std::cout << "Parallel Gram replay and authenticated FTZ and range rejections passed\n";
            return 0;
        }
        if (args.size() == 4 && mode == "serial") {
            const auto current = calculate(true, plan);
            require(current.execution().lanes() == 1, "explicit Gram rule was not serial");
            verify(current, args[2], args[3], core::FailureCode::CheckpointIncompatible, plan);
            std::cout << "Identical Gram endpoints with a different actual task layout rejected\n";
            return 0;
        }
        return 2;
    } catch (const std::exception& failure) {
        std::cerr << failure.what() << '\n';
        return 1;
    }
}
