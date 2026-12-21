#include "case_schema_test_adapter.hpp"
#include "resolved_case_document.hpp"
#include "source_digest.hpp"
#if defined(_WIN32) || defined(__linux__)
#include "reference_file_test_fixture.hpp"
#include "result_publication.hpp"
#endif

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <array>
#include <bit>
#include <charconv>
#include <cmath>
#include <set>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {
using namespace uvlas;
using namespace uvlas::io;
using namespace uvlas::io::detail;
using Json = nlohmann::json;
constexpr std::uint64_t build_budget = std::uint64_t{1} << 50U;
constexpr std::uint64_t output_budget = 2000000;
constexpr ResolvedCaseDocumentLimits limits{1000000, output_budget, 64000000};

template <class T>
T take(core::Result<T> value) {
    if (!value) {
        throw std::runtime_error("Expected a value, code=" +
                                 std::to_string(static_cast<unsigned>(value.error().code)));
    }
    return std::move(*value);
}

struct Input {
    SiCase value;
    std::uint64_t quantities;
};

Input prepare(std::string_view wire) {
    const InputLimits syntax{
        10000000, 256,      1000000,  1000000,
        10000000, 10000000, 10000000, {ParserAllocationMode::EstimateAdmission, build_budget}};
    core::ResourcePlan plan{build_budget};
    std::optional<InputDiagnostic> diagnostic;
    const auto document = take(read_input_document(std::as_bytes(std::span{wire}), SourceId{716},
                                                   syntax, plan, diagnostic));
    std::array<std::uint64_t, static_cast<std::size_t>(SchemaQuota::Count)> schema_caps{};
    schema_caps.fill(1000000000);
    const auto checked =
        take(validate_case_schema(document, SchemaLimits{schema_caps}, plan, nullptr));
    std::array<std::uint64_t, static_cast<std::size_t>(SiQuota::Count)> si_caps{};
    si_caps.fill(1000000);
    for (const auto quota :
         {SiQuota::OwnedBytes, SiQuota::ScratchBytes, SiQuota::CumulativeBytes, SiQuota::Work}) {
        si_caps[static_cast<std::size_t>(quota)] = build_budget;
    }
    si_caps[static_cast<std::size_t>(SiQuota::UnitPower)] = 64;
    const SiLimits si_limits{si_caps,
                             {100000, 100000, 100000, 64, 64, 1000000, 2000000,
                              structure::ExactEstimateAdmission{build_budget},
                              structure::ExactTimingMode::Disabled}};
    const auto catalog = take(make_si_catalog(checked, si_limits, plan, nullptr));
    const auto count = take(catalog.size());
    std::vector<SiRequirementRow> rows;
    for (std::uint64_t i = 0; i < count; ++i) {
        const auto entry = take(catalog.entry(i));
        rows.push_back({entry.key,
                        {SiDecimalInput{"1"}, entry.recipe.dimensions},
                        SiDecimalInput{"1e-25"},
                        SiDecimalInput{"1e-25"}});
    }
    const auto request = take(make_si_request(catalog, rows, si_limits, plan, nullptr));
    return {take(convert_case_to_si(checked, catalog, request, si_limits, plan, nullptr)), count};
}

std::string sha256(std::string_view text) {
    const auto digest = source_digest(std::as_bytes(std::span{text}));
    constexpr std::string_view digits = "0123456789abcdef";
    std::string result;
    for (const auto value : digest.bytes) {
        const auto index = std::to_integer<unsigned>(value);
        result.push_back(digits[index / 16]);
        result.push_back(digits[index % 16]);
    }
    return result;
}

std::uint64_t word(const Json& value) {
    const auto& text = value.get_ref<const std::string&>();
    REQUIRE(text.size() == 16);
    std::uint64_t result = 0;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), result, 16);
    REQUIRE(error == std::errc{});
    REQUIRE(end == text.data() + text.size());
    return result;
}

TEST_CASE("Resolved UTF-8 and result provenance own the same SI case", "[IO4-01][IO4-05][QA-06]") {
    using namespace uvlas::test::schema_adapter;
    auto source = root();
    source.field("units").set("length", string("mm"));
    source.field("model").field("geometry").elements[0].set("reference_length", parse("37.00"));
    const std::string wire = "\n\t" + source.wire() + "\r\n";
    const auto original = Json::parse(wire);
    constexpr std::string_view length_path = "/model/geometry/0/reference_length";
    const auto status = take(ResultStatus::completed());
    const auto bundle = [&] {
        const auto input = prepare(wire);
        const auto checked = take(input.value.source_case());
        const auto typed_root = take(checked.get().root());
        const auto geometry =
            std::get<schema::GeometryPg>(take(typed_root.model.record().geometry.at(0)).record());
        const auto typed = take(input.value.quantity(geometry.reference_length));
        const auto expected = std::get<ScaledTwoWord>(typed.enclosure);
        core::ResourcePlan plan{output_budget};
        auto documents = take(
            write_resolved_result_documents(input.value, status, limits, output_budget, plan, {}));
        const auto bytes = documents.resolved_case.text();
        const auto resolved = Json::parse(bytes);
        const auto& rows = resolved.at("quantities");
        CHECK(Json::parse(documents.resolved_case.quantity_records()) == rows);
        const auto& defaults = resolved.at("structural_defaults");
        CHECK(resolved.at("original_units").at("length") == "mm");
        CHECK(defaults.at("provenance_missing") == true);
        CHECK(defaults.at("initial_missing") == true);
        CHECK(defaults.at("restart_missing") == true);
        const Json empty_provenance = {
            {"description", ""}, {"references", Json::array()}, {"assumptions", Json::array()}};
        CHECK(defaults.at("applied_provenance") == empty_provenance);
        REQUIRE(rows.size() == input.quantities);
        std::set<std::string> unique_paths;
        const Json* length = nullptr;
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto& row = rows.at(i);
            const auto& path = row.at("path").get_ref<const std::string&>();
            CHECK(unique_paths.insert(path).second);
            CHECK(original.contains(Json::json_pointer{path}));
            CHECK(row.at("ledger_origin") == std::to_string(i));
            if (path == length_path) {
                length = &row;
            }
        }
        REQUIRE(length);
        if (length) {
            CHECK(length->at("dimension") == Json::array({1, 0, 0, 0}));
            CHECK(length->at("original").at("decimal").at("digits") == "37");
            CHECK(length->at("original").at("token") == "37.00");
            const Json requests = {{"si_scale", "1"}, {"absolute", "1e-25"}, {"relative", "1e-25"}};
            CHECK(length->at("requirements") == requests);
            const auto& enclosure = length->at("enclosure");
            CHECK(enclosure.at("representation") == "TwoWord");
            CHECK(enclosure.at("exponent2") == std::to_string(expected.exponent2));
            CHECK(word(enclosure.at("high_bits")) == std::bit_cast<std::uint64_t>(expected.high));
            CHECK(word(enclosure.at("low_bits")) == std::bit_cast<std::uint64_t>(expected.low));
            CHECK(word(enclosure.at("radius_bits")) ==
                  std::bit_cast<std::uint64_t>(expected.radius));
            CHECK(expected.low != 0.0);
            CHECK(std::ldexp(expected.high, static_cast<int>(expected.exponent2)) == 0.037);
        }
        CHECK(plan.allocated_bytes() == bytes.size() + documents.result.status().size() +
                                            documents.result.provenance().size());
        const ResolvedCaseDocumentLimits tight{input.quantities, bytes.size(), limits.maximum_work};
        core::ResourcePlan exact{bytes.size()};
        const auto replay = take(write_resolved_case_document(input.value, tight, exact, {}));
        CHECK(replay.text() == bytes);
        CHECK(exact.allocated_bytes() == bytes.size());

        const auto reject = [&](ResolvedCaseDocumentLimits caps, std::uint64_t memory,
                                core::FailureCode code, const std::stop_token& stop = {}) {
            core::ResourcePlan denied{memory};
            const auto rejected = write_resolved_case_document(input.value, caps, denied, stop);
            REQUIRE_FALSE(rejected);
            CHECK(rejected.error().code == code);
            CHECK(rejected.error().operation == core::Operation::WriteResults);
            CHECK(denied.allocated_bytes() == 0);
        };
        const auto resource = core::FailureCode::ResourceExceeded;
        reject({input.quantities - 1, output_budget, limits.maximum_work}, output_budget, resource);
        reject({input.quantities, bytes.size() - 1, limits.maximum_work}, output_budget, resource);
        reject({input.quantities, bytes.size(), bytes.size()}, output_budget, resource);
        reject(tight, bytes.size() - 1, resource);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop() is a non-const member.
        std::stop_source cancelled;
        REQUIRE(cancelled.request_stop());
        reject(tight, output_budget, core::FailureCode::Cancelled, cancelled.get_token());
        core::ResourcePlan late_failure{output_budget};
        const auto rejected =
            write_resolved_result_documents(input.value, status, tight, 0, late_failure, {});
        REQUIRE_FALSE(rejected);
        CHECK(rejected.error().code == resource);
        CHECK(late_failure.allocated_bytes() == bytes.size());
        return documents;
    }();
    const auto resolved = Json::parse(bundle.resolved_case.text());
    const auto result = Json::parse(bundle.result.status());
    const auto provenance = Json::parse(bundle.result.provenance());
    CHECK(resolved.at("original_case_utf8") == wire);
    CHECK(resolved.at("source").at("sha256") == sha256(wire));
    CHECK(result.at("completed") == true);
    CHECK(result.at("provenance_sha256") == sha256(bundle.result.provenance()));
    CHECK(provenance.at("original_case").at("source_id") == "716");
    CHECK(provenance.at("original_case").at("byte_count") == std::to_string(wire.size()));
    CHECK(provenance.at("original_case").at("sha256") == sha256(wire));
    CHECK(provenance.at("resolved_case_sha256") == sha256(bundle.resolved_case.text()));
}
} // namespace

#if defined(_WIN32) || defined(__linux__)
TEST_CASE("Result publication never replaces an existing directory",
          "[IO4-01][IO4-05][FD-11][negative][verification]") {
    namespace fs = std::filesystem;
    const test::reference_file_fixture::Tree tree;
    const auto path = tree.root / u8"結果";
    const auto input = prepare(test::schema_adapter::root().wire());
    core::ResourcePlan plan{build_budget};
    const auto bundle = take(write_resolved_result_documents(
        input.value, take(ResultStatus::completed()), limits, output_budget, plan, {}));
    constexpr std::string_view csv = "a,b\r\n1,2\r\n";
    const auto read = [&](std::string_view name) {
        std::ifstream file(path / name, std::ios::binary);
        REQUIRE(file.good());
        return std::string{std::istreambuf_iterator<char>{file}, {}};
    };
    SECTION("all four files become visible together and a retry cannot overwrite them") {
        REQUIRE(publish_result_directory(path, bundle, plan, {}, csv));
        CHECK_FALSE(publish_result_directory(path, bundle, plan, {}, "replacement"));
        CHECK(read("observations.csv") == csv);
        CHECK(read("resolved-case.json") == bundle.resolved_case.text());
        CHECK(read("provenance.json") == bundle.result.provenance());
        CHECK(read("status.json") == bundle.result.status());
        CHECK(std::distance(fs::directory_iterator(tree.root), fs::directory_iterator{}) == 1);
    }
    SECTION("publish resource failure directly under the held Case root without a CSV") {
        const auto checkpoint = tree.root / "checkpoint-7";
        REQUIRE(fs::create_directory(checkpoint));
        const auto source = take(ReadRoot::open(checkpoint, {}));
        const auto root = take(ReadRoot::open(tree.root, {}));
        const auto leaf = path.filename();
        REQUIRE(verify_resume_output_parent(leaf, root, source, plan, {}));
        const core::Failure failure{core::FailureCode::ResourceExceeded,
                                    core::Operation::LinearizeEquilibrium};
        const auto status = take(ResultStatus::failed(failure, FailedResultExit::Resources));
        const auto limited = take(
            write_resolved_result_documents(input.value, status, limits, output_budget, plan, {}));
        REQUIRE(publish_result_directory(leaf, limited, plan, {}, {}, nullptr, &root, nullptr,
                                         &source));
        CHECK(read("status.json") == limited.result.status());
        CHECK(read("resolved-case.json") == limited.resolved_case.text());
        CHECK(read("provenance.json") == limited.result.provenance());
        CHECK_FALSE(fs::exists(path / "observations.csv"));
        CHECK(fs::is_empty(checkpoint));
        CHECK_FALSE(publish_result_directory(leaf, bundle, plan, {}, csv, nullptr, &root));
        CHECK(read("status.json") == limited.result.status());
        REQUIRE(publish_result_directory("independent", bundle, plan, {}, csv, nullptr, &root));
    }
    SECTION("a deadline reached after staging prevents publication and permits retry") {
        const std::uint64_t elapsed = 42;
        const PublicationDeadline deadline{
            &elapsed, 42,
            [](const void* clock, std::uint64_t limit) noexcept -> core::Result<void> {
                if (*static_cast<const std::uint64_t*>(clock) >= limit)
                    return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded,
                                                         core::Operation::WriteResults});
                return {};
            }};
        const auto refused = publish_result_directory(path, bundle, plan, {}, csv, &deadline);
        REQUIRE_FALSE(refused);
        CHECK(refused.error().code == core::FailureCode::ResourceExceeded);
        CHECK(fs::is_empty(tree.root));
        auto later = deadline;
        ++later.limit_ns;
        REQUIRE(publish_result_directory(path, bundle, plan, {}, csv, &later));
        CHECK(read("observations.csv") == csv);
    }
    SECTION("a visualization follows the same commit and cleanup boundary as the documents") {
        const std::array<VisualizationPoint, 3> points{
            {{{0, 0, 0}, {0, 0, 0}, {0, 0, 1}, {0, 0, 1}, 1, 1, 1},
             {{1, 0, 0}, {2, 0, 0}, {0, 0, 1}, {0, 0, 1}, 1, 1, 1},
             {{0, 1, 0}, {0, 1, 0}, {0, 0, 1}, {0, 0, 1}, 1, 1, 1}}};
        const std::array<VisualizationTriangle, 1> triangles{{{0, 1, 2}}};
        const std::array parts{VisualizationPart{
            {core::ComponentId{8}, core::LayerId{4}, VisualizationLayerSide::Upper},
            points,
            triangles,
            {}}};
        const std::array frames{VisualizationFrame{0, core::AcceptedStateId{0}, 0, parts}};
        const auto files = take(encode_visualization_series(frames, {1, 2, 3, 1, 16384}, plan));
        const bool reject = true;
        const PublicationDeadline deadline{
            &reject, 0, [](const void*, std::uint64_t) noexcept -> core::Result<void> {
                return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded,
                                                     core::Operation::WriteResults});
            }};
        const auto save = [&](const PublicationDeadline* end) {
            return publish_result_directory(path, bundle, plan, {}, csv, end, nullptr, nullptr,
                                            nullptr, &files);
        };
        const auto expired = save(&deadline);
        REQUIRE_FALSE(expired);
        CHECK(expired.error().code == core::FailureCode::ResourceExceeded);
        CHECK(fs::is_empty(tree.root));
        REQUIRE(save(nullptr));
        REQUIRE(files.size() == 2);
        for (std::size_t i = 0; i < files.size(); ++i) {
            const auto file = files.at(i);
            if (!file)
                FAIL("missing visualization output");
            CHECK(read(file->name) == file->text);
        }
        CHECK(read("observations.csv") == csv);
        CHECK_FALSE(save(nullptr));
        CHECK(read("status.json") == bundle.result.status());
    }
    SECTION("an interrupt at the final deadline check beats publication, but not a prior commit") {
        struct LateInterrupt {
            mutable std::atomic_flag flag{};
        };
        const LateInterrupt signal;
        const PublicationDeadline deadline{
            &signal, 42, [](const void* clock, std::uint64_t) noexcept -> core::Result<void> {
                static_cast<const LateInterrupt*>(clock)->flag.test_and_set();
                return {};
            }};
        const auto cancelled =
            publish_result_directory(path, bundle, plan, {}, csv, &deadline, nullptr, &signal.flag);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == core::FailureCode::Cancelled);
        CHECK(signal.flag.test());
        CHECK(fs::is_empty(tree.root));
        signal.flag.clear();
        REQUIRE(
            publish_result_directory(path, bundle, plan, {}, csv, nullptr, nullptr, &signal.flag));
        signal.flag.test_and_set();
        CHECK(read("status.json") == bundle.result.status());
        CHECK(read("observations.csv") == csv);
    }
    SECTION("protect the acquired checkpoint and its descendants, not similar sibling names") {
        const auto source = tree.root / "checkpoint-7";
        REQUIRE(fs::create_directories(source / "notes"));
        REQUIRE(fs::create_directory(tree.root / "checkpoint-70"));
        const auto checkpoint = take(ReadRoot::open(source, {}));
        const auto root = take(ReadRoot::open(tree.root, {}));
        const auto destination = [&](const fs::path& name) {
            return publish_result_directory(name, bundle, plan, {}, csv, nullptr, &root, nullptr,
                                            &checkpoint);
        };
        for (const auto* target : {"checkpoint-7/chunk-extra.bin", "checkpoint-7/notes/results"}) {
            const auto result = destination(target);
            REQUIRE_FALSE(result);
            CHECK(result.error().code == core::FailureCode::InvalidInput);
            CHECK(result.error().operation == core::Operation::WriteResults);
            CHECK_FALSE(fs::exists(tree.root / target));
        }
#ifdef _WIN32
        // Lookup is case-insensitive. Compare the actual directory and its normalized name.
        CHECK_FALSE(destination("CHECKPOINT-7/chunk-extra.bin"));
        CHECK_FALSE(destination("CHECKPOINT-7/NOTES/results"));
#endif
        CHECK(fs::is_empty(source / "notes"));
        CHECK(std::distance(fs::directory_iterator(source), fs::directory_iterator{}) == 1);
        REQUIRE(destination("checkpoint-70/results"));
#ifdef __linux__
        fs::rename(source, tree.root / "relocated");
        REQUIRE(fs::create_directory(source));
        CHECK_FALSE(destination("relocated/notes/results"));
        REQUIRE(destination("checkpoint-7/results"));
#endif
    }
#ifdef __linux__
    SECTION("a result parent moved under the checkpoint during staging is rejected") {
        const auto source = tree.root / "checkpoint-7";
        REQUIRE(fs::create_directory(source));
        struct Move {
            fs::path from;
            fs::path to;
        };
        const Move move{tree.root / "safe", source / "notes"};
        REQUIRE(fs::create_directory(move.from));
        const auto checkpoint = take(ReadRoot::open(source, {}));
        const auto root = take(ReadRoot::open(tree.root, {}));
        REQUIRE(verify_resume_output_parent("safe/results", root, checkpoint, plan, {}));
        const PublicationDeadline deadline{
            &move, 42, [](const void* context, std::uint64_t) noexcept -> core::Result<void> {
                const auto& paths = *static_cast<const Move*>(context);
                std::error_code ec;
                fs::rename(paths.from, paths.to, ec);
                if (ec)
                    return std::unexpected(core::Failure{core::FailureCode::ResourceExceeded,
                                                         core::Operation::WriteResults});
                return {};
            }};
        const auto result = publish_result_directory("safe/results", bundle, plan, {}, csv,
                                                     &deadline, &root, nullptr, &checkpoint);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == core::FailureCode::InvalidInput);
        CHECK(fs::is_empty(move.to));
    }
#endif
    SECTION("an empty directory is still an existing destination") {
        REQUIRE(fs::create_directory(path));
        CHECK_FALSE(publish_result_directory(path, bundle, plan, {}));
        CHECK(fs::is_empty(path));
    }
    SECTION("no partial publication on cancellation or scratch exhaustion") {
        core::ResourcePlan empty{0};
        const auto denied = publish_result_directory(path, bundle, empty, {});
        REQUIRE_FALSE(denied);
        CHECK(denied.error().operation == core::Operation::WriteResults);
        CHECK(denied.error().code == core::FailureCode::ResourceExceeded);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source cancel;
        REQUIRE(cancel.request_stop());
        const auto stopped = publish_result_directory(path, bundle, plan, cancel.get_token());
        REQUIRE_FALSE(stopped);
        CHECK(stopped.error().code == core::FailureCode::Cancelled);
        CHECK_FALSE(publish_result_directory(path, bundle, plan, {}, ""));
        CHECK(fs::is_empty(tree.root));
        REQUIRE(publish_result_directory(path, bundle, plan, {}));
        CHECK_FALSE(fs::exists(path / "observations.csv"));
        CHECK(read("status.json") == bundle.result.status());
    }
}
#endif
