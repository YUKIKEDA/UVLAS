#include "../structure/pg_partition_test_support.hpp"
#include "recover_static_case.hpp"
#include "reference_file_test_fixture.hpp"
#include "si_catalog_preview.hpp"
#include "source_digest.hpp"

#include <catch2/catch_test_macros.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <array>
#include <fstream>
#include <string>
#include <vector>

namespace {
using namespace uvlas;
namespace files = test::reference_file_fixture;
namespace fixture = test::declaration_fixture;
namespace cp = io::detail;
using Code = core::FailureCode;
using Json = nlohmann::json;
constexpr std::uint64_t budget = 67'108'864;
constexpr cp::ResolvedCaseDocumentLimits output{100000, 2000000, 64000000};

std::string load(const std::filesystem::path& path) {
    std::ifstream stream(path, std::ios::binary);
    REQUIRE(stream.good());
    return {std::istreambuf_iterator<char>{stream}, {}};
}

std::string digest(std::string_view bytes) {
    constexpr std::string_view digits = "0123456789abcdef";
    std::string result;
    for (const auto byte : cp::source_digest(files::bytes_of(bytes)).bytes) {
        const auto value = std::to_integer<unsigned>(byte);
        result.push_back(digits[value >> 4]);
        result.push_back(digits[value & 15]);
    }
    return result;
}

template <bool changed>
core::Result<io::SiRequest> requirements(const app::ValidatedCase&, const io::SiCatalog& catalog,
                                         const io::SiLimits& limits, core::ResourcePlan& plan,
                                         io::SiDiagnostic* diagnostic) noexcept {
    return core::guard_entry(
        core::Operation::PrepareModel, Code::InvalidInput, {},
        [&]() -> core::Result<io::SiRequest> {
            std::vector<io::SiRequirementRow> rows;
            const auto count = fixture::take(catalog.size());
            for (std::uint64_t i = 0; i < count; ++i) {
                const auto entry = fixture::take(catalog.entry(i));
                rows.push_back(
                    {entry.key,
                     {io::SiRationalInput{i == 0 ? "3" : "1", "2"}, entry.recipe.dimensions},
                     io::SiDecimalInput{changed && i == 1 ? "2e-25" : "1e-25"},
                     io::SiDecimalInput{"3e-25"}});
            }
            return io::make_si_request(catalog, rows, limits, plan, diagnostic);
        });
}

TEST_CASE("Original static Case and exact SI requirements must reproduce the stored ledger",
          "[IO4-01][IO4-05][QA-06][FD-11][verification][integration][negative]") {
    const files::Tree inputs, results;
    const auto path = inputs.root / "case.json";
    const auto external = inputs.root / "parametric-observations.json";
    const auto wire = load(UVLAS_STATIC_OBSERVATION_CASE);
    const auto observation = load(UVLAS_STATIC_OBSERVATION_FILE);
    files::write_file(path, wire);
    files::write_file(external, observation);
    const auto file = app::validate_case_file(path);
    const auto memory = app::validate_case_memory(files::bytes_of(wire), inputs.root);
    REQUIRE(file);
    REQUIRE(memory);
    const structure::PgReferenceLimits work{partition_test::exact_limits(), 200000, 256, {}};
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> quotas{};
    quotas.fill(fixture::budget);
    const io::SiLimits limits{quotas, work.algebra};
    core::ResourcePlan plan{budget};
    const auto prepared = fixture::take(app::prepare_static_case_recovery_input(
        *file, requirements<false>, limits, work, {}, plan));
    const auto original = fixture::take(cp::write_resolved_result_documents(
        prepared.source, fixture::take(cp::ResultStatus::completed()), output, 2000000, plan, {}));
    const auto bytes = original.resolved_case.text();
    const auto document = Json::parse(bytes);
    REQUIRE(document.at("original_case_utf8") == wire);
    REQUIRE(document.at("source").at("sha256") == digest(wire));
    const auto& first = document.at("quantities").at(0).at("requirements");
    CHECK(first.at("si_scale").at("numerator") == "3");
    CHECK(first.at("si_scale").at("denominator") == "2");
    CHECK(first.at("absolute") == "1e-25");
    CHECK(first.at("relative") == "3e-25");

    // Rebuild both outer digests independently of the product writer. Every
    // variant must pass ordinary inspection before testing its source identity.
    const auto publish = [&](std::string_view ledger, bool swap_source = false, bool omit = false) {
        auto provenance = Json::parse(original.result.provenance());
        if (swap_source)
            provenance.at("original_case").at("source_id") = "1";
        if (omit)
            provenance.at("resolved_case_sha256") = nullptr;
        else
            provenance.at("resolved_case_sha256") = digest(ledger);
        const auto recorded = provenance.dump();
        auto status = Json::parse(original.result.status());
        status.at("provenance_sha256") = digest(recorded);
        files::write_file(results.root / "resolved-case.json", ledger);
        files::write_file(results.root / "provenance.json", recorded);
        files::write_file(results.root / "status.json", status.dump());
        REQUIRE(app::inspect_result_file(results.root, app::InspectionOutput::Provenance));
    };
    const auto verify = [&](const app::ValidatedCase& input, app::StaticCaseSiRequirements policy,
                            cp::ResolvedCaseDocumentLimits caps = output) {
        core::ResourcePlan receiving{budget};
        return app::prepare_saved_static_case(input, results.root, policy, limits, work, caps, {},
                                              receiving);
    };
    const auto reject = [](const auto& result, std::string_view subject) {
        REQUIRE_FALSE(result);
        CHECK(result.error().failure.operation == core::Operation::Recover);
        CHECK(result.error().failure.code == Code::InvalidInput);
        CHECK(result.error().subject == subject);
    };
    publish(bytes);
    REQUIRE(verify(*file, requirements<false>));
    REQUIRE(verify(*memory, requirements<false>));
    reject(verify(*file, requirements<true>), "resolved-case.json");
    const auto foreign = app::validate_case_memory(files::bytes_of(wire + " "), inputs.root);
    REQUIRE(foreign);
    reject(verify(*foreign, requirements<false>), "original_case");

    auto sibling = app::validate_case_memory(files::bytes_of(wire + " "), inputs.root);
    auto acquired = app::validate_case_file(path);
    REQUIRE(sibling);
    REQUIRE(acquired);
    const app::ValidatedCase mixed{std::move(acquired->input), std::move(sibling->references),
                                   acquired->identity, std::move(acquired->observations)};
    const auto stale = verify(mixed, requirements<false>);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().failure.code == Code::StaleGeneration);
    CHECK(stale.error().subject == "Case references");

    const std::array substitutions{
        std::pair{R"("dimension":[1,0,0,0])", R"("dimension":[0,1,0,0])"},
        std::pair{R"("numerator":"3","denominator":"2")", R"("numerator":"4","denominator":"2")"},
        std::pair{R"("absolute":"1e-25")", R"("absolute":"2e-25")"},
        std::pair{R"("relative":"3e-25")", R"("relative":"4e-25")"},
        std::pair{R"("ledger_origin":"0")", R"("ledger_origin":"1")"},
        std::pair{R"("original_case_utf8":")", R"("original_case_utf8":" )"}};
    for (const auto& [before, after] : substitutions) {
        CAPTURE(before);
        std::string altered{bytes};
        const auto pos = altered.find(before);
        REQUIRE(pos != std::string::npos);
        altered.replace(pos, std::string_view{before}.size(), after);
        publish(altered);
        reject(verify(*memory, requirements<false>), "resolved-case.json");
    }
    constexpr std::string_view marker = R"("low_bits":")";
    constexpr std::string_view digits = "0123456789abcdef";
    std::string changed_word{bytes};
    const auto start = changed_word.find(marker);
    REQUIRE(start != std::string::npos);
    auto& last = changed_word.at(start + marker.size() + 15);
    const auto nibble = digits.find(last);
    REQUIRE(nibble != std::string_view::npos);
    last = digits[nibble ^ 1U];
    publish(changed_word);
    reject(verify(*memory, requirements<false>), "resolved-case.json");
    publish(bytes, true);
    reject(verify(*file, requirements<false>), "original_case");
    publish(bytes, false, true);
    reject(verify(*memory, requirements<false>), "resolved_case_sha256");
    publish(bytes);
    auto caps = output;
    caps.maximum_output_bytes = bytes.size() - 1;
    const auto capped = verify(*file, requirements<false>, caps);
    REQUIRE_FALSE(capped);
    CHECK(capped.error().failure.code == Code::ResourceExceeded);
    auto stopped = work;
    stopped.cancellation = partition_test::requested_stop_token();
    core::ResourcePlan unused{budget};
    const auto cancelled = app::prepare_saved_static_case(*file, results.root, requirements<false>,
                                                          limits, stopped, output, {}, unused);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().failure.code == Code::Cancelled);
    CHECK(unused.allocated_bytes() == 0);

    // A previously acquired snapshot stays valid. A new acquisition must
    // reject a changed external reference even if its JSON is still valid.
    files::write_file(external, observation + " ");
    REQUIRE(verify(*file, requirements<false>));
    REQUIRE(verify(*memory, requirements<false>));
    const auto changed_file = app::validate_case_file(path);
    const auto changed_memory = app::validate_case_memory(files::bytes_of(wire), inputs.root);
    for (const auto* rejected : {&changed_file, &changed_memory}) {
        REQUIRE_FALSE(*rejected);
        CHECK(rejected->error().failure.code == Code::InvalidInput);
        CHECK(rejected->error().stage == "reference SHA-256 mismatch");
    }
}

TEST_CASE("Exact static replay authenticates relocated external model inputs",
          "[IO4-01][IO4-06][QA-06][verification][integration][negative]") {
    for (const bool gmsh : {true, false}) {
        CAPTURE(gmsh);
        const auto folder =
            std::filesystem::path{UVLAS_R05_FIXTURE_DIR} / (gmsh ? "gmsh" : "nastran");
        const auto mesh_name = gmsh ? "plate.msh" : "plate.bdf";
        const auto side_name = gmsh ? "plate-gmsh.json" : "plate-nastran.json";
        const auto mesh = load(folder / mesh_name);
        const auto side = load(folder / side_name);
        const files::Tree inputs, results, moved;
        auto document = fixture::parse(load(folder / "case.json"));
        // An observation file binds its own Case condition, including restart.
        for (auto& observation : document.field("observations").elements)
            observation.field("comparison").set("reference", fixture::parse(R"({"kind":"none"})"));
        files::write_file(inputs.root / mesh_name, mesh);
        files::write_file(inputs.root / side_name, side);
        files::write_file(inputs.root / "case.json", document.wire());
        const auto original = app::validate_case_file(inputs.root / "case.json");
        REQUIRE(original);
        const structure::PgReferenceLimits work{partition_test::exact_limits(), 200000, 256, {}};
        std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> quotas{};
        quotas.fill(fixture::budget);
        const io::SiLimits limits{quotas, work.algebra};
        core::ResourcePlan memory{budget};
        const auto prepared = fixture::take(app::prepare_static_case_recovery_input(
            *original, requirements<false>, limits, work, {}, memory));
        const auto saved = fixture::take(cp::write_resolved_result_documents(
            prepared.source, fixture::take(cp::ResultStatus::completed()), output, 2000000, memory,
            {}));
        files::write_file(results.root / "status.json", saved.result.status());
        files::write_file(results.root / "provenance.json", saved.result.provenance());
        files::write_file(results.root / "resolved-case.json", saved.resolved_case.text());
        auto restart = fixture::parse(
            R"({"directory":"checkpoint-1","compatibility":"same_environment_bitwise","budget":[]})");
        restart.set("manifest_sha256", fixture::string(std::string(64, '1')));
        document.set("restart", std::move(restart));
        const auto replay = [&](bool file, const std::string& model, const std::string& mapping,
                                bool change_id = false) {
            files::write_file(moved.root / "relocated.mesh", model);
            files::write_file(moved.root / "relocated.json", mapping);
            auto candidate = document;
            auto& geometry = candidate.field("model").field("geometry").elements.at(1);
            auto& source = geometry.field(gmsh ? "mesh" : "deck");
            source.set("path", fixture::string("relocated.mesh"));
            source.set("sha256", fixture::string(digest(model)));
            if (change_id)
                source.set("source_id", fixture::string("33"));
            auto& sidecar = geometry.field("sidecar");
            sidecar.set("path", fixture::string("relocated.json"));
            sidecar.set("sha256", fixture::string(digest(mapping)));
            const auto wire = candidate.wire();
            files::write_file(moved.root / "case.json", wire);
            auto checked = file ? app::validate_case_file(moved.root / "case.json")
                                : app::validate_case_memory(files::bytes_of(wire), moved.root);
            REQUIRE(checked);
            files::write_file(moved.root / "relocated.mesh", "invalid");
            files::write_file(moved.root / "relocated.json", "invalid");
            return app::prepare_verified_static_case_replay(
                std::move(checked), {*original, results.root, requirements<false>, output}, {},
                requirements<false>, limits, work);
        };
        auto altered = mesh;
        const auto pos = altered.find("2000", gmsh ? altered.find("$Nodes") : 0);
        REQUIRE(pos != std::string::npos);
        altered[pos + 3] = '1';
        auto changed_side = side;
        const auto whitespace = changed_side.find(' ');
        REQUIRE(whitespace != std::string::npos);
        changed_side[whitespace] = '\t';
        const auto reject = [](const auto& result) {
            REQUIRE_FALSE(result);
            CHECK(result.error().failure.operation == core::Operation::Recover);
            CHECK(result.error().failure.code == Code::CheckpointIncompatible);
            CHECK(result.error().stage == "saved model references");
        };
        for (const auto file : {true, false}) {
            CAPTURE(file);
            REQUIRE(replay(file, mesh, side));
            reject(replay(file, altered, side));
            reject(replay(file, mesh, changed_side));
            reject(replay(file, mesh, side, true));
        }
    }
}

TEST_CASE("Retained static inputs check the original Case, dependency graph and exact SI request",
          "[IO4-01][FD-03][verification][integration][negative]") {
    namespace fs = std::filesystem;
    const files::Tree moved;
    const auto folder = fs::path{UVLAS_R05_FIXTURE_DIR} / "parametric";
    for (const auto& entry : fs::directory_iterator(folder))
        fs::copy_file(entry.path(), moved.root / entry.path().filename());
    const auto path = moved.root / "case.json";
    const auto request_path = moved.root / "requirements.json";
    const auto original = load(path);
    const auto limits = app::si_host_limits();
    const auto catalog = [](const app::ValidatedCase& value) {
        const auto data = fixture::take(app::si_catalog_preview(value));
        auto request = Json::parse(data.values());
        request["schema"] = "uvlas.si-requirements/1";
        for (auto& row : request["quantities"]) {
            row["si_scale"] = "1";
            row["absolute"] = "1e-25";
            row["relative"] = "3e-25";
        }
        return request;
    };
    const auto convert = [&](const fs::path& file, const Json* given = nullptr,
                             const std::stop_token& stop = std::stop_token{}) {
        auto source = app::validate_case_file(file, stop);
        REQUIRE(source);
        const auto req = given ? *given : catalog(*source);
        files::write_file(request_path, req.dump());
        const structure::PgReferenceLimits work{limits.exact(), 200000, 256, stop};
        return app::prepare_validated_static_case(std::move(*source), request_path, {}, work);
    };
    const auto refuse = [](const auto& result, Code code = Code::StaleGeneration) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
        CHECK(result.error().operation == core::Operation::PrepareModel);
    };
    const std::stop_source previous;
    auto before = convert(folder / "case.json", nullptr, previous.get_token());
    REQUIRE(before);
    auto held = fixture::take(app::PreparedStaticInputs::retain(
        std::move(*before), app::si_host_limits(previous.get_token())));
    REQUIRE(held.source().source_case());
    REQUIRE(previous.request_stop());
    auto current = convert(path);
    REQUIRE(current);
    refuse(held.match(current->view(), app::si_host_limits(partition_test::requested_stop_token())),
           Code::Cancelled);
    REQUIRE(held.match(current->view(), limits));
    // Both rows use one observation file. The two declaration edges must survive relocation.
    CHECK(current->validated.references.dependency_first().size() == 1);
    CHECK(fixture::take(current->validated.references.dependency_count({})) == 2);
    const auto request = catalog(current->validated);
    auto equivalent = request;
    auto& reversed = equivalent["quantities"];
    std::ranges::reverse(reversed.begin(), reversed.end());
    reversed.back()["si_scale"] = {{"numerator", "5"}, {"denominator", "5"}};
    reversed.back()["absolute"] = "10e-26";
    auto same = convert(path, &equivalent);
    REQUIRE(same);
    REQUIRE(held.match(same->view(), limits));
    for (const auto* key : {"si_scale", "absolute", "relative"}) {
        CAPTURE(key);
        auto modified = equivalent;
        modified["quantities"].back()[key] = "2";
        auto different = convert(path, &modified);
        REQUIRE(different);
        refuse(held.match(different->view(), limits));
    }
    for (const bool wrong_dimension : {true, false}) {
        auto invalid = request;
        auto& rows = invalid["quantities"];
        if (wrong_dimension)
            rows[0]["dimension"][0] = 7;
        else
            rows[0]["path"] = rows[1]["path"];
        const auto bad = convert(path, &invalid);
        REQUIRE_FALSE(bad);
        CHECK(bad.error().failure.code == Code::InvalidInput);
    }
    auto renamed = original;
    const auto directory = renamed.find(R"("results")");
    REQUIRE(directory != std::string::npos);
    renamed[directory + 1] = 'R';
    files::write_file(path, renamed);
    auto same_length = convert(path);
    REQUIRE(same_length);
    refuse(held.match(same_length->view(), limits));
    files::write_file(path, original + " ");
    auto other = convert(path);
    REQUIRE(other);
    refuse(held.match(other->view(), limits));
    refuse(held.match({current->validated, other->prepared, current->memory.get()}, limits));
    files::write_file(path, original);

    // This file is valid with the revised manifest. Both occurrences have the
    // same path and the same file length. Compare the graph independently of
    // the outer manifest digest, or the earlier identity check would mask it.
    auto content = load(folder / "observations.json");
    const auto old_hash = digest(content);
    const auto pos = content.find(R"("value":0,)");
    REQUIRE(pos != std::string::npos);
    content[pos + 8] = '1';
    files::write_file(moved.root / "observations.json", content);
    REQUIRE_FALSE(app::validate_case_file(path));
    auto patched = original;
    const auto new_hash = digest(content);
    for (int i = 0; i < 2; ++i) {
        const auto at = patched.find(old_hash);
        REQUIRE(at != std::string::npos);
        patched.replace(at, old_hash.size(), new_hash);
    }
    files::write_file(path, patched);
    auto changed_file = convert(path);
    REQUIRE(changed_file);
    refuse(app::match_prepared_references(held.validated().references,
                                          changed_file->validated.references,
                                          changed_file->prepared.clock));
    refuse(held.match(changed_file->view(), limits));
    REQUIRE(held.match(current->view(), limits));
    auto fresh = convert(path);
    REQUIRE(fresh);
    auto retained = fixture::take(app::PreparedStaticInputs::retain(std::move(*fresh), limits));
    REQUIRE(retained.match(changed_file->view(), limits));
    auto receiver = std::move(retained);
    // NOLINTNEXTLINE(bugprone-use-after-move): a transferred preparation must reject reuse.
    refuse(retained.match(changed_file->view(), limits));
    REQUIRE(receiver.match(changed_file->view(), limits));

    core::ResourcePlan short_plan{0};
    refuse(held.match({current->validated, current->prepared, &short_plan}, limits),
           Code::ResourceExceeded);
    auto stopped = partition_test::requested_stop_token();
    const app::StaticCaseRecoveryClock expired{current->validated, 0, {}},
        cancelled{current->validated, {}, stopped};
    const auto compare = [&](const auto& clock) {
        return app::match_prepared_references(held.validated().references,
                                              current->validated.references, clock);
    };
    refuse(compare(expired), Code::ResourceExceeded);
    refuse(compare(cancelled), Code::Cancelled);
    REQUIRE(held.match(current->view(), limits));
}

// Vary one property of a nested dependency without changing the Case. In
// particular, moving only the second edge leaves both snapshots intact.
class RepeatedChild final : public cp::ReferenceDependencyExtractor {
public:
    RepeatedChild(core::ResourcePlan& plan, std::uint64_t second, cp::ReferenceRole role,
                  std::string_view bytes) noexcept
        : plan_(plan),
          second_(second),
          role_(role),
          digest_(cp::source_digest(files::bytes_of(bytes))) {}
    core::Result<cp::ExtractedReferenceDependencies>
    extract(const cp::AcquiredRootSnapshot& source) noexcept override {
        if (source.location.source != io::SourceId{11})
            return cp::ExtractedReferenceDependencies{};
        auto edges =
            plan_.allocate<cp::ChildReferenceDeclaration>(2, core::Operation::PrepareModel);
        if (!edges)
            return std::unexpected(edges.error());
        const cp::ChildReferenceDeclaration child{io::SourceId{12}, role_,  digest_, 0,
                                                  "child",          "child"};
        edges->values()[0] = child;
        edges->values()[1] = child;
        edges->values()[1].declaration_byte = second_;
        return cp::ExtractedReferenceDependencies{std::move(*edges), {}};
    }

private:
    core::ResourcePlan& plan_;
    std::uint64_t second_;
    cp::ReferenceRole role_;
    io::SourceDigest digest_;
};

TEST_CASE("Preparation traverses repeated child declarations even when file hashes match",
          "[IO4-01][FD-03][verification][integration][negative]") {
    const auto folder = std::filesystem::path{UVLAS_R05_FIXTURE_DIR} / "parametric";
    const files::Tree moved;

    files::write_file(moved.root / "observations.json", load(folder / "observations.json"));
    const auto wire = load(folder / "case.json");
    const auto source = app::validate_case_memory(files::bytes_of(wire), moved.root);
    REQUIRE(source);
    const auto graph = [&](std::uint64_t second,
                           cp::ReferenceRole role = cp::ReferenceRole::ReferenceGeometry,
                           std::string_view bytes = "abc") {
        files::write_file(moved.root / "child", std::string{bytes});
        core::ResourcePlan memory{budget};
        RepeatedChild declarations{memory, second, role, bytes};
        const cp::ReferenceGraphLimits cap{
            {{files::manifest_limits.file, 8, 256}, 2, budget, budget, 16, budget, 8},
            {2, 4, 3, 65536, 256},
            512,
            {128, 128, 4}};
        return fixture::take(
            cp::resolve_reference_graph(source->input, files::prepare(source->input), cap,
                                        declarations, memory, {}, nullptr, nullptr));
    };
    const app::StaticCaseRecoveryClock clock{*source, {}, {}};
    const auto base = graph(1);
    const auto same = graph(1);

    CHECK(fixture::take(base.dependency_count(0)) == 2);

    REQUIRE(app::match_prepared_references(base, same, clock));
    const auto mismatch_for = [&](const auto& changed) {
        CHECK(fixture::take(changed.dependency_count(0)) == 2);
        const auto mismatch = app::match_prepared_references(base, changed, clock);
        REQUIRE_FALSE(mismatch);
        CHECK(mismatch.error().code == Code::StaleGeneration);
    };
    mismatch_for(graph(2));
    mismatch_for(graph(1, cp::ReferenceRole::PreparationHistory));
    mismatch_for(graph(1, cp::ReferenceRole::ReferenceGeometry, "abd"));
    mismatch_for(graph(1, cp::ReferenceRole::ReferenceGeometry, "abcd"));
    REQUIRE(app::match_prepared_references(base, same, clock));
}

TEST_CASE("Prepared axial references survive rejection and repeat with the current output root",
          "[IO4-01][FD-11][verification][integration][negative]") {
    namespace fs = std::filesystem;
    const files::Tree first;
    const files::Tree second;
    const files::Tree control;
    const auto fixture_dir = fs::path{UVLAS_R05_FIXTURE_DIR}.parent_path() / "nastran-weld-v1";
    auto input = Json::parse(load(fixture_dir / "case.json"));
    input.erase("initial");
    auto& analysis = input.at("analysis");
    analysis.erase("intervals");
    analysis["kind"] = "static";
    analysis["speed"] = {{"kind", "none"}};
    auto& comparison = input.at("observations").at(0).at("comparison");
    comparison["window"] = {0, 0};
    comparison["side"] = "right";
    input["resources"]["maximum_total_iterations"] = 0;
    const auto setup = [&](const files::Tree& location) {
        for (const auto* name : {"chain.bdf", "chain.json"})
            files::write_file(location.root / name, load(fixture_dir / name));
        const auto path = location.root / "case.json";
        files::write_file(path, input.dump());
        const auto source = app::validate_case_file(path);
        REQUIRE(source);
        const auto data = fixture::take(app::si_catalog_preview(*source));
        auto request = Json::parse(data.values());
        request["schema"] = "uvlas.si-requirements/1";
        for (auto& row : request["quantities"]) {
            row["si_scale"] = "1";
            row["absolute"] = "1e-25";
            row["relative"] = "1e-25";
        }
        files::write_file(location.root / "requests.json", request.dump());
    };
    setup(first);
    setup(second);
    setup(control);
    const std::stop_source preparation;
    auto owner = app::prepare_static_case(first.root / "case.json", first.root / "requests.json",
                                          preparation.get_token());
    if (!owner)
        FAIL(app::case_diagnostic(owner.error()));
    REQUIRE(preparation.request_stop());
    CHECK_FALSE(fs::exists(first.root / "results"));
    const auto run = [&](const files::Tree& location,
                         const app::StaticCaseRecoveryHostLimits& host = {},
                         const std::stop_token& stop = {}) {
        return app::run_prepared_case(*owner, location.root / "case.json",
                                      location.root / "requests.json", host, stop);
    };
    const auto reject = [&](const auto& attempt, Code failure) {
        REQUIRE_FALSE(attempt);
        CHECK(attempt.error().failure.code == failure);
        CHECK_FALSE(fs::exists(second.root / "results"));
    };
    reject(run(second, {1, {}}), Code::ResourceExceeded);
    reject(run(second, {{}, 0}), Code::ResourceExceeded);
    reject(run(second, {}, partition_test::requested_stop_token()), Code::Cancelled);
    const auto csv = [](const files::Tree& location) {
        return load(location.root / "results" / "observations.csv");
    };
    const auto direct = app::run_case(control.root / "case.json", control.root / "requests.json");
    if (!direct)
        FAIL(app::case_diagnostic(direct.error()));
    const auto expected = csv(control);
    CHECK(std::ranges::count(expected, '\n') == 4);
    for (const auto* place : {&first, &second}) {
        const auto attempt = run(*place);
        if (!attempt)
            FAIL(app::case_diagnostic(attempt.error()));
        CHECK(Json::parse(attempt->result.status()).at("completed") == true);
        CHECK(csv(*place) == expected);
    }
    CHECK_FALSE(run(second));
    CHECK(csv(second) == expected);
}

} // namespace
