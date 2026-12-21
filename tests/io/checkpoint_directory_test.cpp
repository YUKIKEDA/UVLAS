#include "case_checkpoint_envelope.hpp"
#include "case_schema_test_adapter.hpp"
#include "checkpoint_directory.hpp"
#include "checkpoint_directory_name.hpp"
#include "checkpoint_si_requirements.hpp"
#include "checkpoint_test_fixture.hpp"
#include "reference_file_test_fixture.hpp"
#include "resume_budget.hpp"
#include "si_case_file.hpp"
#include "si_catalog_path.hpp"
#include "si_host_limits.hpp"
#include "source_digest.hpp"

#include <nlohmann/json.hpp>

#ifdef _WIN32
#include "windows_checkpoint_query.hpp"
#include "windows_reference_test_fixture.hpp"
#endif

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {

namespace cp = uvlas::io::detail;
namespace core = uvlas::core;
namespace fs = std::filesystem;
namespace fixture = uvlas::test::checkpoint_fixture;
namespace reference = uvlas::test::reference_file_fixture;

class TestDirectory {
public:
    TestDirectory() {
        static std::atomic_uint_fast64_t serial{0};
        const auto now = std::chrono::steady_clock::now().time_since_epoch().count();
        path_ =
            fs::current_path() / ("checkpoint-directory-test-" + std::to_string(now) + "-" +
                                  std::to_string(serial.fetch_add(1, std::memory_order_relaxed)));
        if (!fs::create_directory(path_))
            throw std::logic_error("Checkpoint test directory is already present");
    }
    TestDirectory(const TestDirectory&) = delete;
    TestDirectory& operator=(const TestDirectory&) = delete;
    ~TestDirectory() {
        std::error_code ignored;
        (void)fs::remove_all(path_, ignored);
    }
    [[nodiscard]] const fs::path& path() const noexcept {
        return path_;
    }

private:
    fs::path path_;
};

template <class T>
T take(core::Result<T> value) {
    if (!value)
        throw std::logic_error("Expected a checkpoint result");
    return std::move(*value);
}

const cp::CheckpointManifestLimits limits{
    {8192,
     8,
     256,
     128,
     64,
     32,
     4096,
     {uvlas::io::ParserAllocationMode::EstimateAdmission, 4'000'000}},
    {4, 1024},
    8,
    2048};
constexpr cp::CheckpointDirectoryLimits files{{8192, 8193, 16, 8192}, 16};
constexpr cp::CheckpointPublicationLimits publication{8, 8192, 16'384};
constexpr cp::CheckpointDiscoveryLimits discovery{16, 8};
constexpr uvlas::io::SourceId input{554};
enum class Newest : std::uint8_t { Corrupt, Incompatible, ExtraChunk };

#ifdef _WIN32
TEST_CASE("Windows checkpoint directory query classifies native resource exhaustion",
          "[IO4-06][negative]") {
    CHECK_FALSE(cp::windows_checkpoint_query_failure(ERROR_NO_MORE_FILES));
    for (const auto error : {ERROR_NOT_ENOUGH_MEMORY, ERROR_OUTOFMEMORY, ERROR_NO_SYSTEM_RESOURCES,
                             ERROR_NOT_ENOUGH_QUOTA, ERROR_COMMITMENT_LIMIT}) {
        CHECK(cp::windows_checkpoint_query_failure(error) == core::FailureCode::ResourceExceeded);
    }
    CHECK(cp::windows_checkpoint_query_failure(ERROR_INVALID_DATA) ==
          core::FailureCode::CheckpointCorrupt);
}
#endif

TEST_CASE("Latest checkpoint lookup stops if a candidate exhausts its enumeration limit",
          "[IO4-06][negative]") {
    const TestDirectory root;
    core::ResourcePlan plan{1'000'000};
    const cp::CheckpointFingerprints context{};
    constexpr std::array<std::uint64_t, 1> values{42};
    const auto chunk = take(cp::CheckpointChunk::encode({}, std::span<const std::uint64_t>{values},
                                                        limits.chunk, plan, {}));
    const std::array named{cp::NamedCheckpointChunk{"node_id", chunk}};
    REQUIRE(cp::save_checkpoint_directory(root.path(), 1, named, context, limits, publication, plan,
                                          {}));
    REQUIRE(cp::save_checkpoint_directory(root.path(), 2, named, context, limits, publication, plan,
                                          {}));
    const auto latest = root.path() / "checkpoint-2";
    REQUIRE(fs::copy_file(latest / "manifest.json", latest / "notes.txt"));

    auto entry_cap = files;
    entry_cap.maximum_entries = 2;
    REQUIRE(cp::read_checkpoint_directory(root.path() / "checkpoint-1", input, context, limits,
                                          entry_cap, plan, {}));
    const auto result = cp::read_latest_checkpoint(root.path(), input, context, limits, entry_cap,
                                                   discovery, plan, {});
    REQUIRE_FALSE(result);
    CHECK(result.error().code == core::FailureCode::ResourceExceeded);
    CHECK(result.error().operation == core::Operation::Recover);
}

TEST_CASE("Checkpoint directories round-trip typed data and discover the latest valid number",
          "[IO4-06][N4-02]") {
    const auto newest = GENERATE(Newest::Corrupt, Newest::Incompatible, Newest::ExtraChunk);
    CAPTURE(newest);
    const TestDirectory root;
    core::ResourcePlan plan{6'000'000};
    auto identity = cp::CheckpointFingerprints{};
    identity.version.bytes[0] = std::byte{0xa7};
    const auto chunk = [&](std::uint64_t value) {
        const std::array numbers{value};
        return take(cp::CheckpointChunk::encode({}, std::span<const std::uint64_t>{numbers},
                                                limits.chunk, plan, {}));
    };
    const auto a = chunk(42);
    const auto b = chunk(47);
    const std::array first{cp::NamedCheckpointChunk{"node_id", a}};
    const std::array second{cp::NamedCheckpointChunk{"node_id", b}};
    const auto save = [&](std::uint64_t number, std::span<const cp::NamedCheckpointChunk> chunks,
                          const cp::CheckpointFingerprints& context) {
        std::optional<cp::CheckpointPublicationDiagnostic> diagnostic;
        const auto result = cp::save_checkpoint_directory(
            root.path(), number, chunks, context, limits, publication, plan, {}, &diagnostic);
        if (diagnostic) {
            UNSCOPED_INFO("native save stage " << static_cast<unsigned>(diagnostic->stage)
                                               << ", error "
                                               << diagnostic->native_error.value_or(0));
        }
        return result;
    };
    REQUIRE(save(4, first, identity));
    REQUIRE(save(12, second, identity));
    CHECK_FALSE(save(12, first, identity));

    const auto good = root.path() / "checkpoint-12";
    if (newest == Newest::Incompatible) {
        auto other = identity;
        other.model.bytes[0] = std::byte{1};
        REQUIRE(save(14, first, other));
        const auto incompatible = cp::read_checkpoint_directory(
            root.path() / "checkpoint-14", input, identity, limits, files, plan, {});
        REQUIRE_FALSE(incompatible);
        CHECK(incompatible.error().code == core::FailureCode::CheckpointIncompatible);
    } else if (newest == Newest::Corrupt) {
        const auto broken = root.path() / "checkpoint-13";
        REQUIRE(fs::create_directory(broken));
        REQUIRE(fs::copy_file(good / "manifest.json", broken / "manifest.json"));
        std::ofstream damage(broken / "chunk-node_id.bin", std::ios::binary | std::ios::trunc);
        REQUIRE(damage.is_open());
        const std::array<char, 8> wrong{};
        damage.write(wrong.data(), static_cast<std::streamsize>(wrong.size()));
        damage.close();
        REQUIRE(damage.good());
        const auto corrupt =
            cp::read_checkpoint_directory(broken, input, identity, limits, files, plan, {});
        REQUIRE_FALSE(corrupt);
        CHECK(corrupt.error().code == core::FailureCode::CheckpointCorrupt);
    } else {
        REQUIRE(save(14, first, identity));
        const auto extra = root.path() / "checkpoint-14";
        REQUIRE(fs::copy_file(good / "chunk-node_id.bin", extra / "chunk-extra.bin"));
        const auto corrupted =
            cp::read_checkpoint_directory(extra, input, identity, limits, files, plan, {});
        REQUIRE_FALSE(corrupted);
        CHECK(corrupted.error().code == core::FailureCode::CheckpointCorrupt);
    }
    // Even a complete set is invisible under a staging name.
    fs::copy(good, root.path() / ".uvlas-checkpoint-fixture");
    const auto staging = cp::read_checkpoint_directory(root.path() / ".uvlas-checkpoint-fixture",
                                                       input, identity, limits, files, plan, {});
    REQUIRE_FALSE(staging);
    CHECK(staging.error().code == core::FailureCode::CheckpointCorrupt);

    const auto latest = take(cp::read_latest_checkpoint(root.path(), input, identity, limits, files,
                                                        discovery, plan, {}));
    CHECK(latest.number == 12);
    CHECK(take(latest.manifest.at(0)).name == "node_id");
    const auto& accepted = take(latest.payloads.at(0)).get();
    auto data = take(accepted.decode(plan, {}));
    CHECK(std::get<core::PlannedBuffer<std::uint64_t>>(data).values().front() == 47);
    const auto first_checkpoint = take(cp::read_checkpoint_directory(
        root.path() / "checkpoint-4", input, identity, limits, files, plan, {}));
    CHECK(first_checkpoint.number == 4);
    auto previous = take(take(first_checkpoint.payloads.at(0)).get().decode(plan, {}));
    CHECK(std::get<core::PlannedBuffer<std::uint64_t>>(previous).values().front() == 42);

    auto entry_cap = files;
    entry_cap.maximum_entries = 2;
    REQUIRE(cp::read_checkpoint_directory(good, input, identity, limits, entry_cap, plan, {}));
    REQUIRE(fs::copy_file(good / "manifest.json", good / "notes.txt"));
    const auto excess_entries =
        cp::read_checkpoint_directory(good, input, identity, limits, entry_cap, plan, {});
    REQUIRE_FALSE(excess_entries);
    CHECK(excess_entries.error().code == core::FailureCode::ResourceExceeded);
    REQUIRE(cp::read_checkpoint_directory(good, input, identity, limits, files, plan, {}));

    const auto denied =
        cp::read_latest_checkpoint(root.path(), input, identity, limits, files, {16, 1}, plan, {});
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == core::FailureCode::ResourceExceeded);

    if (newest == Newest::ExtraChunk) {
        for (int i = 0; i < 40; ++i)
            REQUIRE(fs::copy_file(good / "manifest.json",
                                  good / ("note-" + std::to_string(i) + ".txt")));
        entry_cap.maximum_entries = 43;
        REQUIRE(cp::read_checkpoint_directory(good, input, identity, limits, entry_cap, plan, {}));
        --entry_cap.maximum_entries;
        const auto bounded =
            cp::read_checkpoint_directory(good, input, identity, limits, entry_cap, plan, {});
        REQUIRE_FALSE(bounded);
        CHECK(bounded.error().code == core::FailureCode::ResourceExceeded);
    }
}

constexpr cp::CaseCheckpointDirectoryLimits case_files{{256, 128, 8}, files};

[[nodiscard]] std::string case_wire(std::string_view path, std::string_view digest) {
    using namespace uvlas::test::schema_adapter;
    auto wire_case = root("coupled_flutter");
    if (!digest.empty()) {
        auto restart = fragment("Restart");
        restart.set("directory", string(path));
        restart.set("manifest_sha256", string(digest));
        wire_case.set("restart", std::move(restart));
    }
    return wire_case.wire();
}

void write_independent_checkpoint(const fs::path& directory) {
    const auto write_bytes = [&](const char* name, const auto& bytes) {
        const auto data = reinterpret_cast<const char*>(bytes.data());
        reference::write_file(directory / name, {data, bytes.size()});
    };
    REQUIRE(fs::create_directories(directory));
    reference::write_file(directory / "manifest.json", fixture::manifest);
    write_bytes("chunk-velocity.bin", fixture::one);
    write_bytes("chunk-node_id.bin", fixture::forty_two);
}

[[nodiscard]] cp::ReferenceInput acquired_case(const fs::path& parent, std::string_view filename,
                                               std::string_view wire, bool from_file) {
    core::ResourcePlan plan{128ULL * 1024 * 1024};
    if (from_file) {
        reference::write_file(parent / filename, wire);
        return take(cp::ReferenceInput::from_file(parent, filename, input,
                                                  reference::manifest_limits, reference::limits(),
                                                  plan, {}, nullptr));
    }
    return take(cp::ReferenceInput::from_memory(reference::bytes_of(wire), input,
                                                take(cp::ReadRoot::open(parent, {})),
                                                reference::limits(), plan, {}, nullptr));
}

class RestoreWorkingDirectory {
public:
    RestoreWorkingDirectory() : previous_(fs::current_path()) {}
    RestoreWorkingDirectory(const RestoreWorkingDirectory&) = delete;
    RestoreWorkingDirectory& operator=(const RestoreWorkingDirectory&) = delete;
    ~RestoreWorkingDirectory() {
        std::error_code ignored;
        fs::current_path(previous_, ignored);
    }

private:
    fs::path previous_;
};

[[nodiscard]] uvlas::io::SiCase converted_case(const uvlas::app::ValidatedCase& validated) {
    namespace io = uvlas::io;
    constexpr auto budget = std::uint64_t{1} << 40U;
    core::ResourcePlan memory{budget};
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> quotas{};
    quotas.fill(budget);
    const io::SiLimits caps{quotas,
                            {100000, 100000, 100000, 64, 64, 1000000, 2000000,
                             uvlas::structure::ExactEstimateAdmission{budget},
                             uvlas::structure::ExactTimingMode::Disabled}};
    const auto checked = take(validated.input.view());
    const auto catalog = take(io::make_si_catalog(checked.schema, caps, memory, nullptr));
    std::vector<io::SiRequirementRow> requirements;
    for (std::uint64_t i = 0; i < take(catalog.size()); ++i) {
        const auto entry = take(catalog.entry(i));
        requirements.push_back({entry.key,
                                {io::SiDecimalInput{"1"}, entry.recipe.dimensions},
                                io::SiDecimalInput{"1e-25"},
                                io::SiDecimalInput{"1e-25"}});
    }
    const auto request = take(io::make_si_request(catalog, requirements, caps, memory, nullptr));
    return take(io::convert_case_to_si(checked.schema, catalog, request, caps, memory, nullptr));
}

TEST_CASE("Explicit SI requirements bind physical checkpoint precision by exact value",
          "[FD-08][IO4-01][IO4-02][IO4-06][integration][verification][negative]") {
    namespace app = uvlas::app;
    namespace io = uvlas::io;
    using Code = core::FailureCode;
    const std::string route = GENERATE("parametric", "gmsh", "nastran");
    CAPTURE(route);
    const TestDirectory dir;
    const auto path = dir.path() / "requirements.json";
    const auto checked =
        app::validate_case_file(fs::path{UVLAS_R05_FIXTURE_DIR} / route / "case.json");
    REQUIRE(checked);
    const auto caps = app::si_host_limits();
    core::ResourcePlan plan{64ULL * 1024 * 1024};
    const auto source = take(checked->input.view());
    const auto catalog = take(io::make_si_catalog(source.schema, caps, plan, nullptr));
    const auto text = take(cp::write_si_catalog(catalog, app::si_host_output_bytes,
                                                take(caps.get(io::SiQuota::Work)), plan));
    auto request = nlohmann::json::parse(text.values().begin(), text.values().end());
    request["schema"] = "uvlas.si-requirements/1";
    auto& rows = request["quantities"];
    for (auto& row : rows) {
        row["si_scale"] = "1";
        row["absolute"] = "1e-25";
        row["relative"] = "1e-25";
    }
    const auto load = [&] {
        reference::write_file(path, request.dump());
        cp::SiDocumentDiagnostic document;
        io::SiDiagnostic numeric;
        core::ResourcePlan memory{64ULL * 1024 * 1024};
        return take(
            app::convert_case_with_requirements(*checked, path, memory, {}, document, numeric));
    };
    std::array<cp::CheckpointFingerprintGroup, cp::checkpoint_fingerprint_members.size()> groups{};
    for (auto& group : groups)
        group.encoding_version = 1;
    const auto frame = [&](const io::SiCase& prepared, cp::CheckpointFingerprintLimits frame_caps,
                           const std::stop_token& stop = {}) {
        core::ResourcePlan memory{64ULL * 1024 * 1024};
        return cp::frame_resume_checkpoint_fingerprints(prepared, groups, caps, frame_caps, memory,
                                                        core::Operation::Recover, stop);
    };
    // Python hashlib, struct.pack and the independent declarations in
    // docs/verification/IM-06/r05-si-requirements-v1/reference.py. The only
    // precision record is the required set of reduced ratios, sorted by path.
    const bool gmsh = route == "gmsh";
    // The other six groups add 534 bytes, including 162 for the version group.
    const std::uint64_t bytes = 534 + (gmsh ? 43679U : 43355U);
    const cp::CheckpointFingerprintLimits bounds{4, bytes};
    const auto original = load();
    const auto expected = take(frame(original, bounds));
    CHECK(expected.precision ==
          cp::decode_source_digest(
              gmsh ? "f15934ed837bf33b968734f9ba04c3a8c2dab423872101b93ed7d5350ee26130"
                   : "a7c8003adc06120f4c8ca8368c4ded4f4591032992d8413af8c7cd6df68cf372"));
    CHECK(expected.version ==
          cp::decode_source_digest(
              "c4d3d58b9511c866de1d3673edb3ed6f6ca1513a9e3bc4ccec8bf9e4fb3f70c9"));
    const auto reject = [&](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
    };
    reject(frame(original, {3, bytes}), Code::ResourceExceeded);
    reject(frame(original, {4, bytes - 1}), Code::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
    std::stop_source cancel;
    cancel.request_stop();
    reject(frame(original, bounds, cancel.get_token()), Code::Cancelled);
    std::reverse(rows.begin(), rows.end());
    for (auto& row : rows) {
        row["si_scale"] = {{"numerator", "12"}, {"denominator", "12"}};
        row["absolute"] = {{"numerator", "2"}, {"denominator", "20000000000000000000000000"}};
        row["relative"] = "0.10e-24";
    }
    const auto equivalent = take(frame(load(), bounds));
    CHECK(equivalent == expected);
    const cp::CheckpointResumeBudget consumed{10'000'000'000, 6'000'000'000, 20, 18};
    const auto budget = take(cp::encode_checkpoint_resume_budget(consumed, limits.chunk, plan, {}));
    const std::array entries{cp::NamedCheckpointChunk{cp::checkpoint_resume_budget_name, budget}};
    REQUIRE(cp::save_checkpoint_directory(dir.path(), 3, entries, expected, limits, publication,
                                          plan, {}));
    const auto read = [&](const auto& context) {
        return cp::read_checkpoint_directory(dir.path() / "checkpoint-3", input, context, limits,
                                             files, plan, {});
    };
    const auto checkpoint = take(read(equivalent));
    CHECK(take(cp::read_checkpoint_resume_budget(checkpoint, plan, {})) == consumed);
    rows[0]["si_scale"] = "2";
    auto changed = take(frame(load(), bounds));
    CHECK(changed.precision != expected.precision);
    reject(read(changed), Code::CheckpointIncompatible);
    const auto acquire = [&](io::SourceDigest version) {
        return cp::PendingCheckpoint::read(dir.path() / "checkpoint-3", input, version, limits,
                                           files, plan, {});
    };
    reject(acquire({}), Code::CheckpointIncompatible);
    auto pending = take(acquire(expected.version));
    CHECK(pending.budget() == consumed);
    const auto length = [&](const cp::PendingCheckpoint& snapshot, const std::stop_token& stop) {
        return snapshot.required_finite_vector_length(cp::checkpoint_resume_budget_name,
                                                      cp::CheckpointDtype::U64, stop);
    };
    reject(length(pending, cancel.get_token()), Code::Cancelled);
    CHECK(take(length(pending, {})) == 4);
    reject(std::move(pending).release(changed, {}), Code::CheckpointIncompatible);
    auto retry = take(acquire(expected.version));
    const auto released = std::move(retry).release(equivalent, {});
    // NOLINTNEXTLINE(bugprone-use-after-move): a released manifest cannot authorize another read.
    reject(length(retry, {}), Code::StaleGeneration);
    CHECK(released);
    CHECK(read(equivalent));
    changed.precision = expected.precision;
    CHECK(changed == expected);
    CHECK(take(frame(original, bounds)) == expected);
}

TEST_CASE("Validated Case checks prepared records and reads its selected checkpoint envelope",
          "[FD-08][IO4-01][IO4-02][IO4-06][integration][verification][negative]") {
    namespace app = uvlas::app;
    namespace schema = uvlas::test::schema_adapter;
    using Code = core::FailureCode;
    const bool file = GENERATE(false, true);
    CAPTURE(file);
    const TestDirectory dir;
    const RestoreWorkingDirectory restore;
    const auto root = dir.path() / "original";
    const auto decoy = dir.path() / "other";
    const auto saved = root / "runs" / "checkpoint-12";
    write_independent_checkpoint(saved);
    write_independent_checkpoint(decoy / "runs" / "checkpoint-12");
    // In addition to the Case and container fields, each domain has a one-byte test record. Its
    // manifest was generated independently with Python struct.pack and hashlib, without the
    // production writer.
    constexpr std::string_view manifest = R"FIXTURE({
  "schema": "uvlas.checkpoint/1",
  "byte_order": "little",
  "fingerprints": {
    "model": "e649656f2d9247f633f7446bec4851309842264ae561cd61632c56f85a9cbe74",
    "basis": "6f9a20bba2c7ddbaa4ee7814faedb94a362a71d20186643aee8b4592aa37c307",
    "material": "83ea17aaad7bb1dd51cc6873715bd8e392de745bbd5093e0ea2320933f6f78ea",
    "constraint": "70500e7b7741d35074c9256649990102773ecafd40b5ec78202ab8d55fcc6cb1",
    "algorithm": "a48d8ccd1657870966ccf28d9fbaff1e7605762fbf78945c708f66ac66aa0ab9",
    "precision": "ec2dfe3a55fa8809c95b17a6b1344f51658156ccfaa6099be3997d03ae0b07be",
    "version": "5218821c1fa9224b5364b5cf7235d3dd65275f7433f60f907de08dc7336712ba"
  },
  "chunks": [
    {"name":"velocity","dtype":"f64","shape":[1],"bytes":8,
     "sha256":"6c3c396ed6b5c36dcae172271f462051b1266b851e92df3deea8ac65478fd712"},
    {"name":"node_id","dtype":"u64","shape":[],"bytes":8,
     "sha256":"ed049108bc18f2c64369e8d0ea42850bdd1a7d1dd340cfde716315579702a76c"}
  ]
})FIXTURE";
    constexpr std::string_view digest =
        "cf80ea6bbc2aca8a6e7c4a084967d528b9cfcbaea6338bed384a378152edf7e1";
    reference::write_file(saved / "manifest.json", manifest);
    auto document = schema::root("structural_static");
    auto restart = schema::fragment("Restart");
    restart.set("directory", schema::string("runs/ignored/../checkpoint-12"));
    restart.set("manifest_sha256", schema::string(digest));
    document.set("restart", std::move(restart));
    const auto bytes = document.wire();
    reference::write_file(root / "case.json", bytes);
    fs::current_path(dir.path());
    const auto checked = file ? app::validate_case_file("original/case.json")
                              : app::validate_case_memory(reference::bytes_of(bytes), "original");
    REQUIRE(checked);
    const auto prepared = converted_case(*checked);
    fs::current_path(decoy);
    constexpr std::size_t count = cp::checkpoint_fingerprint_members.size();
    std::array<std::byte, count> values{};
    std::array<cp::CheckpointFingerprintRecord, count> records{};
    std::array<cp::CheckpointFingerprintGroup, count> groups{};
    for (std::size_t i = 0; i < count; ++i) {
        values[i] = static_cast<std::byte>(i);
        records[i] = {"test", 1, &values[i],
                      [](const auto& record, cp::CheckpointFingerprintSink& sink) noexcept {
                          return sink.write({static_cast<const std::byte*>(record.source), 1});
                      }};
        groups[i] = {1, std::span{records}.subspan(i, 1)};
    }
    const app::CaseCheckpointEnvelopeLimits caps{{count + 2, 705}, limits, case_files};
    cp::CaseCheckpointDirectoryDiagnostic diagnostic;
    const auto load = [&](core::ResourcePlan& memory, const auto& current, const auto& bounds,
                          const std::stop_token& stop = {}) {
        return app::read_case_checkpoint_envelope(*checked, current, input, groups, bounds, memory,
                                                  stop, &diagnostic);
    };
    const auto expect = [&](const auto& result, Code expected) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == expected);
        CHECK(result.error().operation == core::Operation::Recover);
    };
    constexpr auto capacity = std::uint64_t{1} << 26U;
    core::ResourcePlan memory{capacity};
    const auto first = take(load(memory, prepared, caps));
    CHECK(first.number == 12);
    CHECK(first.payloads.size() == 2);
    CHECK(diagnostic.pointer().empty());
    for (std::size_t i = 0; i < count; ++i) {
        CAPTURE(i);
        values[i] ^= std::byte{1};
        expect(load(memory, prepared, caps), Code::CheckpointIncompatible);
        values[i] ^= std::byte{1};
    }
    for (const auto index : {std::size_t{0}, count - 1}) {
        records[index].key = index == 0 ? "analysis.kind" : "container.schema";
        expect(load(memory, prepared, caps), Code::InvalidInput);
        records[index].key = "test";
    }
    auto reduced_caps = caps;
    --reduced_caps.fingerprints.maximum_records;
    expect(load(memory, prepared, reduced_caps), Code::ResourceExceeded);
    reduced_caps = caps;
    --reduced_caps.fingerprints.maximum_framed_bytes;
    expect(load(memory, prepared, reduced_caps), Code::ResourceExceeded);
    core::ResourcePlan excessive{capacity + 1};
    const auto denied = load(excessive, prepared, caps);
    expect(denied, Code::ResourceExceeded);
    CHECK(denied.error().details.resources ==
          core::ResourceUsage{core::ResourceKind::Bytes, capacity + 1, capacity});
    CHECK(excessive.allocated_bytes() == 0);
    const auto before = take(cp::frame_case_checkpoint_fingerprints(
        prepared, groups, caps.fingerprints, core::Operation::SaveCheckpoint, {}));
    for (const auto fixture : {"structural_static", "coupled_transient", "coupled_flutter"}) {
        CAPTURE(fixture);
        auto variant = schema::root(fixture);
        std::ranges::reverse(variant.members);
        const auto other = app::validate_case_memory(reference::bytes_of(variant.wire()), root);
        REQUIRE(other);
        const auto candidate = converted_case(*other);
        auto bounds = caps.fingerprints;
        bounds.maximum_framed_bytes += 3;
        const auto calculated = take(cp::frame_case_checkpoint_fingerprints(
            candidate, groups, bounds, core::Operation::Recover, {}));
        CHECK((calculated.model == before.model) ==
              (std::string_view{fixture} == "structural_static"));
        CHECK(calculated.version == before.version);
        if (std::string_view{fixture} == "structural_static") {
            CHECK(calculated == before);
            continue;
        }
        if (variant.contains("initial"))
            variant.erase("initial");
        variant.set("restart", document.field("restart"));
        const auto changed = app::validate_case_memory(reference::bytes_of(variant.wire()), root);
        REQUIRE(changed);
        auto wider = caps;
        wider.fingerprints = bounds;
        expect(app::read_case_checkpoint_envelope(*changed, converted_case(*changed), input, groups,
                                                  wider, memory, {}, &diagnostic),
               Code::CheckpointIncompatible);
    }
    const auto foreign = app::validate_case_memory(reference::bytes_of(bytes + " "), root);
    REQUIRE(foreign);
    expect(load(memory, converted_case(*foreign), caps), Code::StaleGeneration);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
    std::stop_source cancel;
    cancel.request_stop();
    expect(load(excessive, prepared, reduced_caps, cancel.get_token()), Code::Cancelled);
    CHECK(diagnostic.pointer().empty());
    reference::write_file(saved / "chunk-node_id.bin", "12345678");
    expect(load(memory, prepared, caps), Code::CheckpointCorrupt);
    const auto retained = take(take(first.payloads.at(0)).get().decode(memory, {}));
    CHECK(std::get<core::PlannedBuffer<std::uint64_t>>(retained).values().front() == 42);
}

TEST_CASE("Case restart selects the owned relative directory from file or memory",
          "[FD-08][IO4-06][IO4-07][integration][negative][verification]") {
    const bool from_file = GENERATE(false, true);
    CAPTURE(from_file);
    const TestDirectory dir;
    const RestoreWorkingDirectory working_directory;
    const auto initial_root = dir.path() / "case-root";
    const auto decoy = dir.path() / "different-cwd";
    const auto owner_case =
        case_wire(R"(runs\discard/.././checkpoint-12)", fixture::manifest_sha256);
    write_independent_checkpoint(initial_root / "runs" / "checkpoint-12");
    write_independent_checkpoint(initial_root / "runs" / "checkpoint-13");
    REQUIRE(fs::create_directories(decoy / "case-root" / "runs" / "checkpoint-12"));
    REQUIRE(fs::create_directories(decoy / "runs" / "checkpoint-12"));
    reference::write_file(decoy / "case-root" / "runs" / "checkpoint-12" / "manifest.json", "{}");
    reference::write_file(decoy / "runs" / "checkpoint-12" / "manifest.json", "{}");
    core::ResourcePlan plan{12'000'000};

    fs::current_path(dir.path());
    const auto declared = acquired_case("case-root", "original.json", owner_case, from_file);
    fs::current_path(decoy);
    // Linux retains the original inode across rename. Windows roots instead deny delete sharing.
    auto active = initial_root;
#ifdef __linux__
    const auto relocated = dir.path() / "relocated-root";
    fs::rename(initial_root, relocated);
    REQUIRE(fs::create_directories(initial_root / "runs" / "checkpoint-12"));
    reference::write_file(initial_root / "runs" / "checkpoint-12" / "manifest.json", "{}");
    active = relocated;
#endif
    const auto checkpoint = active / "runs" / "checkpoint-12";
    cp::CaseCheckpointDirectoryDiagnostic diagnostic;
    const auto accepted = take(cp::read_case_checkpoint_directory(
        declared, input, fixture::fingerprints, limits, case_files, plan, {}, &diagnostic));
    CHECK(accepted.number == 12);
    CHECK(diagnostic.pointer().empty());
    const auto original_view = accepted.manifest_file.view();
    REQUIRE((original_view &&
             std::ranges::equal(original_view->bytes, reference::bytes_of(fixture::manifest))));

    // Whitespace preserves the parsed manifest but must fail the source digest before JSON and
    // enumeration limits get a chance to reject the envelope.
    reference::write_file(checkpoint / "manifest.json", std::string{fixture::manifest} + ' ');
    REQUIRE(cp::read_checkpoint_directory(checkpoint, input, fixture::fingerprints, limits, files,
                                          plan, {}));
    auto no_enumeration = case_files;
    no_enumeration.container.maximum_entries = 0;
    const auto rejected = cp::read_case_checkpoint_directory(
        declared, input, fixture::fingerprints, limits, no_enumeration, plan, {}, &diagnostic);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::CheckpointCorrupt);
    CHECK(rejected.error().operation == core::Operation::Recover);
    CHECK(diagnostic.pointer() == "/restart/manifest_sha256");

    const auto updated = acquired_case(
        active, "updated.json",
        case_wire("runs/checkpoint-12", fixture::manifest_sha256_with_space), from_file);
    auto no_parse = limits;
    no_parse.json.maximum_nodes = 1;
    const auto pre_parse = cp::read_case_checkpoint_directory(
        declared, input, fixture::fingerprints, no_parse, case_files, plan, {}, &diagnostic);
    REQUIRE_FALSE(pre_parse);
    CHECK(pre_parse.error().code == core::FailureCode::CheckpointCorrupt);
    CHECK(diagnostic.pointer() == "/restart/manifest_sha256");
    const auto parser_limit = cp::read_case_checkpoint_directory(
        updated, input, fixture::fingerprints, no_parse, case_files, plan, {}, &diagnostic);
    REQUIRE_FALSE(parser_limit);
    CHECK(parser_limit.error().code == core::FailureCode::ResourceExceeded);
    CHECK(diagnostic.stage == cp::CaseCheckpointDirectoryStage::Envelope);

    const auto bounded = cp::read_case_checkpoint_directory(
        updated, input, fixture::fingerprints, limits, no_enumeration, plan, {}, &diagnostic);
    REQUIRE_FALSE(bounded);
    CHECK(bounded.error().code == core::FailureCode::ResourceExceeded);
    const auto matching = take(cp::read_case_checkpoint_directory(
        updated, input, fixture::fingerprints, limits, case_files, plan, {}));
    CHECK(matching.number == 12);

    auto context = fixture::fingerprints;
    context.material.bytes[0] = std::byte{1};
    const auto incompatible =
        cp::read_case_checkpoint_directory(updated, input, context, limits, case_files, plan, {});
    REQUIRE_FALSE(incompatible);
    CHECK(incompatible.error().code == core::FailureCode::CheckpointIncompatible);

    REQUIRE(fs::remove(checkpoint / "chunk-node_id.bin"));
    const auto missing = cp::read_case_checkpoint_directory(updated, input, fixture::fingerprints,
                                                            limits, case_files, plan, {});
    REQUIRE_FALSE(missing);
    CHECK(missing.error().code == core::FailureCode::CheckpointCorrupt);
    // No retry chooses the intact newer checkpoint. The last verified result owns its bytes.
    const auto previous = take(take(accepted.payloads.at(0)).get().decode(plan, {}));
    CHECK(std::get<core::PlannedBuffer<std::uint64_t>>(previous).values().front() == 42);
    const auto retained_view = accepted.manifest_file.view();
    REQUIRE((retained_view &&
             std::ranges::equal(retained_view->bytes, reference::bytes_of(fixture::manifest))));
}

TEST_CASE("Case restart rejects invalid relative paths and enforces bounded acquisition",
          "[FD-08][IO4-06][integration][negative][verification]") {
    using Code = core::FailureCode;
    using Stage = cp::CaseCheckpointDirectoryStage;

    const TestDirectory dir;
    const auto parent = dir.path() / "root";
    REQUIRE(fs::create_directory(parent));
    write_independent_checkpoint(parent / "runs" / "checkpoint-12");
    reference::write_file(parent / "regular", "");
    reference::write_file(parent / "checkpoint-16", "");

    core::ResourcePlan plan{128ULL * 1024 * 1024};
    cp::CaseCheckpointDirectoryDiagnostic diagnostic;
    const auto acquire = [&](std::string_view path) {
        return acquired_case(parent, "", case_wire(path, fixture::manifest_sha256), false);
    };
    const auto expect = [&](const cp::ReferenceInput& declared,
                            cp::CaseCheckpointDirectoryLimits caps, Code code, Stage stage) {
        const auto result = cp::read_case_checkpoint_directory(
            declared, input, fixture::fingerprints, limits, caps, plan, {}, &diagnostic);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
        CHECK(result.error().operation == core::Operation::Recover);
        CHECK(diagnostic.stage == stage);
    };

    for (const std::string_view path :
         {"/checkpoint-12", R"(X:checkpoint-12)", R"(X:\checkpoint-12)",
          R"(\\network\share\checkpoint-12)", "run:stream/checkpoint-12", "../checkpoint-12",
          "runs/../../checkpoint-12", "runs/checkpoint-12/", "runs/..", "runs/checkpoint-012",
          "runs/checkpoint-18446744073709551616", "runs/latest"}) {
        CAPTURE(path);
        expect(acquire(path), case_files, Code::InvalidInput, Stage::Path);
        CHECK(diagnostic.pointer() == "/restart/directory");
        CHECK(diagnostic.path);
    }
    for (const std::string_view path : {"missing/checkpoint-12", "regular/checkpoint-12",
                                        "checkpoint-16", "runs/checkpoint-99"}) {
        CAPTURE(path);
        expect(acquire(path), case_files, Code::CheckpointCorrupt, Stage::Open);
        CHECK(diagnostic.pointer() == "/restart/directory");
        CHECK(diagnostic.open);
    }
#ifdef _WIN32
    using uvlas::test::windows_reference_fixture::Junction;
    const Junction link{parent / "link", parent / "runs"};
    const Junction leaf{parent / "checkpoint-12", parent / "runs" / "checkpoint-12"};
#elif defined(__linux__)
    fs::create_directory_symlink(parent / "runs", parent / "link");
    fs::create_directory_symlink(parent / "runs" / "checkpoint-12", parent / "checkpoint-12");
#endif
    for (const std::string_view path : {"link/checkpoint-12", "checkpoint-12"}) {
        CAPTURE(path);
        expect(acquire(path), case_files, Code::CheckpointCorrupt, Stage::Open);
#ifdef _WIN32
        REQUIRE((diagnostic.open &&
                 diagnostic.open->reason == cp::WindowsReferenceOpenReason::Reparse));
        CHECK((diagnostic.open && diagnostic.open->normalized_offset == 0));
#elif defined(__linux__)
        REQUIRE((diagnostic.open && *diagnostic.open == cp::LinuxReferenceOpenReason::Link));
#endif
    }

    const auto declared = acquire("runs//./checkpoint-12");
    auto caps = case_files;
    caps.path.input_bytes = 20;
    expect(declared, caps, Code::ResourceExceeded, Stage::Path);
    REQUIRE((diagnostic.path && diagnostic.path->reason == cp::ReferencePathReason::InputBytes));
    caps = case_files;
    caps.path.normalized_bytes = 17;
    expect(declared, caps, Code::ResourceExceeded, Stage::Path);
    REQUIRE(
        (diagnostic.path && diagnostic.path->reason == cp::ReferencePathReason::NormalizedBytes));
    caps = case_files;
    caps.path.normalized_components = 1;
    expect(declared, caps, Code::ResourceExceeded, Stage::Path);
    REQUIRE(
        (diagnostic.path && diagnostic.path->reason == cp::ReferencePathReason::NormalizedDepth));
    REQUIRE(cp::read_case_checkpoint_directory(declared, input, fixture::fingerprints, limits,
                                               {{21, 18, 2}, files}, plan, {}));

    core::ResourcePlan small_plan{18}; // Just the normalized bytes, no native scratch.
    const auto over_budget = cp::read_case_checkpoint_directory(
        declared, input, fixture::fingerprints, limits, case_files, small_plan, {}, &diagnostic);
    REQUIRE_FALSE(over_budget);
    CHECK(over_budget.error().code == Code::ResourceExceeded);
    CHECK(over_budget.error().operation == core::Operation::Recover);
    CHECK(diagnostic.stage == Stage::Open);

    const auto absent = acquired_case(parent, "", case_wire("", ""), false);
    expect(absent, case_files, Code::InvalidInput, Stage::Restart);
    const auto no_root_wire = case_wire("runs/checkpoint-12", fixture::manifest_sha256);
    const auto no_root =
        take(cp::ReferenceInput::from_memory(reference::bytes_of(no_root_wire), input, std::nullopt,
                                             reference::limits(), plan, {}, nullptr));
    expect(no_root, case_files, Code::InvalidInput, Stage::Path);
    CHECK(diagnostic.pointer() == "/restart/directory");

    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
    std::stop_source cancellation;
    REQUIRE(cancellation.request_stop());
    core::ResourcePlan no_io{0};
    const auto stopped = cp::read_case_checkpoint_directory(declared, input, fixture::fingerprints,
                                                            limits, case_files, no_io,
                                                            cancellation.get_token(), &diagnostic);
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == Code::Cancelled);
    CHECK(stopped.error().operation == core::Operation::Recover);
    CHECK(diagnostic.pointer().empty());
    CHECK_FALSE(diagnostic.path);
    CHECK_FALSE(diagnostic.open);
}

#ifdef __linux__
TEST_CASE("Linux checkpoint save and recovery reject an ancestor symlink", "[IO4-06][negative]") {
    const TestDirectory root;
    const auto actual = root.path() / "actual";
    const auto parent = actual / "runs";
    const auto alias = root.path() / "alias";
    REQUIRE(fs::create_directories(parent));
    fs::create_directory_symlink(actual, alias);
    const auto via_alias = alias / "runs";
    core::ResourcePlan plan{1'000'000};
    const cp::CheckpointFingerprints context{};
    const std::array<std::uint64_t, 1> values{42};
    const auto chunk = take(cp::CheckpointChunk::encode({}, std::span<const std::uint64_t>{values},
                                                        limits.chunk, plan, {}));
    const std::array named{cp::NamedCheckpointChunk{"node_id", chunk}};
    CHECK_FALSE(
        cp::save_checkpoint_directory(via_alias, 1, named, context, limits, publication, plan, {}));
    CHECK(fs::is_empty(parent));
    REQUIRE(
        cp::save_checkpoint_directory(parent, 1, named, context, limits, publication, plan, {}));
    CHECK_FALSE(cp::read_checkpoint_directory(via_alias / "checkpoint-1", input, context, limits,
                                              files, plan, {}));
    REQUIRE(cp::read_checkpoint_directory(parent / "checkpoint-1", input, context, limits, files,
                                          plan, {}));
}
#endif

} // namespace

TEST_CASE("Resume verifies one authenticated budget and preserves the original checkpoint",
          "[IO4-06][FD-11][V-STATE][negative][verification]") {
    const TestDirectory root;
    core::ResourcePlan memory{10'000'000};
    const cp::CheckpointFingerprints fingerprint{};
    const cp::CheckpointResumeBudget record{10'000'000'000, 6'000'000'000, 20, 18};
    const auto encoded =
        take(cp::encode_checkpoint_resume_budget(record, limits.chunk, memory, {}));
    const auto view = encoded.view();
    if (!view)
        FAIL("Missing resume budget bytes");
    const std::array<std::uint64_t, 4> expected{10'000'000'000, 6'000'000'000, 20, 18};
    REQUIRE(view->bytes.size() == 32);
    for (std::size_t i = 0; i < 32; ++i)
        CHECK(std::to_integer<unsigned>(view->bytes[i]) ==
              ((expected[i / 8] >> (8 * (i % 8))) & 255U));
    const auto save = [&](std::uint64_t id, std::string_view key,
                          const cp::CheckpointChunk& chunk) {
        const std::array entries{cp::NamedCheckpointChunk{key, chunk}};
        REQUIRE(cp::save_checkpoint_directory(root.path(), id, entries, fingerprint, limits,
                                              publication, memory, {}));
    };
    const auto read = [&](std::uint64_t id) {
        const auto path = root.path() / ("checkpoint-" + std::to_string(id));
        const auto loaded = take(
            cp::read_checkpoint_directory(path, input, fingerprint, limits, files, memory, {}));
        return cp::read_checkpoint_resume_budget(loaded, memory, {});
    };
    save(1, cp::checkpoint_resume_budget_name, encoded);
    CHECK(take(read(1)) == record);
    const auto rejected = [&](std::uint64_t id) {
        const auto result = read(id);
        REQUIRE_FALSE(result);
        CHECK(result.error().code == core::FailureCode::CheckpointCorrupt);
    };
    save(2, "wrong-name", encoded);
    rejected(2);
    const std::array matrix_shape{core::Index{2}, core::Index{2}};
    const auto wrong_shape = take(cp::CheckpointChunk::encode(
        matrix_shape, std::span<const std::uint64_t>{expected}, limits.chunk, memory, {}));
    save(3, cp::checkpoint_resume_budget_name, wrong_shape);
    rejected(3);
    const std::array vector_shape{core::Index{4}};
    const std::array<std::int64_t, 4> signed_data{10, 6, 20, 18};
    const auto wrong_type = take(cp::CheckpointChunk::encode(
        vector_shape, std::span<const std::int64_t>{signed_data}, limits.chunk, memory, {}));
    save(4, cp::checkpoint_resume_budget_name, wrong_type);
    rejected(4);
    std::uint64_t id = 4;
    using Words = std::array<std::uint64_t, 4>;
    for (const auto fields : {Words{0, 0, 20, 18}, Words{10, 11, 20, 18}, Words{10, 6, 20, 21}}) {
        const auto malformed = take(cp::CheckpointChunk::encode(
            vector_shape, std::span<const std::uint64_t>{fields}, limits.chunk, memory, {}));
        ++id;
        save(id, cp::checkpoint_resume_budget_name, malformed);
        rejected(id);
        CHECK_FALSE(cp::encode_checkpoint_resume_budget(
            {fields[0], fields[1], fields[2], fields[3]}, limits.chunk, memory, {}));
    }
    auto older = fingerprint;
    older.version.bytes.front() ^= std::byte{1};
    const auto legacy = cp::read_checkpoint_directory(root.path() / "checkpoint-1", input, older,
                                                      limits, files, memory, {});
    REQUIRE_FALSE(legacy);
    CHECK(legacy.error().code == core::FailureCode::CheckpointIncompatible);
    CHECK(take(read(1)) == record);
}

TEST_CASE("Resume carries the original wall and outer Newton counters across two processes",
          "[IO4-06][FD-11][V-STATE][negative][verification]") {
    using uvlas::app::ResumeBudget;
    using Code = core::FailureCode;
    constexpr std::uint64_t second = 1'000'000'000;
    const ResumeBudget::Record saved{10 * second, 6 * second, 20, 18};
    const uvlas::app::ResumeLimits caps{12 * second, 30, 3 * second};
    for (const bool active : {false, true}) {
        auto restored =
            take(ResumeBudget::restore(saved, {active ? 17U : 18U, active}, caps, second, {}));
        CHECK(restored.execution_limit_ns() == 3 * second);
        if (active) {
            REQUIRE(restored.enter_newton(second, {}));
            CHECK(take(restored.snapshot(second, {})).started_iterations == 18);
        }
        const auto next = take(restored.snapshot(2 * second, {}));
        CHECK(next == ResumeBudget::Record{10 * second, 8 * second, 20, 18});
        CHECK(take(restored.snapshot(2 * second, {})) == next);
        REQUIRE(restored.snapshot(3 * second - 1, {}));
        const auto expired = restored.snapshot(3 * second, {});
        REQUIRE_FALSE(expired);
        CHECK(expired.error().code == Code::ResourceExceeded);
        auto following =
            take(ResumeBudget::restore(next, {18, false}, {12 * second, 30, {}}, 0, {}));
        CHECK(following.execution_limit_ns() == 2 * second);
        REQUIRE(following.enter_newton(0, {}));
        REQUIRE(following.enter_newton(second, {}));
        const auto full = take(following.snapshot(second, {}));
        CHECK(full.started_iterations == 20);
        const auto exhausted = following.enter_newton(second, {});
        REQUIRE_FALSE(exhausted);
        CHECK(exhausted.error().code == Code::ResourceExceeded);
        CHECK(exhausted.error().details.resources ==
              core::ResourceUsage{core::ResourceKind::Iterations, 21, 20});
        CHECK(take(following.snapshot(second, {})) == full);
        auto last = take(ResumeBudget::restore(full, {19, true}, caps, 0, {}));
        REQUIRE(last.enter_newton(0, {}));
        const auto next_attempt = last.enter_newton(0, {});
        REQUIRE_FALSE(next_attempt);
        CHECK(next_attempt.error().details.resources ==
              core::ResourceUsage{core::ResourceKind::Iterations, 21, 20});
    }
    const auto reject = [&](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
    };
    // A lower receiving cap permits finishing the first correction, but
    // the next start needs a second iteration and may not consume it.
    auto one = take(ResumeBudget::restore({10 * second, 6 * second, 4, 1}, {0, true},
                                          {10 * second, 1, {}}, 0, {}));
    REQUIRE(one.enter_newton(0, {}));
    const auto denied = one.enter_newton(0, {});
    reject(denied, Code::ResourceExceeded);
    CHECK(denied.error().details.resources ==
          core::ResourceUsage{core::ResourceKind::Iterations, 2, 1});
    CHECK(take(one.snapshot(0, {})).started_iterations == 1);
    reject(ResumeBudget::restore(saved, {17, false}, caps, 0, {}), Code::CheckpointCorrupt);
    reject(ResumeBudget::restore(saved, {18, true}, caps, 0, {}), Code::CheckpointCorrupt);
    reject(ResumeBudget::restore(saved, {18, false}, {5 * second, 25, {}}, 0, {}),
           Code::ResourceExceeded);
    reject(ResumeBudget::restore(saved, {18, false}, {10 * second, 17, {}}, 0, {}),
           Code::ResourceExceeded);
    reject(ResumeBudget::restore(saved, {18, false}, caps, 3 * second, {}), Code::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 requires mutable request_stop().
    std::stop_source cancel;
    cancel.request_stop();
    reject(ResumeBudget::restore(saved, {18, false}, caps, 3 * second, cancel.get_token()),
           Code::Cancelled);
    constexpr auto max = std::numeric_limits<std::uint64_t>::max();
    auto near_limit = take(ResumeBudget::restore({max, max - 2, max, max - 1}, {max - 1, false},
                                                 {max, max, {}}, 1, {}));
    REQUIRE(near_limit.enter_newton(1, {}));
    CHECK(take(near_limit.snapshot(1, {})) == ResumeBudget::Record{max, max - 1, max, max});
    const auto overflow = near_limit.enter_newton(1, {});
    reject(overflow, Code::ResourceExceeded);
    CHECK_FALSE(overflow.error().details.resources);
    CHECK(take(near_limit.snapshot(1, {})).started_iterations == max);
    reject(near_limit.snapshot(max, {}), Code::ResourceExceeded);
}
