#include "io/checkpoint_fields.hpp"
#include "io/reference_native.hpp"
#include "io/static_files.hpp"

#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>
#include <type_traits>
#include <utility>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
TEST_CASE("Only the complete static input can move between owners", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<StaticInput>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticInput>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().plate()), const PreparedStaticPlate&>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().catalog()), const FieldCatalog&>);
    STATIC_REQUIRE(
        std::is_same_v<decltype(std::declval<StaticInput&>().numerics()), const StaticNumerics&>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
constexpr StaticPlateLimits cap{{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {tokens, {16384, 100000}, 100000},
                                1000000};
namespace pg = uvlas::structure;
constexpr pg::PgTraceLimits trace{10000, 1000000, 10'000'000'000, 2'000'000'000, 32768};
constexpr pg::PgTransformLimits gram{1'000'000'000, 200'000'000'000};
constexpr PlatePreparationLimits prep{{21, 933, 10000000, 1000000, 2000000000},
                                      {4, 4, 1000000000, 128, 4},
                                      {100, 1000, 1000, 10000, 1000000, 4096, 128},
                                      gram,
                                      gram,
                                      224,
                                      256,
                                      192,
                                      trace,
                                      {trace, 1, 1, 1024, 1024, 1000000},
                                      1000000,
                                      100000};
constexpr InputLimits doc{
    1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
constexpr StaticInputLimits config{{0}, {99}, doc, doc, limits, cap, prep, 500000000};
std::string read(const std::filesystem::path& path) {
    std::ifstream in(path, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>(in), {}};
}
auto bytes(const std::string& s) {
    return std::as_bytes(std::span{s});
}
void rejects(const uvlas::numeric::Result<StaticInput>& r, Code expected) {
    REQUIRE_FALSE(r);
    REQUIRE(r.error().code == expected);
}
TEST_CASE("Static preparation owns one matched Case, SI identity and numerical policy",
          "[CS-03][IO4-01]") {
    using Clock = std::chrono::steady_clock;
    const auto root = std::filesystem::path(UVLAS_NUMERICS_INPUTS);
    auto model = read(root / "high.json");
    auto requirements = read(root / "high.si");
    auto exact = config;
    exact.case_document.source = model.size();
    exact.si_document.source = requirements.size();
    const auto begin = Clock::now();
    auto result = prepare_static_input(bytes(model), bytes(requirements), exact);
    const auto end = Clock::now();
    REQUIRE(result);
    model.assign(model.size(), 'x');
    requirements.assign(requirements.size(), 'x');
    const auto input = std::move(*result);
    REQUIRE(input.validated_at() >= begin);
    REQUIRE(input.validated_at() <= end);
    const auto& p = input.plate().input().data();
    const auto& n = input.numerics();
    REQUIRE(input.catalog().identity());
    REQUIRE(input.catalog().identity()->digest == p.source.digest);
    REQUIRE(n.source.digest == p.source.digest);
    REQUIRE(n.requirements.digest == p.requirements.digest);
    REQUIRE(n.source.source.value == 0);
    REQUIRE(n.requirements.source.value == 99);
    REQUIRE(n.source.bytes == model.size());
    REQUIRE(n.requirements.bytes == requirements.size());
    REQUIRE(n.primary.surface_degree == 36);
    REQUIRE(n.independent.thickness_points == 10);
    REQUIRE(n.maximum_iterations == 13);
    REQUIRE(n.maximum_line_searches == 7);
    REQUIRE(n.relative == Rational(5, 1000000000000000LL));
    REQUIRE_FALSE(input.plate().reference().empty());
}
TEST_CASE("Static preparation rejects stale SI bindings and invalid settings", "[CS-03][IO4-01]") {
    const auto root = std::filesystem::path(UVLAS_NUMERICS_INPUTS);
    for (auto name : {"negative", "equal"}) {
        CAPTURE(name);
        rejects(prepare_static_input(bytes(read(root / (std::string(name) + ".json"))),
                                     bytes(read(root / (std::string(name) + ".si"))), config),
                Code::InvalidInput);
    }
    const auto model = read(root / "high.json");
    const auto requirements = read(root / "high.si");
    auto same = config;
    same.si_id = same.case_id;
    rejects(prepare_static_input(bytes(model + " "), bytes(requirements), same),
            Code::InvalidInput);
    rejects(prepare_static_input(
                bytes(read(std::filesystem::path(UVLAS_R05_INPUTS) / "parametric/case.json")),
                bytes(requirements), config),
            Code::Unsupported);
    REQUIRE(prepare_static_input(bytes(model), bytes(requirements), same));
}
TEST_CASE("Cancellation and each independent resource limit leave no partial input",
          "[CS-03][IO4-01]") {
    const auto root = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto model = read(root / "solve-plus.json");
    const auto requirements = read(root / "solve-plus.si");
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    rejects(prepare_static_input({}, {}, config, stop.get_token()), Code::Cancelled);
    auto run = [&](const StaticInputLimits& c) {
        return prepare_static_input(bytes(model), bytes(requirements), c);
    };
    auto small = config;
    small.case_document.source = model.size() - 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.si_document.source = requirements.size() - 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.document_bytes = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.catalog.quantities = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.plate.match.rows = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.plate.actions = 1;
    rejects(run(small), Code::ResourceExceeded);
    small = config;
    small.preparation.chart.sources = 0;
    rejects(run(small), Code::ResourceExceeded);
    REQUIRE(run(config));
}
namespace fs = std::filesystem;
struct Pair {
    fs::path root = fs::temp_directory_path() /
                    ("uvlas-pair-" +
                     std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::path model = root / u8"平板" / u8"試験 case.json";
    fs::path si = root / u8"要求.si";
    StaticFileLimits policy{config, {}, {}, {}, 4096};
    Pair() {
        REQUIRE(fs::create_directory(root));
        REQUIRE(fs::create_directory(model.parent_path()));
        auto source = fs::path(UVLAS_NUMERICS_INPUTS);
        REQUIRE(fs::copy_file(source / "high.json", model));
        REQUIRE(fs::copy_file(source / "high.si", si));
        const auto m = fs::file_size(model), s = fs::file_size(si);
        policy.path_bytes =
            (model.native().size() + si.native().size()) * sizeof(fs::path::value_type);
        policy.case_file = {m, m + 1, 2, m};
        policy.si_file = {s, s + 1, 2, s};
        policy.total = {m + s, m + s + 2, 4, m + s};
    }
    Pair(const Pair&) = delete;
    Pair& operator=(const Pair&) = delete;
    ~Pair() {
        std::error_code ec;
        fs::remove_all(root, ec);
    }
};
TEST_CASE("Host files use their own directories and preserve exact bytes after replacement",
          "[CS-03][IO4-01]") {
    Pair pair;
    auto model = read(pair.model);
    auto si = read(pair.si);
    auto memory = prepare_static_input(bytes(model), bytes(si), config);
    auto files = prepare_static_files(pair.model, pair.si, pair.policy);
    REQUIRE(memory);
    REQUIRE(files);
    fs::rename(pair.model, pair.root / "old");
    fs::rename(pair.si, pair.root / "old.si");
    std::ofstream(pair.model, std::ios::binary) << model << "\r\n";
    std::ofstream(pair.si, std::ios::binary) << si;
    const auto& actual = files->numerics();
    const auto& expected = memory->numerics();
    REQUIRE(actual.source.digest == expected.source.digest);
    REQUIRE(actual.requirements.digest == expected.requirements.digest);
    REQUIRE(actual.relative == expected.relative);
    auto more = pair.policy;
    more.case_file = more.total = {100000, 100100, 10, 100000};
    rejects(prepare_static_files(pair.model, pair.si, more), Code::InvalidInput);
}
TEST_CASE("Both native file identities are checked before any byte is read", "[IO4-01]") {
    Pair pair;
    auto blocked = pair.policy;
    blocked.path_bytes = 100000;
    blocked.total.reads = 0;
    auto alias = pair.root / "alias";
    fs::create_hard_link(pair.model, alias);
    for (const auto& name : {pair.model, alias, pair.root, pair.root / ".", pair.root / "missing",
                             pair.root / "bad:stream"}) {
        rejects(prepare_static_files(pair.model, name, blocked), Code::InvalidInput);
    }
    auto invalid = pair.si;
    invalid += fs::path::value_type{};
    invalid += "after";
    rejects(prepare_static_files(pair.model, invalid, blocked), Code::InvalidInput);
    rejects(prepare_static_files(pair.model, pair.si, blocked), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    rejects(prepare_static_files({}, {}, blocked, stop.get_token()), Code::Cancelled);
    using namespace uvlas::io::reference_detail;
    Origin origin;
    DocumentBudget budget{1000000};
    auto before = pin_manifest(pair.si, origin, budget, {});
    const auto moved = pair.root / "moved";
    uvlas::numeric::Array<std::byte> data;
    auto pool = pair.policy.total;
#ifdef __linux__
    fs::rename(pair.si, moved);
    fs::create_symlink(moved, pair.si);
    rejects(prepare_static_files(pair.model, pair.si, blocked), Code::InvalidInput);
    // An in-place change to the pinned object is visible even after a rename.
    std::ofstream(moved, std::ios::binary) << "new";
    REQUIRE_THROWS_AS(
        snapshot(origin.manifest, before, pair.policy.si_file, pool, budget, {}, data, nullptr),
        Stop);
#else
    std::error_code ec;
    fs::rename(pair.si, moved, ec);
    REQUIRE(ec);
    snapshot(origin.manifest, before, pair.policy.si_file, pool, budget, {}, data, nullptr);
    REQUIRE(data.size() == before.length);
#endif
}
TEST_CASE("File plans include the EOF probe, aggregate usage, paths and both input documents",
          "[IO4-01][N4-08]") {
    Pair pair;
    const auto check = [&](const StaticFileLimits& small) {
        rejects(prepare_static_files(pair.model, pair.si, small), Code::ResourceExceeded);
    };
    for (auto which :
         {&StaticFileLimits::case_file, &StaticFileLimits::si_file, &StaticFileLimits::total}) {
        for (auto field : {&FileLimits::bytes, &FileLimits::reads, &FileLimits::requested,
                           &FileLimits::hashed}) {
            auto small = pair.policy;
            --((small.*which).*field);
            check(small);
        }
    }
    auto small = pair.policy;
    --small.path_bytes;
    check(small);
    small = pair.policy;
    small.input.document_bytes = 1;
    check(small);
    small = pair.policy;
    small.input.si_document.source = small.si_file.bytes - 1;
    check(small);
    const auto model = read(pair.model);
    for (const auto key : {"source_bytes", "depth", "nodes", "members", "decoded_string_bytes",
                           "decimal_token_bytes", "total_text_bytes"}) {
        CAPTURE(key);
        auto text = model;
        auto row = std::string("\"maximum_") + key + "\":";
        auto pos = text.find(row);
        REQUIRE(pos != std::string::npos);
        text.replace(pos + row.size(), 7, "0");
        std::ofstream(pair.model, std::ios::binary) << text;
        check(pair.policy);
    }
    // Depth six admits the SI document but not the Case itself.
    auto nested = model;
    const std::string depth = "\"maximum_depth\":";
    auto depth_pos = nested.find(depth);
    REQUIRE(depth_pos != std::string::npos);
    nested.replace(depth_pos + depth.size(), 7, "6");
    std::ofstream(pair.model, std::ios::binary) << nested;
    check(pair.policy);
    // The Case fits its new cap. The larger SI document must fail at
    // acquisition, before the now-stale digest could obscure the shortage.
    auto text = model;
    const std::string row = "\"maximum_source_bytes\":";
    auto pos = text.find(row);
    REQUIRE(pos != std::string::npos);
    text.replace(pos + row.size(), 7, std::to_string(model.size()));
    std::ofstream(pair.model, std::ios::binary) << text;
    check(pair.policy);
}
StaticFileLimits reuse_limits(const Pair& pair) {
    auto result = pair.policy;
    result.case_file = {};
    result.input.case_document.parser_bytes = 0;
    result.path_bytes = pair.si.native().size() * sizeof(fs::path::value_type);
    result.total = result.si_file;
    return result;
}
TEST_CASE("Loaded file preparation pins identity, reuses the Case and reads only the supplied SI",
          "[IO4-01][CS-03]") {
    Pair pair;
    const auto alias = pair.root / "alias";
    fs::create_hard_link(pair.model, alias);
    DocumentBudget budget{config.document_bytes};
    std::optional<ReferenceIssue> issue;
    auto source = ReferenceInput::file(pair.model, config.case_id,
                                       {doc, limits, pair.policy.case_file}, budget, {}, issue);
    REQUIRE(source);
    const auto digest = source->catalog().identity()->digest;
    auto policy = reuse_limits(pair);
    auto one = prepare_static_files(*source, pair.si, policy);
    REQUIRE(one);
    // Alter the pinned object, then on Linux replace the original name too.
    {
        std::fstream file(pair.model, std::ios::binary | std::ios::in | std::ios::out);
        file.put('!');
        file.close();
        REQUIRE(file.good());
    }
    REQUIRE(read(pair.model).front() == '!');
#ifdef __linux__
    fs::rename(pair.model, pair.root / "moved");
    std::ofstream(pair.model, std::ios::binary) << "{}";
#endif
    auto blocked = policy;
    blocked.path_bytes = 100000;
    blocked.total.reads = 0;
    rejects(prepare_static_files(*source, alias, blocked), Code::InvalidInput);
    rejects(prepare_static_files(*source, pair.si, blocked), Code::ResourceExceeded);
    const auto si = read(pair.si);
    std::ofstream(pair.si, std::ios::binary) << "{}";
    rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
    std::ofstream(pair.si, std::ios::binary) << si;
    auto two = prepare_static_files(*source, pair.si, policy);
    REQUIRE(two);
    REQUIRE(two->numerics().requirements.digest == one->numerics().requirements.digest);
    REQUIRE(two->numerics().source.digest == digest);
    REQUIRE(source->catalog().identity()->digest == digest);
    auto moved = std::move(*source);
    rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
    REQUIRE(moved.check_origin(CaseUse::Resume));
}
TEST_CASE("A rootless memory Case can prepare independent owned results under new quotas",
          "[IO4-01][CS-03]") {
    Pair pair;
    auto owned = [&] {
        auto model = read(pair.model);
        DocumentBudget budget{config.document_bytes};
        std::optional<ReferenceIssue> issue;
        auto source =
            ReferenceInput::memory(bytes(model), {47}, {}, {doc, limits, {}}, budget, {}, issue);
        REQUIRE(source);
        model.assign(model.size(), 'x');
        REQUIRE(source->check_origin(CaseUse::Prepare));
        REQUIRE_FALSE(source->check_origin(CaseUse::Run));
        auto policy = reuse_limits(pair);
        rejects(prepare_static_files(*source, pair.si, policy), Code::InvalidInput);
        policy.input.case_id = {47};
        auto small = policy;
        small.input.case_document.source = model.size() - 1;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        small.input.catalog.quantities = 0;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        small.input.document_bytes = 0;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        small = policy;
        --small.path_bytes;
        rejects(prepare_static_files(*source, pair.si, small), Code::ResourceExceeded);
        std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
        stop.request_stop();
        rejects(prepare_static_files(*source, pair.si, policy, stop.get_token()), Code::Cancelled);
        auto result = prepare_static_files(*source, pair.si, policy);
        REQUIRE(result);
        REQUIRE(result->catalog().identity()->digest == source->catalog().identity()->digest);
        const auto a = result->catalog().quantities(), b = source->catalog().quantities();
        REQUIRE(a.size() == b.size());
        REQUIRE_FALSE(a.empty());
        for (std::size_t i = 0; i < a.size(); ++i) {
            REQUIRE(a[i].pointer == b[i].pointer);
            REQUIRE(a[i].pointer.data() != b[i].pointer.data());
            REQUIRE(a[i].field != b[i].field);
        }
        return std::move(*result);
    }();
    REQUIRE(owned.numerics().source.source.value == 47);
    REQUIRE(owned.numerics().maximum_iterations == 13);
    REQUIRE(owned.catalog().quantities().front().pointer.starts_with("/"));
    REQUIRE(owned.catalog().quantities().front().field.ordinal() > 0);
}
TEST_CASE("Static SI checkpoint value depends on exact terms rather than spelling or source order",
          "[CS-03][IO4-06]") {
    namespace cp = checkpoint_detail;
    const auto root = fs::path(UVLAS_NUMERICS_INPUTS);
    const auto expected = read(root / "si-record.bin");
    const cp::RequirementLimits policy{290, expected.size(), 10000000, {16384, 100000}};
    for (const auto& name : {"high", "reordered", "si_scale", "absolute", "relative"}) {
        CAPTURE(name);
        const auto raw =
            read(root / (std::string_view(name) == "high" ? "high.json" : "reordered.json"));
        const auto request = read(root / (std::string(name) + ".si"));
        const auto input = prepare_static_input(bytes(raw), bytes(request), config);
        REQUIRE(input);
        const auto result = cp::si_requirements(*input, policy);
        REQUIRE(result);
        const bool equivalent =
            std::string_view(name) == "high" || std::string_view(name) == "reordered";
        REQUIRE((*result == expected) == equivalent);
    }
}
#endif
} // namespace
