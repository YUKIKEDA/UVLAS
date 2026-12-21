#include "io/checkpoint_fields.hpp"

#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <iterator>

namespace {
using namespace uvlas::io;
using namespace uvlas::io::checkpoint_detail;
using uvlas::numeric::Code;
using namespace std::string_view_literals;
std::string hex(const SourceDigest& bytes) {
    std::string result;
    for (auto c : bytes) {
        result.push_back("0123456789abcdef"[c >> 4]);
        result.push_back("0123456789abcdef"[c & 15]);
    }
    return result;
}
template <class T>
void rejects(const uvlas::numeric::Result<T>& result, Code code) {
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == code);
}
TEST_CASE("Checkpoint outer frames preserve lengths, binary bytes and key order", "[IO4-06]") {
    constexpr std::array pair{Record{"flow", "\x00\x80"sv}, Record{"geometry", "ABC"}};
    constexpr FrameLimits cap{2, 4096};
    const auto digest = frame_group(Group::Model, 1, pair, cap);
    REQUIRE(digest);
    REQUIRE(hex(*digest) == "5669a92d1e620f269743067b62554d040ce4551865dc797b18648c3d277ce2f7");
    const auto next = frame_group(Group::Model, 2, pair, cap);
    REQUIRE(next);
    REQUIRE(*digest != *next);
    rejects(frame_group(Group::Model, 1, std::array{pair[1], pair[0]}, cap), Code::InvalidInput);
    rejects(frame_group(Group::Model, 1, std::array{pair[0], pair[0]}, cap), Code::InvalidInput);
    rejects(frame_group(Group::Model, 1, std::array{Record{"\x80", ""}}, cap), Code::InvalidInput);
    rejects(frame_group(Group::Model, 1, pair, {1, 4096}), Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    rejects(frame_group(Group::Model, 1, pair, cap, cancel.get_token()), Code::Cancelled);
}
TEST_CASE("All seven envelopes match the independent Python struct and hashlib vectors",
          "[IO4-06]") {
    // Reproducer: docs/verification/IM-06/case-checkpoint-envelope.md.
    constexpr std::array expected{
        "e649656f2d9247f633f7446bec4851309842264ae561cd61632c56f85a9cbe74",
        "6f9a20bba2c7ddbaa4ee7814faedb94a362a71d20186643aee8b4592aa37c307",
        "83ea17aaad7bb1dd51cc6873715bd8e392de745bbd5093e0ea2320933f6f78ea",
        "70500e7b7741d35074c9256649990102773ecafd40b5ec78202ab8d55fcc6cb1",
        "a48d8ccd1657870966ccf28d9fbaff1e7605762fbf78945c708f66ac66aa0ab9",
        "ec2dfe3a55fa8809c95b17a6b1344f51658156ccfaa6099be3997d03ae0b07be",
        "5218821c1fa9224b5364b5cf7235d3dd65275f7433f60f907de08dc7336712ba"};
    constexpr std::array<std::uint64_t, 7> sizes{121, 86, 89, 91, 90, 90, 138};
    for (std::size_t i = 0; i < expected.size(); ++i) {
        CAPTURE(i);
        const auto group = static_cast<Group>(i);
        const char b = static_cast<char>(i);
        std::vector<Record> records;
        if (group == Group::Model)
            records.push_back({"analysis.kind", "static"});
        if (group == Group::Version)
            records.push_back(container_schema);
        records.push_back({"test", {&b, 1}});
        const auto result = frame_group(group, 1, records, {2, sizes[i]});
        REQUIRE(result);
        REQUIRE(hex(*result) == expected[i]);
        rejects(frame_group(group, 1, records, {2, sizes[i] - 1}), Code::ResourceExceeded);
    }
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
std::string bytes(const std::string& path) {
    std::ifstream f(std::filesystem::path(UVLAS_SCHEMA_INPUTS) / path, std::ios::binary);
    REQUIRE(f.good());
    return {std::istreambuf_iterator<char>{f}, {}};
}
FieldCatalog load(const std::string& name) {
    const auto raw = bytes(name + ".json");
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diagnostic;
    const auto doc = read_document(
        std::as_bytes(std::span{raw}), {3}, Envelope::Case,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diagnostic);
    REQUIRE(doc);
    std::optional<CatalogIssue> issue;
    auto result = catalog_fields(
        *doc, {{4096, 4096, 16, 1000000}, 128, 1000000, 10000, 10000, 10000, 2048, 1000000}, budget,
        {}, issue);
    REQUIRE(result);
    return std::move(*result);
}
SiRows match(const FieldCatalog& catalog, const std::string& path) {
    auto raw = bytes(path + ".request");
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> issue;
    const auto document = read_document(
        std::as_bytes(std::span{raw}), {9}, Envelope::SiRequirements,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, issue);
    REQUIRE(document);
    std::optional<SiMapIssue> error;
    auto rows = catalog.match(
        *document,
        {{4096, 4096, 16, 1000000}, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
        budget, {}, error);
    REQUIRE(rows);
    return std::move(*rows);
}
TEST_CASE("The isolated precision record matches R-05 across three source formats",
          "[IO4-06][CS-03]") {
    // These vectors contain no solver precision policy or state codec.
    // See docs/verification/IM-06/standalone-flat-resume.md.
    constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
    for (const std::string name : {"parametric", "gmsh", "nastran"}) {
        CAPTURE(name);
        auto catalog = load(name);
        const auto kind = analysis_kind(catalog);
        REQUIRE(kind);
        REQUIRE(kind->key == "analysis.kind");
        REQUIRE(kind->value == "static");
        const auto rows = match(catalog, name);
        const bool gmsh = name == "gmsh";
        const RequirementLimits limits{
            gmsh ? 275U : 273U, gmsh ? 43576U : 43252U, 10000000, {16384, 100000}};
        const auto body = si_requirements(catalog, rows, tokens, limits);
        REQUIRE(body);
        REQUIRE(body->size() == limits.bytes);
        const auto digest = frame_group(Group::Precision, 2, std::array{Record{si_key, *body}},
                                        {1, limits.bytes + 103});
        REQUIRE(digest);
        REQUIRE(hex(*digest) ==
                (gmsh ? "f15934ed837bf33b968734f9ba04c3a8c2dab423872101b93ed7d5350ee26130"
                      : "a7c8003adc06120f4c8ca8368c4ded4f4591032992d8413af8c7cd6df68cf372"));
        auto small = limits;
        --small.bytes;
        rejects(si_requirements(catalog, rows, tokens, small), Code::ResourceExceeded);
        small = limits;
        --small.rows;
        rejects(si_requirements(catalog, rows, tokens, small), Code::ResourceExceeded);
        small = limits;
        small.work = 0;
        rejects(si_requirements(catalog, rows, tokens, small), Code::ResourceExceeded);
        small = limits;
        small.each.bits = 1;
        rejects(si_requirements(catalog, rows, tokens, small), Code::ResourceExceeded);
        rejects(si_requirements(load("whitespace"), rows, tokens, limits), Code::StaleGeneration);
        std::stop_source cancel;
        cancel.request_stop();
        rejects(si_requirements(catalog, rows, tokens, limits, cancel.get_token()),
                Code::Cancelled);
        const auto retry = si_requirements(catalog, rows, tokens, limits);
        REQUIRE(retry);
        REQUIRE(*retry == *body);
    }
}
#endif
} // namespace
