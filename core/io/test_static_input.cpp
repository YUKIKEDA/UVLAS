#include "io/static_input.hpp"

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
#endif
} // namespace
