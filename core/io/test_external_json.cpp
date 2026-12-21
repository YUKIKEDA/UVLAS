#include "io/external_json.hpp"

#include <catch2/catch_test_macros.hpp>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
TEST_CASE("A checked leaf owns its document", "[IO4-01]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<CheckedJson>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<CheckedJson>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
constexpr FileLimits per{1048576, 1048577, 32, 1048576};
constexpr AcquisitionLimits acquisition{
    {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
    {{4096, 4096, 16, 1000000}, 128, 1000000, 10000, 10000, 10000, 2048, 1000000},
    per};
constexpr ExternalLimits limits{
    acquisition.input, acquisition.catalog.token, {16384, 100000}, 10000000};
struct Inputs {
    DocumentBudget budget{500000000};
    std::optional<ReferenceIssue> issue;
    ReferenceInput input;
    RootSnapshots snapshots;
    std::optional<ExternalIssue> failure;
    explicit Inputs(const fs::path& path)
        : input(ReferenceInput::file(path, {7}, acquisition, budget, {}, issue).value()),
          snapshots(
              acquire_root_references(input, {20, 20, 2048, 8, 100000, per, per}, budget, {}, issue)
                  .value()) {}
    auto read(std::uint64_t source) {
        return check_external_json(input.catalog(), snapshots, {source}, limits, budget, {},
                                   failure);
    }
};
TEST_CASE("R-05 observations and both external sidecars bind to their exact Case",
          "[IO4-03][IO4-04][FD-09]") {
    for (std::string route : {"parametric", "gmsh", "nastran"}) {
        CAPTURE(route);
        Inputs data{fs::path(UVLAS_REFERENCE_INPUTS) / route / "case.json"};
        if (route != "parametric") {
            auto side = data.read(2);
            REQUIRE(side);
            REQUIRE(side->dependencies().empty());
            REQUIRE(side->components().empty());
            REQUIRE(data.read(1).error().code == Code::Unsupported);
        }
        auto rows = data.read(11);
        REQUIRE(rows);
        REQUIRE(rows->components().size() == 9);
        auto& y = rows->components()[1];
        REQUIRE(y.name == "y");
        REQUIRE(y.unit == "m");
        REQUIRE(y.value == Rational(1) / 512);
        REQUIRE(rows->components()[4].value == Rational(-4167633984375LL) / 4194304);
        REQUIRE(rows->dependencies().empty());
        REQUIRE_FALSE(data.failure);
    }
    auto doc = Inputs(fs::path(UVLAS_OBSERVATION_DOCS) / "static-observation-case.json").read(10);
    REQUIRE(doc);
    REQUIRE(doc->components().size() == 9);
    REQUIRE(doc->document().identity()->source.value == 10);
}
TEST_CASE("Selected columns use physical order, exact SI origins, times and scales", "[FD-09]") {
    Inputs data(fs::path(UVLAS_EXTERNAL_INPUTS) / "subset" / "case.json");
    auto rows = data.read(11);
    REQUIRE(rows);
    auto values = rows->components();
    REQUIRE(values.size() == 5);
    REQUIRE(values[3].name == "Fx");
    REQUIRE(values[3].uncertainty == 4000);
    REQUIRE(values[4].name == "Mz");
    REQUIRE(values[4].uncertainty == 3);
    bool force = false, moment = false;
    for (auto& q : data.input.catalog().quantities()) {
        if (q.pointer == "/observations/1/comparison/reference/uncertainty/0")
            moment = q.dimension == Dimension{2, 1, -2, 0};
        if (q.pointer == "/observations/1/comparison/reference/uncertainty/1")
            force = q.dimension == Dimension{1, 1, -2, 0};
    }
    REQUIRE(force);
    REQUIRE(moment);
}
TEST_CASE("Reauthenticated mutations still fail closed", "[FD-09][IO4-03][IO4-04]") {
    auto reject = [](const std::string& label, std::uint64_t id, Code expected) {
        CAPTURE(label);
        Inputs data(fs::path(UVLAS_EXTERNAL_INPUTS) / label / "case.json");
        auto result = data.read(id);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
        REQUIRE(data.failure);
        REQUIRE(data.failure->declaration);
        REQUIRE(data.failure->file.value == id);
    };
    for (auto label : {"time", "side", "unit", "source", "duplicate", "unexpected", "unknown",
                       "component", "negative", "basis", "columns", "bounds"})
        reject(label, 11, Code::InvalidInput);
    for (auto label : {"new-version", "unsupported"})
        reject(label, 11, Code::Unsupported);
    for (auto label : {"layer", "thickness", "dimension", "orientation", "vertices", "chart",
                       "other", "element", "extra", "mid", "component-order", "generator"})
        reject(label, 2, Code::InvalidInput);
}
TEST_CASE("A stale snapshot, resource stop and cancellation never publish components", "[FD-09]") {
    Inputs first(fs::path(UVLAS_REFERENCE_INPUTS) / "parametric" / "case.json");
    Inputs other(fs::path(UVLAS_REFERENCE_INPUTS) / "gmsh" / "case.json");
    auto run = [&](const RootSnapshots& snapshots, ExternalLimits policy,
                   std::stop_token stop = {}) {
        return check_external_json(first.input.catalog(), snapshots, {11}, policy, first.budget,
                                   stop, first.failure);
    };
    REQUIRE(run(other.snapshots, limits).error().code == Code::StaleGeneration);
    auto small = limits;
    small.work = 100;
    REQUIRE(run(first.snapshots, small).error().code == Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    REQUIRE(run(first.snapshots, limits, stop.get_token()).error().code == Code::Cancelled);
    REQUIRE(run(first.snapshots, limits));
    REQUIRE_FALSE(first.failure);
}
#endif
} // namespace
