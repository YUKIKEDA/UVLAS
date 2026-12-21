#include "io/gmsh_si.hpp"

#include <catch2/catch_test_macros.hpp>
namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;
namespace fs = std::filesystem;
using Point = std::array<Rational, 3>;
TEST_CASE("Gmsh SI faces own their rational positions", "[IO4-04]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<GmshSi>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<GmshSi>);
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
    std::optional<ReferenceIssue> reference;
    std::optional<MeshIssue> problem;
    std::optional<ExternalIssue> invalid;
    DocumentBudget budget{500000000};
    ReferenceInput input;
    RootSnapshots snapshots;
    GmshMesh mesh;
    CheckedJson side;
    MeshSelection selection;
    explicit Inputs(const fs::path& path)
        : input(ReferenceInput::file(path, {7}, acquisition, budget, {}, reference).value()),
          snapshots(acquire_root_references(input, {20, 20, 2048, 8, 100000, per, per}, budget, {},
                                            reference)
                        .value()),
          mesh(read_gmsh(input.catalog(), snapshots, {1}, {1048576, 2, 4, 6, 4, 4, 100000}, budget,
                         {}, problem)
                   .value()),
          side(check_external_json(input.catalog(), snapshots, {2}, limits, budget, {}, invalid)
                   .value()),
          selection(match_gmsh(input.catalog(), mesh, side, 100000, budget, {}, problem).value()) {}
    auto convert() {
        return gmsh_si(mesh, selection, side, limits, budget, {});
    }
};
fs::path sample(const char* name) {
    return fs::path(UVLAS_GMSH_INPUTS) / name / "case.json";
}
TEST_CASE("R-05 millimetre quadrilateral remains in original order and world axes",
          "[IO4-04][FD-03]") {
    auto data = Inputs(fs::path(UVLAS_REFERENCE_INPUTS) / "gmsh" / "case.json").convert();
    REQUIRE(data);
    REQUIRE(data->mesh().source.value == 1);
    REQUIRE(data->sidecar().source.value == 2);
    REQUIRE(data->faces().size() == 1);
    const auto& face = data->faces()[0];
    REQUIRE(face.source.element.tag == 701);
    REQUIRE(face.source.element.count == 4);
    REQUIRE(face.source.shell == 1);
    REQUIRE(face.source.pg == 1);
    REQUIRE_FALSE(face.source.reversed);
    REQUIRE(face.metres ==
            std::array<Point, 4>{Point{1, 2, 3}, Point{1, 4, 3}, Point{1, 4, 5}, Point{1, 2, 5}});
}
TEST_CASE("MSH position tokens are independent of parameter coordinates and chart orientation",
          "[IO4-04][FD-01]") {
    auto data = Inputs(sample("split")).convert();
    REQUIRE(data);
    REQUIRE(data->faces().size() == 2);
    auto f = data->faces();
    const Rational mm = Rational(1) / 1000;
    Rational tiny = mm;
    for (int i = 0; i < 500; ++i)
        tiny /= 10;
    REQUIRE(f[0].source.element.nodes[1] == UINT64_MAX);
    REQUIRE(f[0].source.element.count == 3);
    REQUIRE(f[0].metres[0] == Point{0, 0, 0});
    REQUIRE(f[0].metres[1] == Point{mm, 0, 0});
    REQUIRE(f[0].metres[2] == Point{mm, mm, tiny});
    REQUIRE(f[1].metres[1] == f[0].metres[2]);
    REQUIRE(f[1].metres[2] == Point{0, mm, 0});
    auto imperial = Inputs(sample("inches")).convert();
    REQUIRE(imperial);
    auto faces = imperial->faces();
    REQUIRE(faces.size() == 2);
    const Rational inch = Rational(254) / 10000;
    REQUIRE(faces[0].source.reversed);
    REQUIRE(faces[0].source.element.tag == 701);
    REQUIRE(faces[0].metres[1] == Point{inch, 0, 0});
    REQUIRE(faces[0].metres[2] == Point{inch / 4, -2 * inch, 10 * inch});
    REQUIRE(faces[1].metres[1] == faces[0].metres[2]);
}
TEST_CASE("A matching payload digest cannot replace the parent Case", "[IO4-04][FD-09]") {
    Inputs a(sample("split")), b(sample("same-mesh")), c(sample("inches"));
    REQUIRE(a.mesh.origin().digest == b.mesh.origin().digest);
    REQUIRE(b.selection.sidecar().digest == c.selection.sidecar().digest);
    auto stale = [&](const Inputs& m, const Inputs& s, const Inputs& table) {
        auto result = gmsh_si(m.mesh, s.selection, table.side, limits, a.budget, {});
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == Code::StaleGeneration);
    };
    stale(a, b, b);
    stale(b, a, b);
    stale(b, b, c);
    REQUIRE(a.convert());
}
TEST_CASE("Gmsh conversion checks exact storage, work, cancellation and retry", "[IO4-04][FD-09]") {
    Inputs a(sample("split"));
    DocumentBudget budget{50000000};
    auto run = [&](ExternalLimits cap, std::stop_token token = {}) {
        return gmsh_si(a.mesh, a.selection, a.side, cap, budget, std::move(token));
    };
    auto reject = [](const auto& result, Code code) {
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == code);
    };
    REQUIRE(run(limits));
    auto bytes = budget.charged;
    REQUIRE(bytes > 0);
    budget = {bytes};
    REQUIRE(run(limits));
    budget = {bytes - 1};
    reject(run(limits), Code::ResourceExceeded);
    budget = {bytes};
    auto cap = limits;
    cap.exact.bits = 128;
    reject(run(cap), Code::ResourceExceeded);
    cap = limits;
    cap.work = 1;
    budget = {bytes};
    reject(run(cap), Code::ResourceExceeded);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    reject(run(limits, stop.get_token()), Code::Cancelled);
    budget = {bytes};
    REQUIRE(run(limits));
}
#endif
} // namespace
