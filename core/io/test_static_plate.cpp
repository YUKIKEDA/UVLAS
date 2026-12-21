#include "io/static_plate.hpp"

#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;

TEST_CASE("Clamped plate input owns the quantity evidence", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<StaticPlate>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticPlate>);
}
#if (defined(_GLIBCXX_RELEASE) && _GLIBCXX_RELEASE == 14 &&                                        \
     (__GLIBCXX__ == 20240801 || __GLIBCXX__ == 20240908) && _GLIBCXX_USE_CXX11_ABI == 1 &&        \
     !defined(_GLIBCXX_DEBUG) && !defined(_GLIBCXX_DEBUG_PEDANTIC) && defined(__x86_64__)) ||      \
    (defined(_MSVC_STL_UPDATE) && _MSVC_STL_UPDATE == 202604L && _MSVC_STL_VERSION == 145 &&       \
     defined(_M_X64) && (_ITERATOR_DEBUG_LEVEL == 0 || _ITERATOR_DEBUG_LEVEL == 2))
using Text = std::string_view;
constexpr TokenLimits tokens{4096, 4096, 16, 1000000};
constexpr CatalogLimits limits{tokens, 128, 1000000, 10000, 10000, 10000, 2048, 1000000};
std::string file(const std::string& name) {
    std::ifstream in(std::filesystem::path(UVLAS_PLATE_INPUTS) / name, std::ios::binary);
    REQUIRE(in.good());
    return {std::istreambuf_iterator<char>{in}, {}};
}
InputDocument read(Text source, Envelope kind = Envelope::Case) {
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diag;
    auto doc = read_document(
        std::as_bytes(std::span{source}), {13}, kind,
        {1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000},
        budget, diag);
    REQUIRE(doc);
    return std::move(*doc);
}
FieldCatalog scan(Text source) {
    DocumentBudget budget{500000000};
    std::optional<CatalogIssue> diag;
    auto catalog = catalog_fields(read(source), limits, budget, {}, diag);
    if (diag)
        FAIL(diag->family << " at " << diag->node);
    REQUIRE(catalog);
    return std::move(*catalog);
}
constexpr StaticPlateLimits cap{{tokens, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {tokens, {16384, 100000}, 100000},
                                1000000};
auto load(std::string name) {
    CAPTURE(name);
    auto catalog = scan(file(name + ".json"));
    auto request = read(file(name + ".si"), Envelope::SiRequirements);
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    auto plate = read_static_plate(catalog, request, cap, budget, {}, issue);
    if (!plate && issue && issue->requirements) {
        auto& d = *issue->requirements;
        FAIL(static_cast<int>(d.field)
             << " " << d.target.value_or(999999) << " " << Text(d.path.get(), d.length));
    }
    return plate;
}
TEST_CASE("A clamped plate in metres and millimetres supplies the same physical fields",
          "[CS-02][IO4-01]") {
    for (auto label : {"zero", "millimetres"}) {
        CAPTURE(label);
        auto plate = load(label);
        if (!plate)
            FAIL(plate.error().operation.data() << " " << static_cast<int>(plate.error().code));
        auto& d = plate->data();
        REQUIRE(d.frame.length == 1);
        REQUIRE(d.graph.width == 1);
        REQUIRE(d.mesh.thickness[0] == Rational(1, 50));
        REQUIRE(d.mesh.layers[0].id == 1);
        REQUIRE(d.shell == 1);
        REQUIRE(d.root_boundary == 2);
        REQUIRE(d.mesh.boundaries[2].start.s == 0);
        REQUIRE(d.mesh.boundaries[2].end.s == 0);
        REQUIRE(d.young == 100000000);
        REQUIRE(d.poisson == Rational(1, 4));
        REQUIRE(d.density == 7850);
        REQUIRE(d.fluid_density == Rational(5, 4));
        REQUIRE(d.core_radius == Rational(1, 100));
        REQUIRE(d.speed == 8);
        REQUIRE(d.area == 1);
        REQUIRE(d.quantities.size() == 290);
        REQUIRE(d.law.young == 100000000);
        REQUIRE(d.law.poisson == 0.25);
        auto dictionary =
            uvlas::structure::PgDictionary::make(d.graph, {21, 933, 10000000, 1000000, 2000000000});
        REQUIRE(dictionary);
        auto rank =
            uvlas::structure::PgRank::make(*dictionary, d.domain, {4, 4, 1000000000, 128, 4});
        REQUIRE(rank);
        auto partition = uvlas::structure::PgPartition::make(
            *rank, d.mesh, {100, 1000, 1000, 10000, 1000000, 4096, 128});
        REQUIRE(partition);
        REQUIRE(partition->data().mesh.layers[0].id == d.layer);
        auto c = plate->conditions({3, 5, 1, 7, 11}, Rational(1, 2));
        REQUIRE(c);
        REQUIRE(c->step == Rational(1, 2));
        REQUIRE(c->chordwise == 1);
        REQUIRE(c->spanwise == 2);
        REQUIRE(c->wind[1].hi == -8);
        REQUIRE(c->transport[1] == -8);
        REQUIRE(c->core_radius.hi == 0.01);
        REQUIRE(c->core_radius.lo < 0);
        REQUIRE(c->density == 1.25);
        REQUIRE_FALSE(plate->conditions({3, 5, 1, 7, 11}, 0));
        REQUIRE_FALSE(plate->conditions({3, 5, 8, 7, 11}, 1));
    }
}
TEST_CASE("Signed one-degree inflow is independent of the prescribed transport", "[CS-02]") {
    auto positive = load("plus"), negative = load("minus");
    REQUIRE(positive);
    REQUIRE(negative);
    auto a = positive->conditions({1, 2, 1, 3, 4}, 1), b = negative->conditions({1, 2, 1, 3, 4}, 1);
    REQUIRE(a);
    REQUIRE(b);
    REQUIRE(a->wind[2].hi == 0.1396192514982681);
    REQUIRE(a->wind[2].lo != 0.);
    REQUIRE(a->wind[2].hi == -b->wind[2].hi);
    REQUIRE(a->wind[2].lo == -b->wind[2].lo);
    REQUIRE(a->transport == b->transport);
    REQUIRE(a->transport[2] == 0);
}
TEST_CASE("Refuse mismatched physical assumptions and uncertified projections", "[CS-02]") {
    for (auto label :
         {"tip", "partial", "moving", "prestrain", "map", "grid", "free", "unsteady"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::Unsupported);
    }
    for (auto label : {"poisson", "core", "repeated", "missing", "coverage"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::InvalidInput);
    }
    for (auto label : {"density", "core-tolerance"}) {
        CAPTURE(label);
        auto r = load(label);
        REQUIRE_FALSE(r);
        REQUIRE(r.error().code == Code::PrecisionUnresolved);
    }
}
TEST_CASE("A stale SI request and stopped attempts cannot replace the parent", "[CS-03]") {
    auto parent = scan(file("zero.json"));
    auto request = read(file("zero.si"), Envelope::SiRequirements);
    auto stale = read(file("plus.si"), Envelope::SiRequirements);
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    REQUIRE_FALSE(read_static_plate(parent, stale, cap, budget, {}, issue));
    REQUIRE(issue->requirements);
    std::stop_source stop;
    stop.request_stop();
    auto cancel = read_static_plate(parent, request, cap, budget, stop.get_token(), issue);
    REQUIRE_FALSE(cancel);
    REQUIRE(cancel.error().code == Code::Cancelled);
    auto tiny = cap;
    tiny.actions = 2;
    auto shortfall = read_static_plate(parent, request, tiny, budget, {}, issue);
    REQUIRE_FALSE(shortfall);
    REQUIRE(shortfall.error().code == Code::ResourceExceeded);
    REQUIRE(read_static_plate(parent, request, cap, budget, {}, issue));
    REQUIRE_FALSE(issue);
}
#endif
} // namespace
