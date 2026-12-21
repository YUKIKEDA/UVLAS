#include "coupled/static_newton.hpp"
#include "io/prepare_static_plate.hpp"

#include <catch2/catch_test_macros.hpp>

#include <bit>
#include <cmath>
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
namespace pg = uvlas::structure;
namespace j1 = uvlas::coupled::j1;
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
PreparedStaticPlate prepare(std::string name) {
    auto input = load(name);
    REQUIRE(input);
    auto result = prepare_static_plate(std::move(*input), prep);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
j1::Limits wing_settings() {
    const Rational width = Rational(1) / (boost::multiprecision::cpp_int(1) << 80);
    const j1::Limits wing_limits{{trace, trace},
                                 {500000000, 8192},
                                 200000000,
                                 10000000,
                                 {width, width, width, width},
                                 {1000000, 1000000},
                                 {{128ULL << 20, 16ULL << 20, 2000, 10000000, 2000000, 40000000},
                                  uvlas::aero::detail::Admission::Estimate,
                                  1e-9,
                                  20.,
                                  1e-6}};
    return wing_limits;
}
auto evaluate(const PreparedStaticPlate& plate) {
    const auto wing_limits = wing_settings();
    auto conditions =
        plate.input().conditions({3, 4, plate.input().data().shell, 5, 6}, Rational(1, 2));
    REQUIRE(conditions);
    auto result = j1::evaluate(plate.trial(), plate.seed(), *conditions, wing_limits);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
TEST_CASE("Physical Case IDs and a reversed root survive chart preparation and owner movement",
          "[J1-D02][SH-D06]") {
    auto owner = prepare("shifted");
    auto plate = std::move(owner);
    auto trial = plate.trial();
    REQUIRE(trial.patch.physical == 81);
    REQUIRE(trial.material.young == 12000000);
    REQUIRE(trial.material.poisson == 0);
    const auto& original = trial.chart.equations().data();
    REQUIRE_FALSE(original.original.empty());
    bool first = false, last = false;
    for (const auto& eq : original.original) {
        REQUIRE(eq.physical == 92);
        REQUIRE(eq.left == 81);
        REQUIRE_FALSE(eq.right);
        auto& piece = eq.piece;
        first |= piece.material.begin == 0;
        last |= piece.material.end == 1;
        REQUIRE(piece.left.lower[0] == Rational(-1, 16));
        REQUIRE(piece.left.upper[1] == Rational(1, 16));
    }
    REQUIRE(first);
    REQUIRE(last);
    // Unit-density volume and first moments of the physical box.
    Rational volume{};
    pg::PgTriple moments{};
    REQUIRE(plate.translation().size() == plate.reference().size());
    for (std::size_t i = 0; i < plate.reference().size(); ++i) {
        const auto& w = plate.translation()[i];
        volume += w * w;
        for (unsigned k = 0; k < 3; ++k)
            moments[k] += w * plate.reference()[i][k];
    }
    // The geometric Gram uses J/L_ref^3. Restore physical units for
    // this 2 m reference length before comparing with the box.
    volume *= 8;
    for (auto& component : moments)
        component *= 8;
    const Rational exact(3, 8), tolerance(1, boost::multiprecision::cpp_int(1) << 67);
    REQUIRE(abs(volume - exact) < tolerance);
    REQUIRE(abs(moments[0] - exact * Rational(15, 4)) < tolerance);
    REQUIRE(abs(moments[1] + 2 * exact) < tolerance);
    REQUIRE(abs(moments[2] - 2 * exact) < tolerance);
    auto result = evaluate(plate);
    REQUIRE(result.structure_action.position == plate.reference());
    REQUIRE(result.structure_action.energy == 0);
    for (auto& row : result.dual.free_force)
        REQUIRE(row == pg::PgTriple{});
    // At zero incidence the leading quarter, TE and wake vertices are
    // exact dyadics. Compare world positions without using a PG evaluator.
    auto points = result.wing.mapping->topology().input().points;
    REQUIRE(points.size() == 9);
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            auto& xyz = points[3 * i + j].current;
            REQUIRE(xyz[0].hi == 3. + 0.75 * j);
            REQUIRE(xyz[1].hi == (i == 0 ? -1.5 : i == 1 ? -3. : -7.));
            REQUIRE(xyz[2].hi == 2.);
            for (auto axis : xyz)
                REQUIRE(axis.lo == 0.);
        }
}
TEST_CASE("Case incidence changes the reference trial force without changing its structural chart",
          "[J1-D02][J1-D04]") {
    auto plus = prepare("plus"), minus = prepare("minus");
    REQUIRE(plus.seed().id == minus.seed().id);
    REQUIRE(plus.input().data().source.digest != minus.input().data().source.digest);
    auto a = evaluate(plus), b = evaluate(minus);
    REQUIRE(a.structure_action.energy == 0);
    auto lift = [](const auto& wing) {
        const auto& f = wing.force[2];
        return std::ldexp(f.center.hi + f.center.lo, f.exponent);
    };
    REQUIRE(lift(a.wing) > 0);
    REQUIRE(std::abs(lift(a.wing) + lift(b.wing)) < 1e-10);
}
TEST_CASE("Stopped or exhausted PG preparation leaves the same authenticated Case reusable",
          "[N4-08]") {
    auto source = load("zero");
    REQUIRE(source);
    auto hash = source->data().source.digest;
    std::stop_source stop;
    stop.request_stop();
    auto stopped = prepare_static_plate(std::move(*source), prep, stop.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    for (unsigned stage = 0; stage < 9; ++stage) {
        CAPTURE(stage);
        auto small = prep;
        switch (stage) {
        case 0:
            small.dictionary.payload_bytes = 1;
            break;
        case 1:
            small.partition.records = 1;
            break;
        case 2:
            small.integration.actions = 1;
            break;
        case 3:
            small.conditioning.actions = 1;
            break;
        case 4:
            small.adapter_actions = 1;
            break;
        case 5:
            small.trace.bytes = 1;
            break;
        case 6:
            small.chart.sources = 0;
            break;
        case 7:
            small.adapter_bytes = 2 * sizeof(pg::PgTraceSegment);
            break;
        case 8:
            small.rank.actions = 1;
            break;
        }
        auto denied = prepare_static_plate(std::move(*source), small);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
        REQUIRE(source->data().source.digest == hash);
        REQUIRE(source->data().quantities.size() == 290);
    }
    auto retry = prepare_static_plate(std::move(*source), prep);
    REQUIRE(retry);
    REQUIRE(retry->input().data().source.digest == hash);
}

TEST_CASE("Static Case and SI fields drive the full constrained equilibrium", "[CS-02][J1-D04]") {
    namespace ad = uvlas::aero::detail;
    const j1::NewtonLimits options{
        {wing_settings(),
         {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
         20,
         1e-12},
        {64ULL << 20},
        trace,
        {36, 9},
        {37, 10},
        trace,
        10,
        1,
        1e-10,
        1e-11,
        1e-10};
    double up = 0, dz = 0;
    for (int sign : {0, 1, -1}) {
        CAPTURE(sign);
        auto plate = prepare(sign == 0 ? "zero" : sign > 0 ? "plus" : "minus");
        auto flow =
            plate.input().conditions({3, 4, plate.input().data().shell, 5, 6}, Rational(1, 2));
        REQUIRE(flow);
        auto result = j1::solve(plate.trial(), plate.seed(), *flow, options);
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        const auto& wing = result->solution.wing;
        const auto& f = wing.force[2];
        const auto lift = std::ldexp(f.center.hi + f.center.lo, f.exponent);
        const auto tip = wing.mapping->topology().input().points[5].current[2].hi;
        const auto& last = result->history.back();
        CAPTURE(lift, tip, last.force, last.change, last.observation);
        REQUIRE(last.force <= 1e-9);
        REQUIRE(last.change <= 1e-11);
        REQUIRE(last.observation <= 1e-10);
        if (!sign) {
            REQUIRE(std::abs(lift) < 1e-10);
            REQUIRE(std::abs(tip) < 1e-11);
        } else {
            REQUIRE(lift * sign > 0);
            REQUIRE(tip * sign > 0);
            if (sign == 1) {
                up = lift;
                dz = tip;
            } else {
                REQUIRE(std::abs(up + lift) < 1e-9);
                REQUIRE(std::abs(dz + tip) < 1e-11);
            }
        }
    }
}
#endif
} // namespace
