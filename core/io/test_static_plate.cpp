#include "aero/scatter_replay.hpp"
#include "app/catalog.hpp"
#include "app/flutter.hpp"
#include "app/flutter_archive.hpp"
#include "app/static_output.hpp"
#include "coupled/advance_j1.hpp"
#include "coupled/history_comparison.hpp"
#include "coupled/static_rank.hpp"
#include "coupled/test_original_columns.hpp"
#include "io/branch_corrector.hpp"
#include "io/branch_plane.hpp"
#include "io/case_history.hpp"
#include "io/checkpoint_directory.hpp"
#include "io/critical_chunk.hpp"
#include "io/flutter_accuracy_detail.hpp"
#include "io/flutter_arnoldi.hpp"
#include "io/flutter_directory.hpp"
#include "io/flutter_extraction.hpp"
#include "io/flutter_loads.hpp"
#include "io/flutter_mode.hpp"
#include "io/flutter_mode_chunk.hpp"
#include "io/flutter_normal.hpp"
#include "io/flutter_queue_chunk.hpp"
#include "io/flutter_refinement.hpp"
#include "io/flutter_scan_chunk.hpp"
#include "io/flutter_search.hpp"
#include "io/flutter_track.hpp"
#include "io/prepare_static_plate.hpp"
#include "io/prescribed_checkpoint.hpp"
#include "io/static_execution.hpp"
#include "io/static_numerics.hpp"
#include "io/static_observations.hpp"
#include "io/test_anchor_process.hpp"
#include "io/test_case_speeds.hpp"
#include "io/transport_policy.hpp"
#include "structure/pg_history_detail.hpp"

#include <boost/hash2/sha2.hpp>
#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>

#include <algorithm>
#include <bit>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <sstream>
#include <string>

namespace {
using namespace uvlas::io;
using uvlas::numeric::Code;

TEST_CASE("Clamped plate input owns the quantity evidence", "[CS-03]") {
    STATIC_REQUIRE(!std::is_copy_constructible_v<StaticPlate>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<StaticPlate>);
    STATIC_REQUIRE(!std::is_aggregate_v<PrescribedInput>);
    STATIC_REQUIRE(!std::is_copy_constructible_v<PrescribedInput>);
    STATIC_REQUIRE(std::is_nothrow_move_constructible_v<PrescribedInput>);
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
TEST_CASE("Free Case retains an explicit transport policy", "[J1-D04][FD-06]") {
    const auto free = load("free");
    REQUIRE(free);
    REQUIRE(free->data().free_transport);
    REQUIRE(free->data().wind == free->data().transport);
}
TEST_CASE("Refuse mismatched physical assumptions and uncertified projections", "[CS-02]") {
    for (auto label : {"tip", "partial", "moving", "prestrain", "map", "grid", "unsteady"}) {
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
constexpr ObservationLimits obs_limits{trace, {500000000, 8192}, {32768, 100000},
                                       32,    200000000,         10000000};
StaticSolutionView view(const PreparedStaticPlate& plate, const j1::Candidate& state) {
    return {state.key,      plate.seed(),        state.structure_action.position,
            state.residual, state.applied_width, state.wing};
}
TEST_CASE("Static Case observation order, moments, and constrained work are physical",
          "[CS-02][J1-D04]") {
    auto catalog = scan(file("observe.json"));
    auto plate = prepare("observe");
    auto state = evaluate(plate);
    auto flow = plate.input().conditions(state.key, Rational(1, 2)).value();
    auto sample = observe_static_plate(catalog, plate, flow, view(plate, state), obs_limits);
    if (!sample)
        FAIL(sample.error().operation.data() << " code " << static_cast<int>(sample.error().code));
    auto& rows = sample->rows;
    REQUIRE(rows.size() == 7);
    REQUIRE(rows[0].id == 6);
    REQUIRE(rows[0].quantity == StaticQuantity::Reaction);
    REQUIRE(rows[4].id == 1);
    REQUIRE(rows[4].components[0].center == 1);
    REQUIRE(rows[4].components[1].center == 0);
    REQUIRE(rows[4].components[2].center == 0);
    REQUIRE(rows[6].depth_side == DepthSide::Upper);
    REQUIRE(rows[6].components[2].center == Rational(1, 16));
    REQUIRE(rows[3].components[2].center > 0);
    const auto& equations = plate.trial().chart.equations();
    auto support = equations.transpose({equations.data().id, state.dual.lambda}, trace);
    REQUIRE(support);
    auto center = [](const auto& x) { return std::ldexp(x.center.hi + x.center.lo, x.exponent); };
    pg::PgTriple origin{1, 2, 3};
    for (unsigned k = 0; k < 3; ++k) {
        REQUIRE(rows[2].components[k].center == 0);
        auto a = (k + 1) % 3, b = (k + 2) % 3;
        auto& force = rows[3].components[k];
        REQUIRE(force.center == 40 * rows[1].components[k].center);
        REQUIRE(force.radius == 40 * rows[1].components[k].radius);
        REQUIRE(std::abs(force.center.convert_to<double>() - center(state.wing.force[k])) < 1e-12);
        auto shift = center(state.wing.moment[k]) - (a + 1) * center(state.wing.force[b]) +
                     (b + 1) * center(state.wing.force[a]);
        REQUIRE(std::abs(rows[5].components[k].center.convert_to<double>() - shift) < 1e-12);
        Rational reaction{}, moment{};
        for (std::size_t i = 0; i < support->size(); ++i) {
            const auto& t = plate.translation()[i];
            const auto& x = state.structure_action.position[i];
            const auto& f = (*support)[i];
            reaction += t * f[k];
            moment += (x[a] - t * origin[a]) * f[b] - (x[b] - t * origin[b]) * f[a];
        }
        REQUIRE(rows[0].components[k].center == reaction);
        REQUIRE(rows[0].components[3 + k].center == moment);
    }
    REQUIRE(rows[0].components[2].radius > 0);
    auto failed = [&](auto& parent, const auto& expected, StaticSolutionView input,
                      ObservationLimits budget, Code error, std::stop_token stop = {}) {
        auto result = observe_static_plate(parent, plate, expected, input, budget, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == error);
    };
    auto other = scan(file("zero.json"));
    failed(other, flow, view(plate, state), obs_limits, Code::StaleGeneration);
    auto stale = flow;
    stale.step *= 2;
    failed(catalog, stale, view(plate, state), obs_limits, Code::StaleGeneration);
    stale = flow;
    ++stale.key.trial;
    failed(catalog, stale, view(plate, state), obs_limits, Code::StaleGeneration);
    auto bad = state.structure_action.position;
    bad.back()[2] += 1;
    auto mixed = view(plate, state);
    mixed.position = bad;
    failed(catalog, flow, mixed, obs_limits, Code::StaleGeneration);
    auto small = obs_limits;
    small.rows = 6;
    failed(catalog, flow, view(plate, state), small, Code::ResourceExceeded);
    std::stop_source stopped;
    stopped.request_stop();
    failed(catalog, flow, view(plate, state), obs_limits, Code::Cancelled, stopped.get_token());
    REQUIRE(observe_static_plate(catalog, plate, flow, view(plate, state), obs_limits));
}
TEST_CASE("Static packets leave zero pressure unavailable and reject unsupported requests",
          "[CS-02]") {
    for (auto label : {"observe-still", "observe-duplicate", "observe-window", "observe-side",
                       "observe-basis"}) {
        CAPTURE(label);
        auto plate = prepare(label);
        auto solution = evaluate(plate);
        auto flow = plate.input().conditions(solution.key, Rational(1, 2)).value();
        auto packet = observe_static_plate(scan(file(std::string(label) + ".json")), plate, flow,
                                           view(plate, solution), obs_limits);
        if (Text(label) == "observe-still") {
            REQUIRE(packet);
            REQUIRE(packet->rows[1].status == ValueStatus::ZeroDynamicPressure);
            REQUIRE(packet->rows[1].components.empty());
            REQUIRE(packet->rows[3].components[2].center > 0);
        } else {
            REQUIRE_FALSE(packet);
            REQUIRE(packet.error().code ==
                    (Text(label) == "observe-basis" ? Code::Unsupported : Code::InvalidInput));
        }
    }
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

StaticInput prepared_case(const std::string& label) {
    const auto source = file(label + ".json"), side = file(label + ".si");
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    auto result =
        prepare_static_input(std::as_bytes(std::span{source}), std::as_bytes(std::span{side}),
                             {{13}, {14}, docs, docs, limits, cap, prep, 500000000});
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
StaticRunLimits run_limits() {
    namespace ad = uvlas::aero::detail;
    auto settings = wing_settings();
    settings.plate.determinant_splits = 20;
    return {{{settings,
              {{ad::P1Precision::TwoWord, 1e-24, 1e-24}, 1e-20, 1e-20, 1e-20, 1e-20, 1e-20},
              20,
              1e-12},
             {64ULL << 20},
             trace,
             {},
             {},
             trace,
             1,
             1,
             1e-12,
             1e-12,
             1e-12},
            obs_limits,
            {}};
}
TEST_CASE(
    "Static execution discards failed observations and checks the clock before any solver work",
    "[IO4-05][IO4-06][J1-D04]") {
    const auto input = prepared_case("solve-zero");
    const uvlas::coupled::transfer::Key key{3, 4, input.plate().input().data().shell, 5, 6};
    const auto cfg = run_limits();
    const auto run = [&](const StaticRunLimits& opts) {
        return run_static_plate(input, key, Rational(1, 2), opts);
    };
    auto stale = key;
    ++stale.patch;
    const auto foreign = run_static_plate(input, stale, Rational(1, 2), cfg);
    REQUIRE_FALSE(foreign);
    REQUIRE(foreign.error().code == Code::StaleGeneration);
    REQUIRE_FALSE(run_static_plate(input, key, 0, cfg));
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = run_static_plate(input, key, 1, cfg, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto timed = cfg;
    timed.host_nanoseconds = 1;
    const auto late = run(timed);
    REQUIRE_FALSE(late);
    REQUIRE(late.error().code == Code::ResourceExceeded);
    REQUIRE(late.error().resource->kind == uvlas::numeric::ResourceKind::Nanoseconds);
    auto small = cfg;
    small.observations.rows = 6;
    const auto failed = run(small);
    REQUIRE_FALSE(failed);
    REQUIRE(failed.error().code == Code::ResourceExceeded);
    const auto retried = run(cfg);
    REQUIRE(retried);
    REQUIRE(retried->observations.rows.size() == 7);
    REQUIRE(retried->execution.spent.iterations == 0);
    REQUIRE(retried->observations.source.digest == input.numerics().source.digest);
    REQUIRE(retried->observations.requirements.digest == input.numerics().requirements.digest);
}
TEST_CASE("Static Case and SI fields drive the full constrained equilibrium", "[CS-02][J1-D04]") {
    namespace ad = uvlas::aero::detail;
    double up = 0, dz = 0;
    const auto cfg = run_limits();
    const auto& options = cfg.solver;
    const auto& settings = options.tangent.value;
    for (int sign : {0, 1, -1}) {
        CAPTURE(sign);
        const std::string label = sign == 0  ? "solve-zero"
                                  : sign > 0 ? "solve-plus"
                                             : "solve-minus";
        auto result = [&] {
            auto input = prepared_case(label);
            return run_static_plate(input, {3, 4, input.plate().input().data().shell, 5, 6},
                                    Rational(1, 2), cfg);
        }();
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        REQUIRE(result->age_step == Rational(1, 2));
        REQUIRE(result->execution.spent.iterations + 1 == result->branch().history.size());
        REQUIRE(result->execution.spent.nanoseconds > 0);
        REQUIRE(result->execution.limit.nanoseconds == 3600000000000ULL);
        const auto& state = result->branch().solution;
        const auto& wing = state.wing;
        // Compare the enclosed P1 load with the independent contour
        // integration on the converged geometry, before support reduction.
        std::vector<ad::Station> stations;
        for (const auto& row : wing.rows)
            stations.push_back(row.station);
        auto contour = ad::solve_wing({wing.geometry,
                                       wing.mapping,
                                       stations,
                                       {},
                                       wing.wind,
                                       wing.origin,
                                       wing.radius,
                                       wing.density},
                                      settings.wing);
        REQUIRE(contour);
        const auto overlaps = [](const auto& left, const auto& right) {
            const auto factor = [](int e) {
                const auto power = boost::multiprecision::cpp_int(1)
                                   << static_cast<unsigned>(std::abs(e));
                return e < 0 ? Rational(1, power) : Rational(power);
            };
            const auto a = factor(left.exponent), b = factor(right.exponent);
            const Rational difference = a * (Rational(left.center.hi) + left.center.lo) -
                                        b * (Rational(right.center.hi) + right.center.lo);
            return abs(difference) <= a * left.radius + b * right.radius;
        };
        for (unsigned k = 0; k < 3; ++k) {
            REQUIRE(overlaps(wing.force[k], contour->force[k]));
            REQUIRE(overlaps(wing.moment[k], contour->moment[k]));
        }
        REQUIRE(wing.generalized.size() == contour->generalized.size());
        for (std::size_t i = 0; i < wing.generalized.size(); ++i)
            REQUIRE(overlaps(wing.generalized[i].force, contour->generalized[i].force));
        const auto& rows = result->observations.rows;
        REQUIRE(rows.size() == 7);
        for (unsigned k = 0; k < 3; ++k) {
            const Rational total = rows[0].components[k].center + rows[3].components[k].center;
            const Rational moment = rows[0].components[k + 3].center + rows[5].components[k].center;
            CAPTURE(k, total, moment);
            REQUIRE(abs(total) < Rational(1, 100000000));
            REQUIRE(abs(moment) < Rational(1, 100000000));
            REQUIRE(rows[3].components[k].center == 40 * rows[1].components[k].center);
        }
        const auto& f = wing.force[2];
        const auto lift = std::ldexp(f.center.hi + f.center.lo, f.exponent);
        const auto tip = wing.mapping->topology().input().points[5].current[2].hi;
        REQUIRE(std::abs(rows[2].components[2].center.convert_to<double>() - tip) < 1e-11);
        const auto& last = result->branch().history.back();
        CAPTURE(lift, tip, last.force, last.change, last.observation);
        REQUIRE(last.force <= options.force_relative * options.force_scale);
        REQUIRE(last.change <= options.correction_relative);
        REQUIRE(last.observation <= options.observation_relative);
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
auto prescribed_case(const std::string& label) {
    const auto source = file(label + ".json"), side = file(label + ".si");
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    return prepare_prescribed_input(std::as_bytes(std::span{source}),
                                    std::as_bytes(std::span{side}),
                                    {{13}, {14}, docs, docs, limits, cap, prep, 500000000});
}
TEST_CASE("Prescribed transient input checks time partition and branch before the solve",
          "[CS-02][J1-D03][IO4-01]") {
    REQUIRE_FALSE(prescribed_case("solve-plus"));
    REQUIRE_FALSE(prescribed_case("solve-start-partial"));
    REQUIRE_FALSE(prescribed_case("solve-start-branch"));
    auto source = prescribed_case("solve-start");
    if (!source)
        FAIL(source.error().operation.data() << " code " << static_cast<int>(source.error().code));
    REQUIRE(source->interval().step == Rational(1, 4));
    REQUIRE(source->interval().end == 1);
    REQUIRE(source->perturbation().fields.size() == 1);
    REQUIRE_FALSE(source->interval().physical);
    const auto physical = prescribed_case("solve-start-physical");
    if (!physical)
        FAIL(physical.error().operation.data()
             << " code " << static_cast<int>(physical.error().code));
    REQUIRE(physical->interval().physical);
    const auto& changes = physical->perturbation();
    REQUIRE(changes.points.size() == 2);
    REQUIRE(changes.points[0].value[2] == Rational(1, 100));
    REQUIRE(changes.points[1].value[2] == Rational(1, 50));
    REQUIRE(changes.fields.size() == 1);
    const auto& field = changes.fields[0].field;
    REQUIRE(field.displacement != source->perturbation().fields[0].field.displacement);
    REQUIRE(field.velocity.size() == field.displacement.size());
    for (std::size_t i = 0; i < field.velocity.size(); ++i)
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(field.velocity[i][k] == 2 * field.displacement[i][k]);
}
j1::InitialLimits prescribed_limits(const StaticRunLimits& cfg) {
    const auto& steady = cfg.solver.tangent.value;
    auto exact = trace;
    exact.integer_bits = 131072;
    const Rational radius(1, 10000000000LL);
    const j1::InitialLimits initial{
        {{exact, exact, 20},
         {steady.reference, steady.bytes, steady.actions, steady.conversion, steady.contact},
         {{100, steady.contact, cfg.solver.tangent.induction, 1e-18, 1e-18, 1e-18, 1e-12, 1e-12},
          32,
          10000,
          1e-12,
          1.,
          1e-15},
         1.,
         {radius, radius},
         {radius, radius}},
        {4096, 1024},
        {1, 1, 1, 1, 1, 1},
        exact};
    return initial;
}
constexpr FlutterAdmission admission{{16384, 100000}, 1000000, 64ULL << 20, {}};
auto flutter_point(const std::string& label, std::uint64_t branch = 1, const Rational& speed = 8,
                   FlutterProgress progress = {}) {
    const auto directory = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto& host = uvlas::app::acquisition;
    const StaticFileLimits policy{
        {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
        host.manifest,
        host.manifest,
        host.manifest,
        256 * 1024};
    const auto checked = uvlas::app::load_case(directory / (label + ".json"));
    REQUIRE(checked);
    return prepare_flutter_point(*checked, directory / (label + ".si"), policy, branch, speed, {},
                                 progress);
}
TEST_CASE("Flutter points share the restored deadline and cumulative iterations",
          "[IO4-06][J1-D08]") {
    namespace num = uvlas::numeric;
    using Budget = num::ExecutionBudget;
    constexpr std::uint64_t second = 1000000000;
    const auto origin = Budget::Clock::now() - std::chrono::seconds(1);
    const num::ExecutionRecord prior{{600 * second, 100}, {200 * second, 13}};
    for (const auto host : {300 * second, 500 * second}) {
        const auto resumed = Budget::start(origin, {700 * second, 90}, prior, host);
        REQUIRE(resumed);
        FlutterProgress progress(*resumed);
        const auto deadline = std::min(host, 400 * second);
        for (unsigned speed : {6U, 7U, 8U}) {
            auto input = flutter_point("solve-flutter-extract", 1, speed, progress);
            REQUIRE(input);
            REQUIRE(input->validated_at() == origin);
            REQUIRE(input->numerics().execution.nanoseconds == deadline);
            REQUIRE(input->numerics().execution.iterations == 77 - 5 * (speed - 6));
            progress.iterations += 5;
        }
        auto budget = progress.checkpoint_budget();
        REQUIRE(budget);
        const auto end = origin + std::chrono::nanoseconds(deadline);
        auto last = budget->inspect({}, end - std::chrono::nanoseconds(1));
        REQUIRE(last);
        REQUIRE(last->limit.nanoseconds == 600 * second);
        REQUIRE(last->limit.iterations == 90);
        REQUIRE(last->spent.iterations == 28);
        REQUIRE(last->spent.nanoseconds == 200 * second + deadline - 1);
        REQUIRE_FALSE(budget->inspect({}, end));
        progress.iterations = 91;
        REQUIRE_FALSE(flutter_point("solve-flutter-extract", 1, 8, progress));
        REQUIRE_FALSE(progress.checkpoint_budget());
        progress.iterations = 0;
        REQUIRE_FALSE(progress.checkpoint_budget());
    }
}
TEST_CASE("Flutter failure publishes exact trial speeds and the limiting residual",
          "[CS-02][IO4-01][J1-D08][N4-08]") {
    namespace fs = std::filesystem;
    namespace app = uvlas::app;
    namespace num = uvlas::numeric;
    const auto root = fs::temp_directory_path() /
                      ("uvlas-flutter-status-" +
                       std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    REQUIRE(fs::create_directory(root));
    struct Cleanup {
        const fs::path& root;
        ~Cleanup() {
            std::error_code error;
            fs::remove_all(root, error);
        }
    } cleanup{root};
    const auto path = root / "case.json";
    REQUIRE(fs::copy_file(fs::path(UVLAS_PLATE_INPUTS) / "solve-flutter-extract.json", path));
    const auto input = app::load_case(path);
    REQUIRE(input);
    app::FlutterStatus state;
    state.requirements = SourceDigest{};
    state.accepted = FlutterTrial{{}, {}, Rational(1, 4), 1, 3, 0, {}, 6};
    state.pending = FlutterTrial{{}, {}, Rational(1, 4), 1, 5, 3, 6, Rational(19, 3)};
    const std::array states{
        FlutterState::Pending,    FlutterState::ReachedUpper,    FlutterState::NoIncrement,
        FlutterState::PointLimit, FlutterState::RetryLimit,      FlutterState::NeedsArclength,
        FlutterState::LimitPoint, FlutterState::AmbiguousBranch, FlutterState::Rejected};
    for (const auto value : states)
        state.unresolved.push_back({state.unresolved.size() + 1,
                                    {6, 8},
                                    3,
                                    value == FlutterState::ReachedUpper ? 8 : 6,
                                    value});
    state.residual = app::FlutterStatus::Rejection{2, {902, 0.25, 0.125, 0.375, 0.0625}};
    auto publish = [&]() {
        return app::publish_static(
            input->input(), "results", nullptr, 0, nullptr,
            std::unexpected(num::Failure(Code::PrecisionUnresolved, "eigenpair.check")), {},
            &state);
    };
    auto result = publish();
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == Code::PrecisionUnresolved);
    auto read = [&]() {
        std::ifstream file(root / "results/status.json");
        REQUIRE(file);
        return std::string(std::istreambuf_iterator<char>(file), {});
    };
    const auto raw = read();
    REQUIRE(raw.contains("\"last_accepted\":3,"));
    std::size_t pos = 0;
    for (const auto name :
         {"pending", "reached_upper", "no_increment", "point_limit", "retry_limit",
          "needs_arclength", "limit_point", "ambiguous_branch", "rejected"}) {
        pos = raw.find(std::string(R"("continuation":")") + name + '"', pos);
        REQUIRE(pos != std::string::npos);
        ++pos;
    }
    REQUIRE(
        raw.contains(R"("accepted_trial":{"branch":1,"attempt":3,"parent":0,"speed_m_s":"6"})"));
    REQUIRE(
        raw.contains(R"("pending_trial":{"branch":1,"attempt":5,"parent":3,"speed_m_s":"19/3"})"));
    REQUIRE(raw.contains(
        R"("residual":{"candidate":2,"row":902,"center":0.25,"radius":0.125,"upper":0.375,"budget":0.0625})"));
    REQUIRE_FALSE(fs::exists(root / "results/observations.csv"));
    state.residual.reset();
    auto duplicate = publish();
    REQUIRE_FALSE(duplicate);
    REQUIRE(std::string_view(duplicate.error().operation.data()) == "run.output");
    REQUIRE(read() == raw);
    REQUIRE(std::distance(fs::directory_iterator(root), fs::directory_iterator{}) == 2);
}
TEST_CASE("Flutter visits predicted and corrected points in speed and coverage order",
          "[CS-02][IO4-01][J1-D04][J1-D07][J1-D08]") {
    namespace app = uvlas::app;
    using namespace uvlas::numeric;
    struct Check final : app::FlutterVisitor {
        std::size_t seen{};
        std::uint64_t remaining = 1000;
        ExecutionBudget::Clock::time_point origin;
        bool fail{}, interrupt{};
        std::optional<CheckpointChunk> schedule;
        std::vector<CaseHistory::Parent> parents;
        std::vector<FlutterTrial> keys;
        std::optional<ExecutionBudget> budget;
        Result<void> accepted(const FlutterQueue& queue,
                              std::span<const CaseHistory::Parent> anchors,
                              const FlutterProgress& progress,
                              const std::stop_token& stop) noexcept override try {
            if (!interrupt || seen != 3)
                return {};
            auto q = flutter_queue_chunk(queue, trace, 1 << 20, stop);
            if (!q)
                return std::unexpected(q.error());
            auto b = progress.checkpoint_budget(stop);
            if (!b)
                return std::unexpected(b.error());
            schedule = std::move(*q);
            budget = std::move(*b);
            parents.assign(anchors.begin(), anchors.end());
            for (const auto& item : queue.journal())
                keys.push_back(item.trial);
            return std::unexpected(Failure(Code::Cancelled, "test.boundary"));
        } catch (...) {
            return std::unexpected(Failure(Code::ResourceExceeded, "test.snapshot"));
        }
        Result<void> visit(const FlutterSearch& search, const FlutterBranch& branch,
                           const FlutterInterval& interval, const FlutterTrial& trial,
                           CaseHistory::Owner owner,
                           const std::stop_token& stop) noexcept override {
            const auto& speed = trial.speed;
            if (fail)
                return std::unexpected(Failure(Code::RankUnresolved, "test.visit"));
            const auto& input = owner->input();
            const auto& data = input.plate().input().data();
            const auto record = owner->execution(stop);
            if (!seen)
                origin = input.validated_at();
            if (seen >= 5 || search.intervals.size() != 3 || search.intervals[0].lower != 8 ||
                branch.id != 2 - seen % 2 || branch.id != data.branch || !branch.sweep ||
                branch.sweep->maximum_points != 5 || speed != (6 + seen / 2) ||
                interval.lower > speed || interval.upper < speed ||
                owner->anchor()->speed() != speed ||
                owner->anchor()->equilibrium().branch.conditions.key.generation != seen + 1 ||
                data.speed != speed || data.wind[1] != -speed || owner->order() != 908 || !record ||
                record->limit.iterations != remaining || input.validated_at() != origin)
                return std::unexpected(Failure(Code::InvalidInput, "test.order"));
            const auto& tangent = owner->anchor()->tangent();
            if (bool(tangent) != (seen >= 2) ||
                (tangent &&
                 (tangent->speed != 1 || tangent->high.size() != 234 ||
                  tangent->low.size() != 234 || bool(tangent->previous_product) != (seen == 4))) ||
                (seen == 4 && *tangent->previous_product <= 0))
                return std::unexpected(Failure(Code::InvalidInput, "test.orientation"));
            remaining -= record->spent.iterations;
            ++seen;
            return {};
        }
    } visitor;
    app::FlutterStatus journal;
    auto run = [&](std::string name, const std::stop_token& stop = {},
                   const app::FlutterRestart* restart = nullptr) {
        const auto directory = std::filesystem::path(UVLAS_PLATE_INPUTS);
        const auto label = "solve-flutter-visit" + name + "-free-zero";
        auto checked = app::load_case(directory / (label + ".json"));
        REQUIRE(checked);
        return app::visit_flutter(*checked, directory / (label + ".si"), visitor, stop, &journal,
                                  restart);
    };
    SECTION("limits apply before a partial visit") {
        for (auto suffix : {"-global", "-local"}) {
            const auto failed = run(suffix);
            REQUIRE_FALSE(failed);
            REQUIRE(failed.error().code == Code::ResourceExceeded);
        }
        std::stop_source cancel;
        cancel.request_stop();
        const auto failed = run("", cancel.get_token());
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::Cancelled);
        REQUIRE(visitor.seen == 0);
        const auto directory = std::filesystem::path(UVLAS_PLATE_INPUTS);
        auto checked = app::load_case(directory / "solve-flutter-visit-global-free-zero.json");
        REQUIRE(checked);
        auto tracked =
            app::track_flutter(*checked, directory / "solve-flutter-visit-global-free-zero.si");
        REQUIRE_FALSE(tracked);
        REQUIRE(tracked.error().code == Code::ResourceExceeded);
        REQUIRE(std::string_view(tracked.error().operation.data()) == "flutter.maximum_points");
    }
    SECTION("first visitor failure survives") {
        visitor.fail = true;
        const auto failed = run("");
        REQUIRE_FALSE(failed);
        REQUIRE(failed.error().code == Code::RankUnresolved);
        REQUIRE(std::string_view(failed.error().operation.data()) == "test.visit");
        REQUIRE_FALSE(journal.accepted);
        REQUIRE(journal.pending);
        REQUIRE(journal.pending->attempt == 1);
    }
    SECTION("Resume after branch two reaches seven while branch one remains at six") {
        visitor.interrupt = true;
        auto paused = run("");
        REQUIRE_FALSE(paused);
        REQUIRE(paused.error().code == Code::Cancelled);
        REQUIRE(visitor.keys.size() == 3);
        REQUIRE(visitor.schedule);
        REQUIRE(visitor.budget);
        REQUIRE(visitor.parents.size() == 2);
        for (std::size_t i = 0; i < visitor.parents.size(); ++i) {
            REQUIRE(visitor.parents[i]);
            auto block = CaseHistory::save_anchor(*visitor.parents[i], trace, trace.bytes);
            REQUIRE(block);
            REQUIRE(block->name == "flutter_anchor_v1_" + std::to_string(2 - i));
            auto by_trial = CaseHistory::save_anchor(*visitor.parents[i], trace, trace.bytes, {},
                                                     CaseHistory::AnchorSlot::Trial);
            REQUIRE(by_trial);
            REQUIRE(by_trial->name == "flutter_point_v1_" + std::to_string(3 - i));
            REQUIRE(by_trial->bytes == block->bytes);
        }
        REQUIRE(journal.accepted);
        REQUIRE(journal.accepted->attempt == 3);
        REQUIRE_FALSE(journal.pending);
        visitor.interrupt = false;
        app::FlutterRestart state{*visitor.schedule, visitor.keys, visitor.parents, *visitor.budget,
                                  1 << 20};
        std::swap(visitor.parents[0], visitor.parents[1]);
        auto wrong = run("", {}, &state);
        REQUIRE_FALSE(wrong);
        REQUIRE(wrong.error().code == Code::StaleGeneration);
        REQUIRE(visitor.seen == 3);
        std::swap(visitor.parents[0], visitor.parents[1]);
        auto resumed = run("", {}, &state);
        REQUIRE_FALSE(resumed);
        CAPTURE(resumed.error().operation.data());
        REQUIRE(std::string_view(resumed.error().operation.data()) == "flutter.point_limit");
        REQUIRE(visitor.seen == 5);
        REQUIRE(journal.accepted);
        REQUIRE(journal.accepted->attempt == 5);
        REQUIRE_FALSE(journal.pending);
    }
    SECTION("two branches and three intervals including a shared endpoint") {
        const auto ok = run("");
        REQUIRE_FALSE(ok);
        CAPTURE(ok.error().operation.data(), visitor.seen);
        REQUIRE(ok.error().code == Code::ResourceExceeded);
        REQUIRE(std::string_view(ok.error().operation.data()) == "flutter.point_limit");
        REQUIRE(visitor.seen == 5);
        REQUIRE(journal.accepted);
        REQUIRE(journal.accepted->attempt == 5);
        REQUIRE(journal.accepted->speed == 8);
        REQUIRE_FALSE(journal.pending);
    }
}
TEST_CASE("Flutter visits the upper endpoint only after two corrections on the same branch",
          "[CS-02][J1-D04][J1-D08]") {
    struct Single final : uvlas::app::FlutterVisitor {
        std::size_t seen{};
        uvlas::numeric::Result<void> visit(const FlutterSearch&, const FlutterBranch& branch,
                                           const FlutterInterval& interval,
                                           const FlutterTrial& trial, CaseHistory::Owner point,
                                           const std::stop_token&) noexcept override {
            const auto& speed = trial.speed;
            const auto anchor = point->anchor();
            if (!anchor || branch.id != 1 || interval.lower != 6 || interval.upper != 8 ||
                speed != 6 + seen || anchor->speed() != speed ||
                bool(anchor->tangent()) != (seen > 0))
                return std::unexpected(
                    uvlas::numeric::Failure(Code::InvalidInput, "test.single_branch"));
            if (seen == 2) {
                const auto& dot = anchor->tangent()->previous_product;
                if (!dot || *dot <= 0)
                    return std::unexpected(
                        uvlas::numeric::Failure(Code::InvalidInput, "test.product"));
            }
            ++seen;
            return {};
        }
    } visitor;
    const auto directory = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto checked = uvlas::app::load_case(directory / "solve-flutter-scales-free-zero.json");
    REQUIRE(checked);
    uvlas::app::FlutterStatus status;
    auto ok = uvlas::app::visit_flutter(*checked, directory / "solve-flutter-scales-free-zero.si",
                                        visitor, {}, &status);
    if (!ok)
        FAIL(ok.error().operation.data()
             << " after " << visitor.seen << " visits, code " << static_cast<int>(ok.error().code));
    REQUIRE(visitor.seen == 3);
    REQUIRE(status.unresolved.size() == 1);
    const auto& range = status.unresolved.front();
    REQUIRE(range.state == FlutterState::ReachedUpper);
    REQUIRE(range.accepted == 8);
    REQUIRE(range.interval.lower == 6);
    REQUIRE(range.interval.upper == 8);
}
TEST_CASE("Flutter Arnoldi preserves exact requests and checks the prepared history order",
          "[CS-02][J1-D05][N4-07][N4-08]") {
    namespace num = uvlas::numeric;
    auto read_policy = [](const std::string& suffix, std::size_t n = 908,
                          FlutterAdmission resources = admission, std::stop_token stop = {}) {
        const auto point = flutter_point("solve-flutter-" + suffix);
        if (!point)
            FAIL(point.error().operation.data()
                 << " code " << static_cast<int>(point.error().code));
        return read_flutter_arnoldi(*point, n, resources, stop);
    };
    SECTION("uniform explicit seed and physical checks survive input destruction") {
        const auto policy = read_policy("free-plus");
        REQUIRE(policy);
        const num::EigenStamp stamp{1, 2, 3, 4, 5, 6, 7, 8};
        const auto request = policy->request(stamp);
        REQUIRE(request.stamp == stamp);
        REQUIRE(request.nev == 1);
        REQUIRE(request.ncv == 3);
        REQUIRE(request.iterations == 100);
        REQUIRE(request.initial.size() == 908);
        REQUIRE(std::ranges::all_of(request.initial, [](double x) { return x == 1; }));
        const Rational tol(1, 1000000000000LL);
        REQUIRE(Rational(request.tolerance) <= tol);
        REQUIRE(Rational(std::nextafter(request.tolerance, 1.)) > tol);
        REQUIRE(policy->multiplier == 1);
        REQUIRE(policy->limits.backend_estimate_bytes == 1048576);
        REQUIRE(policy->limits.order == 1000);
        REQUIRE(policy->limits.candidates == 100);
        REQUIRE(policy->attempts == 1);
        REQUIRE(policy->forward == 1000);
        REQUIRE(policy->inverse == 1000);
        REQUIRE(policy->adjoint == 1000);
        REQUIRE(policy->checks.residual.budget == tol);
        REQUIRE(policy->checks.normalization.budget == tol);
        REQUIRE(policy->checks.orthogonality.budget == tol);
        REQUIRE(policy->checks.association_absolute == tol);
        REQUIRE(policy->checks.association_relative == tol);
        REQUIRE(policy->checks.residual.observation == 1);
        REQUIRE(policy->checks.physical_coverage);
        REQUIRE_FALSE(policy->checks.left);
        REQUIRE_FALSE(policy->checks.backward);
        REQUIRE_FALSE(policy->subspace);
    }
    SECTION("layout-identified seed and cluster are not converted to a uniform pair request") {
        auto matched = admission;
        matched.layout.emplace().fill(255);
        const auto policy = read_policy("explicit", 908, matched);
        REQUIRE(policy);
        REQUIRE(policy->nev == 2);
        REQUIRE(policy->ncv == 8);
        REQUIRE(policy->multiplier == 3);
        REQUIRE(policy->initial.size() == 908);
        REQUIRE(std::ranges::count(policy->initial, 0.) == 907);
        REQUIRE(policy->initial[889] == -0x1p-7);
        REQUIRE(policy->subspace);
        REQUIRE(policy->checks.left);
        REQUIRE(policy->checks.backward);
        REQUIRE(policy->checks.backward->budget == Rational(1, 10000000000000LL));
        REQUIRE(policy->checks.clusters.size() == 1);
        REQUIRE(policy->checks.clusters[0] == std::vector<std::uint64_t>{1, 0});
        const auto width = read_policy("explicit", 907, matched);
        REQUIRE_FALSE(width);
        REQUIRE(width.error().code == Code::InvalidInput);
        matched.layout->front() = 0;
        const auto stale = read_policy("explicit", 908, matched);
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
    }
    SECTION("no clipping, real-part truncation, policy substitution or memory promotion") {
        auto reject = [&](const std::string& name, Code code, std::size_t n = 908,
                          FlutterAdmission resources = admission) {
            CAPTURE(name, n);
            const auto failed = read_policy(name, n, resources);
            REQUIRE_FALSE(failed);
            REQUIRE(failed.error().code == code);
        };
        for (auto name : {"zero-seed", "residual", "cluster", "tolerance"})
            reject(name, Code::InvalidInput);
        for (auto name : {"complex", "shift", "proven"})
            reject(name, Code::Unsupported);
        for (auto name : {"too-many", "unpaired"})
            reject(name, Code::ResourceExceeded);
        reject("too-many", Code::InvalidInput, 63);
        reject("free-plus", Code::InvalidInput, 2);
        reject("free-plus", Code::ResourceExceeded, 1001);
        auto small = admission;
        small.bytes = 1;
        reject("free-plus", Code::ResourceExceeded, 908, small);
        small = admission;
        small.actions = 1;
        reject("free-plus", Code::ResourceExceeded, 908, small);
        std::stop_source cancel;
        cancel.request_stop();
        const auto stopped = read_policy("free-plus", 908, admission, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
    }
}
j1::TransientControls history_controls(const StaticRunLimits& cfg) {
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    return controls;
}
TEST_CASE("Native flutter certifies local static regularity at a loaded requested speed",
          "[.history-rank][CS-02][J1-D04][J1-D08]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const uvlas::numeric::ComparisonLimits budget{236, 64ULL << 20, 100000000, 32768};
    const bool defer = GENERATE(false, true);
    CAPTURE(defer);
    if (!defer)
        cfg.flutter_rank = budget;
    const auto controls = history_controls(cfg);
    FlutterProgress progress;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    auto input = flutter_point("solve-flutter-free-plus", 1, 6, progress);
    REQUIRE(input);
    REQUIRE(input->plate().input().data().projected_wind_gap);
    REQUIRE(*input->plate().input().data().projected_wind_gap > 0);
    auto point = CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
    if (!point)
        FAIL(point.error().operation.data() << " code " << static_cast<int>(point.error().code));
    const auto anchor = (*point)->anchor();
    REQUIRE(anchor);
    REQUIRE(anchor->speed() == 6);
    REQUIRE((*point)->order() == 908);
    auto proof = anchor->regularity();
    REQUIRE(bool(proof) == !defer);
    const auto& history = **point;
    if (defer) {
        std::stop_source stop;
        stop.request_stop();
        auto cancelled = history.verify_regularity(cfg.solver, budget, stop.get_token());
        REQUIRE_FALSE(cancelled);
        REQUIRE(cancelled.error().code == Code::Cancelled);
        auto shortfall = budget;
        --shortfall.order;
        const auto reject = history.verify_regularity(cfg.solver, shortfall);
        REQUIRE_FALSE(reject);
        REQUIRE(reject.error().code == Code::ResourceExceeded);
        auto verified = history.verify_regularity(cfg.solver, budget);
        if (!verified)
            FAIL(verified.error().operation.data()
                 << " code " << static_cast<int>(verified.error().code));
        proof = std::move(*verified);
        REQUIRE_FALSE(anchor->regularity());
    }
    REQUIRE(proof);
    REQUIRE(proof->rank.kind == uvlas::numeric::BranchKind::Regular);
    REQUIRE(proof->rank.state.lower == 236);
    REQUIRE(proof->rank.augmented.lower == 236);
    REQUIRE(proof->rank.contraction);
    REQUIRE(*proof->rank.contraction < 1);
    std::cout << "q=" << proof->rank.contraction->convert_to<double>()
              << " bytes=" << proof->comparison_bytes << " actions=" << proof->comparison_actions
              << '\n';
}
TEST_CASE("Closed wake shape checks regularity dimensions before any matrix allocation",
          "[CS-02][J1-D04][J1-D08]") {
    constexpr auto maximum = std::numeric_limits<std::size_t>::max();
    STATIC_REQUIRE(j1::supports_static_rank(1, 2, 1));
    STATIC_REQUIRE(j1::supports_static_rank(1, 2, 3));
    STATIC_REQUIRE_FALSE(j1::supports_static_rank(1, 2, 0));
    STATIC_REQUIRE_FALSE(j1::supports_static_rank(2, 2, 4));
    STATIC_REQUIRE_FALSE(j1::supports_static_rank(1, 3, 4));
    STATIC_REQUIRE(j1::static_rank_order(72, 1, 1) == 223);
    STATIC_REQUIRE(j1::static_rank_order(72, 2, 3) == 245);
    STATIC_REQUIRE(j1::static_rank_order(72, 2, 8) == 290);
    STATIC_REQUIRE_FALSE(j1::static_rank_order(72, 2, maximum));
    STATIC_REQUIRE_FALSE(j1::static_rank_order(maximum, 2, 8));
    STATIC_REQUIRE_FALSE(j1::static_rank_order(72, maximum, 3));
    auto point = flutter_point("solve-flutter-refined-wide-search", 1, 6);
    REQUIRE(point);
    const auto rejected = read_flutter_arnoldi(*point, 1028, admission);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == uvlas::numeric::Code::ResourceExceeded);
    auto quarter = flutter_point("solve-flutter-quarter-wide-search", 1, 6);
    REQUIRE(quarter);
    REQUIRE(regular_spectrum_order(*quarter) == 290);
    REQUIRE(read_flutter_arnoldi(*quarter, 1028, admission));
    REQUIRE_FALSE(read_flutter_arnoldi(*quarter, 1029, admission));
}
CaseHistory::Owner prepare_rank_rows(const std::string& label, unsigned rows, std::size_t order,
                                     std::size_t history, StaticRunLimits& cfg) {
    cfg.wake_intervals = rows;
    auto input = flutter_point(label, 1, 6);
    REQUIRE(input);
    REQUIRE(regular_spectrum_order(*input) == order);
    REQUIRE(input->plate().input().data().window->intervals == rows);
    const auto policy = read_flutter_arnoldi(*input, history, admission);
    REQUIRE(policy);
    REQUIRE(policy->limits.order == (rows == 8 ? 1028 : 1000));
    auto controls = history_controls(cfg);
    const auto tolerance = material_transport(input->numerics(), Rational(1, 2 * rows));
    REQUIRE(tolerance);
    controls.endpoint.flow.growth.transport = *tolerance;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    auto point = CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
    if (!point)
        FAIL(point.error().operation.data() << " code " << static_cast<int>(point.error().code));
    const auto& h = **point;
    REQUIRE(h.order() == history);
    REQUIRE(h.anchor());
    REQUIRE(h.anchor()->equilibrium().wake.size() == 3 * rows);
    return std::move(*point);
}
void check_rank_rows(const std::string& label, unsigned rows, std::size_t order,
                     std::size_t history) {
    namespace num = uvlas::numeric;
    auto cfg = run_limits();
    const auto point = prepare_rank_rows(label, rows, order, history, cfg);
    const auto& h = *point;
    const num::ComparisonLimits budget{order, 64ULL << 20, 100000000, 32768};
    auto small = budget;
    --small.order;
    const auto rejected = h.verify_regularity(cfg.solver, small);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == Code::ResourceExceeded);
    std::cout << "prepared, checking all " << order << " state columns and speed" << std::endl;
    auto proof = h.verify_regularity(cfg.solver, budget);
    if (!proof)
        FAIL(proof.error().operation.data() << " code " << static_cast<int>(proof.error().code));
    REQUIRE(proof->rank.kind == num::BranchKind::Regular);
    REQUIRE(proof->rank.state.lower == order);
    REQUIRE(proof->rank.augmented.lower == order);
    REQUIRE(proof->rank.contraction);
    REQUIRE(*proof->rank.contraction < 1);
    std::cout << "q=" << std::setprecision(17) << proof->rank.contraction->convert_to<double>()
              << " bytes=" << proof->comparison_bytes << " actions=" << proof->comparison_actions
              << std::endl;
}
TEST_CASE("Four age rows retain all twelve stationary wake vertices in the local rank",
          "[.history-rank-four][CS-02][J1-D04][J1-D08]") {
    check_rank_rows("solve-flutter-refined-wide-search", 4, 254, 948);
}
TEST_CASE("Eight age rows retain all twenty-four stationary wake vertices in the local rank",
          "[.history-rank-eight][CS-02][J1-D04][J1-D08]") {
    check_rank_rows("solve-flutter-quarter-wide-search", 8, 290, 1028);
}
TEST_CASE("Eight age rows advance a previous survivor perturbation through a closed history",
          "[.history-quarter-rows][CS-02][J1-D04][J1-D05][UW-D04]") {
    auto cfg = run_limits();
    const auto point = prepare_rank_rows("solve-flutter-quarter-wide-search", 8, 290, 1028, cfg);
    auto& op = *point;
    std::vector<uvlas::numeric::WordPair> direction(op.order());
    constexpr std::size_t material = 12 * 72 + 4;
    direction[material + 3 * 6 + 3].hi = 0x1p-9;
    const auto width = Rational(1, boost::multiprecision::cpp_int(1) << 80);
    const auto result = op.apply(direction, width);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    REQUIRE(result->step.maximum_scaled <= 1);
    const auto& action = result->step.action;
    const auto& primal = action.structure.value;
    const auto& tangent = action.structure.derivative;
    auto grid = op.model().grid;
    grid.key = op.endpoint().key;
    const auto measured = j1::column_test::take(j1::mapping::measured_wing(
        op.model().plate.trial.patch, grid,
        {grid.key, primal.position, primal.endpoint.velocity, {1}},
        {grid.key, tangent.position, tangent.endpoint.velocity, {1}}, op.limits().mapping));
    std::vector<uvlas::aero::Position> motion;
    for (const auto& row : result->step.next.material)
        motion.push_back(row.position);
    // The sole input perturbation is in a previous position. No
    // parent position, velocity or circulation changes at birth.
    const auto mapped =
        j1::mapping::endpoint_radii(op.model(), op.endpoint(), op.limits(), measured, action.flow,
                                    motion, nullptr, {2, 131072, 1000000});
    if (!mapped)
        FAIL(mapped.error().operation.data() << " code " << static_cast<int>(mapped.error().code));
    REQUIRE(mapped->transport.size() == 24);
    for (const auto& width_si : mapped->transport)
        REQUIRE(width_si > 0);
    REQUIRE(result->step.next.material.size() == 24);
    const auto rows = j1::column_test::take(
        j1::history_residuals(op.model(), result->step, op.limits().plate.integration));
    REQUIRE(rows.size() == 506);
    auto count = [&](j1::HistoryEquation kind) {
        return std::count_if(rows.begin(), rows.end(),
                             [&](const auto& row) { return row.equation == kind; });
    };
    REQUIRE(count(j1::HistoryEquation::BirthDistance) == 9);
    REQUIRE(count(j1::HistoryEquation::Bdf2Speed) == 63);
}
TEST_CASE("Loaded flutter continuation retains each requested speed after arclength correction",
          "[CS-02][J1-D04][J1-D08][N4-05]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto controls = history_controls(cfg);
    const BranchCorrection arc{6, 8, Rational(1, 1000000000000LL), admission.each};
    FlutterProgress progress;
    CaseHistory::Parent parent;
    std::uint64_t total{};
    for (std::uint64_t u = 6; u <= 8; ++u) {
        CAPTURE(u);
        const uvlas::coupled::transfer::Key key{3, u - 2, 1, 5, 6};
        auto input = flutter_point("solve-flutter-free-plus", 1, u, progress);
        REQUIRE(input);
        const auto flow = input->plate().input().conditions(key, Rational(1, 4), 2);
        REQUIRE(flow);
        auto point = parent ? CaseHistory::continue_flutter(std::move(*input), key, cfg, controls,
                                                            *parent, {}, u == 7 ? &arc : nullptr)
                            : CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
        if (!point)
            FAIL(point.error().operation.data()
                 << " code " << static_cast<int>(point.error().code));
        const auto spent = (*point)->execution();
        REQUIRE(spent);
        if (!parent)
            total = spent->limit.iterations;
        REQUIRE(spent->limit.iterations == total - progress.iterations);
        progress.iterations += spent->spent.iterations;
        const auto anchor = (*point)->anchor();
        REQUIRE(anchor);
        REQUIRE(anchor->speed() == u);
        REQUIRE((*point)->order() == 908);
        REQUIRE((*point)->input().plate().input().data().speed == u);
        const auto& eq = anchor->equilibrium().branch;
        REQUIRE(eq.conditions.key == key);
        REQUIRE(eq.conditions.transport == flow->transport);
        const auto& tangent = anchor->tangent();
        REQUIRE(bool(tangent) == bool(parent));
        std::size_t intermediate{};
        if (parent) {
            REQUIRE(parent->speed() == u - 1);
            REQUIRE(tangent->speed == 1);
            REQUIRE(bool(tangent->arc) == (u == 7));
            if (u == 7) {
                const auto& path = tangent->arc->path;
                REQUIRE(path.size() > 1);
                intermediate = path.size() - 1;
                REQUIRE(path.front().speed == 7);
                REQUIRE(path.back().speed != 7);
                REQUIRE(tangent->arc->corrected.branch.conditions.transport !=
                        eq.conditions.transport);
                REQUIRE(tangent->arc->corrected.branch.free != eq.free);
            } else {
                REQUIRE(tangent->previous_product);
                REQUIRE(*tangent->previous_product > 0);
            }
        }
        CAPTURE(progress.iterations, spent->spent.iterations, intermediate, eq.history.size());
        // Endpoint circulation can consume additional iterations.
        REQUIRE(spent->spent.iterations >= intermediate + eq.history.size() - 1);
        parent = anchor;
    }
}
TEST_CASE("Flutter fingerprints separate restart policy from the fixed-window problem",
          "[IO4-06][J1-D08]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    auto controls = history_controls(cfg);
    const BranchCorrection arc{6, 8, Rational(1, 1000000000000LL), admission.each};
    const checkpoint_detail::RequirementLimits cap_rows{10000, 1ULL << 24, 10000000,
                                                        admission.each};
    auto get = [&](const std::string& stem, unsigned speed) {
        CAPTURE(stem, speed);
        const auto point = flutter_point("solve-flutter-" + stem + "free-plus", 1, speed);
        REQUIRE(point);
        const auto ids = flutter_fingerprints(*point, cfg, controls, arc, trace, cap_rows);
        REQUIRE(ids);
        return *ids;
    };
    const auto base = get("", 6);
    controls.endpoint.flow.fixed_replay_bytes = 0;
    CHECK(get("", 6) == base);
    controls.endpoint.flow.fixed_replay_bytes = 6201792;
    CHECK(get("", 6) == base);
    controls.endpoint.flow.fixed_replay_bytes.reset();
    CHECK(get("anchor-", 7) == base);
    CHECK(get("storage-", 8) == base);
    auto change = [&](const std::string& stem, std::size_t group) {
        CAPTURE(stem);
        const auto other = get(stem, 7);
        for (std::size_t i = 0; i < base.size(); ++i) {
            CAPTURE(i);
            CHECK((other[i] != base[i]) == (i == group));
        }
    };
    change("wind-", 0);
    change("law-", 2);
    change("axis-", 2);
    const auto moved = get("origin-", 6);
    for (std::size_t i = 0; i < base.size(); ++i) {
        CAPTURE(i);
        CHECK((moved[i] != base[i]) == (i == 0 || i == 1 || i == 3));
    }
    change("search-", 4);
    change("seed-", 4);
    change("window-", 4);
    change("angle-", 4);
    change("si-", 5);
    cfg.host_nanoseconds = 1000000000;
    CHECK(get("", 7) == base);
    ++cfg.solver.krylov.restart;
    change("", 4);
    --cfg.solver.krylov.restart;
    controls.endpoint.tangent_residual_scale *= 2;
    change("", 5);
    const auto point = flutter_point("solve-flutter-free-plus", 1, 6);
    REQUIRE(point);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped =
        flutter_fingerprints(*point, cfg, controls, arc, trace, cap_rows, cancel.get_token());
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == Code::Cancelled);
    auto small = cap_rows;
    small.bytes = 16;
    const auto denied = flutter_fingerprints(*point, cfg, controls, arc, trace, small);
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == Code::ResourceExceeded);
}
TEST_CASE("Restore the seven metre per second equilibrium in a new process",
          "[.anchor-process][CS-02][J1-D08][IO4-06]") {
    const auto start = uvlas::numeric::ExecutionBudget::Clock::now();
    const auto directory = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto& host = uvlas::app::acquisition;
    const StaticFileLimits policy{
        {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
        host.manifest,
        host.manifest,
        host.manifest,
        256 * 1024};
    const auto source = uvlas::app::load_case(directory / "solve-flutter-anchor-free-plus.json");
    REQUIRE(source);
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    anchor_test::run(*source, directory / "solve-flutter-anchor-free-plus.si", policy, cfg,
                     history_controls(cfg), {6, 8, Rational(1, 1000000000000LL), admission.each},
                     trace, start);
}
TEST_CASE("Validated anchor continues the loaded Case without resolving completed speeds",
          "[.anchor-resume][CS-02][J1-D04][J1-D08][IO4-06]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto controls = history_controls(cfg);
    const BranchCorrection arc{6, 8, Rational(1, 1000000000000LL), admission.each};
    constexpr auto cap_bytes = 64ULL << 20;
    const std::string label = "solve-flutter-free-plus";
    const auto key = [](std::uint64_t u) {
        return uvlas::coupled::transfer::Key{3, u - 2, 1, 5, 6};
    };
    FlutterProgress progress;
    CaseHistory::Parent parent;
    CheckpointChunk saved;
    for (std::uint64_t u = 6; u <= 7; ++u) {
        auto input = flutter_point(label, 1, u, progress);
        REQUIRE(input);
        auto point = parent
                         ? CaseHistory::continue_flutter(std::move(*input), key(u), cfg, controls,
                                                         *parent, {}, &arc)
                         : CaseHistory::prepare_flutter(std::move(*input), key(u), cfg, controls);
        REQUIRE(point);
        const auto spent = (*point)->execution();
        REQUIRE(spent);
        progress.iterations += spent->spent.iterations;
        parent = (*point)->anchor();
        auto chunk = CaseHistory::save_anchor(*parent, trace, cap_bytes);
        if (!chunk)
            FAIL(chunk.error().operation.data()
                 << " code " << static_cast<int>(chunk.error().code));
        saved = std::move(*chunk);
        std::cout << "anchor " << u << " bytes " << saved.bytes.size() << " iterations "
                  << progress.iterations << '\n'
                  << std::flush;
        if (u == 6) {
            auto seed = flutter_point(label, 1, 6, progress);
            REQUIRE(seed);
            auto restored =
                CaseHistory::restore_anchor(*seed, key(6), cfg, saved, trace, cap_bytes);
            if (!restored)
                FAIL(restored.error().operation.data()
                     << " code " << static_cast<int>(restored.error().code));
            REQUIRE_FALSE((*restored)->tangent());
        }
    }
    REQUIRE(parent->tangent());
    REQUIRE(parent->tangent()->arc);
    auto finish = [&](const FlutterProgress& state, const CaseHistory::Anchor& a) {
        auto input = flutter_point(label, 1, 8, state);
        REQUIRE(input);
        auto point = CaseHistory::continue_flutter(std::move(*input), key(8), cfg, controls, a);
        REQUIRE(point);
        const auto spent = (*point)->execution();
        REQUIRE(spent);
        auto end = (*point)->anchor();
        REQUIRE(end->tangent());
        REQUIRE(end->tangent()->previous_product);
        REQUIRE(*end->tangent()->previous_product > 0);
        auto block = CaseHistory::save_anchor(*end, trace, cap_bytes);
        REQUIRE(block);
        return std::pair{std::move(*block), spent->spent.iterations};
    };
    const auto expected = finish(progress, *parent);
    parent.reset();
    FlutterProgress restart;
    restart.iterations = progress.iterations;
    auto input = flutter_point(label, 1, 7, restart);
    REQUIRE(input);
    auto restore = [&](const CheckpointChunk& chunk, auto key7, std::uint64_t n,
                       const std::stop_token& stop = {}) {
        return CaseHistory::restore_anchor(*input, key7, cfg, chunk, trace, n, stop);
    };
    const auto n = saved.bytes.size();
    const auto resumed = restore(saved, key(7), n);
    if (!resumed)
        FAIL(resumed.error().operation.data()
             << " code " << static_cast<int>(resumed.error().code));
    REQUIRE((*resumed)->speed() == 7);
    REQUIRE((*resumed)->tangent());
    REQUIRE((*resumed)->tangent()->speed == 1);
    REQUIRE_FALSE((*resumed)->tangent()->arc);
    const auto roundtrip = CaseHistory::save_anchor(**resumed, trace, n);
    REQUIRE(roundtrip);
    REQUIRE(*roundtrip == saved);
    REQUIRE_FALSE(CaseHistory::save_anchor(**resumed, trace, n - 1));
    const auto actual = finish(restart, **resumed);
    REQUIRE(actual.second == expected.second);
    REQUIRE(actual.first == expected.first);
    std::cout << "end bytes " << actual.first.bytes.size() << " iterations "
              << restart.iterations + actual.second << '\n';
    auto reject = [&](const auto& value, Code code) {
        REQUIRE_FALSE(value);
        REQUIRE(value.error().code == code);
    };
    reject(restore(saved, key(8), n), Code::CheckpointIncompatible);
    reject(restore(saved, key(7), n - 1), Code::ResourceExceeded);
    std::stop_source stop;
    stop.request_stop();
    reject(restore(saved, key(7), n, stop.get_token()), Code::Cancelled);
    auto reset = flutter_point(label, 1, 7, FlutterProgress{});
    REQUIRE(reset);
    reject(CaseHistory::restore_anchor(*reset, key(7), cfg, saved, trace, n),
           Code::CheckpointIncompatible);
    auto bad = saved;
    bad.bytes.back() ^= 1;
    reject(restore(bad, key(7), n), Code::CheckpointCorrupt);
    // Move one wake coordinate without changing the trial or any saved
    // witness. Recompute the checksum; no correcting Newton step is allowed.
    bad = saved;
    {
        namespace hd = uvlas::structure::shell::history_detail;
        const std::stop_token token;
        hd::Work work{trace, token};
        hd::Reader reader{work, bad.bytes};
        (void)reader.raw(8 * 8);
        (void)reader.scalar();
        (void)reader.scalar();
        (void)reader.word();
        (void)reader.raw(32);
        (void)reader.values(reader.word());
        REQUIRE(reader.word() == 6);
        (void)reader.word();
        const auto offset = n - reader.bytes.size();
        auto moved = std::bit_cast<std::uint64_t>(std::bit_cast<double>(reader.word()) + 1.e-6);
        for (unsigned j = 0; j < 8; ++j) {
            bad.bytes.at(offset + j) = static_cast<unsigned char>(moved & 255U);
            moved >>= 8;
        }
        bad.sha256 = hd::checksum(bad.bytes, work);
        const auto perturbed = restore(bad, key(7), n);
        reject(perturbed, Code::CheckpointCorrupt);
        REQUIRE(std::string_view(perturbed.error().operation.data()) == "flutter.anchor.balance");
    }
    // Flip one bit in the final air residual's exponent, before the
    // regularity flag and up to seven zero pad bytes. Rehash the chunk.
    bad = saved;
    bad.bytes.at(n - 16) ^= 1;
    boost::hash2::sha2_256 hash;
    hash.update(bad.bytes.data(), n);
    std::ranges::copy(hash.result(), bad.sha256.begin());
    reject(restore(bad, key(7), n), Code::CheckpointCorrupt);
}

TEST_CASE("Flutter continuation uses the previous equilibrium after releasing its history",
          "[CS-02][J1-D04][J1-D08]") {
    const auto solve = [](const std::string& label, bool multi) {
        FlutterProgress progress;
        auto cfg = run_limits();
        cfg.wake_intervals = 2;
        const auto controls = history_controls(cfg);
        const uvlas::coupled::transfer::Key first{3, 4, 1, 5, 6}, next{3, 5, 1, 5, 6};
        auto start = flutter_point(label, 1, 6, progress);
        REQUIRE(start);
        auto point = CaseHistory::prepare_flutter(std::move(*start), first, cfg, controls);
        REQUIRE(point);
        const auto anchor = (*point)->anchor();
        REQUIRE(anchor);
        REQUIRE(anchor->speed() == 6);
        REQUIRE_FALSE(anchor->regularity());
        const auto spent = (*point)->execution();
        REQUIRE(spent);
        point->reset();
        progress.iterations += spent->spent.iterations;
        auto advance = [&](auto key, std::uint64_t branch, const FlutterProgress& state) {
            auto input = flutter_point(label, branch, 7, state);
            REQUIRE(input);
            return CaseHistory::continue_flutter(std::move(*input), key, cfg, controls, *anchor);
        };
        if (multi) {
            cfg.flutter_rank = uvlas::numeric::ComparisonLimits{236, 64ULL << 20, 100000000, 32768};
            auto mixed = advance(next, 1, progress);
            REQUIRE_FALSE(mixed);
            REQUIRE(mixed.error().code == Code::StaleGeneration);
            cfg.flutter_rank.reset();
            auto wrong = advance(next, 2, progress);
            REQUIRE_FALSE(wrong);
            REQUIRE(wrong.error().code == Code::StaleGeneration);
            auto reset = advance(next, 1, FlutterProgress{});
            REQUIRE_FALSE(reset);
            REQUIRE(reset.error().code == Code::StaleGeneration);
            auto invalid = flutter_point(label, 1, 7, progress);
            REQUIRE(invalid);
            const BranchCorrection outside{Rational(13, 2), 8, 0, admission.each};
            auto rejected = CaseHistory::continue_flutter(std::move(*invalid), next, cfg, controls,
                                                          *anchor, {}, &outside);
            REQUIRE_FALSE(rejected);
            REQUIRE(rejected.error().code == Code::InvalidInput);
            REQUIRE(anchor->speed() == 6);
            auto stale = advance(first, 1, progress);
            REQUIRE_FALSE(stale);
            REQUIRE(stale.error().code == Code::StaleGeneration);
        }
        auto corrected = advance(next, 1, progress);
        if (!corrected)
            FAIL(corrected.error().operation.data()
                 << " code " << static_cast<int>(corrected.error().code));
        REQUIRE((*corrected)->order() == 908);
        const auto parent = (*corrected)->anchor();
        REQUIRE(parent);
        REQUIRE(parent->speed() == 7);
        REQUIRE(anchor->speed() == 6);
        REQUIRE(parent->equilibrium().branch.conditions.key == next);
        const auto record = (*corrected)->execution();
        REQUIRE(record);
        REQUIRE(record->limit.iterations == spent->limit.iterations - spent->spent.iterations);
        CAPTURE(spent->spent.iterations, record->spent.iterations);
        REQUIRE(parent->equilibrium().wake.size() == 6);
    };
    SECTION("two branches and one clock") {
        solve("solve-flutter-visit-free-zero", true);
    }
    SECTION("loaded plate") {
        solve("solve-flutter-free-plus", false);
    }
}
double fixture_scale(std::size_t i) {
    if (i < 864)
        return (i / 216 % 2 == 0 ? 2. : 5.) + static_cast<double>(i % 3);
    if (i < 868)
        return 8.;
    if (i < 904)
        return 9. + static_cast<double>((i - 868) % 3);
    return 12.;
}
TEST_CASE("History diagonal follows both PG frames and each material ID in physical SI order",
          "[CS-02][J1-D05][FD-10][N4-07]") {
    const auto load_history = [](const std::string& label) {
        auto point = flutter_point(label);
        if (!point)
            FAIL(point.error().operation.data()
                 << " code " << static_cast<int>(point.error().code));
        auto cfg = run_limits();
        cfg.wake_intervals = point->plate().input().data().window->intervals;
        auto value = CaseHistory::prepare_flutter(std::move(*point), {3, 4, 1, 5, 6}, cfg,
                                                  history_controls(cfg));
        if (!value)
            FAIL(value.error().operation.data()
                 << " code " << static_cast<int>(value.error().code));
        return std::move(*value);
    };
    constexpr std::uint64_t bytes = 908 * sizeof(double);
    SECTION("every scale and both histories, excluding dependent trailing-edge strengths") {
        auto point = load_history("solve-flutter-scales-free-zero");
        std::stop_source cancel;
        cancel.request_stop();
        const auto stopped = point->history_diagonal(admission.each, bytes, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        const auto small = point->history_diagonal(admission.each, bytes - 1);
        REQUIRE_FALSE(small);
        REQUIRE(small.error().code == Code::ResourceExceeded);
        const auto limited = point->history_diagonal({1, 1}, bytes);
        REQUIRE_FALSE(limited);
        REQUIRE(limited.error().code == Code::ResourceExceeded);
        const auto d = point->history_diagonal(admission.each, bytes);
        REQUIRE(d);
        REQUIRE(point->order() == 908);
        REQUIRE(d->size() == point->order());
        point.reset();
        for (std::size_t i = 0; i < d->size(); ++i) {
            CAPTURE(i);
            REQUIRE(d->at(i) == fixture_scale(i));
        }
    }
    SECTION("a two-word velocity can still exceed its binary64 SI allowance") {
        const auto point = load_history("solve-flutter-restricted-free-zero");
        const auto& scale = point->input().numerics().scales.structural_velocity;
        REQUIRE(scale);
        REQUIRE((*scale)[1] == Rational(1, 10));
        const auto denied = point->history_diagonal(admission.each, bytes);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::PrecisionUnresolved);
    }
}
TEST_CASE("Flutter displacement MAC lifts PG constraints before matching physical modes",
          "[CS-02][J1-D07][J1-D08][SH-D03][N4-06]") {
    namespace num = uvlas::numeric;
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const std::string label = "solve-flutter-scales-free-zero";
    auto source = uvlas::app::load_case(dir / (label + ".json"));
    REQUIRE(source);
    const auto& host = uvlas::app::acquisition;
    const StaticFileLimits files{
        {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
        host.manifest,
        host.manifest,
        host.manifest,
        256 * 1024};
    auto search = prepare_flutter_search(*source, dir / (label + ".si"), files);
    REQUIRE(search);
    REQUIRE(search->mac_minimum == 0);
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto controls = history_controls(cfg);
    FlutterProgress progress;
    CaseHistory::Parent parent;
    FlutterTrack track{trace, {2, 100000}};
    FlutterTrack isolated{trace, {2, 100000}};
    auto modes = [&](std::uint64_t speed) {
        auto input = flutter_point(label, 1, speed, progress);
        REQUIRE(input);
        const uvlas::coupled::transfer::Key key{3, speed, 1, 5, 6};
        auto point =
            parent ? CaseHistory::continue_flutter(std::move(*input), key, cfg, controls, *parent)
                   : CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
        REQUIRE(point);
        const auto spent = (*point)->execution();
        REQUIRE(spent);
        progress.iterations += spent->spent.iterations;
        parent = (*point)->anchor();
        const auto k = (*point)->endpoint_key();
        const num::EigenStamp stamp{k.model, k.trial, k.generation, 1, 2, 3, 4, 5};
        // Manufactured physical vectors in the actual Case layout, not
        // claimed eigenpairs. Subsequent histories deliberately disagree.
        num::PairCheck pair{};
        pair.stamp = stamp;
        pair.side = num::PairSide::Right;
        const auto& chart = (*point)->input().plate().trial().chart;
        const auto& free = chart.data().free_columns;
        const auto& eq = chart.equations().data();
        std::vector<FlutterMode> result;
        std::vector<uvlas::io::CheckedMode> checks;
        pair.requested.residual.scope = pair.requested.normalization.scope = 1;
        pair.diagonal.assign((*point)->order(), 1.);
        pair.eigenvalue.real.hi = 1.;
        for (unsigned i = 0; i < 3; ++i) {
            const unsigned axis = speed == 6 || i == 2 ? i : 1 - i;
            pair.vector.assign((*point)->order(), {});
            for (std::size_t j = 0; j < free.size(); ++j) {
                auto& z = pair.vector[3 * j + axis];
                (speed == 6 ? z.real : z.imag) = {1, 0x1p-80};
            }
            pair.vector[3 * free.size()].real.hi = speed == 6 ? 42 : -19;
            pair.vector.back().imag.hi = i + 1.;
            auto mode = FlutterMode::prepare(**point, pair, stamp, trace);
            if (!mode)
                FAIL(mode.error().operation.data()
                     << " code " << static_cast<int>(mode.error().code));
            if (i == 0) {
                const auto rows = FlutterMode::normal_rows(**point, pair, stamp, trace);
                if (!rows)
                    FAIL(rows.error().operation.data()
                         << " code " << static_cast<int>(rows.error().code));
                REQUIRE(rows->size() == (*point)->endpoint().parent->wake()->circulation().size());
                REQUIRE_FALSE(rows->empty());
                REQUIRE(rows->front().current[1].center != 0);
                auto zero = pair;
                zero.eigenvalue = {};
                REQUIRE_FALSE(FlutterMode::normal_rows(**point, zero, stamp, trace));
            }
            const auto view = mode->field();
            const auto displacement = speed == 6 ? view.real : view.imag;
            REQUIRE(displacement.size() == eq.columns);
            REQUIRE(displacement.size() > free.size());
            for (auto index : free)
                REQUIRE(displacement[index][axis] == Rational(1) + Rational(0x1p-80));
            for (std::size_t row = 0; row < eq.original.size(); ++row) {
                pg::PgTriple sum{};
                for (const auto& term : eq.entries(row))
                    for (unsigned j = 0; j < 3; ++j)
                        sum[j] += term.weight * displacement[term.column][j];
                REQUIRE(sum == pg::PgTriple{});
            }
            result.push_back(std::move(*mode));
            auto rated = num::with_rates(num::Result<num::PairCheck>(pair), search->step);
            REQUIRE(rated);
            checks.push_back({std::move(rated->pair), std::move(rated->rates), {}});
            checks.back().endpoint_loads.real.key = k;
            checks.back().endpoint_loads.imag.key = k;
            checks.back().endpoint_loads.real.mapping[1] = i + 1.;
            checks.back().endpoint_loads.imag.solve[4] = i + 2.;
        }
        FlutterTrial trial{search->source.digest,
                           search->requirements.digest,
                           search->step,
                           1,
                           speed,
                           0,
                           {},
                           speed};
        unsigned calls = 0;
        bool fail = false;
        auto provide = [&](std::size_t i) -> num::Result<uvlas::io::CheckedMode> {
            ++calls;
            if (fail && i == 1)
                return std::unexpected(num::Failure(Code::PrecisionUnresolved, "test.second"));
            return checks.at(i);
        };
        if (speed == 7) {
            trial.from = 6;
            trial.parent = 5;
            auto stale_parent = track.append(*search, trial, **point, stamp, 2, provide);
            REQUIRE_FALSE(stale_parent);
            REQUIRE(stale_parent.error().code == Code::StaleGeneration);
            REQUIRE(calls == 0);
            trial.parent = 6;
            fail = true;
            auto incomplete = track.append(*search, trial, **point, stamp, 2, provide);
            REQUIRE_FALSE(incomplete);
            REQUIRE(incomplete.error().code == Code::PrecisionUnresolved);
            REQUIRE(calls == 2);
            REQUIRE(track.points().size() == 1);
            fail = false;
            ++checks[0].pair.requested.residual.scope;
            auto mismatch = track.append(*search, trial, **point, stamp, 2, provide);
            REQUIRE_FALSE(mismatch);
            REQUIRE(mismatch.error().code == Code::StaleGeneration);
            REQUIRE(track.points().size() == 1);
            --checks[0].pair.requested.residual.scope;
            for (auto* load : {&checks[1].endpoint_loads.real, &checks[1].endpoint_loads.imag}) {
                ++load->key.trial;
                auto stale_load = track.append(*search, trial, **point, stamp, 2, provide);
                REQUIRE_FALSE(stale_load);
                REQUIRE(stale_load.error().code == Code::StaleGeneration);
                REQUIRE(track.points().size() == 1);
                --load->key.trial;
            }
        } else {
            CaseHistory::Regularity unresolved{};
            unresolved.rank.kind = num::BranchKind::Unresolved;
            auto rejected =
                track.append(*search, trial, **point, stamp, 2, provide, {}, unresolved);
            REQUIRE_FALSE(rejected);
            REQUIRE(rejected.error().code == Code::RankUnresolved);
            REQUIRE(calls == 0);
            auto tiny = trace;
            tiny.bytes = 1;
            FlutterTrack limited{tiny, {2, 100000}};
            auto denied = limited.append(*search, trial, **point, stamp, 2, provide);
            REQUIRE_FALSE(denied);
            REQUIRE(denied.error().code == Code::ResourceExceeded);
            REQUIRE(calls == 0);
        }
        auto appended = track.append(*search, trial, **point, stamp, 2, provide);
        if (!appended)
            FAIL(appended.error().operation.data()
                 << " code " << static_cast<int>(appended.error().code));
        // A manufactured isolated oscillatory mode crosses the unit circle.
        auto one = checks.at(2);
        one.pair.eigenvalue = {{speed == 6 ? 0.5 : 1., 0}, {0.5, 0}};
        auto rates = num::multiplier_rates(one.pair.eigenvalue, search->step);
        REQUIRE(rates);
        one.rates = *rates;
        auto single = isolated.append(*search, trial, **point, stamp, 1,
                                      [&](std::size_t) -> num::Result<CheckedMode> { return one; });
        if (!single)
            FAIL(single.error().operation.data()
                 << " code " << static_cast<int>(single.error().code));
        auto duplicate = track.append(*search, trial, **point, stamp, 2, provide);
        REQUIRE_FALSE(duplicate);
        REQUIRE(duplicate.error().code == Code::StaleGeneration);
        auto wrong = stamp;
        ++wrong.layout;
        auto stale = FlutterMode::prepare(**point, pair, wrong, trace);
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
        auto narrow = trace;
        narrow.bytes = 1;
        auto exhausted = FlutterMode::prepare(**point, pair, stamp, narrow);
        REQUIRE_FALSE(exhausted);
        REQUIRE(exhausted.error().code == Code::ResourceExceeded);
        // An invalid low word in a previous frame or a velocity must
        // not pass just because the current displacement is finite.
        for (std::size_t block = 0; block < 4; ++block) {
            const auto offset = (block + 1) * 3 * free.size() - 1;
            for (auto component : {&num::Multiplier::real, &num::Multiplier::imag}) {
                auto& word = pair.vector.at(offset).*component;
                const auto saved = word;
                word.lo = std::numeric_limits<double>::infinity();
                const auto invalid = FlutterMode::prepare(**point, pair, stamp, trace);
                REQUIRE_FALSE(invalid);
                REQUIRE(invalid.error().code == Code::Nonfinite);
                word = saved;
            }
        }
        return result;
    };
    auto left_bank = modes(6);
    auto right_bank = modes(7);
    REQUIRE(track.points().size() == 2);
    REQUIRE(track.points().front().from_parent.empty());
    const auto& last = track.points().back();
    REQUIRE(last.trial.parent == 6);
    REQUIRE(last.from_parent.size() == 1);
    REQUIRE(last.from_parent.front().reference.size() == 2);
    REQUIRE(last.from_parent.front().observed.size() == 2);
    REQUIRE(last.roots.size() == 2);
    REQUIRE(last.angles == std::vector<num::AngleDecision>{num::AngleDecision::Within});
    REQUIRE(last.roots.front().rates.at_static_boundary);
    REQUIRE(last.roots.front().endpoint_loads.real.mapping[1] == 1.);
    const auto loads = compare_endpoint_loads(track.points().front(), 0, last, 1, trace);
    REQUIRE(loads);
    REQUIRE_FALSE(loads->force.mac);
    REQUIRE_FALSE(loads->moment.mac);
    REQUIRE_FALSE(compare_endpoint_loads(track.points().front(), 0, last, 2, trace));
    REQUIRE(last.roots.front().endpoint_loads.imag.solve[4] == 2.);
    REQUIRE(last.roots.front().pair.vector.back().imag.hi == 1.);
    constexpr FlutterQueueLimits qlim{65536, 4, 2};
    auto qualify = [](const TrackedSpectrum& p, std::size_t j) -> num::Result<ModeQualification> {
        REQUIRE(p.roots.at(j).endpoint_loads.real.key.generation == p.trial.attempt);
        return ModeQualification{Rational(1, 10000), true};
    };
    unsigned links = 0;
    auto confirm = [&](const TrackedSpectrum& l, std::size_t i, const TrackedSpectrum& r,
                       std::size_t j) -> num::Result<bool> {
        ++links;
        return l.trial.attempt == r.trial.parent && i == 0 && j == 0;
    };
    auto clustered = track.scan(6, qlim, qualify, confirm);
    REQUIRE(clustered);
    REQUIRE(clustered->interrupted);
    REQUIRE(clustered->intervals.empty());
    REQUIRE(links == 0);
    auto signed_scan = isolated.scan(6, qlim, qualify, confirm);
    REQUIRE(signed_scan);
    REQUIRE(links == 1);
    REQUIRE(signed_scan->intervals.size() == 1);
    REQUIRE(signed_scan->intervals.front().lower.speed == 6);
    REQUIRE(signed_scan->intervals.front().upper.speed == 7);
    auto unknown = isolated.scan(6, qlim, {}, confirm);
    REQUIRE(unknown);
    REQUIRE(unknown->intervals.empty());
    auto unlinked = isolated.scan(6, qlim, qualify, {});
    REQUIRE(unlinked);
    REQUIRE(unlinked->intervals.empty());
    auto nonseed = isolated.scan(7, qlim, qualify, confirm);
    REQUIRE_FALSE(nonseed);
    REQUIRE(nonseed.error().code == Code::InvalidInput);
    auto exhausted = isolated.scan(6, {65536, 1, 2}, qualify, confirm);
    REQUIRE_FALSE(exhausted);
    REQUIRE(exhausted.error().code == Code::ResourceExceeded);
    std::stop_source cancel_scan;
    cancel_scan.request_stop();
    auto cancelled = isolated.scan(6, qlim, qualify, confirm, cancel_scan.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
    auto first = std::span(left_bank).first(2);
    auto second = std::span(right_bank).first(2);
    constexpr num::SearchLimits budget{2, 100000};
    // The actual Case admits all matches, even orthogonal ones.
    const auto tied = FlutterMode::match(first, second, *search, budget, trace.integer_bits);
    if (!tied)
        FAIL(tied.error().operation.data() << " code " << static_cast<int>(tied.error().code));
    REQUIRE(tied->size() == 1);
    REQUIRE(tied->front().reference.size() == 2);
    const num::SubspaceLimits cluster{budget, trace.integer_bits, trace.bytes};
    REQUIRE(search->angle_coefficient == 1);
    const auto shared = FlutterMode::subspace(first, second, *search, cluster);
    REQUIRE(shared);
    REQUIRE(*shared == num::AngleDecision::Within);
    const auto axes = FlutterMode::subspace(std::span(first).first(1), std::span(second).first(1),
                                            *search, cluster);
    REQUIRE(axes);
    REQUIRE(*axes == num::AngleDecision::Exceeds);
    const num::RootGroup selected{{2, 0}, {1, 2}};
    const auto subset = FlutterMode::subspace(left_bank, right_bank, selected, *search, cluster);
    REQUIRE(subset);
    REQUIRE(*subset == num::AngleDecision::Within);
    const auto distinct =
        FlutterMode::subspace(left_bank, right_bank, {{0, 2}, {0, 2}}, *search, cluster);
    REQUIRE(distinct);
    REQUIRE(*distinct == num::AngleDecision::Exceeds);
    for (const auto& bad : std::array<num::RootGroup, 2>{{{{2, 2}, {0, 1}}, {{0, 1}, {3, 0}}}}) {
        auto refused = FlutterMode::subspace(left_bank, right_bank, bad, *search, cluster);
        REQUIRE_FALSE(refused);
        REQUIRE(refused.error().code == Code::InvalidInput);
    }
    // A separate exact-unit control must distinguish the two axes.
    const std::array left{first[0].field(), first[1].field()};
    const std::array right{second[0].field(), second[1].field()};
    const auto matched = num::mass_mac_groups(left, right, 1, budget, trace.integer_bits);
    if (!matched)
        FAIL(matched.error().operation.data()
             << " code " << static_cast<int>(matched.error().code));
    REQUIRE(matched->size() == 2);
    REQUIRE(matched->at(0).observed == std::vector<std::size_t>{1});
    REQUIRE(matched->at(1).observed == std::vector<std::size_t>{0});
    auto stale = FlutterMode::match(first, first, *search, budget, trace.integer_bits);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    search->step *= 2;
    REQUIRE_FALSE(FlutterMode::match(first, second, *search, budget, trace.integer_bits));
}
FlutterExtraction::Owner native_point(const std::string& label,
                                      uvlas::numeric::EigenStamp* stamp = nullptr,
                                      const Rational& speed = 8) {
    auto input = flutter_point(label, 1, speed);
    REQUIRE(input);
    const auto& data = input->plate().input().data();
    REQUIRE(data.window);
    auto cfg = run_limits();
    const auto controls = history_controls(cfg);
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    cfg.wake_intervals = data.window->intervals;
    auto history = CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
    REQUIRE(history);
    const auto k = (*history)->endpoint_key();
    const Rational gap(1, boost::multiprecision::cpp_int(1) << 80);
    const ExtractionWork work{
        {k.model, k.trial, k.generation, 1, 2, 3, 4, 5}, trace, gap, gap, gap, 1e-12};
    if (stamp)
        *stamp = work.stamp;
    auto result = FlutterExtraction::prepare(std::move(*history), admission, work);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    return std::move(*result);
}
TEST_CASE("Flutter extraction reserves two replay tables without consuming comparison storage",
          "[CS-02][J1-D05][J1-D07][N4-07]") {
    namespace num = uvlas::numeric;
    using flutter_detail::replay_allowance;
    constexpr auto entry = uvlas::aero::detail::FixedScatterTerms::entry_bytes();
    constexpr auto bytes = entry * 36 * 37;
    num::ArnoldiLimits budget{1028, 100, 100, 8, 64ULL << 20, 1ULL << 20};
    auto grant = [&] { return replay_allowance(1028, 290, 2, 24, 36, budget); };
    REQUIRE(grant() == bytes);
    const auto matrix = num::comparison_plan(290);
    REQUIRE(matrix);
    constexpr auto stride = 2 * sizeof(num::Multiplier) + sizeof(double) + sizeof(num::WordPair) +
                            2 * sizeof(num::BoundedWord);
    const auto needed = 2 * budget.backend_estimate_bytes + 1028 * stride +
                        290 * 6 * sizeof(double) +
                        std::max(matrix->preparation_bytes, matrix->bound_bytes);
    budget.bytes = needed + 2 * bytes;
    REQUIRE(grant() == bytes);
    --budget.bytes;
    REQUIRE(grant() == bytes - entry);
    budget.bytes = needed;
    REQUIRE(grant() == 0);
    --budget.bytes;
    REQUIRE(grant() == 0);
    constexpr auto maximum = std::numeric_limits<std::size_t>::max();
    budget.bytes = 64ULL << 20;
    REQUIRE(replay_allowance(1028, 290, maximum, 24, 36, budget) == 0);
    REQUIRE(replay_allowance(1028, 290, 2, maximum, 36, budget) == 0);
    REQUIRE(replay_allowance(1028, 290, 2, 24, 0, budget) == 0);
    budget.backend_estimate_bytes = std::numeric_limits<std::uint64_t>::max();
    REQUIRE(grant() == 0);
}
// Diagnostic-only layout binding. The digest comes entirely from the
// prepared physical order, never from the explicit seed or its Case.
SourceDigest target_layout(const CaseHistory& h) {
    boost::hash2::sha2_256 hash;
    auto word = [&](std::uint64_t value) {
        std::array<unsigned char, 8> bytes{};
        for (auto& b : bytes) {
            b = static_cast<unsigned char>(value & 255U);
            value >>= 8;
        }
        hash.update(bytes.data(), bytes.size());
    };
    const auto& w = *h.endpoint().parent->wake();
    std::size_t n = 0;
    auto coordinate = [&](unsigned block, auto id, auto epoch, unsigned component) {
        word(block);
        word(id);
        word(epoch);
        word(component);
        ++n;
    };
    for (unsigned block = 0; block < 4; ++block)
        for (auto id : h.model().plate.trial.chart.data().free_columns)
            for (unsigned k = 0; k < 3; ++k)
                coordinate(block, id, 0U, k);
    for (const auto& g : w.circulation())
        coordinate(4, g.face.value, 0U, 0);
    for (const auto& g : w.prior_circulation())
        coordinate(5, g.face.value, 0U, 0);
    for (const auto& row : w.rows())
        for (unsigned k = 0; k < 6; ++k)
            coordinate(6, row.id.point.value, row.id.epoch.value, k);
    for (const auto& band : w.bands())
        if (band.epoch != w.material_epoch())
            coordinate(7, band.trailing.value, band.epoch.value, 0);
    if (n != h.order())
        throw Code::StaleGeneration;
    SourceDigest out{};
    std::ranges::copy(hash.result(), out.begin());
    return out;
}
std::string target_hex(const SourceDigest& digest) {
    std::ostringstream s;
    for (auto x : digest)
        s << std::hex << std::setw(2) << std::setfill('0') << static_cast<unsigned>(x);
    return s.str();
}
// Timing only. Every equilibrium up to the target is visited by the native
// continuation. Skipped spectral checks do not constitute accepted spectra.
TEST_CASE("Time one loaded target after continuous equilibrium correction",
          "[.wide-target][CS-02][J1-D07][N4-07]") {
    namespace app = uvlas::app;
    namespace num = uvlas::numeric;
    using Clock = std::chrono::steady_clock;
    struct Target final : app::FlutterVisitor {
        Clock::time_point start = Clock::now(), last = start;
        unsigned target{}, next{6};
        std::size_t checked{}, passed{};
        bool complete{};
        void lap(const char* phase, std::uint64_t used = 0) {
            const auto now = Clock::now();
            std::cout << std::setprecision(17) << "phase=" << phase
                      << " seconds=" << std::chrono::duration<double>(now - last).count()
                      << " elapsed=" << std::chrono::duration<double>(now - start).count()
                      << " forward=" << used << std::endl;
            last = now;
        }
        num::Result<void> visit(const FlutterSearch&, const FlutterBranch& branch,
                                const FlutterInterval&, const FlutterTrial& trial,
                                CaseHistory::Owner h, const std::stop_token& stop) noexcept override
            try {
            if (trial.speed != next || trial.attempt != next - 5 || trial.parent != next - 6 ||
                (next > 6 && (!trial.from || *trial.from != next - 1)))
                return std::unexpected(
                    num::Failure(Code::StaleGeneration, "diagnostic.continuation"));
            auto spent = h->execution(stop);
            if (!spent)
                return std::unexpected(spent.error());
            std::cout << "speed=" << trial.speed << " attempt=" << trial.attempt
                      << " parent=" << trial.parent << " iterations=" << spent->spent.iterations
                      << " spent_ns=" << spent->spent.nanoseconds
                      << " limit_ns=" << spent->limit.nanoseconds << " target=" << target
                      << std::endl;
            lap("equilibrium");
            if (next++ != target) {
                std::cout << "skip=spectrum diagnostic_only=true" << std::endl;
                return {};
            }
            const auto k = h->endpoint_key();
            const Rational gap(1, boost::multiprecision::cpp_int(1) << 80);
            const ExtractionWork work{
                {k.model, k.trial, k.generation, 1, 1, 1, 1, 1}, trace, gap, gap, gap, 1e-12};
            auto bound = admission;
            bound.layout = target_layout(*h);
            std::cout << "layout=" << target_hex(*bound.layout) << " order=" << h->order()
                      << std::endl;
            auto owner = FlutterExtraction::prepare(std::move(h), bound, work, stop);
            if (!owner)
                return std::unexpected(owner.error());
            auto& point = **owner;
            std::cout << "replay_bytes="
                      << point.history().limits().flow.fixed_replay_bytes.value_or(0)
                      << " remaining=" << point.policy().limits.bytes << std::endl;
            lap("prepare");
            std::cout << "requested=" << point.policy().nev << " subspace=" << point.policy().ncv
                      << std::endl;
            const auto batch = point.extract(stop);
            lap("extract", point.forward().used);
            const auto& diag = batch ? batch->diagnostics : batch.error().diagnostics;
            std::cout << "iterations=" << diag.backend_iterations.value_or(0)
                      << " backend_actions=" << diag.backend_actions.value_or(0)
                      << " converged=" << diag.converged.value_or(0)
                      << " actual_actions=" << diag.actions
                      << " estimated_bytes=" << diag.backend_estimate_bytes << std::endl;
            if (!batch)
                return std::unexpected(batch.error().cause);
            std::cout << "seed=" << target_hex(batch->initial_sha256)
                      << " norm=" << batch->initial_norm << " nev=" << batch->effective_nev
                      << " ncv=" << batch->effective_ncv << " tolerance=" << batch->tolerance
                      << " candidates=" << batch->candidates.size()
                      << " iterations=" << batch->diagnostics.backend_iterations.value_or(0)
                      << " actions=" << batch->diagnostics.actions << std::endl;
            const auto& policy_limits = point.policy().limits;
            if (batch->diagnostics.bytes > policy_limits.bytes)
                return std::unexpected(num::Failure(Code::ResourceExceeded, "flutter.rank"));
            auto proof = point.history().verify_regularity(
                run_limits().solver,
                {policy_limits.order, policy_limits.bytes - batch->diagnostics.bytes, 100000000,
                 trace.integer_bits},
                stop);
            lap("regularity", point.forward().used);
            if (!proof)
                return std::unexpected(proof.error());
            std::cout << "regular=" << (proof->rank.kind == num::BranchKind::Regular)
                      << " order=" << proof->rank.state.lower
                      << " comparison_actions=" << proof->comparison_actions
                      << " comparison_bytes=" << proof->comparison_bytes << std::endl;
            for (std::size_t i = 0; i < batch->candidates.size(); ++i) {
                std::optional<num::ResidualCheck> diagnostic;
                std::cout << "start_candidate=" << i
                          << " added_conjugate=" << batch->candidates[i].added_conjugate
                          << " value=" << batch->candidates[i].value << std::endl;
                const auto pair = point.check_right(*batch, i, branch.id, stop, &diagnostic);
                lap("physical", point.forward().used);
                std::cout << "candidate=" << i << " accepted=" << pair.has_value();
                if (!pair)
                    std::cout << " error=" << pair.error().operation.data()
                              << " code=" << static_cast<int>(pair.error().code);
                if (diagnostic) {
                    const auto& r = *diagnostic;
                    std::cout << " row=" << r.row << " center=" << r.center
                              << " radius=" << r.radius << " envelope=" << r.envelope
                              << " budget=" << r.budget;
                }
                std::cout << std::endl;
                if (!diagnostic ||
                    (pair.has_value() != (diagnostic->envelope <= diagnostic->budget)) ||
                    (!pair && pair.error().code != Code::PrecisionUnresolved))
                    return std::unexpected(
                        num::Failure(Code::PrecisionUnresolved, "diagnostic.inconsistent"));
                ++checked;
                if (pair && pair->rates.principal) {
                    const auto& history = point.history();
                    const auto rows =
                        FlutterMode::normal_rows(history, pair->pair, work.stamp, trace, stop);
                    if (!rows)
                        return std::unexpected(rows.error());
                    const auto valid =
                        check_modal_normals(history.input().numerics(), pair->pair.eigenvalue,
                                            history.endpoint().parent->wake()->circulation().size(),
                                            *rows, trace, stop);
                    std::cout << "normal_candidate=" << i << " valid=" << valid.has_value()
                              << std::endl;
                    if (!valid)
                        return std::unexpected(valid.error());
                    ++passed;
                }
            }
            complete = true;
            std::cout << "checked=" << checked << " passed=" << passed << " diagnostic_only=true"
                      << std::endl;
            return std::unexpected(num::Failure(Code::Cancelled, "diagnostic.target"));
        } catch (...) {
            return std::unexpected(num::Failure(Code::InvalidInput, "diagnostic.exception"));
        }
    } run;
    SECTION("6") {
        run.target = 6;
    }
    SECTION("7") {
        run.target = 7;
    }
    SECTION("8") {
        run.target = 8;
    }
    if (!run.target)
        return;
    const auto dir = std::filesystem::current_path();
    const auto input = app::load_case(dir / "solve-flutter-wide-search.json");
    REQUIRE(input);
    const auto result = app::visit_flutter(*input, dir / "solve-flutter-wide-search.si", run);
    run.lap("finish");
    REQUIRE_FALSE(result);
    if (!run.complete)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    REQUIRE(result.error().code == Code::Cancelled);
    REQUIRE(run.checked > 0);
}
TEST_CASE("Native six metre per second physical residual audit",
          "[.ritz-audit][J1-D05][CS-02][J1-D07][N4-07]") {
    std::string label;
    SECTION("baseline") {
        label = "solve-flutter-extract";
    }
    SECTION("wider search") {
        label = "solve-flutter-wide-search";
    }
    if (label.empty())
        return;
    uvlas::numeric::EigenStamp stamp{};
    auto point = native_point(label, &stamp, 6);
    const auto batch = point->extract();
    if (!batch)
        FAIL(batch.error().cause.operation.data()
             << " code " << static_cast<int>(batch.error().cause.code) << " actions "
             << point->forward().used);
    REQUIRE_FALSE(batch->candidates.empty());
    for (std::size_t i = 0; i < batch->candidates.size(); ++i) {
        std::optional<uvlas::numeric::ResidualCheck> diagnostic;
        const auto candidate = point->check_right(*batch, i, 1, {}, &diagnostic);
        CAPTURE(i, point->forward().used, batch->candidates[i].value);
        if (!diagnostic) {
            if (!candidate)
                FAIL(candidate.error().operation.data()
                     << " code " << static_cast<int>(candidate.error().code));
            FAIL("Missing original residual");
        }
        const auto& r = *diagnostic;
        std::ostringstream message;
        message << std::scientific << std::setprecision(16) << "row " << r.row << " center "
                << r.center << " radius " << r.radius << " envelope " << r.envelope << " budget "
                << r.budget;
        INFO(message.str());
        REQUIRE(r.budget <= 1e-12);
        REQUIRE(r.envelope >= r.center);
        REQUIRE(r.envelope >= r.radius);
        REQUIRE(r.row < 908);
        if (candidate) {
            REQUIRE(r.envelope <= r.budget);
            REQUIRE(r.envelope == candidate->pair.residual_upper);
            REQUIRE(candidate->rates.principal);
            const auto rows = uvlas::io::FlutterMode::normal_rows(point->history(), candidate->pair,
                                                                  stamp, trace);
            if (!rows)
                FAIL(rows.error().operation.data()
                     << " code " << static_cast<int>(rows.error().code));
            REQUIRE(rows->size() ==
                    point->history().endpoint().parent->wake()->circulation().size());
            for (const auto& row : *rows) {
                for (const auto* frame : {&row.current, &row.scaled_previous}) {
                    for (const auto& component : *frame) {
                        REQUIRE(component.mapping >= 0);
                        REQUIRE(component.local >= 0);
                        std::cout << std::setprecision(17) << "candidate=" << i
                                  << " face=" << row.face.value << " frame="
                                  << (frame == &row.current ? "current" : "scaled_previous")
                                  << " part=" << (&component == &frame->front() ? "real" : "imag")
                                  << " center=" << component.center.convert_to<double>()
                                  << " local=" << component.local.convert_to<double>()
                                  << " mapping=" << component.mapping.convert_to<double>()
                                  << std::endl;
                    }
                }
            }
        } else {
            REQUIRE(candidate.error().code == Code::PrecisionUnresolved);
            REQUIRE(candidate.error().component == static_cast<uvlas::numeric::Index>(r.row));
            REQUIRE(r.envelope > r.budget);
        }
    }
}
TEST_CASE("Native physical recheck rejects a false mode after both bounded actions",
          "[.][CS-02][J1-D05][N4-07][N4-08]") {
    uvlas::numeric::EigenStamp stamp{};
    auto point = native_point("solve-flutter-extract", &stamp);
    uvlas::numeric::ArnoldiCandidates probe{};
    probe.stamp = stamp;
    probe.candidates.resize(1);
    auto& mode = probe.candidates.front();
    mode.vector.resize(point->diagonal().size());
    mode.vector.at(889) = 1.;
    ++probe.stamp.generation;
    auto stale = point->check_right(probe, 0, 1);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    probe.stamp = stamp;
    REQUIRE(point->forward().used == 0);
    auto check = point->check_right(probe, 0, 1);
    REQUIRE_FALSE(check);
    CAPTURE(check.error().operation.data());
    REQUIRE(check.error().code == Code::PrecisionUnresolved);
    REQUIRE(std::string_view(check.error().operation.data()) == "eigenpair.check");
    REQUIRE(point->forward().used == 2);
}
// Two real rotation blocks in four coordinates with identical Case scales.
// This manufactured operator exercises complex encoding, not J1 accuracy.
struct RotationProbe final : uvlas::numeric::PhysicalAction {
    uvlas::numeric::EigenStamp id{};
    std::size_t n{};
    std::array<std::size_t, 4> rows{};
    uvlas::numeric::EigenStamp stamp() const noexcept override {
        return id;
    }
    std::size_t order() const noexcept override {
        return n;
    }
    bool supports_two_word(uvlas::numeric::PairSide s) const noexcept override {
        return s == uvlas::numeric::PairSide::Right;
    }
    uvlas::numeric::Result<void> apply(uvlas::numeric::PairSide,
                                       std::span<const uvlas::numeric::WordPair> x,
                                       std::span<uvlas::numeric::BoundedWord> y,
                                       const std::stop_token&) const noexcept override {
        std::ranges::fill(y, uvlas::numeric::BoundedWord{});
        for (std::size_t i = 0; i < 2; ++i) {
            y[rows[i]].value = x[rows[i + 2]];
            y[rows[i + 2]].value = {-x[rows[i]].hi, -x[rows[i]].lo};
        }
        return {};
    }
};
std::vector<CheckedMode> manufactured_modes(const ModeBinding& binding, std::size_t order = 908,
                                            bool decaying = false, bool alternate = false) {
    namespace num = uvlas::numeric;
    RotationProbe action;
    action.id = binding.stamp;
    const auto& trial = binding.trial;
    const auto& policy = binding.policy;
    const auto diagonal = binding.diagonal;
    action.n = diagonal.size();
    REQUIRE(action.n == order);
    std::size_t filled = 0;
    for (std::size_t j = 0; j < action.n && filled < 4; ++j)
        if (diagonal[j] == diagonal.front())
            action.rows[filled++] = j;
    REQUIRE(filled == 4);
    num::ActionQuota quota{4, 0};
    std::vector<CheckedMode> roots;
    for (double sign : {1., -1.}) {
        std::vector<num::Multiplier> vector(action.n);
        for (std::size_t j = 0; j < 2; ++j) {
            const auto value = (alternate && j == 1 ? -1. : 1.) * diagonal.front() / 2;
            vector[action.rows[j]].real.hi = value;
            vector[action.rows[j + 2]].imag.hi = sign * value;
        }
        // The low word changes the growth interval. The exact physical
        // residual is nonzero and below the Case tolerance.
        const num::PhysicalPair p{action.id,
                                  num::PairSide::Right,
                                  {{0., 0.}, {sign, sign * (decaying ? -0x1p-70 : 0x1p-70)}},
                                  vector,
                                  diagonal,
                                  policy.multiplier};
        const auto accuracy = flutter_detail::accuracy_for(policy.checks, trial.branch);
        auto result = num::with_rates(
            num::check_eigenpair(action, p, accuracy, {action.n, trace.bytes, trace.integer_bits},
                                 quota),
            trial.step);
        REQUIRE(result);
        REQUIRE(result->pair.residual_upper > 0);
        if (decaying)
            REQUIRE(result->rates.principal->growth.upper < 0);
        else
            REQUIRE(result->rates.principal->growth.lower > 0);
        EndpointLoads loads{};
        for (auto* x : {&loads.real, &loads.imag}) {
            x->key = binding.key;
            x->origin = binding.origin;
            for (std::size_t j = 0; j < 6; ++j) {
                x->local[j] = {{sign * (x == &loads.real ? 1. : -1.), 0x1p-60},
                               0x1p-62,
                               static_cast<int>(j) - 3};
                x->mapping[j] = 0x1p-80;
                x->solve[j] = 0x1p-90;
            }
        }
        roots.push_back({std::move(result->pair), std::move(result->rates), loads});
    }
    REQUIRE(quota.used == 4);
    return roots;
}
TEST_CASE("Flutter checked modes preserve a conjugate pair and reject a mismatched trial",
          "[CS-02][J1-D05][J1-D07][N4-07]") {
    uvlas::numeric::EigenStamp stamp{};
    auto point = native_point("solve-flutter-scales-free-zero", &stamp, 6);
    const auto& data = point->history().input().plate().input().data();
    FlutterTrial trial{data.source.digest,
                       data.requirements.digest,
                       data.window->step,
                       data.branch,
                       stamp.generation,
                       0,
                       {},
                       data.speed};
    const auto policy = point->policy();
    std::vector<double> diagonal(point->diagonal().begin(), point->diagonal().end());
    const ModeBinding binding{trial,
                              policy,
                              stamp,
                              diagonal,
                              point->history().endpoint_key(),
                              point->history().endpoint().origin};
    // A restart rereads the policy without allocating a workspace.
    const auto raw = read_flutter_arnoldi(point->history().input(), diagonal.size(), admission);
    REQUIRE(raw);
    const auto grant = point->history().limits().flow.fixed_replay_bytes;
    REQUIRE(grant);
    REQUIRE(*grant > 0);
    REQUIRE(raw->limits.bytes ==
            policy.limits.bytes + 2 * (*grant) + diagonal.size() * sizeof(double));
    REQUIRE(policy.limits.bytes == policy.limits.combined_bytes);
    const ModeBinding restored_binding{trial,
                                       *raw,
                                       stamp,
                                       diagonal,
                                       point->history().endpoint_key(),
                                       point->history().endpoint().origin};
    point.reset();
    auto roots = manufactured_modes(binding);
    { // Synthetic regularity metadata accompanies the manufactured pair.
        using Kind = uvlas::numeric::BranchKind;
        constexpr std::size_t n = 236;
        const Rational ratio(17, 31);
        CaseHistory::Regularity proof{{Kind::Regular, {n, n}, {n, n}, ratio}, 4096, 321};
        auto save = [&] {
            return regular_spectrum_chunk(binding, roots, proof, n, trace, trace.bytes);
        };
        auto saved = save();
        REQUIRE(saved);
        const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
        const std::string label = "solve-flutter-scales-free-zero";
        auto source = uvlas::app::load_case(dir / (label + ".json"));
        REQUIRE(source);
        const auto& host = uvlas::app::acquisition;
        const StaticFileLimits files{
            {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
            host.manifest,
            host.manifest,
            host.manifest,
            256 * 1024};
        auto loaded_search = prepare_flutter_search(*source, dir / (label + ".si"), files);
        REQUIRE(loaded_search);
        auto& search = *loaded_search;
        const auto index = inspect_regular_spectrum(*saved, search, trace, trace.bytes);
        REQUIRE(index);
        REQUIRE(index->trial == trial);
        REQUIRE(index->count == 2);
        search.step += 1;
        REQUIRE_FALSE(inspect_regular_spectrum(*saved, search, trace, trace.bytes));
        search.step -= 1;
        auto other = *saved;
        other.name = "flutter_regular_v1_5";
        REQUIRE_FALSE(inspect_regular_spectrum(other, search, trace, trace.bytes));
        other = *saved;
        other.bytes.back() ^= 1;
        REQUIRE_FALSE(inspect_regular_spectrum(other, search, trace, trace.bytes));
        const auto capacity = saved->bytes.size();
        REQUIRE_FALSE(restore_mode_chunk(*saved, binding, 2, trace, capacity));
        REQUIRE_FALSE(restore_regular_spectrum(*saved, binding, 2, n - 1, trace, capacity));
        REQUIRE_FALSE(restore_regular_spectrum(*saved, binding, 2, n, trace, capacity - 1));
        auto loaded = restore_regular_spectrum(*saved, restored_binding, 2, n, trace, capacity);
        REQUIRE(loaded);
        REQUIRE(loaded->roots.size() == 2);
        REQUIRE(loaded->proof.rank.contraction == ratio);
        REQUIRE(loaded->proof.comparison_bytes == 4096);
        REQUIRE(loaded->proof.comparison_actions == 321);
        auto again = regular_spectrum_chunk(restored_binding, loaded->roots, loaded->proof, n,
                                            trace, capacity);
        REQUIRE(again);
        REQUIRE(again->bytes == saved->bytes);
        proof.rank.state.lower = n - 1;
        REQUIRE_FALSE(save());
        proof.rank.state.lower = n;
        proof.rank.augmented.upper = n + 1;
        REQUIRE_FALSE(save());
        proof.rank.augmented.upper = n;
        proof.rank.kind = Kind::Unresolved;
        REQUIRE_FALSE(save());
        proof.rank.kind = Kind::Regular;
        proof.rank.contraction.reset();
        REQUIRE_FALSE(save());
        for (int bad : {-1, 1, 2}) {
            proof.rank.contraction = bad;
            REQUIRE_FALSE(save());
        }
        proof.rank.contraction = ratio;
        proof.comparison_actions = 0;
        REQUIRE_FALSE(save());
    }
    const auto block = mode_chunk(binding, roots, trace, trace.bytes);
    REQUIRE(block);
    REQUIRE(block->name == "flutter_modes_v1_4");
    const auto bytes = block->bytes.size();
    const auto restored = restore_mode_chunk(*block, binding, 2, trace, bytes);
    REQUIRE(restored);
    REQUIRE(restored->size() == 2);
    for (std::size_t j = 0; j < 2; ++j) {
        const auto& x = restored->at(j);
        REQUIRE(x.rates.principal->growth == roots[j].rates.principal->growth);
        REQUIRE(x.rates.principal->angular_frequency ==
                roots[j].rates.principal->angular_frequency);
        REQUIRE(x.endpoint_loads.imag.local.back().center.lo == 0x1p-60);
        REQUIRE(x.endpoint_loads.real.local.front().exponent == -3);
        REQUIRE(x.endpoint_loads.real.mapping.back() == 0x1p-80);
        REQUIRE(x.endpoint_loads.imag.solve.front() == 0x1p-90);
    }
    const auto again = mode_chunk(binding, *restored, trace, bytes);
    REQUIRE(again);
    REQUIRE(*again == *block);
    REQUIRE_FALSE(mode_chunk(binding, roots, trace, bytes - 1));
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, trace, bytes - 1));
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 1, trace, bytes));
    auto wrong = binding;
    ++wrong.stamp.layout;
    REQUIRE_FALSE(restore_mode_chunk(*block, wrong, 2, trace, bytes));
    diagonal.front() *= 2;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, trace, bytes));
    diagonal.front() /= 2;
    ++trial.source[0];
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, trace, bytes));
    --trial.source[0];
    trial.step *= 2;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, trace, bytes));
    trial.step /= 2;
    std::stop_source cancel;
    cancel.request_stop();
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, trace, bytes, cancel.get_token()));
    auto tight = trace;
    tight.bytes = bytes;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, tight, bytes));
    auto damaged = *block;
    damaged.bytes[0] ^= 1;
    REQUIRE_FALSE(restore_mode_chunk(damaged, binding, 2, trace, bytes));
    const std::stop_token stop;
    pg::shell::history_detail::Work work{trace, stop};
    damaged.sha256 = pg::shell::history_detail::checksum(damaged.bytes, work);
    REQUIRE_FALSE(restore_mode_chunk(damaged, binding, 2, trace, bytes));
    damaged = *block;
    // Last load has 6 solve words before at most 7 padding bytes.
    std::fill_n(damaged.bytes.end() - 24, 16, 0xff);
    damaged.sha256 = pg::shell::history_detail::checksum(damaged.bytes, work);
    REQUIRE_FALSE(restore_mode_chunk(damaged, binding, 2, trace, bytes));
    auto altered = policy;
    altered.checks.normalization.observation++;
    const ModeBinding other{trial, altered, stamp, diagonal, binding.key, binding.origin};
    REQUIRE_FALSE(restore_mode_chunk(*block, other, 2, trace, bytes));
    auto shifted = binding;
    shifted.origin[0].lo = 0x1p-60;
    REQUIRE_FALSE(restore_mode_chunk(*block, shifted, 2, trace, bytes));
    auto moved = binding;
    ++moved.key.basis;
    REQUIRE_FALSE(restore_mode_chunk(*block, moved, 2, trace, bytes));
    auto bad = roots;
    bad[1].endpoint_loads.imag.local[3].exponent = std::numeric_limits<int>::min();
    REQUIRE_FALSE(mode_chunk(binding, bad, trace, bytes));
    bad = roots;
    bad[1].pair.vector.front().real.hi *= -1;
    REQUIRE_FALSE(mode_chunk(binding, bad, trace, bytes));
    bad = roots;
    bad[1].pair.vector.front().real.hi *= 2;
    REQUIRE_FALSE(mode_chunk(binding, bad, trace, bytes));
    bad = roots;
    bad[0].pair.residual_upper = 1.;
    REQUIRE_FALSE(mode_chunk(binding, bad, trace, bytes));
    bad = roots;
    bad[0].endpoint_loads.real.key.trial++;
    REQUIRE_FALSE(mode_chunk(binding, bad, trace, bytes));
    tight = trace;
    tight.nonzeros = 2 * diagonal.size() - 1;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, tight, bytes));
    tight = trace;
    tight.actions = bytes;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, tight, bytes));
    tight = trace;
    tight.integer_bits = 1;
    REQUIRE_FALSE(restore_mode_chunk(*block, binding, 2, tight, bytes));
    roots[0].pair.pivot++;
    REQUIRE_FALSE(mode_chunk(binding, roots, trace, bytes));
    roots[0].pair.pivot--;
    roots[0].rates.at_static_boundary = true;
    REQUIRE_FALSE(mode_chunk(binding, roots, trace, bytes));
    roots[0].rates.at_static_boundary = false;
    roots[0].endpoint_loads.real.solve[1] = -1;
    REQUIRE_FALSE(mode_chunk(binding, roots, trace, bytes));
}
// Fixed test fingerprints isolate the container and mode payload from the
// separate product policy for fingerprint generation and compatibility.
constexpr auto mode_file_bytes = 1ULL << 20;
constexpr ManifestLimits mode_manifest{
    uvlas::app::acquisition.input, 32ULL << 20, 2, 1, mode_file_bytes, mode_file_bytes};
namespace mode_disk = uvlas::io::checkpoint_detail;
constexpr mode_disk::DirectoryLimits mode_plan{mode_manifest, 32, 32, 1ULL << 26, 1ULL << 26};
Fingerprints mode_ids() {
    Fingerprints ids{};
    for (std::size_t j = 0; j < ids.size(); ++j)
        ids[j].fill(static_cast<unsigned char>(j + 1));
    return ids;
}
FlutterTrial mode_trial(const PlateFields& data) {
    REQUIRE(data.window);
    return {data.source.digest, data.requirements.digest, data.window->step, data.branch, 4, 0, {},
            data.speed};
}
TEST_CASE("Write checked modes to a committed directory", "[.mode-write][IO4-06][J1-D07]") {
    uvlas::numeric::EigenStamp stamp{};
    auto point = native_point("solve-flutter-scales-free-zero", &stamp, 6);
    const auto& h = point->history();
    const auto trial = mode_trial(h.input().plate().input().data());
    const ModeBinding binding{
        trial, point->policy(), stamp, point->diagonal(), h.endpoint_key(), h.endpoint().origin};
    const auto roots = manufactured_modes(binding);
    const auto chunk = mode_chunk(binding, roots, trace, mode_file_bytes);
    REQUIRE(chunk);
    REQUIRE(mode_disk::commit(std::filesystem::current_path(), 4, mode_ids(), std::span{&*chunk, 1},
                              mode_plan));
}
auto track_search(const std::string& label) {
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    auto source = uvlas::app::load_case(dir / (label + ".json"));
    REQUIRE(source);
    const auto& host = uvlas::app::acquisition;
    const StaticFileLimits files{
        {{1}, {2}, host.input, host.input, host.catalog, cap, prep, 500000000},
        host.manifest,
        host.manifest,
        host.manifest,
        256 * 1024};
    auto search = prepare_flutter_search(*source, dir / (label + ".si"), files);
    REQUIRE(search);
    return search;
}
TEST_CASE("Half-step comparison retains the common physical displacement space",
          "[IO4-06][J1-D07][N4-08]") {
    namespace num = uvlas::numeric;
    const checkpoint_detail::RequirementLimits rows{10000, 1ULL << 24, 10000000, admission.each};
    const num::SubspaceLimits bounds{{2, 100000}, trace.integer_bits, trace.bytes};
    const auto budget =
        num::ExecutionBudget::start(num::ExecutionBudget::Clock::now(), {120000000000ULL, 100});
    REQUIRE(budget);
    const auto restore = [&](const std::string& stem, unsigned speed, std::size_t order,
                             bool reverse = false) {
        const std::string label = "solve-flutter-" + stem + "free-plus";
        CAPTURE(label, speed);
        auto input = flutter_point(label, 1, speed, FlutterProgress(*budget));
        REQUIRE(input);
        auto search = track_search(label);
        auto d = history_diagonal(*input, *budget, admission.each, trace.bytes);
        REQUIRE(d);
        REQUIRE(d->size() == order);
        auto policy = read_flutter_arnoldi(*input, order, admission);
        REQUIRE(policy);
        const auto& data = input->plate().input().data();
        const auto trial = mode_trial(data);
        const ModeBinding binding{trial, *policy,         {3, 8, 4, 1, 2, 3, 4, 5},
                                  *d,    {3, 4, 1, 5, 8}, {}};
        auto modes = manufactured_modes(binding, order);
        if (policy->nev == 4) {
            auto additional = manufactured_modes(binding, order, true, true);
            modes.insert(modes.begin(), std::make_move_iterator(additional.begin()),
                         std::make_move_iterator(additional.end()));
        }
        if (reverse || stem == "mac-refined-")
            std::ranges::reverse(modes);
        const auto saved = mode_chunk(binding, modes, trace, mode_file_bytes);
        REQUIRE(saved);
        auto roots = restore_mode_chunk(*saved, binding, modes.size(), trace, mode_file_bytes);
        REQUIRE(roots);
        FlutterTrack track{trace, {modes.size(), bounds.search.actions}};
        auto added = track.restore(*search, *input, binding, *budget, std::move(*roots));
        if (!added)
            FAIL(added.error().operation.data()
                 << " code " << static_cast<int>(added.error().code));
        auto cfg = run_limits();
        cfg.wake_intervals = data.window->intervals;
        auto controls = history_controls(cfg);
        const auto tolerance = material_transport(input->numerics(), trial.step);
        REQUIRE(tolerance);
        controls.endpoint.flow.growth.transport = *tolerance;
        struct Owner {
            StaticInput input;
            FlutterSearch search;
            FlutterTrack track;
            StaticRunLimits cfg;
            j1::TransientControls controls;
            RefinementPoint view() const& {
                return {input, search, track.points().front(), cfg, controls};
            }
        };
        return Owner{std::move(*input), std::move(*search), std::move(track), std::move(cfg),
                     std::move(controls)};
    };
    {
        const auto baseline = restore("krylov-", 6, 908);
        const auto more = restore("krylov-count-", 6, 908);
        const auto larger = restore("krylov-large-", 6, 908);
        const auto changed = restore("krylov-count-changed-", 6, 908);
        constexpr auto count = RefinementAxis::RequestedRoots;
        constexpr auto space = RefinementAxis::KrylovDimension;
        const auto x = baseline.view(), y = more.view(), z = larger.view();
        REQUIRE(x.point.roots.size() == 2);
        REQUIRE(y.point.roots.size() == 4);
        const num::RootGroup retained{{1, 0}, {3, 2}};
        const auto paired = compare_steps(x, y, trace, rows, bounds, {}, count, &retained);
        if (!paired)
            FAIL(paired.error().operation.data() << " " << static_cast<int>(paired.error().code));
        REQUIRE(paired->displacement.angles == std::vector{num::AngleDecision::Within});
        REQUIRE(paired->pairs.size() == 4);
        for (std::size_t k = 0; k < 4; ++k) {
            const auto& pair = paired->pairs[k];
            REQUIRE(pair.coarse == k / 2);
            REQUIRE(pair.fine == 2 + k % 2);
            REQUIRE(pair.growth_difference);
            REQUIRE(pair.growth_difference->lower == 0);
            REQUIRE(pair.growth_difference->upper == 0);
            REQUIRE(paired->loads(x.point, y.point, k, trace));
            REQUIRE_FALSE(paired->loads(x.point, z.point, k, trace));
        }
        REQUIRE(compare_steps(x, z, trace, rows, bounds, {}, space));
        REQUIRE_FALSE(compare_steps(z, x, trace, rows, bounds, {}, space));
        REQUIRE_FALSE(compare_steps(x, x, trace, rows, bounds, {}, space));
        REQUIRE_FALSE(compare_steps(x, y, trace, rows, bounds, {}, count));
        REQUIRE_FALSE(compare_steps(x, y, trace, rows, bounds, {}, space, &retained));
        REQUIRE_FALSE(compare_steps(x, changed.view(), trace, rows, bounds, {}, count, &retained));
        REQUIRE_FALSE(compare_steps(z, y, trace, rows, bounds, {}, count, &retained));
        REQUIRE_FALSE(
            compare_steps(x, y, trace, rows, bounds, {}, RefinementAxis::Duration, &retained));
        for (const num::RootGroup& invalid :
             {num::RootGroup{{0, 0}, {2, 3}}, num::RootGroup{{0, 1}, {2, 2}},
              num::RootGroup{{0, 1}, {2, 4}}, num::RootGroup{{0}, {2, 3}}, num::RootGroup{}}) {
            REQUIRE_FALSE(compare_steps(x, y, trace, rows, bounds, {}, count, &invalid));
        }
        std::stop_source cancelled;
        cancelled.request_stop();
        const auto stopped =
            compare_steps(x, y, trace, rows, bounds, cancelled.get_token(), count, &retained);
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == num::Code::Cancelled);
    }
    const auto coarse = restore("", 6, 908);
    auto fine = restore("refined-", 6, 948);
    const auto a = coarse.view(), b = fine.view();
    const auto longer = restore("long-", 6, 928);
    const auto twice = restore("double-", 6, 948);
    const auto duration = [&](RefinementPoint x, RefinementPoint y) {
        return compare_steps(x, y, trace, rows, bounds, {}, RefinementAxis::Duration);
    };
    for (const auto& extended : {longer.view(), twice.view()}) {
        const auto retained = duration(a, extended);
        if (!retained)
            FAIL(retained.error().operation.data()
                 << " code " << static_cast<int>(retained.error().code));
        REQUIRE(retained->pairs.size() == 4);
        REQUIRE(retained->displacement.angles == std::vector{num::AngleDecision::Within});
        for (const auto& pair : retained->pairs) {
            REQUIRE(pair.growth_difference);
            REQUIRE(pair.growth_difference->lower == 0);
            REQUIRE(pair.growth_difference->upper == 0);
        }
        REQUIRE(retained->loads(a.point, extended.point, 0, trace));
        REQUIRE_FALSE(compare_steps(a, extended, trace, rows, bounds));
        REQUIRE_FALSE(duration(extended, a));
    }
    auto left = duration(a, longer.view()), right = duration(longer.view(), twice.view());
    REQUIRE(left);
    REQUIRE(right);
    using T = ChangeTrend;
    const auto trend = [&](std::size_t i, std::size_t j) {
        return compare_three_levels({*left, i}, {*right, j}, a.point, longer.view().point,
                                    twice.view().point, trace);
    };
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j) {
            const auto result = trend(i, j);
            if (i % 2 != j / 2) {
                REQUIRE_FALSE(result);
                REQUIRE(result.error().code == num::Code::StaleGeneration);
                continue;
            }
            REQUIRE(result);
            REQUIRE(result->growth == T::Unchanged);
            const bool same = i / 2 == i % 2 && j / 2 == j % 2;
            REQUIRE(result->turns.has_value() == same);
            REQUIRE(result->angular_frequency == (same ? T::Unchanged : T::Unresolved));
        }
    const auto reordered = restore("long-", 6, 928, true);
    const auto shifted = duration(reordered.view(), twice.view());
    REQUIRE(shifted);
    REQUIRE_FALSE(compare_three_levels({*left, 0}, {*shifted, 0}, a.point, longer.view().point,
                                       twice.view().point, trace));
    REQUIRE_FALSE(left->loads(a.point, reordered.view().point, 0, trace));
    TrackedSpectrum altered{};
    altered.trial = longer.view().point.trial;
    altered.roots = longer.view().point.roots;
    altered.roots[0].pair.vector.front().real.lo += 0x1p-100;
    REQUIRE_FALSE(left->loads(a.point, altered, 0, trace));
    REQUIRE_FALSE(trend(4, 0));
    REQUIRE_FALSE(trend(0, 4));
    std::stop_source interrupted;
    interrupted.request_stop();
    const auto cancelled_trend =
        compare_three_levels({*left, 0}, {*right, 0}, a.point, longer.view().point,
                             twice.view().point, trace, interrupted.get_token());
    REQUIRE_FALSE(cancelled_trend);
    REQUIRE(cancelled_trend.error().code == num::Code::Cancelled);
    ++left->fine_source.stamp.generation;
    REQUIRE_FALSE(trend(0, 0));
    --left->fine_source.stamp.generation;
    right->axis = RefinementAxis::Step;
    REQUIRE_FALSE(trend(0, 0));
    right->axis = RefinementAxis::Duration;
    // Feed exact differences and overlapping enclosures into the classifier.
    using I = num::RateInterval;
    const auto check_trend = [&](I x, I y, T expected) {
        left->pairs[0].growth_difference = x;
        right->pairs[0].growth_difference = y;
        left->pairs[0].phase->angular_difference = x;
        right->pairs[0].phase->angular_difference = y;
        const auto result = trend(0, 0);
        REQUIRE(result);
        REQUIRE(result->growth == expected);
        REQUIRE(result->angular_frequency == expected);
    };
    left->pairs[0].growth_difference = I{2, 1};
    auto invalid = trend(0, 0);
    REQUIRE_FALSE(invalid);
    REQUIRE(invalid.error().code == num::Code::InvalidInput);
    auto trend_limits = trace;
    trend_limits.integer_bits = 1;
    const auto limited_trend = compare_three_levels(
        {*left, 0}, {*right, 0}, a.point, longer.view().point, twice.view().point, trend_limits);
    REQUIRE_FALSE(limited_trend);
    REQUIRE(limited_trend.error().code == num::Code::ResourceExceeded);
    check_trend({-4, -3}, {-2, -1}, T::Shrinking);
    check_trend({1, 2}, {3, 4}, T::Growing);
    check_trend({-2, -1}, {-4, -3}, T::Growing);
    check_trend({3, 4}, {1, 2}, T::Shrinking);
    check_trend({-2, -1}, {1, 2}, T::Reversed);
    check_trend({1, 2}, {0, 0}, T::Settled);
    check_trend({0, 0}, {1, 2}, T::Departed);
    check_trend({1, 1}, {1, 1}, T::Equal);
    check_trend({1, 2}, {2, 3}, T::Unresolved);
    check_trend({0, 1}, {2, 3}, T::Unresolved);
    left->pairs[0].phase->coarse_turns = 1;
    right->pairs[0].phase->coarse_turns = -1;
    const auto lifted = trend(0, 0);
    REQUIRE(lifted);
    REQUIRE(lifted->turns);
    REQUIRE(lifted->turns->first == 0);
    REQUIRE(lifted->turns->middle == -1);
    right->pairs[0].phase->coarse_turns = 2;
    REQUIRE_FALSE(trend(0, 0));
    const auto two = restore("two-", 6, 908), four = restore("four-", 6, 948),
               eight = restore("eight-", 6, 1028);
    auto h1 = compare_steps(two.view(), four.view(), trace, rows, bounds);
    auto h2 = compare_steps(four.view(), eight.view(), trace, rows, bounds);
    REQUIRE(h1);
    REQUIRE(h2);
    // The synthetic multipliers are +/-i, so switching conjugates on
    // each edge changes the winding on both time refinements.
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j) {
            const auto result = compare_three_levels({*h1, i}, {*h2, j}, two.view().point,
                                                     four.view().point, eight.view().point, trace);
            if (i % 2 != j / 2) {
                REQUIRE_FALSE(result);
                continue;
            }
            REQUIRE(result);
            REQUIRE(result->turns);
            REQUIRE(result->growth == T::Growing);
            const int x = two.view().point.roots[i / 2].pair.eigenvalue.imag.hi > 0 ? 1 : -1;
            const int y = four.view().point.roots[i % 2].pair.eigenvalue.imag.hi > 0 ? 1 : -1;
            const int z = eight.view().point.roots[j % 2].pair.eigenvalue.imag.hi > 0 ? 1 : -1;
            const int p = x == y ? 0 : y, q = y == z ? 0 : z;
            REQUIRE(result->turns->middle == q);
            REQUIRE(result->turns->first == p + 2 * q);
            REQUIRE(result->angular_frequency == (x == y ? T::Growing : T::Reversed));
        }
    REQUIRE_FALSE(duration(a, a));
    REQUIRE_FALSE(duration(a, b));
    REQUIRE_FALSE(duration(restore("window-", 6, 908).view(), longer.view()));
    REQUIRE_FALSE(duration(restore("wind-", 6, 908).view(), longer.view()));
    REQUIRE_FALSE(duration(restore("si-", 6, 908).view(), longer.view()));
    REQUIRE_FALSE(duration(restore("search-", 6, 908).view(), longer.view()));
    const auto compared = compare_displacements(a, b, trace, rows, bounds);
    if (!compared)
        FAIL(compared.error().operation.data()
             << " code " << static_cast<int>(compared.error().code));
    REQUIRE(compared->groups.size() == 1);
    REQUIRE(compared->groups.front().reference == std::vector<std::size_t>{0, 1});
    REQUIRE(compared->groups.front().observed == std::vector<std::size_t>{0, 1});
    REQUIRE(compared->angles == std::vector{num::AngleDecision::Within});
    const auto phases = compare_steps(a, b, trace, rows, bounds);
    REQUIRE(phases);
    REQUIRE(phases->pairs.size() == 4);
    for (std::size_t k = 0; k < 4; ++k) {
        const auto& link = phases->pairs[k];
        REQUIRE(link.group == 0);
        REQUIRE(link.coarse == k / 2);
        REQUIRE(link.fine == k % 2);
        REQUIRE(link.growth_difference);
        REQUIRE(link.growth_difference->lower > 0);
        REQUIRE(link.growth_difference->upper <
                Rational(1, boost::multiprecision::cpp_int(1) << 67));
        REQUIRE(link.phase);
        const auto load = phases->loads(a.point, b.point, k, trace);
        REQUIRE(load);
        // The opposite signs change the complex phase, not the axis.
        // The exact vectors, before adding widths, are collinear.
        for (const auto* channel : {&load->force, &load->moment}) {
            REQUIRE(channel->mac);
            REQUIRE(channel->mac->lower > 0);
            REQUIRE(channel->mac->lower < 1);
            REQUIRE(channel->mac->upper == 1);
            if (link.coarse == link.fine) {
                REQUIRE(channel->transfer);
                REQUIRE(channel->transfer->real.lower > 0);
                REQUIRE(channel->transfer->imag.lower <= 0);
                REQUIRE(channel->transfer->imag.upper >= 0);
            }
        }
        // Both manufactured spectra use ±i. For opposite signs the
        // coarse frequency must wrap by one turn relative to the fine.
        const int turns = link.coarse == link.fine ? 0 : link.fine == 0 ? 1 : -1;
        REQUIRE(link.phase->coarse_turns == turns);
        const auto& c = link.phase->coarse_hz;
        const auto& f = link.phase->fine_hz;
        const auto hz = turns == 0 ? 1 : 3;
        REQUIRE(c.lower <= hz);
        REQUIRE(c.upper >= hz);
        REQUIRE(f.lower <= 2);
        REQUIRE(f.upper >= 2);
    }
    REQUIRE_FALSE(phases->loads(b.point, a.point, 0, trace));
    REQUIRE_FALSE(phases->loads(a.point, b.point, 4, trace));
    REQUIRE_FALSE(phases->loads(a.point, restore("duration-", 6, 928).view().point, 0, trace));
    // A unit MAC threshold separates independent complex conjugates, including
    // when the fine spectrum was saved in the opposite order.
    const auto strong_a = restore("mac-", 6, 908), strong_b = restore("mac-refined-", 6, 948);
    const auto strong = compare_steps(strong_a.view(), strong_b.view(), trace, rows, bounds);
    REQUIRE(strong);
    REQUIRE(strong->pairs.size() == 2);
    for (const auto& link : strong->pairs) {
        REQUIRE(link.coarse != link.fine);
        REQUIRE(link.phase);
        REQUIRE(link.phase->coarse_turns == 0);
    }
    for (std::size_t k = 0; k < strong->pairs.size(); ++k) {
        const auto load = strong->loads(strong_a.view().point, strong_b.view().point, k, trace);
        REQUIRE(load);
        REQUIRE(load->force.transfer);
        REQUIRE(load->moment.transfer);
        REQUIRE(load->force.transfer->real.lower > 0);
        REQUIRE(load->moment.transfer->real.lower > 0);
    }
    REQUIRE(strong->displacement.groups.size() == 2);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& g = strong->displacement.groups[i];
        REQUIRE(g.reference.size() == 1);
        REQUIRE(g.observed == std::vector<std::size_t>{1 - g.reference[0]});
        REQUIRE(strong->displacement.angles.at(i) == num::AngleDecision::Within);
    }
    // Cross-step matches must never relax the ordinary same-Case gate.
    REQUIRE_FALSE(
        FlutterMode::match(a.point.modes, b.point.modes, a.search, bounds.search, bounds.bits));
    const auto ids = [&](RefinementPoint p) {
        return flutter_fingerprints(p.input, p.cfg, p.controls, std::nullopt, trace, rows);
    };
    const auto old = ids(a), now = ids(b);
    REQUIRE(old);
    REQUIRE(now);
    REQUIRE(old->at(4) != now->at(4));
    const auto stale = [&](RefinementPoint l, RefinementPoint r) {
        const auto rejected = compare_displacements(l, r, trace, rows, bounds);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::StaleGeneration);
    };
    stale(a, a);
    stale(b, a);
    stale(a, {b.input, b.search, a.point, b.cfg, b.controls});
    stale(restore("", 7, 908).view(), b);
    stale(a, restore("duration-", 6, 928).view());
    for (auto label : {"law-", "wind-", "window-", "si-", "search-", "support-"}) {
        CAPTURE(label);
        stale(restore(label, 6, 908).view(), b);
    }
    fine.search.mac_minimum = 1;
    stale(a, b);
    fine.search.mac_minimum = 0;
    fine.controls.endpoint.flow.growth.transport->trapezoid[0] += 1.;
    stale(a, b);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = compare_displacements(a, b, trace, rows, bounds, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto small = bounds;
    small.search.roots = 1;
    const auto denied = compare_displacements(a, b, trace, rows, small);
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::ResourceExceeded);
}
TEST_CASE("Read checked modes without solving the previous equilibrium",
          "[.mode-read][IO4-06][J1-D07]") {
    const auto root = std::filesystem::current_path();
    const std::string label = "solve-flutter-scales-free-zero";
    const auto search = track_search(label);
    const auto clock = uvlas::numeric::ExecutionBudget::start(
        uvlas::numeric::ExecutionBudget::Clock::now(), {120000000000ULL, 100});
    REQUIRE(clock);
    const auto input = flutter_point(label, 1, 6, FlutterProgress(*clock));
    REQUIRE(input);
    const auto& data = input->plate().input().data();
    const auto trial = mode_trial(data);
    const auto policy = read_flutter_arnoldi(*input, 908, admission);
    REQUIRE(policy);
    // Independent expected layout, stamp and origin of this fixture. Do not
    // consult the previous solver, a reconstructed history or saved scales.
    std::array<double, 908> d{};
    for (std::size_t i = 0; i < d.size(); ++i)
        d[i] = fixture_scale(i);
    for (const auto& q : data.moment_origin)
        REQUIRE(q == 0);
    // The operating trial starts at 6. material_model and CaseHistory
    // each advance its trial ID once, independently of attempt number 4.
    const ModeBinding binding{trial, *policy, {3, 8, 4, 1, 2, 3, 4, 5}, d, {3, 4, 1, 5, 8}, {}};
    auto saved = mode_disk::acquire_selected(root / "checkpoint-4", mode_ids(), mode_plan);
    REQUIRE(saved);
    REQUIRE(saved->saved.number == 4);
    REQUIRE(saved->chunks.size() == 1);
    auto operating = binding;
    operating.key.trial = operating.stamp.trial = 6;
    const auto wrong =
        restore_mode_chunk(saved->chunks.front(), operating, 2, trace, mode_file_bytes);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().code == Code::CheckpointIncompatible);
    auto restored = restore_mode_chunk(saved->chunks.front(), binding, 2, trace, mode_file_bytes);
    REQUIRE(restored);
    REQUIRE(restored->size() == 2);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& x = restored->at(i);
        const auto sign = i == 0 ? 1. : -1.;
        REQUIRE(x.pair.eigenvalue.imag.lo == sign * 0x1p-70);
        REQUIRE(x.rates.principal);
        REQUIRE(x.rates.principal->growth.lower > 0);
        REQUIRE(x.endpoint_loads.imag.local.back().center.hi == -sign);
        REQUIRE(x.endpoint_loads.real.mapping.front() == 0x1p-80);
    }
    FlutterTrack track{trace, {2, 100000}};
    REQUIRE(track.restore(*search, *input, binding, *clock, std::move(*restored)));
    REQUIRE(track.points().size() == 1);
    REQUIRE(track.points().front().modes.size() == 2);
    REQUIRE_FALSE(track.points().front().regularity);
    auto encoded = mode_chunk(binding, track.points().front().roots, trace, mode_file_bytes);
    REQUIRE(encoded);
    REQUIRE(*encoded == saved->chunks.front());
    REQUIRE(mode_disk::commit(root, 5, mode_ids(), std::span{&*encoded, 1}, mode_plan));
}
namespace {
void capture_test_point(const std::string& label, const FlutterTrial& trial,
                        FlutterProgress& progress, CaseHistory::Parent& parent, FlutterQueue& queue,
                        FlutterTrack& track, uvlas::app::FlutterArchive& archive, bool crossing,
                        std::vector<TrackedSpectrum>* synthetic) {
    namespace num = uvlas::numeric;
    auto input = flutter_point(label, trial.branch, trial.speed, progress);
    REQUIRE(input);
    if (!progress.window()) {
        const auto clock = num::ExecutionBudget::start(progress.start, input->numerics().execution);
        REQUIRE(clock);
        progress = FlutterProgress(*clock);
    }
    auto cfg = run_limits();
    cfg.wake_intervals = input->plate().input().data().window->intervals;
    const auto controls = history_controls(cfg);
    const uvlas::coupled::transfer::Key k{1, trial.attempt, input->plate().input().data().shell, 1,
                                          1};
    auto result = parent
                      ? CaseHistory::continue_flutter(std::move(*input), k, cfg, controls, *parent)
                      : CaseHistory::prepare_flutter(std::move(*input), k, cfg, controls);
    REQUIRE(result);
    auto& h = **result;
    const auto used = h.execution();
    REQUIRE(used);
    progress.iterations += used->spent.iterations;
    parent = h.anchor();
    const auto key = h.endpoint_key();
    auto d = h.history_diagonal(admission.each, trace.bytes);
    REQUIRE(d);
    const auto policy = read_flutter_arnoldi(h.input(), h.order(), admission);
    REQUIRE(policy);
    const ModeBinding binding{trial, *policy, {key.model, key.trial, key.generation, 1, 1, 1, 1, 1},
                              *d,    key,     h.endpoint().origin};
    // Synthetic regularity and right pairs are confined to these tests.
    // Reverse the two conjugates on the growing side of a group crossing.
    auto roots = manufactured_modes(binding, h.order(), crossing && !trial.parent);
    if (policy->nev == 4) {
        auto extra = manufactured_modes(binding, h.order(), true, true);
        roots.insert(roots.begin(), std::make_move_iterator(extra.begin()),
                     std::make_move_iterator(extra.end()));
    }
    if (crossing && trial.parent)
        std::ranges::reverse(roots);
    const auto n = regular_spectrum_order(h.input());
    REQUIRE(n);
    const CaseHistory::Regularity proof{
        {num::BranchKind::Regular, {*n, *n}, {*n, *n}, Rational(17, 31)}, 4096, 321};
    if (synthetic) {
        TrackedSpectrum point{trial, roots, {}, {}, {}, proof};
        for (const auto& root_mode : point.roots) {
            auto field = FlutterMode::prepare(h, root_mode.pair, binding.stamp, trace);
            REQUIRE(field);
            point.modes.push_back(std::move(*field));
        }
        synthetic->push_back(std::move(point));
    }
    REQUIRE(track.append(
        archive.search, trial, h, binding.stamp, roots.size(),
        [&](std::size_t i) -> num::Result<CheckedMode> { return std::move(roots.at(i)); }, {},
        proof));
    REQUIRE(archive.capture(h, binding, track.points().back(), {}));
    REQUIRE(queue.submit(trial, trial.from ? FlutterReport::Corrected : FlutterReport::Seed));
}
void save_two_point_session(const std::filesystem::path& root, const std::string& label,
                            std::vector<TrackedSpectrum>* synthetic = nullptr, unsigned first = 6) {
    namespace app = uvlas::app;
    namespace fs = std::filesystem;
    auto source = app::load_case(root / "case.json");
    REQUIRE(source);
    FlutterProgress progress;
    auto session =
        app::prepare_flutter_session(*source, root / "source.si", nullptr, progress.start);
    if (!session)
        FAIL(session.error().operation.data());
    REQUIRE(session->archive);
    auto& archive = *session->archive;
    auto queue = FlutterQueue::make(archive.search, archive.queue);
    REQUIRE(queue);
    FlutterTrack track{trace, {4, 100000}};
    CaseHistory::Parent parent;
    for (unsigned speed : {first, first + 1}) {
        auto next = queue->next();
        REQUIRE(next);
        REQUIRE(*next);
        const auto& trial = **next;
        REQUIRE(trial.speed == speed);
        capture_test_point(label, trial, progress, parent, *queue, track, archive, false,
                           synthetic);
        auto saved = archive.publish(*queue, track, progress, {});
        if (!saved)
            FAIL(saved.error().operation.data()
                 << " code " << static_cast<int>(saved.error().code));
        REQUIRE(fs::exists(root / "history") == (speed == first + 1));
    }
    REQUIRE(fs::is_directory(root / "history" / "checkpoint-2"));
    REQUIRE_FALSE(archive.publish(*queue, track, progress, {}));
}
} // namespace
TEST_CASE("A fresh process rechecks both groups and visits only pending branch points",
          "[.flutter-group-process][CS-02][J1-D07][J1-D08][IO4-06]") {
    namespace app = uvlas::app;
    namespace fs = std::filesystem;
    namespace num = uvlas::numeric;
    const auto root = fs::current_path();
    const auto si = root / "source.si";
    const auto checked = app::load_case(root / "case.json");
    REQUIRE(checked);
    const auto validated = num::ExecutionBudget::Clock::now();
    auto session = app::prepare_flutter_session(*checked, si, nullptr, validated);
    REQUIRE(session);
    REQUIRE(session->archive);
    auto& archive = *session->archive;
    const auto capacity = archive.limits.manifest.chunk_bytes;
    // Synthetic qualifications only. The public archive takes no such
    // evidence, and must not consume this as a physically certified run.
    const FlutterScanEvidence evidence{
        [](const TrackedSpectrum& p, std::size_t j) -> num::Result<ModeQualification> {
            return ModeQualification{Rational(0x1p-75),
                                     p.roots.at(j).rates.kind == num::RootKind::Oscillatory};
        },
        {},
        [](const TrackedSpectrum& a, const TrackedSpectrum& b,
           const num::RootGroup& group) -> num::Result<bool> {
            return a.trial.branch == b.trial.branch && a.trial.attempt == b.trial.parent &&
                   group.reference.size() == 2 && group.observed.size() == 2;
        }};
    FlutterTrack track{trace, {2, 100000}};
    auto queue = FlutterQueue::make(archive.search, archive.queue);
    REQUIRE(queue);
    std::vector<CaseHistory::Parent> parents(archive.search.covered_branches.size());
    REQUIRE(parents.size() == 2);
    FlutterProgress progress;
    progress.start = validated;
    const std::string label = "solve-flutter-visit-group-free-zero";
    std::uint64_t cut{};
    std::vector<CheckpointChunk> prefix;
    if (fs::exists(root / "restart")) {
        std::ifstream file_in(root / "restart");
        REQUIRE(file_in >> cut);
        REQUIRE(cut >= 1);
        REQUIRE(cut <= 4);
        const auto input = flutter_point(label, 1, 6, progress);
        REQUIRE(input);
        auto saved = acquire_flutter(root / ("checkpoint-" + std::to_string(cut)), archive.ids,
                                     archive.limits, FlutterContents::AllPoints, validated,
                                     input->numerics().execution);
        REQUIRE(saved);
        REQUIRE(saved->saved.number == cut);
        auto resumed =
            app::restore_sweep(*checked, si, saved->schedule, saved->spectra, saved->points,
                               saved->budget, capacity, {}, CaseHistory::AnchorSlot::Trial);
        if (!resumed)
            FAIL(resumed.error().operation.data()
                 << " code " << static_cast<int>(resumed.error().code));
        REQUIRE(resumed->trials.size() == cut);
        queue = resume_flutter_queue(archive.search, archive.queue, resumed->trials,
                                     saved->schedule, trace, capacity);
        REQUIRE(queue);
        parents = std::move(resumed->parents);
        track = std::move(resumed->track);
        progress = FlutterProgress(saved->budget);
        prefix = std::move(saved->critical);
        REQUIRE_FALSE(restore_flutter_scan_chunks(prefix, track, archive.queue, trace, capacity));
        REQUIRE(resume_flutter_group_scans(prefix, cut, track, archive.queue, trace, capacity,
                                           evidence));
        archive.points = std::move(saved->points);
        archive.spectra = std::move(saved->spectra);
        for (const auto* blocks : {&archive.points, &archive.spectra})
            for (const auto& chunk : *blocks) {
                REQUIRE(chunk.bytes.size() <= archive.remaining);
                archive.remaining -= chunk.bytes.size();
            }
    }
    std::ofstream visited(root / "visited");
    for (;;) {
        auto next = queue->next();
        REQUIRE(next);
        if (!*next)
            break;
        const auto& t = **next;
        REQUIRE(t.attempt == track.points().size() + 1);
        REQUIRE(t.attempt > cut);
        visited << t.attempt << '\n';
        const auto& branches = archive.search.covered_branches;
        const auto index = std::ranges::find(branches, t.branch) - branches.begin();
        auto& parent = parents.at(static_cast<std::size_t>(index));
        REQUIRE(bool(parent) == t.from.has_value());
        capture_test_point(label, t, progress, parent, *queue, track, archive, true, nullptr);
        auto scans = flutter_scan_chunks(track, archive.queue, trace, capacity, {}, evidence);
        REQUIRE(scans);
        auto budget = progress.checkpoint_budget();
        REQUIRE(budget);
        auto published =
            commit_flutter(root, t.attempt, archive.ids, archive.search, *queue, archive.points,
                           archive.spectra, *scans, *budget, trace, archive.limits);
        if (!published)
            FAIL(published.error().operation.data()
                 << " code " << static_cast<int>(published.error().code));
    }
    for (const auto& point : track.points()) {
        REQUIRE(point.conjugates.real.empty());
        REQUIRE(point.conjugates.nonreal.size() == 1);
        const auto& family = point.conjugates.nonreal.front();
        REQUIRE(family.balanced());
        REQUIRE(family.positive.size() == 1);
        REQUIRE(family.positive.front() == (point.trial.parent ? 1 : 0));
        REQUIRE(family.direction == DirectionEvidence::ExactConjugate);
    }
    REQUIRE(track.points().size() == 4);
    std::vector<GroupCriticalScan> groups;
    if (cut) {
        auto resumed = resume_flutter_group_scans(prefix, cut, track, archive.queue, trace,
                                                  capacity, evidence);
        REQUIRE(resumed);
        groups = std::move(*resumed);
    } else {
        for (unsigned seed : {1U, 2U}) {
            auto full =
                track.scan_groups(seed, archive.queue, evidence.qualify, evidence.confirm_group);
            REQUIRE(full);
            groups.push_back(std::move(*full));
        }
    }
    REQUIRE(groups.size() == 2);
    std::ofstream out(root / "intervals");
    for (const auto& g : groups) {
        REQUIRE_FALSE(g.interrupted);
        REQUIRE(g.intervals.size() == 1);
        const auto& hit = g.intervals.front();
        REQUIRE(hit.lower.speed == 6);
        REQUIRE(hit.upper.speed == 7);
        REQUIRE(hit.lower.growth.upper < 0);
        REQUIRE(hit.upper.growth.lower > 0);
        out << g.seed.branch << ' ' << g.seed.attempt << '\n';
        for (const auto* end : {&hit.lower, &hit.upper}) {
            REQUIRE(end->members == std::vector<std::size_t>{0, 1});
            out << end->attempt << ' ' << end->speed << ' ' << end->growth.lower << ' '
                << end->growth.upper << '\n';
        }
    }
    REQUIRE(out.flush().good());
    REQUIRE(visited.flush().good());
}

TEST_CASE("Prepare a two-point archive for the public flutter resume test",
          "[.public-flutter-save][CS-02][CS-03][IO4-06][J1-D08]") {
    save_two_point_session(std::filesystem::current_path(), "solve-flutter-archive-free-zero");
}
TEST_CASE("Prepare a two-point archive with an offset moment origin and backward check",
          "[.public-flutter-offset][CS-02][CS-03][IO4-06][J1-D08]") {
    save_two_point_session(std::filesystem::current_path(),
                           "solve-flutter-archive-offset-free-zero");
}
TEST_CASE("Prepare a completed continuation with no physical coverage proof",
          "[.public-flutter-terminal][CS-02][CS-03][IO4-06][J1-D08]") {
    save_two_point_session(std::filesystem::current_path(),
                           "solve-flutter-archive-terminal-free-zero");
}
namespace {
void compare_sessions(RefinementAxis axis) {
    namespace app = uvlas::app;
    namespace fs = std::filesystem;
    namespace num = uvlas::numeric;
    using Clock = num::ExecutionBudget::Clock;
    const auto root =
        fs::temp_directory_path() /
        ("uvlas-refinement-" + std::to_string(Clock::now().time_since_epoch().count()));
    REQUIRE(fs::create_directory(root));
    struct Cleanup {
        fs::path path;
        ~Cleanup() {
            std::error_code ec;
            fs::remove_all(path, ec);
        }
    } cleanup{root};
    const auto make = [&](const std::string& label) {
        const auto dir = root / label;
        REQUIRE(fs::create_directory(dir));
        const auto fixture = fs::path(UVLAS_PLATE_INPUTS);
        REQUIRE(fs::copy_file(fixture / (label + ".json"), dir / "case.json"));
        REQUIRE(fs::copy_file(fixture / (label + ".si"), dir / "source.si"));
        return dir;
    };
    const bool count = axis == RefinementAxis::RequestedRoots;
    const bool extraction = extraction_axis(axis);
    const bool step = axis == RefinementAxis::Step;
    const std::string coarse = extraction ? "solve-flutter-archive-base-free-zero"
                               : step     ? "solve-flutter-archive-two-free-zero"
                                          : "solve-flutter-archive-free-zero",
                      fine = count        ? "solve-flutter-archive-count-free-zero"
                             : extraction ? "solve-flutter-archive-space-free-zero"
                             : step       ? "solve-flutter-archive-four-free-zero"
                                          : "solve-flutter-archive-long-free-zero",
                      last = step ? "solve-flutter-archive-eight-free-zero"
                                  : "solve-flutter-archive-double-free-zero";
    const auto left = make(coarse), right = make(fine);
    const auto a = app::load_case(left / "case.json"), b = app::load_case(right / "case.json");
    REQUIRE(a);
    REQUIRE(b);
    const auto sa = left / "source.si", sb = right / "source.si";
    const auto checkpoint = fs::path("history") / "checkpoint-2";
    const auto ca = left / checkpoint, cb = right / checkpoint;
    std::vector<TrackedSpectrum> c, f;
    const auto seed = step ? 7U : 6U;
    save_two_point_session(left, coarse, &c, seed);
    auto x = app::prepare_flutter_session(*a, sa, &ca, Clock::now());
    REQUIRE(x);
    REQUIRE_FALSE(app::prepare_flutter_session(*b, sb, &cb, Clock::now()));
    const auto missing = app::prepare_flutter_session(*b, sb, nullptr, Clock::now());
    REQUIRE(missing);
    const app::FlutterComparisonInput u{*a, sa, *x};
    auto rejected = app::compare_restored_trials(u, {*b, sb, *missing}, 1);
    REQUIRE_FALSE(rejected);
    REQUIRE(rejected.error().code == num::Code::CheckpointIncompatible);
    save_two_point_session(right, fine, &f, seed);
    auto y = app::prepare_flutter_session(*b, sb, &cb, Clock::now());
    if (!y)
        FAIL(y.error().operation.data());
    x->archive.reset();
    y->archive.reset();
    const app::FlutterComparisonInput v{*b, sb, *y};
    if (extraction) {
        REQUIRE_FALSE(app::prepare_flutter_session(*a, sa, &cb, Clock::now()));
        REQUIRE_FALSE(app::prepare_flutter_session(*b, sb, &ca, Clock::now()));
        const num::RootGroup subset{{0, 1}, {2, 3}};
        const auto other = count ? RefinementAxis::KrylovDimension : RefinementAxis::RequestedRoots;
        std::optional<StepComparison> parent;
        for (auto attempt : {1U, 2U}) {
            auto result =
                app::compare_restored_trials(u, v, attempt, {}, axis, count ? &subset : nullptr);
            if (!result)
                FAIL(result.error().operation.data()
                     << " " << static_cast<int>(result.error().code));
            REQUIRE(result->pairs.size() == 4);
            for (std::size_t i = 0; i < 4; ++i)
                REQUIRE(app::compare_restored_loads(*result, *x, *y, i));
            if (parent) {
                for (std::size_t i = 0; i < 4; ++i) {
                    for (std::size_t j = 0; j < 4; ++j) {
                        const auto edge =
                            app::compare_restored_edge({*parent, i}, {*result, j}, *x, *y);
                        REQUIRE(edge);
                        REQUIRE(edge->coarse);
                        REQUIRE(edge->fine);
                        // Pure imaginary multipliers. Opposite signs on any
                        // side of the loop leave two equally close phase lifts.
                        const bool unique = i == j && (i == 0 || i == 3);
                        REQUIRE(edge->phase.has_value() == unique);
                        if (unique)
                            REQUIRE(edge->phase->mismatch == 0);
                    }
                }
                REQUIRE_FALSE(app::compare_restored_edge({*result, 0}, {*parent, 0}, *x, *y));
                parent->axis = other;
                REQUIRE_FALSE(app::compare_restored_edge({*parent, 0}, {*result, 0}, *x, *y));
                result->axis = other;
                REQUIRE_FALSE(app::compare_restored_edge({*parent, 0}, {*result, 0}, *x, *y));
            } else {
                parent.emplace(*result);
            }
            result->axis = other;
            REQUIRE_FALSE(app::compare_restored_loads(*result, *x, *y, 0));
        }
        return;
    }
    const auto third = make(last);
    const auto third_si = third / "source.si", third_checkpoint = third / checkpoint;
    const auto source = app::load_case(third / "case.json");
    REQUIRE(source);
    save_two_point_session(third, last, nullptr, seed);
    auto z = app::prepare_flutter_session(*source, third_si, &third_checkpoint, Clock::now());
    if (!z)
        FAIL(z.error().operation.data() << " code " << static_cast<int>(z.error().code));
    z->archive.reset();
    const app::FlutterComparisonInput w{*source, third_si, *z};
    const auto trends = [&](const StepComparison& earlier, unsigned id) {
        const auto later = app::compare_restored_trials(v, w, id, {}, axis);
        REQUIRE(later);
        REQUIRE(later->pairs.size() == 4);
        using T = ChangeTrend;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                const auto result =
                    app::compare_restored_trend({earlier, i}, {*later, j}, *x, *y, *z);
                const auto& l = earlier.pairs.at(i);
                const auto& r = later->pairs.at(j);
                if (l.fine != r.coarse) {
                    REQUIRE_FALSE(result);
                    REQUIRE(result.error().code == num::Code::StaleGeneration);
                    continue;
                }
                REQUIRE(result);
                REQUIRE(result->growth == (step ? T::Growing : T::Unchanged));
                const bool same = l.coarse == l.fine && r.coarse == r.fine;
                REQUIRE(result->turns.has_value() == (step || same));
                if (step) {
                    const int p = l.coarse == l.fine ? 0 : l.fine ? -1 : 1;
                    const int q = r.coarse == r.fine ? 0 : r.fine ? -1 : 1;
                    REQUIRE(result->turns->middle == q);
                    REQUIRE(result->turns->first == p + 2 * q);
                    REQUIRE(result->angular_frequency == (p ? T::Reversed : T::Growing));
                } else {
                    REQUIRE(result->angular_frequency == (same ? T::Unchanged : T::Unresolved));
                }
            }
        const StepChoice left_choice{earlier, 0}, right_choice{*later, 0};
        REQUIRE_FALSE(app::compare_restored_trend(left_choice, right_choice, *x, *y, *missing));
        REQUIRE_FALSE(app::compare_restored_trend(left_choice, right_choice, *x, *y, *x));
        std::stop_source cancelled;
        cancelled.request_stop();
        REQUIRE_FALSE(app::compare_restored_trend(left_choice, right_choice, *x, *y, *z,
                                                  cancelled.get_token()));
        const auto bytes = z->storage_bytes;
        z->storage_bytes = 1;
        const auto limited = app::compare_restored_trend(left_choice, right_choice, *x, *y, *z);
        REQUIRE_FALSE(limited);
        REQUIRE(limited.error().code == num::Code::ResourceExceeded);
        z->storage_bytes = bytes;
        auto expired = num::ExecutionBudget::start(Clock::now() - std::chrono::seconds(1), {1, 1});
        REQUIRE(expired);
        std::swap(z->loaded->budget, *expired);
        const auto late = app::compare_restored_trend(left_choice, right_choice, *x, *y, *z);
        std::swap(z->loaded->budget, *expired);
        REQUIRE_FALSE(late);
        REQUIRE(late.error().code == num::Code::ResourceExceeded);
    };
    if (axis == RefinementAxis::Duration) {
        std::optional<StepComparison> initial;
        for (auto i : {1U, 2U}) {
            auto compared = app::compare_restored_trials(u, v, i, {}, axis);
            REQUIRE(compared);
            REQUIRE(compared->pairs.size() == 4);
            REQUIRE(compared->axis == axis);
            trends(*compared, i);
            REQUIRE_FALSE(app::compare_restored_trials(u, v, i));
            REQUIRE_FALSE(app::compare_restored_trials(v, u, i, {}, axis));
            for (std::size_t k = 0; k < 4; ++k)
                REQUIRE(app::compare_restored_loads(*compared, *x, *y, k));
            if (i == 1)
                initial.emplace(std::move(*compared));
            else {
                REQUIRE(initial);
                const auto edge = app::compare_restored_edge({*initial, 0}, {*compared, 0}, *x, *y);
                REQUIRE(edge);
                REQUIRE(edge->phase);
                REQUIRE(edge->phase->mismatch == 0);
                initial->axis = RefinementAxis::RequestedRoots;
                REQUIRE_FALSE(app::compare_restored_loads(*initial, *x, *y, 0));
                initial->axis = static_cast<RefinementAxis>(255);
                REQUIRE_FALSE(app::compare_restored_loads(*initial, *x, *y, 0));
                initial->axis = RefinementAxis::Step;
                REQUIRE_FALSE(app::compare_restored_edge({*initial, 0}, {*compared, 0}, *x, *y));
            }
        }
        return;
    }
    std::stop_source stop;
    stop.request_stop();
    std::optional<StepComparison> first;
    for (unsigned attempt : {1U, 2U}) {
        auto steps = app::compare_restored_trials(u, v, attempt);
        if (!steps)
            FAIL(steps.error().operation.data()
                 << " code " << static_cast<int>(steps.error().code));
        trends(*steps, attempt);
        REQUIRE(steps->coarse_source.trial.step == Rational(1, 4));
        REQUIRE(steps->fine_source.trial.step == Rational(1, 8));
        for (const auto* side : {&steps->coarse_source, &steps->fine_source}) {
            REQUIRE(side->trial.attempt == attempt);
            REQUIRE(side->trial.speed == seed + attempt - 1);
        }
        REQUIRE(steps->pairs.size() == 4);
        for (std::size_t i = 0; i < 4; ++i) {
            REQUIRE(steps->pairs.at(i).phase);
            const auto load = app::compare_restored_loads(*steps, *x, *y, i);
            REQUIRE(load);
            for (const auto* channel : {&load->force, &load->moment}) {
                REQUIRE(channel->mac);
                REQUIRE(channel->mac->lower > 0);
                REQUIRE(channel->mac->upper == 1);
            }
        }
        REQUIRE_FALSE(app::compare_restored_loads(*steps, *x, *y, 4));
        REQUIRE_FALSE(app::compare_restored_loads(*steps, *x, *missing, 0));
        REQUIRE_FALSE(app::compare_restored_loads(*steps, *y, *x, 0));
        const auto cancelled = app::compare_restored_loads(*steps, *x, *y, 0, stop.get_token());
        REQUIRE_FALSE(cancelled);
        REQUIRE(cancelled.error().code == num::Code::Cancelled);
        auto& session = attempt == 1 ? *x : *y;
        const auto original_storage = session.storage_bytes;
        session.storage_bytes = 1;
        const auto limited = app::compare_restored_loads(*steps, *x, *y, 0);
        REQUIRE_FALSE(limited);
        REQUIRE(limited.error().code == num::Code::ResourceExceeded);
        session.storage_bytes = original_storage;
        if (attempt == 1) {
            first.emplace(std::move(*steps));
            continue;
        }
        REQUIRE(first);
        const StepChoice start{*first, 0}, end{*steps, 0};
        REQUIRE_FALSE(app::compare_restored_edge(end, start, *x, *y));
        REQUIRE_FALSE(app::compare_restored_edge(start, start, *x, *y));
        REQUIRE_FALSE(app::compare_restored_edge(start, end, *y, *x));
        REQUIRE_FALSE(app::compare_restored_edge(start, end, *x, *missing));
        REQUIRE_FALSE(app::compare_restored_edge({*first, 4}, end, *x, *y));
        REQUIRE_FALSE(app::compare_restored_edge(start, {*steps, 4}, *x, *y));
        REQUIRE_FALSE(app::compare_restored_edge(start, end, *x, *y, stop.get_token()));
        auto stale = *first;
        ++stale.fine_source.stamp.generation;
        REQUIRE_FALSE(app::compare_restored_edge({stale, 0}, end, *x, *y));
        stale = *first;
        stale.displacement.angles.clear();
        REQUIRE_FALSE(app::compare_restored_edge({stale, 0}, end, *x, *y));
        session.storage_bytes = 1;
        auto exhausted = app::compare_restored_edge(start, end, *x, *y);
        REQUIRE_FALSE(exhausted);
        REQUIRE(exhausted.error().code == num::Code::ResourceExceeded);
        session.storage_bytes = original_storage;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                const auto edge = app::compare_restored_edge({*first, i}, {*steps, j}, *x, *y);
                REQUIRE(edge);
                REQUIRE(edge->coarse);
                REQUIRE(edge->fine);
                // The manufactured roots are antipodes. Changing either
                // conjugate makes that speed lift ambiguous.
                const auto& from_pair = first->pairs[i];
                const auto& to_pair = steps->pairs[j];
                const bool same =
                    from_pair.coarse == to_pair.coarse && from_pair.fine == to_pair.fine;
                REQUIRE(edge->phase.has_value() == same);
                if (same)
                    REQUIRE(edge->phase->mismatch == 0);
                for (const auto* group : {&edge->parent, &edge->child, &edge->coarse->displacement,
                                          &edge->fine->displacement}) {
                    REQUIRE(group->reference_count == 2);
                    REQUIRE(group->observed_count == 2);
                    REQUIRE(group->angle == num::AngleDecision::Within);
                }
                for (const auto* link : {&*edge->coarse, &*edge->fine})
                    for (const auto* channel : {&link->loads.force, &link->loads.moment}) {
                        REQUIRE(channel->mac);
                        REQUIRE(channel->mac->lower > 0);
                        REQUIRE(channel->mac->upper == 1);
                    }
            }
        // Separate the two indices artificially. The fine ordering is
        // reversed to expose any implicit association by position.
        auto& left_child = c.back();
        auto& right_child = f.back();
        left_child.from_parent = {{{0}, {0}}, {{1}, {1}}};
        right_child.from_parent = {{{0}, {1}}, {{1}, {0}}};
        left_child.angles = {num::AngleDecision::Exceeds, num::AngleDecision::Within};
        right_child.angles = {num::AngleDecision::Unresolved, num::AngleDecision::RankDeficient};
        const auto compare = [&](std::size_t j, std::size_t i = 0) {
            return compare_speed_edge({*first, i}, {c.front(), f.front()}, {*steps, j},
                                      {left_child, right_child}, trace);
        };
        for (std::size_t i = 0; i < first->pairs.size(); ++i)
            for (std::size_t j = 0; j < steps->pairs.size(); ++j) {
                const auto edge = compare(j, i);
                REQUIRE(edge);
                const auto& before = first->pairs[i];
                const auto& after = steps->pairs[j];
                REQUIRE(edge->coarse.has_value() == (before.coarse == after.coarse));
                REQUIRE(edge->fine.has_value() == (before.fine != after.fine));
                if (edge->coarse)
                    REQUIRE(edge->coarse->displacement.angle ==
                            left_child.angles.at(before.coarse));
                if (edge->fine)
                    REQUIRE(edge->fine->displacement.angle == right_child.angles.at(before.fine));
            }
        auto changed = *first;
        f.front().trial.from = 5;
        changed.fine_source.trial = f.front().trial;
        REQUIRE_FALSE(compare_speed_edge({changed, 0}, {c.front(), f.front()}, end,
                                         {left_child, right_child}, trace));
        f.front().trial.from.reset();
        right_child.from_parent[1].reference.push_back(0);
        REQUIRE_FALSE(compare(0));
        right_child.from_parent[1].reference.pop_back();
        right_child.angles.clear();
        REQUIRE_FALSE(compare(0));
    }
    REQUIRE_FALSE(app::compare_restored_trials(u, v, 3));
    REQUIRE_FALSE(app::compare_restored_trials(v, u, 1));
    REQUIRE_FALSE(app::compare_restored_trials(u, u, 1));
    REQUIRE_FALSE(app::compare_restored_trials(u, {*a, sa, *y}, 1));
    REQUIRE_FALSE(app::compare_restored_trials(u, v, 1, stop.get_token()));
    auto expired = num::ExecutionBudget::start(Clock::now() - std::chrono::seconds(1), {1, 1});
    REQUIRE(expired);
    y->loaded->budget = std::move(*expired);
    const auto late = app::compare_restored_trials(u, v, 1);
    REQUIRE_FALSE(late);
    REQUIRE(late.error().code == num::Code::ResourceExceeded);
}
} // namespace
TEST_CASE("Restored sessions compare only the same accepted trial in both windows",
          "[CS-02][IO4-06][J1-D07][N4-08]") {
    compare_sessions(GENERATE(RefinementAxis::Step, RefinementAxis::Duration));
}
TEST_CASE("Restored sessions track extraction groups across speeds",
          "[CS-02][IO4-06][J1-D05][J1-D07][N4-08]") {
    compare_sessions(GENERATE(RefinementAxis::RequestedRoots, RefinementAxis::KrylovDimension));
}
TEST_CASE("Flutter restored track replays parent groups and visits only the pending speed",
          "[CS-02][IO4-06][J1-D05][J1-D07][J1-D08][N4-07]") {
    namespace num = uvlas::numeric;
    const std::string label = "solve-flutter-scales-free-zero";
    const auto search = track_search(label);
    FlutterTrack live{trace, {2, 100000}}, restored{trace, {2, 100000}};
    // Artificial evidence exercises regular-packet plumbing, not certification.
    const CaseHistory::Regularity proof{
        {num::BranchKind::Regular, {236, 236}, {236, 236}, Rational(17, 31)}, 4096, 321};
    FlutterProgress progress;
    CaseHistory::Parent parent;
    std::vector<CheckpointChunk> chunks, equilibria, invalid_normals;
    std::vector<uvlas::coupled::transfer::Key> keys;
    auto stamp = [](const uvlas::coupled::transfer::Key& k) {
        return num::EigenStamp{k.model, k.trial, k.generation, 1, 1, 1, 1, 1};
    };
    auto schedule = FlutterQueue::make(*search, {16384, 100000, 100000});
    REQUIRE(schedule);
    for (std::uint64_t speed : {6U, 7U}) {
        auto scheduled = schedule->next();
        REQUIRE(scheduled);
        REQUIRE(*scheduled);
        const auto trial = **scheduled;
        REQUIRE(trial.speed == speed);
        auto input = flutter_point(label, 1, speed, progress);
        REQUIRE(input);
        auto cfg = run_limits();
        cfg.wake_intervals = 2;
        const auto controls = history_controls(cfg);
        const uvlas::coupled::transfer::Key key{1, trial.attempt,
                                                input->plate().input().data().shell, 1, 1};
        auto point =
            parent ? CaseHistory::continue_flutter(std::move(*input), key, cfg, controls, *parent)
                   : CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
        REQUIRE(point);
        auto& h = **point;
        const auto record = h.execution();
        REQUIRE(record);
        progress.iterations += record->spent.iterations;
        parent = h.anchor();
        auto trial_state = CaseHistory::save_anchor(*parent, trace, trace.bytes, {},
                                                    CaseHistory::AnchorSlot::Trial);
        REQUIRE(trial_state);
        equilibria.push_back(std::move(*trial_state));
        keys.push_back(h.endpoint_key());
        auto diagonal = h.history_diagonal(admission.each, trace.bytes);
        REQUIRE(diagonal);
        auto policy = read_flutter_arnoldi(h.input(), h.order(), admission);
        REQUIRE(policy);
        const ModeBinding binding{trial,     *policy,     stamp(keys.back()),
                                  *diagonal, keys.back(), h.endpoint().origin};
        auto roots = manufactured_modes(binding, h.order(), speed == 6);
        if (speed == 7)
            std::ranges::reverse(roots);
        auto appended = live.append(
            *search, trial, h, binding.stamp, roots.size(),
            [&](std::size_t i) -> num::Result<CheckedMode> { return std::move(roots.at(i)); }, {},
            proof);
        REQUIRE(appended);
        const auto n = regular_spectrum_order(h.input());
        REQUIRE(n);
        REQUIRE(*n == 236);
        auto chunk = regular_spectrum_chunk(binding, live.points().back().roots, proof, *n, trace,
                                            trace.bytes);
        REQUIRE(chunk);
        if (speed == 6) {
            // These manufactured vectors move only in-plane at zero
            // incidence. They exercise a necessary condition, not modal
            // eligibility. Move one scaled component of the second root
            // to a bound-circulation slot without changing its norm.
            const auto first = 12 * h.model().plate.trial.chart.data().free_columns.size();
            for (auto offset : {first, first + h.endpoint().parent->wake()->circulation().size()}) {
                auto bad = live.points().back().roots;
                auto& pair = bad.at(1).pair;
                REQUIRE(pair.vector.at(3).real.hi == pair.diagonal.at(3) / 2);
                pair.vector.at(3).real = {};
                pair.vector.at(offset).real.hi = pair.diagonal.at(offset) / 2;
                auto modified = regular_spectrum_chunk(binding, bad, proof, *n, trace, trace.bytes);
                REQUIRE(modified);
                REQUIRE(restore_regular_spectrum(*modified, binding, 2, *n, trace, trace.bytes));
                invalid_normals.push_back(std::move(*modified));
            }
        }
        chunks.push_back(std::move(*chunk));
        REQUIRE(
            schedule->submit(trial, trial.from ? FlutterReport::Corrected : FlutterReport::Seed));
    }
    auto saved_parent = CaseHistory::save_anchor(*parent, trace, trace.bytes);
    REQUIRE(saved_parent);
    auto saved_queue = flutter_queue_chunk(*schedule, trace, trace.bytes);
    REQUIRE(saved_queue);
    namespace fs = std::filesystem;
    const auto root =
        fs::temp_directory_path() /
        ("uvlas-sweep-" +
         std::to_string(num::ExecutionBudget::Clock::now().time_since_epoch().count()));
    REQUIRE(fs::create_directory(root));
    struct Cleanup {
        fs::path path;
        ~Cleanup() {
            std::error_code ec;
            fs::remove_all(path, ec);
        }
    } cleanup{root};
    constexpr auto capacity = 16ULL << 20;
    constexpr mode_disk::DirectoryLimits plan{
        {uvlas::app::acquisition.input, 32ULL << 20, 16, 1, capacity, capacity},
        32,
        32,
        1ULL << 26,
        1ULL << 26};
    const auto basis = flutter_point(label, 1, 6);
    REQUIRE(basis);
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto ids = flutter_fingerprints(*basis, cfg, history_controls(cfg), std::nullopt, trace,
                                          {10000, 1ULL << 24, 10000000, admission.each});
    REQUIRE(ids);
    const auto current = basis->numerics().execution;
    const auto session = num::ExecutionBudget::start(
        progress.start, current, num::ExecutionRecord{current, {0, progress.iterations}});
    REQUIRE(session);
    auto save = [&](mode_disk::DirectoryLimits storage, const CaseHistory::Parent& parent_slot) {
        return commit_flutter(root, 7, *ids, *search, *schedule, std::span{&parent_slot, 1}, chunks,
                              *session, trace, storage);
    };
    auto tight = plan;
    tight.manifest.total_bytes = 1024;
    REQUIRE_FALSE(save(tight, parent));
    REQUIRE_FALSE(save(plan, {}));
    REQUIRE(chunks.size() == 2);
    REQUIRE(fs::is_empty(root));
    const auto published = save(plan, parent);
    if (!published)
        FAIL(published.error().operation.data()
             << " code " << static_cast<int>(published.error().code));
    REQUIRE_FALSE(save(plan, parent));
    REQUIRE(chunks.size() == 2);
    const auto folder = root / "checkpoint-7";
    auto changed = *ids;
    changed[0][0] ^= 1;
    const auto validated = num::ExecutionBudget::Clock::now();
    REQUIRE_FALSE(acquire_flutter(folder, changed, plan, validated, current));
    auto disk_state = acquire_flutter(folder, *ids, plan, validated, current);
    REQUIRE(disk_state);
    REQUIRE(disk_state->saved.manifest == published->manifest);
    REQUIRE(disk_state->saved.number == 7);
    REQUIRE(disk_state->parents.size() == 1);
    REQUIRE(disk_state->parents.front() == *saved_parent);
    REQUIRE(disk_state->schedule == *saved_queue);
    REQUIRE(disk_state->spectra == chunks);
    REQUIRE(disk_state->budget.window().origin == validated);
    REQUIRE(disk_state->budget.window().cumulative.spent.iterations == progress.iterations);
    REQUIRE(disk_state->budget.window().available_nanoseconds < current.nanoseconds);
    constexpr auto contents = FlutterContents::AllPoints;
    REQUIRE_FALSE(acquire_flutter(folder, *ids, plan, contents, validated, current));
    const auto growth = [](const FlutterTrack& track) {
        std::vector<GrowthPoint> result;
        for (const auto& item : track.points()) {
            GrowthPoint point{item.trial, {}, {}};
            for (const auto& mode : item.roots)
                point.roots.push_back({mode.rates, {}, false});
            for (std::size_t j = 0; j < item.from_parent.size(); ++j)
                point.from_parent.push_back({item.from_parent[j], item.angles[j], false});
            result.push_back(std::move(point));
        }
        return result;
    };
    constexpr FlutterQueueLimits scan_cap{16384, 1000, 1000};
    const auto intervals = live.scan(1, scan_cap, {}, {});
    REQUIRE(intervals);
    auto scan = critical_chunk(growth(live), *intervals, scan_cap, trace, capacity);
    REQUIRE(scan);
    scan->name = "flutter_scan_v1_1";
    std::vector<CheckpointChunk> scans;
    scans.push_back(std::move(*scan));
    auto publish_all = [&] {
        return commit_flutter(root, 8, *ids, *search, *schedule, equilibria, chunks, scans,
                              *session, trace, plan);
    };
    scans.front().name = "flutter_scan_v1_2";
    REQUIRE_FALSE(publish_all());
    scans.front().name = "flutter_scan_v1_1";
    equilibria[0].name = equilibria[1].name;
    REQUIRE_FALSE(publish_all());
    equilibria[0].name = "flutter_point_v1_1";
    const auto complete = publish_all();
    REQUIRE(complete);
    REQUIRE_FALSE(publish_all());
    REQUIRE_FALSE(acquire_flutter(root / "checkpoint-8", *ids, plan, validated, current));
    auto archive = acquire_flutter(root / "checkpoint-8", *ids, plan, contents, validated, current);
    REQUIRE(archive);
    REQUIRE(archive->spectra == chunks);
    REQUIRE(archive->critical == scans);
    REQUIRE(archive->points == equilibria);
    REQUIRE(archive->schedule == *saved_queue);
    REQUIRE(archive->parents.empty());
    REQUIRE(archive->points.size() == 2);
    REQUIRE(archive->critical.size() == 1);
    parent.reset();
    const num::ExecutionLimit allowed{120000000000ULL, 200};
    const num::ExecutionRecord past{allowed, {1, 13}};
    const auto budget =
        num::ExecutionBudget::start(num::ExecutionBudget::Clock::now(), allowed, past);
    REQUIRE(budget);
    std::size_t index = 0;
    for (const auto& original : live.points()) {
        auto trial = original.trial;
        auto input = flutter_point(label, 1, trial.speed, FlutterProgress(*budget));
        REQUIRE(input);
        const auto order = original.roots.front().pair.diagonal.size();
        const auto bytes = order * sizeof(double);
        REQUIRE_FALSE(history_diagonal(*input, *budget, admission.each, bytes - 1));
        auto d = history_diagonal(*input, *budget, admission.each, bytes);
        REQUIRE(d);
        REQUIRE(*d == original.roots.front().pair.diagonal);
        auto policy = read_flutter_arnoldi(*input, d->size(), admission);
        REQUIRE(policy);
        const auto key = keys.at(index);
        const ModeBinding binding{trial, *policy, stamp(key), *d, key, {}};
        auto n = regular_spectrum_order(*input);
        REQUIRE(n);
        auto packet =
            restore_regular_spectrum(chunks.at(index), binding, 2, *n, trace, trace.bytes);
        REQUIRE(packet);
        auto reject = [&](const ModeBinding& b, Code reason, const num::ExecutionBudget& clock,
                          const std::stop_token& stop = {},
                          std::optional<CaseHistory::Regularity> evidence = {}) {
            auto roots = packet->roots;
            auto result = restored.restore(*search, *input, b, clock, std::move(roots), stop,
                                           std::move(evidence));
            REQUIRE_FALSE(result);
            REQUIRE(result.error().code == reason);
            REQUIRE(restored.points().size() == index);
        };
        if (!index) {
            const auto expired = num::ExecutionBudget::start(
                num::ExecutionBudget::Clock::now() - std::chrono::seconds(1), {1, 1});
            REQUIRE(expired);
            reject(binding, Code::ResourceExceeded, *expired);
            const auto reset =
                num::ExecutionBudget::start(num::ExecutionBudget::Clock::now(), allowed);
            REQUIRE(reset);
            reject(binding, Code::StaleGeneration, *reset);
            const auto reset_iterations = num::ExecutionBudget::start(
                budget->window().origin, allowed, {}, budget->window().available_nanoseconds);
            REQUIRE(reset_iterations);
            reject(binding, Code::StaleGeneration, *reset_iterations);
            auto stale = proof;
            --stale.rank.state.upper;
            reject(binding, Code::CheckpointCorrupt, *budget, {}, stale);
            std::stop_source cancel;
            cancel.request_stop();
            reject(binding, Code::Cancelled, *budget, cancel.get_token());
            auto wrong = binding;
            wrong.origin[2].hi = 1;
            reject(wrong, Code::StaleGeneration, *budget);
            d->front() *= 2;
            reject(binding, Code::StaleGeneration, *budget);
            d->front() /= 2;
            auto bad = packet->roots;
            bad[0].rates.at_static_boundary = true;
            REQUIRE_FALSE(restored.restore(*search, *input, binding, *budget, std::move(bad)));
            REQUIRE(restored.points().empty());
            CaseHistory::Regularity unresolved{};
            unresolved.rank.kind = num::BranchKind::Unresolved;
            reject(binding, Code::RankUnresolved, *budget, {}, unresolved);
        } else {
            --trial.parent;
            reject(binding, Code::StaleGeneration, *budget, {}, proof);
            ++trial.parent;
            reject(binding, Code::StaleGeneration, *budget);
        }
        auto added = restored.restore(*search, *input, binding, *budget, std::move(packet->roots),
                                      {}, std::move(packet->proof));
        if (!added)
            FAIL(added.error().operation.data()
                 << " code " << static_cast<int>(added.error().code));
        const auto& actual = restored.points().back();
        REQUIRE(actual.trial == original.trial);
        REQUIRE(actual.angles == original.angles);
        REQUIRE(actual.from_parent.size() == original.from_parent.size());
        if (index) {
            REQUIRE(actual.from_parent.size() == 1);
            REQUIRE(actual.angles == std::vector<num::AngleDecision>{num::AngleDecision::Within});
            REQUIRE(actual.from_parent.front().reference == original.from_parent.front().reference);
            REQUIRE(actual.from_parent.front().observed == original.from_parent.front().observed);
        }
        REQUIRE(actual.modes.size() == original.modes.size());
        for (std::size_t j = 0; j < actual.modes.size(); ++j) {
            const auto got = actual.modes[j].field(), expected = original.modes[j].field();
            REQUIRE(std::ranges::equal(got.real, expected.real));
            REQUIRE(std::ranges::equal(got.imag, expected.imag));
            REQUIRE(std::ranges::equal(got.mass_real, expected.mass_real));
            REQUIRE(std::ranges::equal(got.mass_imag, expected.mass_imag));
        }
        REQUIRE(actual.regularity);
        REQUIRE(actual.regularity->rank.contraction == proof.rank.contraction);
        const auto again = regular_spectrum_chunk(binding, actual.roots, *actual.regularity, *n,
                                                  trace, trace.bytes);
        REQUIRE(again);
        REQUIRE(*again == chunks.at(index));
        ++index;
    }
    REQUIRE(index == 2);
    namespace app = uvlas::app;
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    auto source = app::load_case(dir / (label + ".json"));
    REQUIRE(source);
    const auto si = dir / (label + ".si");
    std::ranges::reverse(chunks);
    auto reload = [&](std::span<const CheckpointChunk> records) {
        return app::restore_sweep(*source, si, *saved_queue, records, std::span{&*saved_parent, 1},
                                  *budget, trace.bytes);
    };
    REQUIRE_FALSE(reload(std::span{chunks}.first(1)));
    std::ranges::reverse(disk_state->spectra);
    auto recovered = app::restore_sweep(*source, si, disk_state->schedule, disk_state->spectra,
                                        disk_state->parents, disk_state->budget, capacity);
    if (!recovered)
        FAIL(recovered.error().operation.data()
             << " code " << static_cast<int>(recovered.error().code));
    auto restore_all = [&](std::span<const CheckpointChunk> points) {
        return app::restore_sweep(*source, si, archive->schedule, archive->spectra, points,
                                  archive->budget, capacity, {}, CaseHistory::AnchorSlot::Trial);
    };
    REQUIRE(invalid_normals.size() == 2);
    for (std::size_t frame = 0; frame < 2; ++frame) {
        std::swap(archive->spectra.front(), invalid_normals[frame]);
        const auto rejected = restore_all(archive->points);
        std::swap(archive->spectra.front(), invalid_normals[frame]);
        REQUIRE_FALSE(rejected);
        REQUIRE(rejected.error().code == Code::EigenCoverageUnresolved);
        REQUIRE(std::string_view(rejected.error().operation.data()) ==
                (frame ? "flutter.normal.previous" : "flutter.normal.current"));
    }
    REQUIRE_FALSE(restore_all(std::span{archive->points}.subspan(1)));
    // A valid checksum for the later equilibrium must not be sufficient
    // when it is substituted for the earlier trial under its original name.
    auto replaced = archive->points;
    replaced[0] = replaced[1];
    replaced[0].name = archive->points[0].name;
    REQUIRE_FALSE(restore_all(replaced));
    std::ranges::reverse(archive->points);
    auto full = restore_all(archive->points);
    REQUIRE(full);
    REQUIRE(full->trials == recovered->trials);
    REQUIRE(full->parents.size() == 1);
    REQUIRE(full->parents.front());
    REQUIRE(full->parents.front()->speed() == 7);
    // Both conjugates cross together in this manufactured example. The
    // order was reversed at the second speed; no member pairing is given.
    const auto eligible = [](const TrackedSpectrum& p,
                             std::size_t j) -> num::Result<ModeQualification> {
        REQUIRE(p.roots.at(j).rates.kind == num::RootKind::Oscillatory);
        return ModeQualification{Rational(0x1p-75), true};
    };
    unsigned groups = 0;
    const auto confirm_group = [&](const TrackedSpectrum& a, const TrackedSpectrum& b,
                                   const num::RootGroup& group) -> num::Result<bool> {
        ++groups;
        REQUIRE(a.trial.speed == 6);
        REQUIRE(b.trial.speed == 7);
        REQUIRE(group.reference.size() == 2);
        REQUIRE(group.observed.size() == 2);
        REQUIRE(a.roots.front().pair.eigenvalue.imag.hi ==
                -b.roots.front().pair.eigenvalue.imag.hi);
        return true;
    };
    const auto direct = live.scan_groups(1, scan_cap, eligible, confirm_group);
    REQUIRE(direct);
    REQUIRE_FALSE(direct->interrupted);
    REQUIRE(direct->intervals.size() == 1);
    const auto& bracket = direct->intervals.front();
    REQUIRE(bracket.lower.speed == 6);
    REQUIRE(bracket.upper.speed == 7);
    REQUIRE(bracket.lower.members.size() == 2);
    REQUIRE(bracket.upper.members.size() == 2);
    REQUIRE(bracket.lower.growth.upper < 0);
    REQUIRE(bracket.upper.growth.lower > 0);
    for (const auto* track : {&restored, &full->track, &recovered->track}) {
        const auto replayed = track->scan_groups(1, scan_cap, eligible, confirm_group);
        REQUIRE(replayed);
        REQUIRE(*replayed == *direct);
    }
    REQUIRE(groups == 4);
    const auto unconfirmed = full->track.scan_groups(1, scan_cap, eligible, {});
    REQUIRE(unconfirmed);
    REQUIRE(unconfirmed->interrupted);
    REQUIRE(unconfirmed->intervals.empty());
    const auto absent = full->track.scan_groups(1, scan_cap, {}, confirm_group);
    REQUIRE(absent);
    REQUIRE(absent->intervals.empty());
    const auto denied = full->track.scan_groups(
        1, scan_cap, eligible, [](const auto&, const auto&, const auto&) -> num::Result<bool> {
            return std::unexpected(num::Failure(Code::PrecisionUnresolved, "test.group"));
        });
    REQUIRE_FALSE(denied);
    REQUIRE(denied.error().code == Code::PrecisionUnresolved);
    const auto individual = full->track.scan(1, scan_cap, eligible, {});
    REQUIRE(individual);
    REQUIRE(individual->intervals.empty());
    std::stop_source abort_scan;
    abort_scan.request_stop();
    const auto stopped =
        full->track.scan_groups(1, scan_cap, eligible, confirm_group, abort_scan.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    auto& restored_scan = archive->critical.front();
    REQUIRE(restored_scan.name == "flutter_scan_v1_1");
    restored_scan.name = "flutter_critical_v1";
    const auto rechecked =
        restore_critical_chunk(restored_scan, growth(full->track), scan_cap, trace, capacity);
    REQUIRE(rechecked);
    REQUIRE(*rechecked == *intervals);
    REQUIRE(recovered->trials.size() == 2);
    REQUIRE(recovered->trials.front().speed == 6);
    REQUIRE(recovered->trials.back().speed == 7);
    REQUIRE(recovered->parents.size() == 1);
    REQUIRE(recovered->parents.front());
    REQUIRE(recovered->parents.front()->speed() == 7);
    REQUIRE(recovered->track.points().back().angles == live.points().back().angles);
    struct FinalPoint final : app::FlutterVisitor {
        unsigned calls{};
        num::Result<void> visit(const FlutterSearch&, const FlutterBranch&, const FlutterInterval&,
                                const FlutterTrial& trial, CaseHistory::Owner history,
                                const std::stop_token&) noexcept override {
            if (++calls != 1 || trial.speed != 8 || trial.parent != 2 ||
                !history->anchor()->tangent())
                return std::unexpected(num::Failure(Code::InvalidInput, "test.final"));
            return {};
        }
    } final_point;
    app::FlutterRestart restart{archive->schedule, full->trials, full->parents, archive->budget,
                                capacity};
    auto finish = app::visit_flutter(*source, si, final_point, {}, nullptr, &restart);
    if (!finish)
        FAIL(finish.error().operation.data() << " code " << static_cast<int>(finish.error().code));
    REQUIRE(final_point.calls == 1);
    const auto spent = archive->budget.inspect({});
    REQUIRE(spent);
    REQUIRE(spent->spent.iterations == progress.iterations);
}
TEST_CASE("Retired history zero root retains both endpoint loads without another action",
          "[.endpoint-load][CS-02][J1-D05][J1-D07][N4-07]") {
    uvlas::numeric::EigenStamp stamp{};
    auto point = native_point("solve-flutter-extract", &stamp);
    uvlas::numeric::ArnoldiCandidates probe{};
    probe.stamp = stamp;
    auto& mode = probe.candidates.emplace_back();
    mode.vector.resize(point->diagonal().size());
    REQUIRE(mode.vector.size() == 908);
    // The previous position of a retiring particle is never sampled.
    // An exact null mode tests the success path without declaring a
    // physical flutter mode or dividing endpoint observations by zero.
    mode.vector.at(871) = 1.;
    auto checked = point->check_right(probe, 0, 1);
    if (!checked)
        FAIL(checked.error().operation.data()
             << " code " << static_cast<int>(checked.error().code));
    REQUIRE(checked->rates.kind == uvlas::numeric::RootKind::Zero);
    REQUIRE_FALSE(checked->rates.principal);
    REQUIRE(checked->pair.actions == 2);
    REQUIRE(point->forward().used == 2);
    const uvlas::coupled::transfer::Key key{stamp.model, stamp.generation, 1, 5, stamp.trial};
    const auto& data = point->history().input().plate().input().data();
    const FlutterTrial trial{data.source.digest,
                             data.requirements.digest,
                             data.window->step,
                             data.branch,
                             stamp.generation,
                             0,
                             {},
                             data.speed};
    const auto diagonal = checked->pair.diagonal;
    const auto policy = point->policy();
    const ModeBinding binding{trial,    policy, stamp,
                              diagonal, key,    point->history().endpoint().origin};
    const auto block = mode_chunk(binding, std::span{&*checked, 1}, trace, trace.bytes);
    REQUIRE(block);
    REQUIRE(point->forward().used == 2);
    point.reset();
    auto saved = restore_mode_chunk(*block, binding, 1, trace, block->bytes.size());
    REQUIRE(saved);
    const auto again = mode_chunk(binding, *saved, trace, trace.bytes);
    REQUIRE(again);
    REQUIRE(*again == *block);
    REQUIRE(saved->front().rates.kind == uvlas::numeric::RootKind::Zero);
    REQUIRE_FALSE(saved->front().rates.principal);
    *checked = std::move(saved->front());
    for (auto* load : {&checked->endpoint_loads.real, &checked->endpoint_loads.imag}) {
        REQUIRE(load->key == key);
        for (unsigned j = 0; j < 6; ++j) {
            const auto& value = load->local[j];
            REQUIRE(abs(Rational(value.center.hi) + Rational(value.center.lo)) <=
                    Rational(value.radius));
            REQUIRE(load->mapping[j] >= 0);
            REQUIRE(load->solve[j] >= 0);
        }
    }
}
TEST_CASE("Native flutter respects cancellation and action limits across calls",
          "[.][CS-02][J1-D05][N4-07][N4-08]") {
    auto point = native_point("solve-flutter-limited");
    REQUIRE(point->forward().allowed == 1);
    std::stop_source cancelled;
    cancelled.request_stop();
    const auto first = point->extract(cancelled.get_token());
    REQUIRE_FALSE(first);
    REQUIRE(first.error().cause.code == Code::Cancelled);
    REQUIRE(point->attempts() == 0);
    REQUIRE(point->forward().used == 0);
    const auto run = point->extract();
    REQUIRE_FALSE(run);
    CAPTURE(run.error().cause.operation.data());
    REQUIRE(run.error().cause.code == Code::ResourceExceeded);
    REQUIRE(run.error().diagnostics.actions == 1);
    REQUIRE(point->attempts() == 1);
    REQUIRE(point->forward().used == 1);
    const auto again = point->extract();
    REQUIRE_FALSE(again);
    REQUIRE(again.error().cause.code == Code::ResourceExceeded);
    REQUIRE(again.error().diagnostics.attempts == 0);
    REQUIRE(point->attempts() == 1);
    REQUIRE(point->forward().used == 1);
}
TEST_CASE("Native flutter extracts using the Case seed and SI scales",
          "[.][CS-02][J1-D05][N4-07][N4-08]") {
    auto point = native_point("solve-flutter-extract");
    REQUIRE(point->diagonal().size() == 908);
    REQUIRE(point->policy().checks.physical_coverage);
    REQUIRE(point->policy().nev == 1);
    REQUIRE(point->policy().ncv == 8);
    REQUIRE(point->policy().limits.iterations == 8);
    REQUIRE(point->policy().multiplier == 1);
    auto run = point->extract();
    CAPTURE(point->attempts(), point->forward().used);
    if (!run)
        FAIL(run.error().cause.operation.data()
             << " code " << static_cast<int>(run.error().cause.code) << " converged "
             << run.error().diagnostics.converged.value_or(999));
    REQUIRE(run->initial == point->policy().initial);
    REQUIRE(run->diagnostics.actions == point->forward().used);
    REQUIRE_FALSE(run->candidates.empty());
    for (const auto& item : run->candidates) {
        CAPTURE(item.value, item.added_conjugate, run->diagnostics.backend_iterations.value_or(0));
        REQUIRE(item.vector.size() == 908);
    }
    const auto again = point->extract();
    REQUIRE_FALSE(again);
    REQUIRE(again.error().cause.code == Code::ResourceExceeded);
    REQUIRE(point->attempts() == 1);
}
TEST_CASE("Flutter Case prepares the selected PG branch and its own material window",
          "[CS-02][J1-D04][J1-D05][J1-D07][UW-D04]") {
    const std::string loaded = "solve-flutter-free-plus";
    SECTION("wrong point or uncertifiable finite time window") {
        auto reject = [&](const std::string& label, Code expected, std::uint64_t branch = 1,
                          const Rational& speed = 8) {
            CAPTURE(label, branch, speed);
            const auto failed = flutter_point(label, branch, speed);
            REQUIRE_FALSE(failed);
            REQUIRE(failed.error().code == expected);
        };
        reject(loaded, Code::InvalidInput, 2);
        reject(loaded, Code::InvalidInput, 1, 5);
        reject(loaded, Code::InvalidInput, 1, 9);
        reject("solve-flutter-all", Code::Unsupported);
        reject("solve-flutter-half", Code::Unsupported);
        reject("solve-flutter-short", Code::ResourceExceeded);
    }
    SECTION("loaded equilibrium has the same invariant response as the single point") {
        auto input = flutter_point(loaded);
        if (!input)
            FAIL(input.error().operation.data()
                 << " code " << static_cast<int>(input.error().code));
        const auto& data = input->plate().input().data();
        REQUIRE(data.window);
        REQUIRE(data.branch == 1);
        REQUIRE(data.free_transport);
        REQUIRE(data.window->step == Rational(1, 4));
        REQUIRE(data.window->duration == Rational(1, 2));
        REQUIRE(data.window->distance == 1);
        REQUIRE(data.window->error_budget == Rational(1, 100));
        REQUIRE(data.wake_capacity == 100);
        REQUIRE(data.window->intervals == 2);
        REQUIRE(input->plate().seed().values.size() == 72);
        const auto wind = data.wind;
        auto cfg = run_limits();
        const auto controls = history_controls(cfg);
        const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
        const auto mismatch = CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
        REQUIRE_FALSE(mismatch);
        REQUIRE(mismatch.error().code == Code::InvalidInput);
        cfg.wake_intervals = data.window->intervals;
        const auto history = CaseHistory::prepare_flutter(std::move(*input), key, cfg, controls);
        if (!history)
            FAIL(history.error().operation.data()
                 << " code " << static_cast<int>(history.error().code));
        const auto extraction =
            read_flutter_arnoldi((*history)->input(), (*history)->order(), admission);
        REQUIRE(extraction);
        REQUIRE(extraction->initial.size() == 908);
        speed_test::SpeedProbe visitor;
        const auto visited = visitor.visit(8, wind, **history, {});
        if (!visited)
            FAIL(visited.error().operation.data()
                 << " code " << static_cast<int>(visited.error().code));
        REQUIRE(visitor.samples.size() == 1);
        const auto& sample = visitor.samples[0];
        REQUIRE(sample.iterations > 0);
        REQUIRE(std::abs(std::abs(sample.circulation) - 0.14488393778202927) < 1e-10);
        REQUIRE(std::abs(sample.response + 0.00065105541454521) < 1e-12);
    }
}

TEST_CASE("Inclined wing prediction and arclength correction share one execution budget",
          "[CS-02][J1-D04][J1-D08][N4-05]") {
    const auto cfg = run_limits();
    const auto start = flutter_point("solve-flutter-free-plus", 1, 6);
    const auto target = flutter_point("solve-flutter-free-plus", 1, 7);
    REQUIRE(start);
    REQUIRE(target);
    const auto& plate = start->plate();
    const auto id = plate.seed().id;
    const uvlas::coupled::transfer::Key first{3, 4, 1, 5, 6}, next{3, 5, 1, 5, 6};
    const auto from = plate.input().conditions(first, Rational(1, 4), 2);
    const auto to = target->plate().input().conditions(next, Rational(1, 4), 2);
    REQUIRE(from);
    REQUIRE(to);
    auto clock =
        uvlas::numeric::ExecutionBudget::start(start->validated_at(), start->numerics().execution);
    REQUIRE(clock);
    const auto options = apply_static_policy(start->numerics(), cfg.solver);
    const auto speeds = transport_criteria(start->numerics());
    REQUIRE(options);
    REQUIRE(speeds);
    auto sheet = j1::seed_free(plate.trial(), plate.seed(), *from, options->tangent.value);
    REQUIRE(sheet);
    auto parent =
        j1::solve_free(plate.trial(), plate.seed(), *from, *sheet, *speeds, *options, {}, &*clock);
    if (!parent)
        FAIL(parent.error().operation.data());
    auto prediction = j1::predict_free(plate.trial(), *parent, *to, Rational(1, 6), *speeds,
                                       *options, {}, &*clock);
    if (!prediction)
        FAIL(prediction.error().operation.data());
    const BranchPlane plane{{*target, {id, prediction->free}, prediction->wake},
                            {prediction->increment.value, prediction->increment.low, 1}};
    const BranchCorrection domain{6, 8, Rational(1, 1000000000000LL), admission.each};
    auto result = correct_branch(plane, next, domain, cfg.solver, {}, &*clock);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    const auto& eq = result->corrected;
    const auto& end = result->path.back();
    REQUIRE(result->path.size() > 1);
    REQUIRE(result->path.size() == eq.branch.history.size());
    REQUIRE(result->path.front().speed == 7);
    REQUIRE(result->path.front().residual == 0);
    REQUIRE(end.speed != 7);
    REQUIRE(end.speed > 6);
    REQUIRE(end.speed < 8);
    REQUIRE(eq.branch.conditions.key == next);
    REQUIRE(eq.branch.free != prediction->free);
    auto metric = BranchMetric::prepare(*target, domain.each);
    REQUIRE(metric);
    const auto norm = metric->product(plane.tangent, plane.tangent);
    REQUIRE(norm);
    REQUIRE(end.residual * end.residual <= *norm * domain.tolerance * domain.tolerance);
    auto reloaded = flutter_point("solve-flutter-free-plus", 1, end.speed);
    REQUIRE(reloaded);
    auto actual = reloaded->plate().input().conditions(next, Rational(1, 4), 2);
    REQUIRE(actual);
    REQUIRE(actual->transport == eq.branch.conditions.transport);
    const BranchPoint accepted{*reloaded, {id, eq.branch.free}, eq.wake};
    const auto check = metric->offset(plane.tangent, accepted, plane.prediction);
    REQUIRE(check);
    REQUIRE(*check == end.residual);
    auto used = clock->inspect({});
    REQUIRE(used);
    REQUIRE(used->spent.iterations == result->path.size() + parent->branch.history.size() - 2);
    CAPTURE(end.speed.convert_to<double>(), result->path.size(), used->spent.iterations);
    REQUIRE(eq.branch.history.back().force < eq.branch.history.front().force);
}
TEST_CASE("Branch correction solves speed and all wake rows in the same Newton system",
          "[CS-02][J1-D04][J1-D08][N4-05]") {
    const auto cfg = run_limits();
    const auto input = flutter_point("solve-flutter-metric-free-zero", 1, 6);
    REQUIRE(input);
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    const auto& plate = input->plate();
    auto flow = plate.input().conditions(key, Rational(1, 4), 2);
    REQUIRE(flow);
    auto sheet = j1::seed_free(plate.trial(), plate.seed(), *flow, cfg.solver.tangent.value);
    REQUIRE(sheet);
    REQUIRE(sheet->size() == 6);
    const auto n = 3 * (plate.seed().values.size() + sheet->size());
    std::vector<double> tangent(n), low(n);
    // Deliberately predict at U=6 with the sheet of U=6.5. The
    // equilibrium line has dy/dU=-age, independently at each station.
    for (std::size_t i = 0; i < sheet->size(); ++i) {
        const auto age = i < 3 ? .25 : .5;
        tangent[3 * (plate.seed().values.size() + i) + 1] = -age;
        (*sheet)[i].current[1].hi -= age / 2;
    }
    const BranchPoint prediction{*input, plate.seed(), *sheet};
    const BranchCorrection bounds{6, 8, Rational(1, 1000000000000LL), admission.each};
    SECTION("the plane and all physical rows intersect at the analytic speed") {
        const BranchPlane plane{prediction, {tangent, low, 1}};
        auto clock = uvlas::numeric::ExecutionBudget::start(input->validated_at(),
                                                            input->numerics().execution);
        REQUIRE(clock);
        auto result = correct_branch(plane, key, bounds, cfg.solver, {}, &*clock);
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        const Rational wake_weight(15, 1600);
        const Rational speed_weight(1, 169);
        const Rational expected = 6 + wake_weight / 2 / (wake_weight + speed_weight);
        const auto& eq = result->corrected;
        REQUIRE(result->path.size() > 1);
        REQUIRE(result->path.size() == eq.branch.history.size());
        REQUIRE(result->path.front().residual == 0);
        const auto& end = result->path.back();
        REQUIRE(abs(end.speed - expected) < Rational(1, 10000000000LL));
        REQUIRE(end.residual * end.residual <=
                (wake_weight + speed_weight) * bounds.tolerance * bounds.tolerance);
        REQUIRE(abs(end.speed + eq.branch.conditions.transport[1]) < Rational(1, 1000000000000LL));
        for (std::size_t i = 0; i < sheet->size(); ++i) {
            const auto& y = eq.wake[i].current[1];
            const Rational difference = Rational(y.hi) + Rational(y.lo) -
                                        Rational((*sheet)[i].current[1].hi) -
                                        Rational((*sheet)[i].current[1].lo);
            REQUIRE(abs(difference - (Rational(13, 2) - expected) * Rational(i / 3 + 1, 4)) <
                    Rational(1, 10000000000LL));
        }
        auto used = clock->inspect({});
        REQUIRE(used);
        REQUIRE(used->spent.iterations == result->path.size() - 1);
    }
    SECTION("a zero speed component of the tangent does not divide the system") {
        const BranchPlane plane{prediction, {tangent, low, 0}};
        auto result = correct_branch(plane, key, bounds, cfg.solver);
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        REQUIRE(abs(result->path.back().speed - Rational(13, 2)) < Rational(1, 10000000000LL));
    }
    SECTION("cancelled, invalid or exhausted correction owns no result") {
        const BranchPlane plane{prediction, {tangent, low, 1}};
        std::stop_source cancel;
        cancel.request_stop();
        const auto stopped = correct_branch(plane, key, bounds, cfg.solver, cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        auto short_clock = uvlas::numeric::ExecutionBudget::start(
            input->validated_at(), {input->numerics().execution.nanoseconds, 0});
        REQUIRE(short_clock);
        const auto denied = correct_branch(plane, key, bounds, cfg.solver, {}, &*short_clock);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
        auto bad = bounds;
        bad.lower = 7;
        REQUIRE_FALSE(correct_branch(plane, key, bad, cfg.solver));
        bad = bounds;
        bad.upper = 9;
        const auto outside = correct_branch(plane, key, bad, cfg.solver);
        REQUIRE_FALSE(outside);
        REQUIRE(std::string_view(outside.error().operation.data()) == "flutter.arc_domain");
    }
}
TEST_CASE("Branch plane couples signed speed to the free wing and the arclength row",
          "[CS-02][J1-D04][J1-D08][FD-10]") {
    const auto tangent_limits = run_limits().solver.tangent;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    const auto wake = [&](const StaticInput& input) {
        auto flow = input.plate().input().conditions(key, Rational(1, 4), 2);
        REQUIRE(flow);
        auto tail =
            j1::seed_free(input.plate().trial(), input.plate().seed(), *flow, tangent_limits.value);
        REQUIRE(tail);
        return std::move(*tail);
    };
    constexpr std::size_t shell = 216;
    constexpr std::size_t n = shell + 18;
    std::vector<double> t(n), d(n), low(n);
    SECTION("offset from prediction, normalization, speed and wake columns") {
        const auto from = flutter_point("solve-flutter-metric-free-zero", 1, 6);
        const auto to = flutter_point("solve-flutter-metric-free-zero", 1, 8);
        REQUIRE(from);
        REQUIRE(to);
        auto predicted = wake(*from);
        auto current = wake(*to);
        const auto initial = from->plate().seed();
        uvlas::structure::PgValues pg(initial.values.begin(), initial.values.end());
        pg[0][0] += Rational(1, 2);
        t[0] = 2;
        t[shell + 1] = 10;
        const BranchPlane plane{{*from, {initial.id, pg}, predicted}, {t, low, -13}};
        const BranchPoint point{*to, to->plate().seed(), current};
        auto evaluate = [&](const std::stop_token& stop = {}) {
            return linearize_branch(plane, point, key, {d, low, 1}, admission.each, tangent_limits,
                                    stop);
        };
        std::stop_source cancel;
        cancel.request_stop();
        auto stopped = evaluate(cancel.get_token());
        REQUIRE_FALSE(stopped);
        REQUIRE(stopped.error().code == Code::Cancelled);
        const auto other = flutter_point("solve-flutter-metric-free-zero", 2, 8);
        REQUIRE(other);
        auto wrong = BranchMetric::prepare(*other, admission.each);
        REQUIRE(wrong);
        const auto stale = wrong->offset(plane.tangent, point, plane.prediction);
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
        const Rational tiny(1, boost::multiprecision::cpp_int(1) << 1200);
        const auto missing =
            linearize_branch(plane, point, key, {d, low, tiny}, admission.each, tangent_limits);
        REQUIRE_FALSE(missing);
        REQUIRE(missing.error().code == Code::PrecisionUnresolved);
        auto short_limit = tangent_limits;
        short_limit.value.bytes = 1;
        const auto denied =
            linearize_branch(plane, point, key, {d, low, 1}, admission.each, short_limit);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
        auto speed = evaluate();
        if (!speed)
            FAIL(speed.error().operation.data()
                 << " code " << static_cast<int>(speed.error().code));
        REQUIRE(speed->norm_squared == 3);
        REQUIRE(speed->residual_numerator == -Rational(1, 4) - Rational(1, 20) - Rational(2, 13));
        REQUIRE(speed->action_numerator == -Rational(1, 13));
        REQUIRE(speed->wind_conversion == 0);
        for (const auto& r : speed->transport.residual)
            REQUIRE(r == uvlas::structure::PgTriple{});
        for (const auto& r : speed->physical.transport_derivative.residual)
            REQUIRE((r == uvlas::structure::PgTriple{0, 1, 0}));
        for (std::size_t i = 0; i < 6; ++i)
            d[shell + 3 * i + 1] = i < 3 ? -.25 : -.5;
        const auto moved = evaluate();
        REQUIRE(moved);
        REQUIRE(moved->residual_numerator == speed->residual_numerator);
        REQUIRE(moved->action_numerator == -Rational(1, 13) - Rational(1, 40));
        for (const auto& r : moved->physical.transport_derivative.residual)
            REQUIRE(r == uvlas::structure::PgTriple{});
        std::ranges::fill(t, 0.);
        const BranchPlane singular{plane.prediction, {t, low, 0}};
        REQUIRE_FALSE(
            linearize_branch(singular, point, key, {d, low, 1}, admission.each, tangent_limits));
        std::swap(predicted[0], predicted[1]);
        REQUIRE_FALSE(evaluate());
    }
    SECTION("speed derivative of eliminated circulation and load at nonzero incidence") {
        const auto input = flutter_point("solve-flutter-free-plus", 1, 8);
        REQUIRE(input);
        auto sheet = wake(*input);
        const BranchPoint point{*input, input->plate().seed(), sheet};
        t[0] = 1;
        const BranchPlane plane{point, {t, low, 0}};
        const auto result =
            linearize_branch(plane, point, key, {d, low, -1}, admission.each, tangent_limits);
        if (!result)
            FAIL(result.error().operation.data()
                 << " code " << static_cast<int>(result.error().code));
        REQUIRE(result->residual_numerator == 0);
        REQUIRE(result->action_numerator == 0);
        const auto& response = result->physical.coupled;
        REQUIRE(response.rows.size() == response.value.wing.rows.size());
        for (std::size_t i = 0; i < response.rows.size(); ++i) {
            const auto variation = response.rows[i].circulation;
            const auto gamma = response.value.wing.rows[i].circulation;
            REQUIRE(gamma != 0);
            REQUIRE(std::abs(variation.hi + variation.lo + gamma / 8) < 1e-11);
        }
        auto center = [](const auto& x) {
            return std::ldexp(x.center.hi + x.center.lo, x.exponent);
        };
        REQUIRE(std::abs(center(response.value.wing.force[2])) > 1e-6);
        for (unsigned k = 0; k < 3; ++k)
            REQUIRE(std::abs(center(response.force[k]) + center(response.value.wing.force[k]) / 4) <
                    1e-9);
    }
}
TEST_CASE("Case speed uses each wind component's own SI bounds", "[CS-02][J1-D04][IO4-01]") {
    const auto source = file("solve-start-free-zero.json");
    auto side = file("solve-start-free-zero.si");
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    const StaticInputLimits input{{13}, {14}, docs, docs, limits, cap, prep, 500000000};
    speed_test::verify_axis(source, std::move(side), input);
}
constexpr std::size_t speed_history_order = 908;
auto extract_pair_at_two_speeds(const char* case_file, const char* si_file, CandidateVisitor& sink,
                                uvlas::numeric::ActionQuota& quota,
                                std::optional<uvlas::numeric::ArnoldiFailure>& failure) {
    const auto source = file(case_file), side = file(si_file);
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    const StaticInputLimits input{{13}, {14}, docs, docs, limits, cap, prep, 500000000};
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    constexpr std::size_t n = speed_history_order;
    std::vector<double> d(n, 1), seed(n);
    // 72 PG columns, two bound panels at two times; perturb the
    // previous x coordinate of the first retained material point.
    constexpr auto material = 12 * 72 + 4;
    constexpr auto previous_x = material + 3 * 6 + 3;
    seed[previous_x] = 0x1p-7;
    d[previous_x] = .25;
    d[material] = 2;
    const Rational width(1, boost::multiprecision::cpp_int(1) << 80);
    const j1::HistoryScaling scales{d, 3, width, width, width, trace};
    const SpeedExtraction policy{
        scales, 1e-12, 1, 2, 3, 4, 5, 1, 8, 6, 1e-10, seed, {n, 2, 8, 6, 1 << 20, 1 << 22}};
    ExtractAtSpeed visitor(policy, quota, sink);
    const std::array<Rational, 2> speeds{6, 8};
    const auto result =
        run_case_speeds(std::as_bytes(std::span{source}), std::as_bytes(std::span{side}), input,
                        {speeds, 2}, {3, 4, 1, 5, 6}, cfg, controls, visitor);
    failure = visitor.failure();
    return result;
}
TEST_CASE("Case speed extraction preserves failures before the first Arnoldi action",
          "[CS-02][J1-D04][J1-D05][N4-07][N4-08]") {
    namespace num = uvlas::numeric;
    std::optional<num::ArnoldiFailure> failure;
    struct Reject final : CandidateVisitor {
        unsigned calls = 0;
        num::Result<void> accept(const Rational&, CaseHistory&, num::ArnoldiCandidates&&,
                                 const std::stop_token&) noexcept override {
            ++calls;
            return std::unexpected(num::Failure(Code::InvalidInput, "test.unexpected"));
        }
    } sink;
    num::ActionQuota quota{9, 9};
    const auto result = extract_pair_at_two_speeds(
        "solve-start-free-zero.json", "solve-start-free-zero.si", sink, quota, failure);
    REQUIRE_FALSE(result);
    REQUIRE(result.error().code == Code::ResourceExceeded);
    REQUIRE(failure);
    REQUIRE(failure->cause.code == result.error().code);
    REQUIRE(failure->diagnostics.actions == 0);
    REQUIRE(failure->diagnostics.attempts == 0);
    REQUIRE(quota.used == 9);
    REQUIRE(sink.calls == 0);
}
TEST_CASE("Case speeds extract full history candidates with one shared action quota",
          "[.][CS-02][J1-D04][J1-D05][N4-07][N4-08]") {
    namespace num = uvlas::numeric;
    std::optional<num::ArnoldiFailure> failure;
    struct Samples final : CandidateVisitor {
        std::array<std::optional<num::ArnoldiCandidates>, 2> values;
        std::size_t used{};
        num::Result<void> accept(const Rational& speed, CaseHistory& point,
                                 num::ArnoldiCandidates&& batch,
                                 const std::stop_token&) noexcept override {
            if (used >= 2 || speed != (used == 0 ? 6 : 8) || point.order() != speed_history_order ||
                batch.stamp.generation != point.endpoint_key().generation)
                return std::unexpected(num::Failure(Code::InvalidInput, "test.point"));
            values[used++].emplace(std::move(batch));
            return {};
        }
    } sink;
    num::ActionQuota quota{128, 0};
    const auto result = extract_pair_at_two_speeds(
        "solve-start-free-plus.json", "solve-start-free-plus.si", sink, quota, failure);
    CAPTURE(quota.used, sink.used);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    REQUIRE_FALSE(failure);
    REQUIRE(sink.used == 2);
    std::uint64_t actions = 0;
    for (std::size_t i = 0; i < sink.used; ++i) {
        const auto& batch = *sink.values[i];
        REQUIRE(batch.stamp.generation == 4 + i);
        REQUIRE_FALSE(batch.candidates.empty());
        actions += batch.diagnostics.actions;
        for (const auto& item : batch.candidates) {
            CAPTURE(i, item.value, item.added_conjugate, batch.diagnostics.actions,
                    batch.diagnostics.backend_iterations.value_or(0));
            REQUIRE(item.vector.size() == speed_history_order);
        }
    }
    REQUIRE(actions == quota.used);
}
TEST_CASE("Case speeds drive independent loaded equilibrium history actions",
          "[CS-02][J1-D04][J1-D05][N4-08]") {
    const auto source = file("solve-start-free-plus.json"), side = file("solve-start-free-plus.si");
    constexpr InputLimits docs{
        1048576, 128, 100000, 50000, 1024, 256, 500000, Admission::EstimateAdmission, 500000000};
    const StaticInputLimits input{{13}, {14}, docs, docs, limits, cap, prep, 500000000};
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    SECTION("a failed point retains its diagnostic and stops the sweep") {
        const auto flat = file("solve-start-free-zero.json"),
                   exact = file("solve-start-free-zero.si");
        const std::array<Rational, 2> speeds{6, 8};
        speed_test::RejectPoint reject;
        const auto ended =
            run_case_speeds(std::as_bytes(std::span{flat}), std::as_bytes(std::span{exact}), input,
                            {speeds, 2}, {3, 4, 1, 5, 6}, cfg, controls, reject);
        REQUIRE_FALSE(ended);
        REQUIRE(ended.error().code == Code::EigenCoverageUnresolved);
        REQUIRE(Text(ended.error().operation.data()) == "test.reject");
        REQUIRE(reject.calls == 1);
    }
    speed_test::verify(source, side, input, cfg, controls);
}

TEST_CASE("Case history rejects a different transport or insufficient budget before equilibrium",
          "[CS-02][J1-D04][N4-08]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    j1::TransientControls controls{
        prescribed_limits(cfg).transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    const auto rejected = [&](const std::string& label, Code expected, std::stop_token stop = {}) {
        auto x = prescribed_case(label);
        REQUIRE(x);
        auto result = CaseHistory::prepare(std::move(*x), {3, 4, 1, 5, 6}, cfg, controls, stop);
        REQUIRE_FALSE(result);
        REQUIRE(result.error().code == expected);
    };
    rejected("solve-start-zero", Code::Unsupported);
    std::stop_source cancel;
    cancel.request_stop();
    const std::string label = "solve-start-free-plus";
    rejected(label, Code::Cancelled, cancel.get_token());
    cfg.host_nanoseconds = 1;
    rejected(label, Code::ResourceExceeded);
    cfg.host_nanoseconds.reset();
    cfg.wake_intervals = 0;
    rejected(label, Code::InvalidInput);
    cfg.wake_intervals = 2;
    controls.endpoint.flow.growth.material_points = 5;
    rejected(label, Code::ResourceExceeded);
    controls.endpoint.flow.growth.material_points = 6;
    controls.endpoint.plate.integration.bytes = 1;
    rejected(label, Code::ResourceExceeded);
}
TEST_CASE("Case history extracts Ritz candidates at a free operating point",
          "[.][CS-02][J1-D04][J1-D05][N4-07]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    auto input = prescribed_case("solve-start-free-plus");
    REQUIRE(input);
    const auto count = input->equilibrium().plate().seed().values.size();
    const auto material = 12 * count + 4;
    const auto history = CaseHistory::prepare(std::move(*input), key, cfg, controls);
    if (!history)
        FAIL(history.error().operation.data()
             << " code " << static_cast<int>(history.error().code));
    auto& op = **history;
    namespace num = uvlas::numeric;
    const auto k = op.endpoint_key();
    const auto n = op.order();
    REQUIRE(n == 908);
    std::vector<double> d(n, 1), seed(n);
    seed[material + 21] = 0x1p-7;
    d[material + 21] = .25;
    d[material] = 2;
    const auto width = Rational(1, boost::multiprecision::cpp_int(1) << 80);
    const j1::HistoryScaling scales{d, 3, width, width, width, trace};
    num::ArnoldiRequest request{
        {k.model, k.trial, k.generation, 1, 2, 3, 4, 5}, 1, 8, 6, 1e-10, seed};
    num::ActionQuota quota{64, 0};
    const auto run = [&](const std::stop_token& stop = {}) {
        return op.extract(scales, 1e-12, request, {n, 2, 8, 6, 1 << 20, 1 << 22}, quota, stop);
    };
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = run(cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().cause.code == Code::Cancelled);
    --request.stamp.trial;
    const auto stale = run();
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().cause.code == Code::StaleGeneration);
    ++request.stamp.trial;
    auto invalid = scales;
    invalid.diagonal = std::span{d}.first(n - 1);
    const auto wrong = op.extract(invalid, 1e-12, request, {n, 2, 8, 6, 1 << 20, 1 << 22}, quota);
    REQUIRE_FALSE(wrong);
    REQUIRE(wrong.error().cause.code == Code::InvalidInput);
    REQUIRE(quota.used == 0);
    auto result = run();
    CAPTURE(quota.used);
    if (!result) {
        const auto& e = result.error();
        FAIL(e.cause.operation.data()
             << " code " << static_cast<int>(e.cause.code) << " attempts " << e.diagnostics.attempts
             << " convergence " << e.diagnostics.converged.value_or(999));
    }
    REQUIRE(result->stamp == request.stamp);
    REQUIRE(result->diagnostics.actions == quota.used);
    REQUIRE_FALSE(result->candidates.empty());
    for (const auto& item : result->candidates) {
        CAPTURE(item.value, item.added_conjugate,
                result->diagnostics.backend_iterations.value_or(0));
        REQUIRE(item.vector.size() == n);
    }
    REQUIRE(op.execution());
}
TEST_CASE("Two-panel Case original coefficients and mapping inputs",
          "[.case-matrix][CS-02][J1-D04][J1-D05][UW-D04]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    auto input = prescribed_case("solve-start-free-plus");
    REQUIRE(input);
    const auto count = input->equilibrium().plate().seed().values.size();
    const auto material = 12 * count + 4;
    const auto history = CaseHistory::prepare(std::move(*input), key, cfg, controls);
    if (!history)
        FAIL(history.error().operation.data()
             << " code " << static_cast<int>(history.error().code));
    auto& op = **history;
    std::vector<uvlas::numeric::WordPair> direction(material + 6 * 6 + 4);
    REQUIRE(op.order() == direction.size());
    direction[material + 3 * 6 + 3].hi = 0x1p-9;
    const auto width = Rational(1, boost::multiprecision::cpp_int(1) << 80);
    REQUIRE(op.order() == 908);
    struct ColumnCase {
        const j1::TransientModel& model;
        pg::PgTraceId id;
        pg::PgValues zero, u;
    };
    const ColumnCase t{op.model(), op.input().plate().seed().id,
                       pg::PgValues(op.input().plate().reference().size()), pg::PgValues(count)};
    const auto& x = op.endpoint();
    const auto& e = op.limits();
    SECTION("certified direction") {
        const auto k = op.endpoint_key();
        const uvlas::numeric::EigenStamp live{k.model, k.trial, k.generation, 1, 2, 3, 4, 5};
        j1::HistoryComparison comparison(live, t.model, x);
        const j1::HistoryVerification verify{
            comparison, live, {236, 64ULL << 20, 100000000, 32768}};
        auto changed = verify;
        ++changed.live.scales;
        auto stale = op.apply(direction, width, {}, &changed);
        REQUIRE_FALSE(stale);
        REQUIRE(stale.error().code == Code::StaleGeneration);
        const auto plan = uvlas::numeric::comparison_plan(236);
        REQUIRE(plan);
        auto shortfall = verify;
        shortfall.limits.bytes = plan->preparation_bytes - 1;
        auto denied = op.apply(direction, width, {}, &shortfall);
        REQUIRE_FALSE(denied);
        REQUIRE(denied.error().code == Code::ResourceExceeded);
        const auto copy = x;
        auto other = comparison.admit(live, verify.limits, t.model, copy);
        REQUIRE_FALSE(other);
        REQUIRE(other.error().code == Code::StaleGeneration);
        std::optional<j1::EndpointLoad> positive;
        for (unsigned pass = 0; pass < 2; ++pass) {
            if (pass)
                direction[material + 3 * 6 + 3].hi *= -1;
            const auto result = op.apply(direction, width, {}, &verify);
            if (!result)
                FAIL(result.error().operation.data()
                     << " code " << static_cast<int>(result.error().code) << " pass " << pass);
            REQUIRE(result->require_complete());
            REQUIRE(result->component_error.size() == 908);
            REQUIRE(result->endpoint_load);
            const auto& load = *result->endpoint_load;
            REQUIRE(load.key == k);
            for (unsigned a = 0; a < 3; ++a) {
                REQUIRE(load.origin[a].hi == x.origin[a].hi);
                REQUIRE(load.origin[a].lo == x.origin[a].lo);
            }
            auto component = [](const auto& v) {
                const Rational scale =
                    v.exponent >= 0 ? Rational(boost::multiprecision::cpp_int(1) << v.exponent)
                                    : Rational(1, boost::multiprecision::cpp_int(1) << -v.exponent);
                return std::pair{Rational((Rational(v.center.hi) + Rational(v.center.lo)) * scale),
                                 Rational(Rational(v.radius) * scale)};
            };
            bool active_force = false, active_moment = false;
            for (unsigned j = 0; j < 6; ++j) {
                const auto [center, local] = component(load.local[j]);
                const auto& flow = result->step.action.flow;
                const auto measured = component(j < 3 ? flow.force[j] : flow.moment[j - 3]);
                REQUIRE(center == measured.first);
                REQUIRE(local == measured.second);
                REQUIRE(load.mapping[j] >= 0);
                REQUIRE(load.solve[j] >= 0);
                const Rational total = local + Rational(load.mapping[j]) + Rational(load.solve[j]);
                if (abs(center) > total)
                    (j < 3 ? active_force : active_moment) = true;
                if (positive) {
                    const auto [opposite, gap] = component(positive->local[j]);
                    REQUIRE(abs(opposite + center) <= gap + Rational(positive->mapping[j]) +
                                                          Rational(positive->solve[j]) + total);
                }
                const auto value = center.convert_to<double>();
                const auto radius = local.convert_to<double>();
                CAPTURE(j, value, radius, load.mapping[j], load.solve[j]);
                REQUIRE(total >= 0);
            }
            REQUIRE(active_force);
            REQUIRE(active_moment);
            if (!pass)
                positive = load;
            const auto& err = result->component_error;
            const auto max_error = [&](std::size_t start, std::size_t n) {
                double peak = 0;
                for (std::size_t k0 = start; k0 < start + n; ++k0)
                    peak = std::max(peak, *err.at(k0));
                return peak;
            };
            const double q = max_error(0, 216), v = max_error(216, 216), g = max_error(864, 2),
                         w = max_error(868, 36);
            CAPTURE(q, v, g, w);
            REQUIRE(q > 0);
            REQUIRE(v > 0);
            REQUIRE(g > 0);
            REQUIRE(w > 0);
            REQUIRE(q <= 8.207e-24);
            REQUIRE(v <= 4.924e-23);
            REQUIRE(g <= 2.709e-21);
            REQUIRE(w <= 1.887e-17);
        }
    }
    SECTION("original action") {
        j1::TransientPoint fixed;
        pg::shell::Bdf2Point point;
        for (unsigned index : {2u, 216u, 217u, 218u, 235u}) {
            CAPTURE(index);
            const auto actual = j1::column_test::take(
                j1::comparison_detail::original_column(t.model, x, e, index, fixed));
            const auto reference = j1::column_test::original_column(t, x, e, point, index);
            REQUIRE(actual.rows.size() == 236);
            for (std::size_t r = 0; r < actual.rows.size(); ++r) {
                CAPTURE(r);
                REQUIRE(bool(actual.rows[r].center == reference.rows[r].first));
                REQUIRE(bool(actual.rows[r].radius == reference.rows[r].second));
            }
        }
        auto invalid = j1::comparison_detail::original_column(t.model, x, e, 236, fixed);
        REQUIRE_FALSE(invalid);
        REQUIRE(invalid.error().code == Code::InvalidInput);
    }
    SECTION("residual") {
        const auto product = j1::column_test::take(op.apply(direction, width));
        j1::column_test::export_mapping(t, x, e, product);
        const auto rows = j1::column_test::take(
            j1::history_residuals(t.model, product.step, e.plate.integration));
        REQUIRE(rows.size() == 452);
        for (const auto& row : rows) {
            if (row.equation != j1::HistoryEquation::KinematicSpeed)
                std::cout << "residual " << row.output << " " << row.center << " " << row.radius
                          << "\n";
        }
        REQUIRE(std::cout.good());
    }
    for (unsigned part = 0; part < 6; ++part) {
        DYNAMIC_SECTION("matrix-" << part) {
            pg::shell::Bdf2Point point;
            for (unsigned col = part; col < 236; col += 6) {
                CAPTURE(col);
                j1::column_test::write_column(t, x, e, point, col);
            }
        }
    }
}
TEST_CASE("Case equilibrium drives the complete fixed-age history action",
          "[CS-02][J1-D04][J1-D05][UW-D04]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::TransientControls controls{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10};
    controls.endpoint.projection = initial.work;
    controls.endpoint.projection->bytes = 24ULL << 30;
    controls.endpoint.plate.integration.bytes = 24ULL << 30;
    controls.endpoint.value.reduced = controls.endpoint.derivative.reduced =
        Rational(controls.force_tolerance) * Rational(controls.linear_fraction) / 8;
    const uvlas::coupled::transfer::Key key{3, 4, 1, 5, 6};
    auto input = prescribed_case("solve-start-free-plus");
    REQUIRE(input);
    const auto count = input->equilibrium().plate().seed().values.size();
    const auto material = 12 * count + 4;
    const auto history = CaseHistory::prepare(std::move(*input), key, cfg, controls);
    if (!history)
        FAIL(history.error().operation.data()
             << " code " << static_cast<int>(history.error().code));
    auto& op = **history;
    std::vector<uvlas::numeric::WordPair> direction(material + 6 * 6 + 4);
    REQUIRE(op.order() == direction.size());
    direction[material + 3 * 6 + 3].hi = 0x1p-9;
    const auto width = Rational(1, boost::multiprecision::cpp_int(1) << 80);
    const auto before = op.execution();
    REQUIRE(before);
    REQUIRE(before->spent.iterations > 0);
    std::stop_source cancel;
    cancel.request_stop();
    const auto stopped = op.apply(direction, width, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
    const auto small = op.apply(std::span{direction}.first(direction.size() - 1), width);
    REQUIRE_FALSE(small);
    REQUIRE(small.error().code == Code::InvalidInput);
    const auto product = op.apply(direction, width);
    if (!product)
        FAIL(product.error().operation.data()
             << " code " << static_cast<int>(product.error().code));
    REQUIRE(product->values.size() == op.order());
    REQUIRE(product->conversion <= width);
    const auto& result = product->step;
    REQUIRE(result.products > 0);
    REQUIRE(result.maximum_scaled <= Rational(controls.linear_fraction));
    REQUIRE(result.next.owner->wake()->rows().size() == 6);
    REQUIRE(result.next.owner->wake()->transport_converged());
    REQUIRE(result.next.owner->current().time == Rational(1, 2));
    REQUIRE(result.action.candidate->current().time == Rational(3, 4));
    REQUIRE(std::abs(result.next.owner->wake()->circulation().front().gamma.hi) > 1e-4);
    REQUIRE(product->values[material].hi < 0);
    const auto& velocity = result.action.flow.transport.front().velocity[0];
    const auto dv = std::ldexp(velocity.center.hi + velocity.center.lo, velocity.exponent);
    REQUIRE(std::abs(dv) > 1e-12);
    const auto dx = product->values[material].hi + product->values[material].lo;
    REQUIRE(std::abs((3 * dx + 0x1p-9) / .5 - dv) <= controls.linear_fraction * 1e-12);
    direction[material + 3 * 6 + 3].hi = -0x1p-9;
    const auto opposite = op.apply(direction, width);
    REQUIRE(opposite);
    REQUIRE(opposite->step.next.owner == result.next.owner);
    REQUIRE(opposite->values.size() == op.order());
    for (std::size_t i = 0; i < op.order(); ++i) {
        REQUIRE(opposite->values[i].hi == -product->values[i].hi);
        REQUIRE(opposite->values[i].lo == -product->values[i].lo);
    }
    const auto after = op.execution();
    REQUIRE(after);
    REQUIRE(after->spent.iterations == before->spent.iterations);
    REQUIRE(after->spent.nanoseconds >= before->spent.nanoseconds);
}
TEST_CASE("Loaded interval advances the inherited sheet under nonzero incidence",
          "[.loaded-interval][CS-02][UW-D03][J1-D03]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    j1::AdvanceLimits controls{{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10},
                               4096,
                               initial.work,
                               Rational(1, 1000)};

    // The auxiliary history contains the exact constrained mass solve.
    // Keep its integer width through the first dynamic residual. The
    // projection grid stays at 256 bits, independent of the input cap.
    controls.solve.endpoint.projection = initial.work;
    controls.solve.endpoint.projection->bytes = 24ULL << 30;
    controls.solve.endpoint.plate.integration.bytes = 24ULL << 30;
    // Split half of the linear residual allowance between the residual
    // and the Jacobian action, reserving space for scalar conversion.
    const Rational allowance =
        Rational(controls.solve.force_tolerance) * Rational(controls.solve.linear_fraction) / 8;
    controls.solve.endpoint.value.reduced = allowance;
    controls.solve.endpoint.derivative.reduced = allowance;
    const auto source = prescribed_case("solve-start");
    REQUIRE(source);
    const auto& plate = source->equilibrium().plate();
    const uvlas::coupled::transfer::Key key{3, 4, plate.input().data().shell, 5, 6};
    const auto run = run_prescribed_plate(*source, key, cfg, initial, controls);
    if (!run)
        FAIL(run.error().operation.data() << " code " << static_cast<int>(run.error().code));
    const auto& end = run->last.recovered.candidate;
    REQUIRE(end->current().time == 1);
    REQUIRE(end->wake()->epoch().value == 4);
    REQUIRE(end->wake()->material_epoch().value == 6);
    REQUIRE(end->wake()->rows().size() == 18);
    REQUIRE(end->current().position != run->start.initial.parent->current().position);
    REQUIRE(end->current().velocity != run->start.initial.parent->current().velocity);
    REQUIRE(run->execution.spent.iterations > run->start.execution.spent.iterations);
}
struct AcceptedFrames final : PrescribedRecorder {
    std::array<std::size_t, 5> rows{};
    unsigned count{};
    std::uint64_t elapsed{};
    uvlas::numeric::Result<void> begin(const j1::TransientModel&,
                                       const PrescribedStart& start) noexcept override {
        rows[0] = start.initial.parent->wake()->rows().size();
        elapsed = start.execution.spent.nanoseconds;
        count = 1;
        return {};
    }
    uvlas::numeric::Result<void>
    accept(const j1::TransientModel&, const j1::AcceptedStep& step,
           const uvlas::numeric::ExecutionRecord& execution) noexcept override {
        if (count >= rows.size() || step.recovered.candidate->wake()->epoch().value != count ||
            step.step.endpoint.parent->wake()->epoch().value != count - 1 ||
            execution.spent.nanoseconds <= elapsed)
            return std::unexpected(uvlas::numeric::Failure(Code::StaleGeneration, "test.sequence"));
        elapsed = execution.spent.nanoseconds;
        rows[count++] = step.recovered.candidate->wake()->rows().size();
        return {};
    }
};
TEST_CASE("Prescribed checkpoint across independent Case preparations",
          "[.prescribed-checkpoint][IO4-06][J1-D08][CS-02]") {
    using namespace uvlas::app;
    const auto dir = std::filesystem::path(UVLAS_PLATE_INPUTS);
    const auto checked = load_case(dir / "solve-start-zero.json");
    REQUIRE(checked);
    const auto model = file("solve-start-zero.json"), si = file("solve-start-zero.si");
    auto input =
        prepare_prescribed_input(std::as_bytes(std::span{model}), std::as_bytes(std::span{si}),
                                 {{1},
                                  {2},
                                  acquisition.input,
                                  acquisition.input,
                                  acquisition.catalog,
                                  cap,
                                  prep,
                                  memory_bytes});
    REQUIRE(input);
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    const auto work = initial.work;
    const j1::AdvanceLimits controls{{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10},
                                     4096,
                                     work,
                                     Rational(1, 1000)};
    const j1::EndpointHistoryLimits history{
        {{{10000000, work, work}, 10000000}, 32000000}, 64000000, work};
    constexpr ManifestLimits manifest{acquisition.input, 32ULL << 20, 256, 4, 10000000, 32000000};
    const CaseReplayLimits replay{{history, {256, 10000000, 32000000, work}},
                                  work,
                                  {512, 512, 8, {manifest, 256, 8, 64000000, 128000000}},
                                  {acquisition.catalog.token, {16384, 100000}, 100000},
                                  {10000, 10000000, 100000000, {16384, 100000}}};
    PrescribedCheckpoint disk{*checked, replay, {}, {}, 1000000};
    const bool resume = std::filesystem::exists("restart");
    if (resume)
        disk.resume.emplace("checkpoint-2");
    else
        disk.save.emplace(PrescribedCheckpoint::Save{".", 2});
    const auto& plate = input->equilibrium().plate();
    AcceptedFrames frames;
    if (resume)
        frames.count = 3;
    const auto run = run_prescribed_plate(*input, {3, 4, plate.input().data().shell, 5, 6}, cfg,
                                          initial, controls, {}, &frames, &disk);
    if (!run)
        FAIL(run.error().operation.data() << " code " << static_cast<int>(run.error().code));
    REQUIRE(frames.count == 5);
    REQUIRE(frames.rows[2] == (resume ? 0 : 12));
    REQUIRE(frames.rows[3] == 15);
    REQUIRE(frames.rows[4] == 18);
    const auto& last = run->last.recovered.candidate;
    REQUIRE(last->current().time == 1);
    REQUIRE(last->earlier().time == Rational(3, 4));
    const auto image = j1::save_transient_parent(
        {{plate.trial(), plate.input().data().density, input->interval().step},
         run->start.initial.parent->grid(),
         run->start.initial.parent->wake()->model(),
         run->start.steady.branch().conditions.density},
        run->last.step.endpoint, controls.solve.endpoint, history.start.blocks);
    REQUIRE(image);
    auto write = [resume](const std::string& part, const auto& data) {
        std::ofstream bytes((resume ? "resumed." : "continuous.") + part, std::ios::binary);
        for (auto byte : data)
            bytes.put(static_cast<char>(byte));
        bytes.close();
        REQUIRE(bytes.good());
    };
    write("plate", image->plate);
    write("wake", image->wake);
}
TEST_CASE("Full interval retains all material rows and honors both Case limits",
          "[CS-02][J1-D03][UW-D03][IO4-05]") {
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    const j1::AdvanceLimits controls{{initial.transient, {1ULL << 26, 90, 100}, 1e-12, .25, 8, 10},
                                     4096,
                                     initial.work,
                                     Rational(1, 1000)};
    for (auto name : {"solve-start-steps", "solve-start-rows", "solve-start-zero"}) {
        CAPTURE(name);
        const auto source = prescribed_case(name);
        REQUIRE(source);
        const auto& plate = source->equilibrium().plate();
        const uvlas::coupled::transfer::Key key{3, 4, plate.input().data().shell, 5, 6};
        AcceptedFrames frames;
        const auto run = run_prescribed_plate(*source, key, cfg, initial, controls, {}, &frames);
        if (std::string_view(name) != "solve-start-zero") {
            REQUIRE(frames.count == 0);
            REQUIRE_FALSE(run);
            REQUIRE(run.error().code == Code::ResourceExceeded);
            REQUIRE(std::string_view(run.error().operation.data()) ==
                    (std::string_view(name) == "solve-start-steps" ? "interval.steps"
                                                                   : "interval.wake_rows"));
            continue;
        }
        if (!run)
            FAIL(run.error().operation.data() << " code " << static_cast<int>(run.error().code));
        const auto& end = run->last.recovered.candidate;
        REQUIRE(end->current().time == 1);
        REQUIRE(frames.count == 5);
        REQUIRE(frames.rows == (std::array<std::size_t, 5>{6, 9, 12, 15, 18}));
        REQUIRE(end->earlier().time == Rational(3, 4));
        REQUIRE(end->wake()->epoch().value == 4);
        REQUIRE(end->wake()->material_epoch().value == 6);
        REQUIRE(end->wake()->rows().size() == 18);
        REQUIRE(end->current().position == run->start.initial.parent->current().position);
        REQUIRE(end->current().velocity == run->start.initial.parent->current().velocity);
        REQUIRE(run->execution.spent.nanoseconds > run->start.execution.spent.nanoseconds);
        REQUIRE(run->execution.spent.iterations == run->start.execution.spent.iterations);
    }
}
TEST_CASE("Transient observations sample the accepted physical time and recovered support",
          "[CS-02][J1-D04][J1-D08]") {
    auto source = prescribed_case("solve-start-zero");
    REQUIRE(source);
    const auto& plate = source->equilibrium().plate();
    auto cfg = run_limits();
    cfg.wake_intervals = 2;
    const auto initial = prescribed_limits(cfg);
    const auto result =
        start_prescribed_plate(*source, {3, 4, plate.input().data().shell, 5, 6}, cfg, initial);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    const auto& frame = result->initial;
    const auto& a = frame.inherited.conditions;
    const j1::TransientModel model{{plate.trial(), plate.input().data().density, a.step},
                                   frame.parent->grid(),
                                   frame.parent->wake()->model(),
                                   a.density};
    const pg::PgValues load(plate.reference().size());
    const j1::AdvanceLimits controls{{initial.transient, {1ULL << 24, 90, 100}, 1e-7, .25, 4, 6},
                                     4096,
                                     initial.work,
                                     Rational(1, 1000)};
    const auto step = j1::advance_transient(
        model, {frame.parent, {plate.seed().id, load}, a.wind, a.origin}, controls);
    if (!step)
        FAIL(step.error().operation.data() << " code " << static_cast<int>(step.error().code));
    const auto sample = observe_prescribed_plate(*source, *step, obs_limits);
    REQUIRE(sample);
    REQUIRE(sample->key == step->recovered.candidate->grid().key);
    REQUIRE(sample->rows.size() == 7);
    const auto& action = step->step.endpoint;
    const auto replay = observe_prescribed_plate(*source, action, step->recovered, obs_limits);
    REQUIRE(replay);
    for (std::size_t i = 0; i < 7; ++i) {
        const auto& row = sample->rows[i];
        REQUIRE(row.time == Rational(1, 4));
        REQUIRE(row.id == result->steady.observations.rows[i].id);
        REQUIRE(row.components.size() == (i == 0 ? 6 : 3));
        for (std::size_t k = 0; k < row.components.size(); ++k) {
            REQUIRE(row.components[k].center == replay->rows[i].components[k].center);
            if (row.quantity != StaticQuantity::Position)
                REQUIRE(row.components[k].center == 0);
        }
    }
    auto other = prescribed_case("solve-start");
    REQUIRE(other);
    const auto foreign = observe_prescribed_plate(*other, *step, obs_limits);
    REQUIRE_FALSE(foreign);
    REQUIRE(foreign.error().code == Code::StaleGeneration);
    auto mixed = step->recovered;
    mixed.candidate = frame.parent;
    auto stale = observe_prescribed_plate(*source, action, mixed, obs_limits);
    REQUIRE_FALSE(stale);
    REQUIRE(stale.error().code == Code::StaleGeneration);
    auto budget = obs_limits;
    budget.rows = 6;
    auto refused = observe_prescribed_plate(*source, *step, budget);
    REQUIRE_FALSE(refused);
    REQUIRE(refused.error().code == Code::ResourceExceeded);
    std::stop_source cancel;
    cancel.request_stop();
    auto stopped = observe_prescribed_plate(*source, *step, obs_limits, cancel.get_token());
    REQUIRE_FALSE(stopped);
    REQUIRE(stopped.error().code == Code::Cancelled);
}
TEST_CASE("Case equilibrium feeds a prescribed two-strip J1 initial frame",
          "[CS-02][J1-D03][SH-D03][UW-D03]") {
    auto source = prescribed_case("solve-start");
    if (!source)
        FAIL(source.error().operation.data() << " code " << static_cast<int>(source.error().code));
    const auto& plate = source->equilibrium().plate();
    const uvlas::coupled::transfer::Key key{3, 4, plate.input().data().shell, 5, 6};
    auto cfg = run_limits();
    const auto initial = prescribed_limits(cfg);
    cfg.wake_intervals = 0;
    const auto missing = start_prescribed_plate(*source, key, cfg, initial);
    REQUIRE_FALSE(missing);
    REQUIRE(missing.error().code == Code::InvalidInput);
    cfg.wake_intervals = 2;
    const auto result = start_prescribed_plate(*source, key, cfg, initial);
    if (!result)
        FAIL(result.error().operation.data() << " code " << static_cast<int>(result.error().code));
    const auto& frame = result->initial;
    REQUIRE(frame.plate.auxiliary.time == -source->interval().step);
    REQUIRE(frame.inherited.conditions.step == source->interval().step);
    REQUIRE(result->execution.spent.iterations == result->steady.execution.spent.iterations);
    REQUIRE(result->execution.spent.nanoseconds > result->steady.execution.spent.nanoseconds);
    const auto& wing = result->steady.branch().solution.wing;
    REQUIRE(frame.rates.size() == wing.rows.size());
    REQUIRE_FALSE(frame.inherited.fixed_age);
    const auto span = frame.inherited.conditions.spanwise;
    REQUIRE(frame.frozen.size() == 3 * span);
    REQUIRE(frame.detached.size() == 3 * (span + 1));
    for (std::size_t j = 0; j < wing.rows.size(); ++j) {
        REQUIRE(frame.inherited.flow.rows[j].circulation == wing.rows[j].circulation);
        REQUIRE(std::isfinite(frame.rates[j].rate.hi));
        REQUIRE(std::abs(frame.rates[j].rate.hi) > 1e-8);
    }
    for (std::size_t j = 0; j < frame.frozen.size(); ++j) {
        const auto& band = frame.frozen[j];
        REQUIRE(band.epoch.value == j / span);
        REQUIRE(band.strength.hi == wing.rows[wing.rows.size() - span + j % span].circulation);
    }
    const auto& lift = wing.force[2];
    REQUIRE(std::abs(std::ldexp(lift.center.hi + lift.center.lo, lift.exponent) - 1.45942) < 5e-6);
    Rational reaction{}, total{}, inertia{};
    for (std::size_t i = 0; i < plate.translation().size(); ++i) {
        reaction += plate.translation()[i] * frame.plate.balance.support[i][2];
        total += plate.translation()[i] * frame.total_force[i][2];
        inertia += plate.translation()[i] * frame.plate.balance.inertia[i][2];
    }
    CAPTURE(reaction.convert_to<double>(), total.convert_to<double>(), inertia.convert_to<double>(),
            frame.rates[0].rate.hi);
    REQUIRE(reaction < 0);
    REQUIRE(reaction + total == inertia);
    const auto packet = observe_prescribed_plate(*source, frame, obs_limits);
    if (!packet)
        FAIL(packet.error().operation.data() << " code " << static_cast<int>(packet.error().code));
    REQUIRE(packet->rows.size() == 7);
    const auto& rows = packet->rows;
    for (const auto& row : rows)
        REQUIRE(row.time == 0);
    REQUIRE(rows[0].components[2].center == reaction);
    REQUIRE(rows[3].components[2].center !=
            result->steady.observations.rows[3].components[2].center);
    // Independent virtual work of the original Cartesian PG loads
    // against three translations and three rotations about (1,2,3).
    for (unsigned k = 0; k < 3; ++k) {
        const auto a = (k + 1) % 3, b = (k + 2) % 3;
        Rational force{}, moment{}, support{}, torque{};
        for (std::size_t j = 0; j < plate.translation().size(); ++j) {
            const auto& t = plate.translation()[j];
            const auto& x = frame.plate.position[j];
            const auto& f = frame.total_force[j];
            const auto& r = frame.plate.balance.support[j];
            force += t * f[k];
            support += t * r[k];
            moment += (x[a] - t * (a + 1)) * f[b] - (x[b] - t * (b + 1)) * f[a];
            torque += (x[a] - t * (a + 1)) * r[b] - (x[b] - t * (b + 1)) * r[a];
        }
        REQUIRE(rows[0].components[k].center == support);
        REQUIRE(rows[0].components[3 + k].center == torque);
        REQUIRE(abs(rows[3].components[k].center - force) < Rational(1, 100000000000LL));
        REQUIRE(abs(rows[5].components[k].center - moment) < Rational(1, 100000000000LL));
        REQUIRE(rows[3].components[k].center == 40 * rows[1].components[k].center);
        REQUIRE(rows[4].components[k].center - rows[2].components[k].center == (k == 0 ? 1 : 0));
    }
}
#endif
} // namespace
