#include "app/catalog.hpp"
#include "io/test_traction_probes.hpp"
#include "io/traction_plate.hpp"
#include "structure/pg_equilibrium.hpp"

#include <catch2/catch_test_macros.hpp>

#include <fstream>

namespace {
using namespace uvlas::io;
namespace pg = uvlas::structure;
using namespace pg::shell;
using uvlas::numeric::Code;
using Q = Rational;
namespace fs = std::filesystem;
constexpr TokenLimits token{4096, 4096, 16, 1000000};
constexpr StaticPlateLimits cap{{token, 10000, 2048, 1000000, 100000000, 10000000, 10000000, 512},
                                {token, {16384, 100000}, 100000},
                                1000000};
constexpr ExternalLimits external{uvlas::app::acquisition.input, token, {16384, 100000}, 10000000};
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
auto request(const fs::path& path) {
    std::ifstream f(path, std::ios::binary);
    REQUIRE(f.good());
    std::string raw{std::istreambuf_iterator<char>(f), {}};
    DocumentBudget budget{500000000};
    std::optional<InputDiagnostic> diag;
    return read_document(std::as_bytes(std::span{raw}), {99}, Envelope::SiRequirements,
                         external.input, budget, diag);
}
auto prepare(const CheckedCase& source, const InputDocument& si, const std::stop_token& stop = {}) {
    DocumentBudget budget{500000000};
    std::optional<StaticPlateIssue> issue;
    auto plate = prepare_traction_plate(source, si, cap, prep, external, budget, stop, issue);
    if (!plate)
        UNSCOPED_INFO(plate.error().operation.data()
                      << " code " << static_cast<int>(plate.error().code) << " node "
                      << (issue ? issue->node.value_or(-1) : -2));
    return plate;
}
pg::PgTriple rotate(const pg::PgFrame& world, const pg::PgTriple& x) {
    pg::PgTriple out{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            out[i] += world.rotation[i][j] * x[j];
    return out;
}
TEST_CASE("Three R-05 inputs recover the analytical displacement and six support components from "
          "PG equilibrium",
          "[IO4-03][IO4-04][SH-D03][SH-D04][SH-D05][FD-09]") {
    const Q tolerance(1, 1000000000000LL);
    const PlateNewton controls{1000000,    2,  tolerance, tolerance, tolerance,
                               Q(1, 2048), 30, 12,        trace};
    const Q stretch(1025, 1024), pressure = 100000000000LL * stretch * (stretch * stretch - 1);
    const Q force = pressure * 2 * Q(127, 50000);
    const pg::PgTriple origin{2, 1, 3};
    const std::array<Q, 9> expected{0, Q(1, 512), 0, 0, -force, 0, force, 0, force};
    for (const std::string route : {"parametric", "gmsh", "nastran"}) {
        DYNAMIC_SECTION(route) {
            CAPTURE(route);
            const auto source =
                uvlas::app::load_case(fs::path(UVLAS_REFERENCE_INPUTS) / route / "case.json");
            REQUIRE(source);
            auto si = request(fs::path(UVLAS_SCHEMA_INPUTS) / (route + ".request"));
            REQUIRE(si);
            auto result = prepare(*source, *si);
            REQUIRE(result);
            const auto& local = result->local;
            const auto& d = local.input().data();
            REQUIRE(d.density == 7850);
            REQUIRE(d.young == 200000000000LL);
            REQUIRE(d.poisson == 0);
            REQUIRE(d.mesh.thickness.front() == Q(127, 50000));
            REQUIRE(result->traction.constant == pg::PgTriple{pressure, 0, 0});
            REQUIRE_FALSE(local.input().conditions({3, 4, d.shell, 5, 6}, Q(1, 2)));
            auto solution =
                solve_plate_tension(local.trial(), result->traction, controls, {trace, trace});
            if (!solution)
                UNSCOPED_INFO(solution.error().cause.operation.data()
                              << " " << static_cast<int>(solution.error().cause.code));
            REQUIRE(solution);
            const auto& step = solution->accepted.back();
            REQUIRE(solution->accepted.size() > 1);
            REQUIRE(abs(step.stretch - stretch) < tolerance);
            const auto& action = solution->action;
            auto displacement = rotate(result->world, {step.tip, 0, 0});
            std::array<Q, 9> values{displacement[0], displacement[1], displacement[2]};
            const auto translation = local.translation();
            REQUIRE(translation.size() == action.position.size());
            REQUIRE(action.residual.support.size() == translation.size());
            for (std::size_t i = 0; i < translation.size(); ++i) {
                auto f = rotate(result->world, action.residual.support[i]);
                auto x = rotate(result->world, action.position[i]);
                for (unsigned k = 0; k < 3; ++k) {
                    x[k] += (result->world.origin[k] - origin[k]) * translation[i];
                    values[3 + k] += translation[i] * f[k];
                }
                for (unsigned k = 0; k < 3; ++k) {
                    const auto a = (k + 1) % 3, b = (k + 2) % 3;
                    values[6 + k] += x[a] * f[b] - x[b] * f[a];
                }
            }
            std::size_t j = 0;
            for (const auto& doc : source->documents())
                for (const auto& ref : doc.components()) {
                    REQUIRE(j < expected.size());
                    REQUIRE(ref.value == expected[j]);
                    REQUIRE(abs(values[j] - ref.value) <= tolerance * (1 + abs(ref.value)));
                    ++j;
                }
            SECTION("nine observations") {
                REQUIRE(j == 9);
            }
            SECTION("stress mass and axial mode") {
                traction_test::probes(*result, action, trace);
                traction_test::axial_mode(*result, action, trace);
            }
        }
    }
}
TEST_CASE("A rotated plate still needs the exact original SI input", "[IO4-01][CS-04]") {
    const auto source =
        uvlas::app::load_case(fs::path(UVLAS_REFERENCE_INPUTS) / "gmsh" / "case.json");
    REQUIRE(source);
    auto si = request(fs::path(UVLAS_SCHEMA_INPUTS) / "parametric.request");
    REQUIRE(si);
    auto mixed = prepare(*source, *si);
    REQUIRE_FALSE(mixed);
    REQUIRE(mixed.error().code == Code::InvalidInput);
    std::stop_source stop; // NOLINT(misc-const-correctness) MSVC requires mutable stop_source.
    stop.request_stop();
    auto cancelled = prepare(*source, *si, stop.get_token());
    REQUIRE_FALSE(cancelled);
    REQUIRE(cancelled.error().code == Code::Cancelled);
}
TEST_CASE("Authenticated geometry, coverage and material are checked before assembly",
          "[IO4-03][IO4-04][SH-D01]") {
    for (const std::string label : {"warped", "orientation", "half", "overlap", "two-triangles",
                                    "deck-density", "deck-thickness", "deck-location"}) {
        CAPTURE(label);
        const auto path = fs::path(UVLAS_TRACTION_INPUTS) / label;
        auto model = uvlas::app::load_case(path / "case.json");
        REQUIRE(model);
        auto si = request(path / "case.si");
        REQUIRE(si);
        auto prepared = prepare(*model, *si);
        if (label == "two-triangles") {
            REQUIRE(prepared);
            REQUIRE(prepared->local.input().data().mesh.thickness.front() == Q(127, 50000));
        } else {
            REQUIRE_FALSE(prepared);
            REQUIRE(prepared.error().code == ((label == "deck-density" || label == "deck-thickness")
                                                  ? Code::InvalidInput
                                                  : Code::GeometryInvalid));
        }
    }
}
} // namespace
