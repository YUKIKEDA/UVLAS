#include "aero/geometry_snapshot_fixture.hpp"
#include "coupling/case_wing_geometry.hpp"
#include "coupling/case_wing_harmonic.hpp"
#include "coupling/case_wing_start.hpp"
#include "coupling/fixed_wake_transport.hpp"
#include "io/case_schema_test_adapter.hpp"

#include <boost/multiprecision/cpp_dec_float.hpp>
#include <boost/multiprecision/cpp_int.hpp>
#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <compare>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <numbers>
#include <ranges>
#include <set>
#include <tuple>

namespace {
using namespace uvlas;
namespace a = aero::detail;
namespace c = coupling::detail;
namespace p = a::pchip;
namespace tokens = test::schema_adapter;
using enum core::FailureCode;
using tokens::JsonToken;

constexpr std::uint64_t capacity = 1ULL << 42U;
const numerics::linear::BackendMemoryLimit metadata = numerics::linear::EstimateAdmission{capacity};
constexpr p::PchipInputStamp stamp{p::PchipIssuerId{41}, p::PchipInputGeneration{6}};
constexpr std::array<std::uint32_t, 1> unit_word{1};
constexpr std::array<std::uint32_t, 2> tight_denominator{0, 1U << 12U};
constexpr std::array<std::uint32_t, 3> two_word_denominator{0, 0, 1U << 16U};
constexpr p::RationalView one{1, unit_word, unit_word}, zero{0, {}, unit_word};

structure::ExactLimits exact() {
    return {100000,
            100000,
            100000,
            64,
            64,
            100000,
            200000,
            structure::ExactEstimateAdmission{capacity},
            structure::ExactTimingMode::Disabled};
}

c::CaseWingLimits limits(const std::stop_token& stop = {}) {
    const p::CurveLimits curve{{256, 100000, capacity, 30000}, metadata};
    return {{exact(), capacity, capacity, stop},
            {{exact(), 100000, c::case_motion_frame_interval_scratch_bytes},
             {exact(), curve, 10000, 100000},
             2048,
             10000000},
            {{exact(), curve, 10000}, 100, 10000},
            capacity,
            {{10000, 10000, 10000, 10000, 10000, 10000}, capacity, {metadata, capacity}},
            {std::numeric_limits<std::uint64_t>::max() / 4, metadata}};
}

c::CaseWingProjection projection(core::Precision format) {
    const auto denominator = format == core::Precision::Binary64
                                 ? std::span<const std::uint32_t>{tight_denominator}
                                 : std::span<const std::uint32_t>{two_word_denominator};
    const c::CaseFlowComponentBudget component{one, {1, unit_word, denominator}, zero};
    const std::array vector{component, component, component};
    c::CaseWingProjection selection{format, {2048, capacity}, vector, vector,    vector,
                                    vector, vector,           {},     component, component};
    selection.motion_pose.fill(component);
    return selection;
}

template <class T>
T take(core::Result<T> result) {
    if (!result) {
        if (const auto& cap = result.error().details.resources)
            INFO("resource " << static_cast<int>(cap->kind) << " needs " << cap->required
                             << " observed " << cap->observed);
        FAIL("Wing geometry failed with " << static_cast<int>(result.error().code));
    }
    return std::move(*result);
}

template <class T>
[[nodiscard]] const T& require_value(const std::optional<T>& value) {
    if (!value)
        FAIL("Expected a populated wing geometry result");
    return *value;
}

template <class T>
void reject(const core::Result<T>& result, core::FailureCode expected) {
    REQUIRE_FALSE(result);
    CHECK(result.error().code == expected);
}

io::SiCase read(std::string_view wire) {
    core::ResourcePlan plan{capacity};
    const io::InputLimits syntax{
        1000000, 256,     100000,  100000,
        1000000, 1000000, 1000000, {io::ParserAllocationMode::EstimateAdmission, capacity}};
    std::optional<io::InputDiagnostic> input_diag;
    const auto doc =
        take(io::read_input_document(std::as_bytes(std::span{wire.data(), wire.size()}),
                                     io::SourceId{19}, syntax, plan, input_diag));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SchemaQuota::Count)> schema_caps{};
    schema_caps.fill(capacity);
    io::SchemaDiagnostic diagnostic;
    const auto schema =
        io::validate_case_schema(doc, io::SchemaLimits{schema_caps}, plan, &diagnostic);
    if (!schema)
        FAIL("Case rejected at " << diagnostic.path().value_or(""));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> si_caps{};
    si_caps.fill(capacity);
    const io::SiLimits requirements{si_caps, exact()};
    const auto catalog = take(io::make_si_catalog(*schema, requirements, plan, nullptr));
    std::vector<io::SiRequirementRow> allocations;
    for (std::uint64_t i = 0; i < take(catalog.size()); ++i) {
        const auto entry = take(catalog.entry(i));
        allocations.push_back({entry.key,
                               {io::SiDecimalInput{"1"}, entry.recipe.dimensions},
                               io::SiDecimalInput{"1e-25"},
                               io::SiDecimalInput{"1e-25"}});
    }
    const auto request =
        take(io::make_si_request(catalog, allocations, requirements, plan, nullptr));
    return take(io::convert_case_to_si(*schema, catalog, request, requirements, plan, nullptr));
}

std::string frozen(int angle, int chord, int span) {
    const auto name = "d" + std::to_string(angle) + "-m" + std::to_string(chord) + "-n" +
                      std::to_string(span) + ".json";
    const auto path = std::filesystem::path{UVLAS_WING_EDGE_CASES} / name;
    std::ifstream file{path, std::ios::binary};
    REQUIRE(file.is_open());
    return {std::istreambuf_iterator<char>{file}, std::istreambuf_iterator<char>{}};
}

struct Run {
    core::ResourcePlan memory{capacity};
    std::unique_ptr<a::GeometryWorkspace> geometry = test_geometry::workspace(memory);
    std::unique_ptr<a::GlobalWorkspace> global = take(a::GlobalWorkspace::create(memory, metadata));
    p::CurveWorkspace motion;
    a::GeometryContext context = test_geometry::context();

    Run() {
        context.time = 0;
    }

    core::Result<c::CaseWingGeometry> prepare(const io::SiCase& input,
                                              std::optional<c::CaseFlowClockQuery> address = {},
                                              const c::CaseWingLimits& bounds = limits(),
                                              core::Precision format = core::Precision::Binary64,
                                              c::CaseWingDiagnostic* diagnostic = nullptr) {
        return c::CaseWingGeometry::prepare(input, context, address, projection(format), bounds,
                                            *geometry, *global, motion, memory, diagnostic);
    }
};

double word(io::SiEnclosure input) {
    return std::visit(
        [](const auto& x) {
            if constexpr (std::is_same_v<std::decay_t<decltype(x)>, io::ScaledBinary64>)
                return std::ldexp(x.center, static_cast<int>(x.exponent2));
            else
                return std::ldexp(x.high + x.low, static_cast<int>(x.exponent2));
        },
        input);
}

void compare(std::span<const io::SiEnclosure, 3> actual, std::array<double, 3> expected,
             double tolerance = 5e-14) {
    for (std::size_t k = 0; k < expected.size(); ++k)
        CHECK(std::abs(word(actual[k]) - expected[k]) <= tolerance);
}

double cosine_coordinate(std::uint64_t i, int count) {
    return (1.0 - std::cos(std::numbers::pi * static_cast<double>(i) / count)) / 2.0;
}

std::array<double, 3> independent_position(std::uint64_t id, int angle, double xi, double eta) {
    const bool main = id <= 2;
    const double half_span = main ? 4.0 : 2.5;
    const double root = main ? 1.5 : 1.0;
    const double taper = main ? 0.9 : 0.6;
    const double sweep = main ? 0x1.66819a3a0bf7ap-1 : 0x1.74b49cf3902d4p-2;
    const double bank = main && angle != 0 ? 0x1.665a8349d55e1p-4 : 0.0;
    const double y = half_span * (eta - (id % 2 != 0 ? 1.0 : 0.0));
    const double abs_y = std::abs(y);
    return {(main ? 0.0 : 5.0) + sweep * abs_y + xi * (root - taper * abs_y / half_span), y,
            (main ? 0.0 : 0.6) + bank * abs_y};
}

JsonToken rational(const std::string& numerator, const std::string& denominator = "1") {
    auto token = tokens::parse(R"({"numerator":"0","denominator":"1"})");
    token.set("numerator", tokens::string(numerator));
    token.set("denominator", tokens::string(denominator));
    return token;
}

JsonToken coordinate(JsonToken x, JsonToken y) {
    auto point = tokens::parse("[]");
    point.elements = {std::move(x), std::move(y)};
    return point;
}

JsonToken pairings(const std::vector<std::array<std::string, 3>>& values) {
    auto knots = tokens::parse("[]");
    for (const auto& row : values) {
        auto knot = tokens::parse("{}");
        const auto parse = [](const std::string& x) {
            const auto i = x.find('/');
            return i == std::string::npos ? rational(x) : rational(x.substr(0, i), x.substr(i + 1));
        };
        knot.set("eta", parse(row[0]));
        knot.set("leading", parse(row[1]));
        knot.set("trailing", parse(row[2]));
        knots.elements.push_back(std::move(knot));
    }
    auto pairing = tokens::parse("{}");
    pairing.set("knots", std::move(knots));
    return pairing;
}

JsonToken& graph(JsonToken& root, std::size_t index = 0) {
    return root.field("model").field("geometry").elements.at(index);
}

JsonToken& surface(JsonToken& root, std::size_t index = 0) {
    return root.field("model").field("aero_surfaces").elements.at(index);
}

void perimeter(JsonToken& geometry, std::vector<JsonToken> leading,
               std::vector<JsonToken> trailing) {
    auto& boundaries = geometry.field("boundaries").elements;
    REQUIRE(boundaries.size() >= 2);
    const auto assign = [](JsonToken& bound, const std::vector<JsonToken>& vertices) {
        auto list = tokens::parse("[]");
        list.elements = vertices;
        bound.set("vertices", std::move(list));
    };
    assign(boundaries[0], leading);
    assign(boundaries[1], trailing);
    auto domain = tokens::parse("[]");
    domain.elements = std::move(leading);
    std::ranges::move(trailing | std::views::reverse, std::back_inserter(domain.elements));
    geometry.set("domain", std::move(domain));
}
} // namespace

TEST_CASE("Typed V-MULTI Cases own all frozen vertices, collocations, seams and TE rows",
          "[GEO-01][PHY-02][AE-02][UW-D01][UW-D03][UW-D06][V-MULTI][verification]") {
    for (const int degrees : {0, 5})
        for (const auto& [m, n] : {std::pair{2, 8}, std::pair{4, 16}, std::pair{8, 32}}) {
            CAPTURE(degrees, m, n);
            const auto source = read(frozen(degrees, m, n));
            Run run;
            const auto prepared = take(run.prepare(source));
            REQUIRE(prepared.validate_for(source, run.context, {}));
            CHECK(prepared.surface_count() == 4);
            CHECK(prepared.sharing().size() == 4);
            CHECK_FALSE(prepared.clock_address());
            for (std::size_t patch = 0; patch < prepared.surface_count(); ++patch) {
                const auto chart = take(prepared.surface(patch));
                CHECK(chart.surface == patch + 1);
                CHECK(chart.geometry == patch + 1);
                CHECK(chart.source_leading == 0);
                CHECK(chart.source_trailing == 1);
                CHECK(chart.leading.size() == 2);
                CHECK(chart.trailing.size() == 2);
                CHECK(chart.knots.size() == 2);
            }
            REQUIRE(prepared.points().size() ==
                    static_cast<std::size_t>(4 * (m + 1) * (n / 2 + 1)));
            REQUIRE(prepared.cells().size() == static_cast<std::size_t>(2 * m * n));
            REQUIRE(prepared.trailing_bands().size() == static_cast<std::size_t>(2 * n));
            const auto& global = take(prepared.global()).get();
            const auto& kinematics = take(prepared.kinematics()).get();
            const auto retained = global.geometry();
            REQUIRE(retained);
            const auto& geometry = retained->get();
            REQUIRE(take(global.reference_topology()).trailing_point_count() ==
                    static_cast<std::size_t>(2 * (n + 1)));
            const auto half = static_cast<std::size_t>(n / 2);
            const auto width = half + 1;
            const auto patch_points = static_cast<std::size_t>(m + 1) * width;
            const auto patch_cells = static_cast<std::size_t>(m) * half;
            for (std::size_t k = 0; k < prepared.points().size(); ++k) {
                const auto& point = prepared.points()[k];
                const auto patch = k / patch_points;
                const auto i = k % patch_points / width, j = k % width;
                const auto low = cosine_coordinate(i, m);
                const auto xi = i == static_cast<std::size_t>(m)
                                    ? 1.0
                                    : (3.0 * low + cosine_coordinate(i + 1, m)) / 4.0;
                const auto eta = cosine_coordinate(j, n / 2);
                const auto expected = independent_position(patch + 1, degrees, xi, eta);
                CHECK(point.original == a::PointId{k + 1});
                CHECK(point.surface == patch + 1);
                CHECK(point.chord == i);
                CHECK(point.span == j);
                CHECK(point.owner_chord == std::min(i, static_cast<std::size_t>(m - 1)));
                CHECK(point.owner_span == (j == 0 ? 0 : j - 1));
                CHECK(point.last_incident_span == std::min(j, half - 1));
                compare(point.reference, expected);
                compare(point.position, expected);
                compare(point.velocity, {0, 0, 0}, 0);
                const auto checked_velocity = kinematics.velocity(point.original, 0);
                REQUIRE(checked_velocity);
                CHECK(checked_velocity->sign == 0);
                CHECK(checked_velocity->limbs.empty());
                const auto actual = test_geometry::take(
                    geometry.point_words(point.original, a::Configuration::Current));
                for (std::size_t axis = 0; axis < actual.size(); ++axis)
                    CHECK(std::get<a::SingleWord>(actual[axis]).value ==
                          word(point.position[axis]));
                const bool aliased = patch % 2 == 1 && j == 0;
                CHECK(point.canonical == a::PointId{aliased ? k + 1 - patch_points + half : k + 1});
            }
            for (std::size_t k = 0; k < prepared.cells().size(); ++k) {
                const auto& cell = prepared.cells()[k];
                const auto patch = k / patch_cells;
                const auto i = k % patch_cells / half, j = k % half;
                const auto xi = (cosine_coordinate(i, m) + 3.0 * cosine_coordinate(i + 1, m)) / 4.0;
                const auto eta =
                    (cosine_coordinate(j, n / 2) + cosine_coordinate(j + 1, n / 2)) / 2.0;
                CHECK(cell.surface == patch + 1);
                CHECK(cell.chord == i);
                CHECK(cell.span == j);
                CHECK(cell.face == a::PhysicalFaceId{k + 1});
                REQUIRE(cell.collocation);
                CHECK(cell.collocation->context() == run.context);
                const auto query = test_geometry::take(cell.collocation->definition());
                CHECK(query.id == a::QueryId{k + 1});
                const auto point =
                    std::get<a::FreeSingle>(std::get<a::FreePoint>(query.definition).words);
                for (std::size_t axis = 0; axis < point.words.size(); ++axis)
                    CHECK(point.words[axis] == word(cell.position[axis]));
                CHECK(cell.facets == std::array{a::FacetId{2 * k + 1}, a::FacetId{2 * k + 2}});
                compare(cell.position, independent_position(patch + 1, degrees, xi, eta));
                compare(cell.velocity, {0, 0, 0}, 0);
                const double slope = degrees != 0 && patch < 2
                                         ? (patch == 0 ? -1.0 : 1.0) * 0x1.665a8349d55e1p-4
                                         : 0.0;
                const double length = std::hypot(slope, 1.0);
                compare(cell.normal, {0, -slope / length, 1 / length});
            }
            for (std::size_t k = 0; k < prepared.trailing_bands().size(); ++k) {
                const auto& band = prepared.trailing_bands()[k];
                const auto patch = k / half, j = k % half;
                const auto bound = a::PhysicalFaceId{
                    patch * patch_cells + static_cast<std::size_t>(m - 1) * half + j + 1};
                CHECK(band.surface == patch + 1);
                CHECK(band.source_boundary == 1);
                CHECK(band.span == j);
                CHECK(band.transfer.bound_face == bound);
                CHECK(band.transfer.coefficient == 1);
                CHECK(band.transfer.wake_sign == 1);
                const auto edge_result = global.uvlm_load_edge(band.transfer.edge, capacity);
                REQUIRE(edge_result);
                CHECK(edge_result->trailing);
                const auto edge = edge_result->endpoints;
                CHECK(edge == std::array{prepared
                                             .points()[patch * patch_points +
                                                       static_cast<std::size_t>(m) * width + j]
                                             .canonical,
                                         prepared
                                             .points()[patch * patch_points +
                                                       static_cast<std::size_t>(m) * width + j + 1]
                                             .canonical});
            }
        }
}

TEST_CASE("Explicit pairing repairs unequal span ranges and still qualifies the exact domain",
          "[GEO-01][AE-02][UW-D01][verification][negative]") {
    auto input = tokens::root("aerodynamic_steady");
    const auto qp = [](const std::string& x, const std::string& y) {
        return coordinate(rational(x, "4"), rational(y, "4"));
    };
    auto& geometry = graph(input);
    perimeter(geometry, {qp("0", "0"), qp("0", "3")}, {qp("4", "1"), qp("4", "4")});
    Run run;
    reject(run.prepare(read(input.wire())), InvalidInput);
    auto& wing = surface(input);
    const auto affine = pairings({{"0", "0", "0"}, {"1", "1", "1"}});
    wing.set("edge_pairing", affine);
    const auto valid = take(run.prepare(read(input.wire())));
    REQUIRE(valid.cells().size() == 1);
    compare(valid.cells()[0].position, {0.75, 0.5625, 0}, 0);
    compare(valid.cells()[0].chord_tangent, {1, 0.25, 0}, 0);
    compare(valid.cells()[0].span_tangent, {0, 0.75, 0}, 0);
    CHECK(valid.trailing_bands()[0].transfer.coefficient == 1);

    SECTION("reversed surface reverses the area and wake traversal") {
        wing.set("orientation", tokens::string("reversed"));
        const auto reversed =
            take(run.prepare(read(input.wire()), {}, limits(), core::Precision::TwoWord));
        CHECK(reversed.cells()[0].reversed);
        compare(reversed.cells()[0].span_tangent, {0, 0.75, 0}, 0);
        compare(reversed.cells()[0].normal, {0, 0, -1}, 0);
        CHECK(reversed.trailing_bands()[0].transfer.coefficient == 1);
        CHECK(reversed.trailing_bands()[0].transfer.wake_sign == -1);
    }
    SECTION("crossing correspondence") {
        wing.set("edge_pairing", pairings({{"0", "0", "1"}, {"1", "1", "0"}}));
        reject(run.prepare(read(input.wire())), GeometryInvalid);
    }
    SECTION("uncovered polygon area") {
        auto& polygon = geometry.field("domain").elements;
        polygon.insert(polygon.begin() + 2, qp("2", "2"));
        reject(run.prepare(read(input.wire())), GeometryInvalid);
    }
    SECTION("an interior collocation knot requires agreement of both derivatives") {
        wing.set("edge_pairing",
                 pairings({{"0", "0", "0"}, {"1/2", "1/4", "1/4"}, {"1", "1", "1"}}));
        c::CaseWingDiagnostic failure;
        reject(run.prepare(read(input.wire()), {}, limits(), core::Precision::Binary64, &failure),
               GeometryInvalid);
        CHECK(failure.phase == c::CaseWingPhase::Collocation);
        CHECK(failure.surface == 1);
        CHECK(failure.chord == 0);
        CHECK(failure.span == 0);
        CHECK(failure.strip == 1);
        CHECK(failure.other_strip == 0);
    }
    SECTION("a straight landing through a redundant knot preserves the result") {
        wing.set("edge_pairing",
                 pairings({{"0", "0", "0"}, {"1/2", "1/2", "1/2"}, {"1", "1", "1"}}));
        const auto redundant = take(run.prepare(read(input.wire())));
        compare(redundant.cells()[0].position, {0.75, 0.5625, 0}, 0);
        compare(redundant.cells()[0].span_tangent, {0, 0.75, 0}, 0);
    }
}

TEST_CASE("Exact sharing rejects false numerical matches and foreign provenance",
          "[GEO-01][UW-D01][UW-D03][UW-D06][V-MULTI][verification][negative]") {
    const auto original = frozen(0, 2, 8);
    auto input = tokens::parse(original);
    Run run;
    SECTION("wrong sharing orientation") {
        for (const unsigned index : {0U, 1U})
            surface(input, index)
                .field("sharing")
                .elements.at(0)
                .set("orientation", tokens::string("reversed"));
        reject(run.prepare(read(input.wire())), GeometryInvalid);
    }
    SECTION("different numbers of named seam edges") {
        surface(input, 1).set("chord", tokens::parse("[0,1]"));
        reject(run.prepare(read(input.wire())), GeometryInvalid);
    }
    SECTION("same endpoints and seam vertices do not prove a curved seam") {
        for (const unsigned index : {0U, 1U})
            surface(input, index).set("chord", tokens::parse("[0,1]"));
        // z(s) = s(s - 3/32)(s - 3/8) on the positive-x wing root.
        // The LE, quarter-chord vertex and TE all have z == 0.
        graph(input).set("degree", tokens::parse("[3,0]"));
        graph(input).set(
            "coefficients",
            tokens::parse(
                R"([{"powers":[1,0],"coefficient":{"numerator":"9","denominator":"256"}},{"powers":[2,0],"coefficient":{"numerator":"-15","denominator":"32"}},{"powers":[3,0],"coefficient":{"numerator":"1","denominator":"1"}}])"));
        reject(run.prepare(read(input.wire())), GeometryInvalid);
    }
    SECTION("primary and tail graphs may not be substituted for a retained result") {
        const auto live = read(original);
        const auto prepared = take(run.prepare(live));
        surface(input, 0).set("geometry", tokens::string("3"));
        surface(input, 1).set("geometry", tokens::string("4"));
        surface(input, 2).set("geometry", tokens::string("1"));
        surface(input, 3).set("geometry", tokens::string("2"));
        const auto swapped = read(input.wire());
        reject(prepared.validate_for(swapped, run.context, {}), StaleGeneration);
        const auto changed = take(run.prepare(swapped));
        CHECK(word(changed.points()[0].position[2]) == 0.6);
        auto stale = run.context;
        stale.connectivity = a::ConnectivityGeneration{8};
        reject(prepared.validate_for(live, stale, {}), StaleGeneration);
    }
}

TEST_CASE("Convex strips that turn back into earlier strips cannot publish a lattice",
          "[GEO-01][AE-02][UW-D01][verification][negative]") {
    auto input = tokens::root("aerodynamic_steady");
    auto& geometry = graph(input);
    const auto polygon = geometry.field("domain");
    const auto point = [](int x, int y) {
        return coordinate(rational(std::to_string(x), "8"), rational(std::to_string(y), "8"));
    };
    const std::array path{std::pair{-1, 2},  std::pair{2, 2},  std::pair{2, -2},
                          std::pair{-2, -2}, std::pair{-2, 2}, std::pair{1, 2}};
    std::vector<JsonToken> leading, trailing;
    for (const auto& [x, y] : path) {
        leading.push_back(point(4 + x, 4 + y));
        trailing.push_back(point(4 + 2 * x, 4 + 2 * y));
    }
    perimeter(geometry, std::move(leading), std::move(trailing));
    geometry.set("domain", polygon);
    surface(input).set("edge_pairing", pairings({{"0", "0", "0"}, {"1", "5", "5"}}));
    Run run;
    reject(run.prepare(read(input.wire())), GeometryInvalid);
}

TEST_CASE("Prepared rigid Case geometry binds exact stage and prescribed point velocities",
          "[GEO-01][AE-02][AE-07][UW-D01][UW-D03][verification][negative]") {
    auto input = tokens::root("aerodynamic_prescribed_transient");
    auto& motion = surface(input).field("attachment").field("motion");
    input.field("units").set("angle", tokens::string("deg"));
    motion.set("rotation_vector", tokens::parse(R"({"kind":"constant","value":[0,0,90]})"));
    const auto source = read(input.wire());
    Run run;
    run.context.time = 1;
    const c::CaseFlowClockQuery end{stamp, 0, 1, p::RequestedSide::Left};
    const auto result = take(run.prepare(source, end, limits(), core::Precision::TwoWord));
    REQUIRE(result.validate_for(source, run.context, end));
    REQUIRE(result.cells().size() == 1);
    compare(result.points()[0].reference, {0.25, 0, 0}, 0);
    compare(result.points()[0].position, {1, 0.25, 0});
    compare(result.points()[0].velocity, {3, 0, 0}, 0);
    compare(result.cells()[0].position, {0.5, 0.75, 0});
    compare(result.cells()[0].velocity, {3, 0, 0}, 0);
    compare(result.cells()[0].chord_tangent, {0, 1, 0});
    compare(result.cells()[0].span_tangent, {-1, 0, 0});
    compare(result.cells()[0].normal, {0, 0, 1});
    CHECK(result.trailing_bands()[0].transfer.coefficient == 1);
    auto right = end;
    right.side = p::RequestedSide::Right;
    reject(result.validate_for(source, run.context, right), StaleGeneration);
    reject(run.prepare(source, {}, limits()), StaleGeneration);
    run.context.time = 0;
    reject(run.prepare(source, end, limits()), StaleGeneration);
}

TEST_CASE("Four Case wing clock stages share a checked reference topology and trailing rows",
          "[GEO-01][AE-02][AE-07][UW-D03][verification][negative]") {
    auto input = tokens::root("aerodynamic_prescribed_transient");
    input.field("analysis")
        .set("intervals",
             tokens::parse(R"([{"start":0,"end":0.75,"step":0.25,"restart":"initial"}])"));
    auto& model = input.field("model");
    auto fixed_graph = model.field("geometry").elements.front();
    fixed_graph.set("id", tokens::string("2"));
    fixed_graph.field("frame").set("origin", tokens::parse("[0,3,0]"));
    model.field("geometry").elements.push_back(std::move(fixed_graph));
    auto fixed_surface = model.field("aero_surfaces").elements.front();
    fixed_surface.set("id", tokens::string("2"));
    fixed_surface.set("geometry", tokens::string("2"));
    fixed_surface.set("attachment", tokens::parse(R"({"kind":"fixed_reference"})"));
    model.field("aero_surfaces").elements.push_back(std::move(fixed_surface));
    const auto source = read(input.wire());
    Run run;
    const auto initial_context = run.context;
    const c::CaseFlowClockQuery start{stamp, 0, 0, p::RequestedSide::Right};
    const auto anchor = take(run.prepare(source, start, limits(), core::Precision::TwoWord));
    const auto anchor_topology = take(take(anchor.global()).get().reference_topology());
    REQUIRE(anchor.trailing_bands().size() == 2);
    const auto prepare_at = [&](const c::CaseWingGeometry& wing, const io::SiCase& typed,
                                c::CaseFlowClockQuery address, const c::CaseWingLimits& caps) {
        return wing.evaluate_stage(typed, run.context, address,
                                   projection(core::Precision::TwoWord), caps, *run.geometry,
                                   *run.global, run.motion, run.memory);
    };
    const auto check = [&](const c::CaseWingGeometry& wing, c::CaseFlowClockQuery address) {
        const auto& contact = take(wing.global()).get();
        CHECK(take(contact.reference_topology()).same_owner(anchor_topology));
        REQUIRE(wing.validate_for(source, run.context, address));
        REQUIRE(wing.points().size() == 8);
        REQUIRE(wing.cells().size() == 2);
        REQUIRE(wing.trailing_bands().size() == 2);
        const double time = static_cast<double>(address.step) / 4;
        for (const auto& vertex : wing.points()) {
            const auto moving = vertex.surface == 1;
            const double base_x = vertex.chord == 0 ? .25 : 1.0;
            const double base_y = static_cast<double>(vertex.span) + (moving ? 0. : 3.);
            compare(vertex.reference, {base_x, base_y, 0}, 0);
            compare(vertex.position, {base_x + (moving ? time * time * time : 0), base_y, 0}, 0);
            compare(vertex.velocity, {moving ? 3 * time * time : 0, 0, 0}, 0);
        }
        for (std::size_t i = 0; i < wing.cells().size(); ++i) {
            const auto& cell = wing.cells()[i];
            const bool moving = cell.surface == 1;
            compare(cell.position, {.75 + (moving ? time * time * time : 0), moving ? .5 : 3.5, 0},
                    0);
            compare(cell.velocity, {moving ? 3 * time * time : 0, 0, 0}, 0);
            compare(cell.normal, {0, 0, 1}, 0);
            REQUIRE(cell.collocation);
            CHECK(cell.collocation->context() == run.context);
            CHECK(cell.facets == anchor.cells()[i].facets);
            const auto row = take(wing.collocation(i));
            CHECK(row.facet == cell.facets[0]);
            CHECK(&row.query == &*cell.collocation);
            CHECK(cell.face == anchor.cells()[i].face);
            const auto& current = wing.trailing_bands()[i].transfer;
            const auto& retained = anchor.trailing_bands()[i].transfer;
            CHECK(current.edge == retained.edge);
            CHECK(current.bound_face == cell.face);
            CHECK(current.bound_face == retained.bound_face);
            CHECK(current.coefficient == retained.coefficient);
            CHECK(current.wake_sign == retained.wake_sign);
        }
    };
    check(anchor, start);
    std::optional<c::CaseWingGeometry> previous;
    for (std::uint64_t i = 1; i < 4; ++i) {
        run.context.time = static_cast<double>(i) / 4;
        run.context.current = core::GeometryGeneration{initial_context.current.value() + i};
        const c::CaseFlowClockQuery address{
            stamp, 0, i, i == 3 ? p::RequestedSide::Left : p::RequestedSide::Automatic};
        auto current = take(prepare_at(previous ? *previous : anchor, source, address, limits()));
        check(current, address);
        previous.emplace(std::move(current));
    }
    const c::CaseFlowClockQuery end{stamp, 0, 3, p::RequestedSide::Left};
    const auto independent = take(run.prepare(source, end, limits(), core::Precision::TwoWord));
    CHECK_FALSE(
        take(take(independent.global()).get().reference_topology()).same_owner(anchor_topology));
    auto changed_stamp = end;
    changed_stamp.stamp = {p::PchipIssuerId{99}, p::PchipInputGeneration{6}};
    reject(prepare_at(anchor, source, changed_stamp, limits()), StaleGeneration);
    auto changed_case = input;
    changed_case.field("flow").field("uniform").set("value", tokens::parse("[2,0,0]"));
    reject(prepare_at(anchor, read(changed_case.wire()), end, limits()), StaleGeneration);
    const c::CaseWingStraightWake closure{};
    auto fixed_transient = input;
    auto& wake = fixed_transient.field("analysis").field("wake");
    wake.set("convection", tokens::fragment("Convection.prescribed"));
    wake.set("retention", tokens::fragment("Retention.closed_window"));
    for (auto& surface : fixed_transient.field("model").field("aero_surfaces").elements)
        surface.set("attachment", tokens::parse(R"({"kind":"fixed_reference"})"));
    const auto fixed_source = read(fixed_transient.wire());
    const auto transient_closure = c::CaseWingGeometry::prepare(
        fixed_source, initial_context, start, projection(core::Precision::TwoWord), limits(),
        *run.geometry, *run.global, run.motion, run.memory, nullptr, closure);
    reject(transient_closure, Unsupported);
    REQUIRE(anchor.validate_for(source, initial_context, start));
    const auto harmonic_source = read(frozen(0, 2, 8));
    const auto harmonic = take(c::CaseWingGeometry::prepare(
        harmonic_source, initial_context, {}, projection(core::Precision::Binary64), limits(),
        *run.geometry, *run.global, run.motion, run.memory, nullptr, closure));
    REQUIRE_FALSE(harmonic.wake_bands().empty());
    c::CaseWingDiagnostic diagnostic;
    const auto staged_closure = harmonic.evaluate_stage(
        harmonic_source, run.context, end, projection(core::Precision::Binary64), limits(),
        *run.geometry, *run.global, run.motion, run.memory, &diagnostic);
    reject(staged_closure, Unsupported);
    CHECK(diagnostic.phase == c::CaseWingPhase::TrailingEdge);
    REQUIRE(harmonic.validate_for(harmonic_source, initial_context, {}));
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    reject(prepare_at(anchor, source, end, limits(stop.get_token())), Cancelled);
    run.context.current = initial_context.current;
    reject(prepare_at(anchor, source, end, limits()), StaleGeneration);
    run.context.current = core::GeometryGeneration{initial_context.current.value() + 3};
    run.context.reference = a::ReferenceGeometryGeneration{initial_context.reference.value() + 1};
    reject(prepare_at(anchor, source, end, limits()), StaleGeneration);
    REQUIRE(anchor.validate_for(source, initial_context, start));
    CHECK(take(take(anchor.global()).get().reference_topology()).same_owner(anchor_topology));

    // The translation crosses the other wing during staging, although the
    // two reference lattices at x=[1/4,1] and [11/8,17/8] are disjoint.
    auto crossing = input;
    crossing.field("model")
        .field("geometry")
        .elements[1]
        .field("frame")
        .set("origin", tokens::parse("[1.125,0,0]"));
    const auto crossing_source = read(crossing.wire());
    run.context = initial_context;
    const auto before_crossing =
        take(run.prepare(crossing_source, start, limits(), core::Precision::TwoWord));
    run.context.time = .75;
    run.context.current = core::GeometryGeneration{initial_context.current.value() + 3};
    reject(prepare_at(before_crossing, crossing_source, end, limits()), GeometryInvalid);
    REQUIRE(before_crossing.validate_for(crossing_source, initial_context, start));
}

TEST_CASE("Case wing normal budgets include fixed and prescribed tangent projection error",
          "[GEO-01][AE-02][AE-07][UW-D03][verification][negative]") {
    using Decimal = boost::multiprecision::cpp_dec_float_50;
    constexpr std::array<std::uint32_t, 1> numerator{5};
    constexpr std::array<std::uint32_t, 2> rejecting_denominator{0, 1U << 24U}; // 5 * 2^-56
    constexpr std::array<std::uint32_t, 2> accepting_denominator{0, 1U << 20U}; // 2^-52
    const p::RationalView tight_normal{1, numerator, rejecting_denominator};
    const Decimal budget{0x1.4p-54};
    const Decimal slope = 1 + Decimal{0x1p-54};
    const Decimal original = -slope / sqrt(Decimal{1} + slope * slope);
    const Decimal retained = -1 / sqrt(Decimal{2});
    // The production projection truncates toward zero; 0x...bcc is the
    // largest binary64 magnitude below 1 / sqrt(2).
    constexpr double rounded = -0x1.6a09e667f3bccp-1;
    REQUIRE(abs(Decimal{rounded} - retained) < budget);
    REQUIRE(abs(Decimal{rounded} - original) > budget);

    for (const bool prescribed : {false, true}) {
        DYNAMIC_SECTION((prescribed ? "prescribed span tangent" : "fixed chord tangent")) {
            auto input = tokens::root(prescribed ? "aerodynamic_prescribed_transient"
                                                 : "aerodynamic_steady");
            std::optional<c::CaseFlowClockQuery> address;
            Run run;
            if (prescribed) {
                input.field("units").set("angle", tokens::string("deg"));
                auto& motion = surface(input).field("attachment").field("motion");
                motion.set("rotation_vector",
                           tokens::parse(R"({"kind":"constant","value":[90,0,0]})"));
                run.context.time = 1;
                address.emplace(stamp, 0, 1, p::RequestedSide::Left);
            }

            auto& geometry = graph(input);
            const auto powers = prescribed ? "[0,1]" : "[1,0]";
            geometry.set("degree", tokens::parse(powers));
            auto term = tokens::parse("[{}]");
            term.elements.front().set("powers", tokens::parse(powers));
            term.elements.front().set("coefficient", rational("1"));
            geometry.set("coefficients", std::move(term));
            const auto axis = prescribed ? 2U : 0U;
            auto tight = projection(core::Precision::Binary64);
            tight.normal[axis].absolute = tight_normal;
            const auto prepare = [&](const io::SiCase& source,
                                     const c::CaseWingProjection& selected,
                                     c::CaseWingDiagnostic* failure = nullptr) {
                return c::CaseWingGeometry::prepare(source, run.context, address, selected,
                                                    limits(), *run.geometry, *run.global,
                                                    run.motion, run.memory, failure);
            };
            {
                const auto exact_case = read(input.wire());
                const auto accepted = take(prepare(exact_case, tight));
                REQUIRE(accepted.cells().size() == 1);
                CHECK(word(accepted.cells()[0].normal[axis]) == rounded);
            }

            // The chord slope (fixed) or span slope (prescribed) is 1 + 2^-54.
            // Binary64 drops the perturbation; the prescribed rotation maps n_y to n_z.
            geometry.field("coefficients")
                .elements[0]
                .set("coefficient", rational("18014398509481985", "18014398509481984"));
            const auto perturbed_case = read(input.wire());
            {
                auto accepting = tight;
                accepting.normal[axis].absolute = {1, unit_word, accepting_denominator};
                const auto accepted = take(prepare(perturbed_case, accepting));
                REQUIRE(accepted.cells().size() == 1);
                const auto& cell = accepted.cells()[0];
                const auto& tangent = prescribed ? cell.span_tangent : cell.chord_tangent;
                CHECK(word(tangent[prescribed ? 1U : 2U]) == (prescribed ? -1 : 1));
                const auto normal = std::get<io::ScaledBinary64>(cell.normal[axis]);
                const Decimal error = abs(Decimal{word(cell.normal[axis])} - original);
                CHECK(error <=
                      Decimal{std::ldexp(normal.radius, static_cast<int>(normal.exponent2))});
            }
            c::CaseWingDiagnostic failure;
            reject(prepare(perturbed_case, tight, &failure), PrecisionUnresolved);
            CHECK(failure.phase == c::CaseWingPhase::Collocation);
            CHECK(failure.surface == 1);
            CHECK(failure.chord == 0);
            CHECK(failure.span == 0);
        }
    }
}

TEST_CASE("A shared seam requires velocity agreement as well as position agreement",
          "[GEO-01][AE-07][UW-D03][verification][negative]") {
    auto input = tokens::root("aerodynamic_prescribed_transient");
    const auto prototype = surface(input).field("attachment");
    const auto frozen_input = tokens::parse(frozen(0, 2, 8));
    input.set("model", frozen_input.field("model"));
    for (const unsigned k : {0U, 1U}) {
        surface(input, k).set("attachment", prototype);
        surface(input, k)
            .field("attachment")
            .field("motion")
            .set(
                "translation",
                tokens::parse(
                    R"({"kind":"polynomial","origin":0,"scale":1,"domain":[0,1],"coefficients":[[0,0,0],[0,0,1]]})"));
    }
    const c::CaseFlowClockQuery start{stamp, 0, 0, p::RequestedSide::Right};
    Run run;
    const auto valid = take(run.prepare(read(input.wire()), start));
    const auto& left = valid.points()[4];
    const auto& right = valid.points()[15];
    CHECK(left.canonical == right.canonical);
    compare(left.position, {0.1875, 0, 0});
    compare(right.velocity, {0, 0, 1}, 0);
    const auto& kinematics = take(valid.kinematics()).get();
    const auto left_exact = kinematics.velocity(left.original, 2);
    const auto right_exact = kinematics.velocity(right.original, 2);
    REQUIRE(left_exact);
    REQUIRE(right_exact);
    CHECK(left_exact->sign == 1);
    CHECK(right_exact->sign == 1);
    CHECK(left_exact->first_limb == right_exact->first_limb);
    CHECK(std::ranges::equal(left_exact->limbs, right_exact->limbs));
    surface(input, 1)
        .field("attachment")
        .field("motion")
        .set(
            "translation",
            tokens::parse(
                R"({"kind":"polynomial","origin":0,"scale":1,"domain":[0,1],"coefficients":[[0,0,0],[0,0,2]]})"));
    reject(run.prepare(read(input.wire()), start), GeometryInvalid);
}

TEST_CASE("Cancelled and over-budget preparation leaves a prior owner active",
          "[GEO-01][UW-D06][verification][negative]") {
    const auto source = read(frozen(0, 2, 8));
    Run run;
    const auto prepared = take(run.prepare(source));
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source cancelled;
    cancelled.request_stop();
    reject(run.prepare(source, {}, limits(cancelled.get_token())), Cancelled);
    auto tiny = limits();
    tiny.chart.maximum_partition_visits = 1;
    reject(run.prepare(source, {}, tiny), ResourceExceeded);
    tiny = limits();
    tiny.geometry.counts.points = 59;
    reject(run.prepare(source, {}, tiny), ResourceExceeded);
    core::ResourcePlan no_memory{0};
    reject(c::CaseWingGeometry::prepare(source, run.context, {},
                                        projection(core::Precision::Binary64), limits(),
                                        *run.geometry, *run.global, run.motion, no_memory),
           ResourceExceeded);
    REQUIRE(prepared.validate_for(source, run.context, {}));
    REQUIRE(prepared.trailing_bands().size() == 16);
}

TEST_CASE("A matched internal trailing boundary is canonical but releases no wake",
          "[GEO-01][UW-D03][UW-D06][verification]") {
    auto input = tokens::root("aerodynamic_steady");
    auto& model = input.field("model");
    auto second_graph = graph(input);
    second_graph.set("id", tokens::string("2"));
    second_graph.field("frame").set("origin", tokens::parse("[1,0,0]"));
    auto& boundaries = second_graph.field("boundaries").elements;
    std::swap(boundaries[0], boundaries[1]);
    model.field("geometry").elements.push_back(std::move(second_graph));
    auto second_surface = surface(input);
    second_surface.set("id", tokens::string("2"));
    second_surface.set("geometry", tokens::string("2"));
    second_surface.set("orientation", tokens::string("reversed"));
    second_surface.set(
        "sharing",
        tokens::parse(
            R"([{"other":"1","own_boundary":1,"other_boundary":1,"orientation":"same"}])"));
    model.field("aero_surfaces").elements.push_back(std::move(second_surface));
    surface(input).set(
        "sharing",
        tokens::parse(
            R"([{"other":"2","own_boundary":1,"other_boundary":1,"orientation":"same"}])"));
    Run run;
    const auto result = take(run.prepare(read(input.wire())));
    REQUIRE(result.points().size() == 8);
    CHECK(result.points()[6].canonical == result.points()[2].original);
    CHECK(result.points()[7].canonical == result.points()[3].original);
    CHECK(result.trailing_bands().empty());
    CHECK(take(result.global()).get().trailing_edge_count() == 0);
}

namespace {
using Json = nlohmann::json;
using Complex = std::complex<long double>;
using Position = std::array<double, 3>;
using ComplexVector = std::array<Complex, 3>;
namespace ls = numerics::linear;

ls::Context harmonic_context(const a::GeometryContext& geometry) {
    const auto trial = require_value(geometry.diagnostics.trial);
    return {{geometry.fingerprint, geometry.model, geometry.current, core::ChartGeneration{1},
             core::SparsityGeneration{2}, core::NumericalGeneration{3}, core::ScaleGeneration{4},
             geometry.precision, core::Precision::Binary64, core::WakePolicyGeneration{5},
             core::TimeIntervalGeneration{6}, core::BackendGeneration{7}},
            trial,
            core::ScopeId{8},
            core::ScopeId{9},
            geometry.time};
}

Complex complex_value(const Json& value) {
    REQUIRE(value.size() == 2);
    return {value[0].get<long double>(), value[1].get<long double>()};
}

long double center(const a::ScaledEnclosure& value) {
    const auto words = value.center();
    if (const auto* single = std::get_if<a::SingleWord>(&words))
        return std::ldexp(static_cast<long double>(single->value), value.exponent());
    const auto pair = std::get<a::DoubleWord>(words);
    return std::ldexp(static_cast<long double>(pair.high) + pair.low, value.exponent());
}

long double radius(const a::ScaledEnclosure& value) {
    return std::ldexp(static_cast<long double>(value.radius()), value.exponent());
}

ComplexVector loads(const c::DiscreteLoadVector& real, const c::DiscreteLoadVector& imag) {
    ComplexVector result;
    for (std::size_t i = 0; i < result.size(); ++i)
        result[i] = {center(real[i]), center(imag[i])};
    return result;
}

template <class A, class B>
auto cross(const std::array<A, 3>& a, const std::array<B, 3>& b) {
    return std::array{a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2],
                      a[0] * b[1] - a[1] * b[0]};
}

Position subtract(const Position& a, const Position& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}

void add(ComplexVector& to, const ComplexVector& from) {
    for (std::size_t i = 0; i < to.size(); ++i)
        to[i] += from[i];
}

void compare_load(const ComplexVector& actual, const ComplexVector& expected) {
    long double difference = 0, scale = 0;
    for (std::size_t i = 0; i < actual.size(); ++i) {
        difference += std::norm(actual[i] - expected[i]);
        scale += std::norm(expected[i]);
    }
    REQUIRE(scale > 0);
    CHECK(std::sqrt(difference / scale) < 1e-9L);
}

enum class HarmonicCore : std::uint8_t { Baseline, Small };

Json harmonic_reference(const char* name, HarmonicCore core = HarmonicCore::Baseline) {
    std::ifstream input{name, std::ios::binary};
    REQUIRE(input);
    const auto result = Json::parse(input);
    REQUIRE(result.at("schema") == "uvlas.vmulti-harmonic-positive-core-companion/1");
    REQUIRE(result.at("core_radius_m") == (core == HarmonicCore::Small ? 1e-7 : 1e-5));
    REQUIRE(result.at("wake_length_m") == 128.);
    return result;
}

Json ideal_harmonic_loads(std::array<int, 3> selected, const Json& finite) {
    std::ifstream input{UVLAS_VMULTI_IDEAL_OBSERVATIONS, std::ios::binary};
    REQUIRE(input);
    const auto reference = Json::parse(input);
    REQUIRE(reference.at("schema") == "uvlas.vmulti-harmonic-ideal-observations/1");
    for (const auto* key : {"wake_length_m", "omega_rad_s", "velocity_m_s", "density_kg_m3",
                            "moment_origin_m", "motions"})
        REQUIRE(reference.at(key) == finite.at(key));
    REQUIRE(reference.at("quantities") == Json::array({"Fz", "My"}));
    const auto& cases = reference.at("records");
    const auto record = std::ranges::find_if(
        cases, [&](const auto& entry) { return entry.at("case") == selected; });
    REQUIRE(record != cases.end());
    return record->at("loads");
}

long double compare_ideal_harmonic_load(const a::ScaledEnclosure& real,
                                        const a::ScaledEnclosure& imaginary, const Json& frozen) {
    using boost::multiprecision::cpp_int;
    using boost::multiprecision::cpp_rational;
    const auto exact_error = [](const a::ScaledEnclosure& enclosure, const cpp_rational& target) {
        const auto words = enclosure.center();
        const cpp_rational retained = std::visit(
            [](const auto& word) -> cpp_rational {
                if constexpr (std::is_same_v<std::decay_t<decltype(word)>, a::SingleWord>)
                    return cpp_rational{word.value};
                else
                    return cpp_rational{word.high} + cpp_rational{word.low};
            },
            words);
        const auto exponent = enclosure.exponent();
        REQUIRE(exponent >= -2200);
        REQUIRE(exponent <= 2200);
        const cpp_int factor = cpp_int{1} << static_cast<unsigned>(std::abs(exponent));
        const cpp_rational scale = exponent < 0 ? cpp_rational{1} / factor : cpp_rational{factor};
        return cpp_rational{abs(retained * scale - target) +
                            cpp_rational{enclosure.radius()} * scale};
    };

    // The extractor round-trips the original binary64 words through JSON.
    const auto expected = frozen.get<std::array<double, 2>>();
    REQUIRE(std::isfinite(expected[0]));
    REQUIRE(std::isfinite(expected[1]));
    const cpp_rational re{expected[0]}, im{expected[1]};
    const cpp_rational norm_squared = re * re + im * im;
    REQUIRE(norm_squared > 0);
    const auto dr = exact_error(real, re);
    const auto di = exact_error(imaginary, im);
    const cpp_rational relative_squared = (dr * dr + di * di) / norm_squared;
    // A5-01 supplies the total 1% amplitude and 0.6 degree phase ceilings.
    // A disk of relative radius 1% implies both (asin(0.01) < 0.6 degrees).
    // This comparison covers the matched frozen grid and wake only.
    CHECK(relative_squared <= cpp_rational{1} / 10000);
    return std::sqrt(relative_squared.convert_to<long double>());
}

std::size_t reference_index(const c::CaseWingCell& cell, std::size_t m, std::size_t n) {
    const auto side = static_cast<std::size_t>(cell.surface - 1);
    return side / 2 * m * n + static_cast<std::size_t>(cell.chord) * n + side % 2 * (n / 2) +
           static_cast<std::size_t>(cell.span);
}

std::vector<Position> independent_points(const c::CaseWingGeometry& wing, const Json& record,
                                         std::size_t n) {
    std::vector<Position> result;
    result.reserve(wing.points().size());
    for (const auto& vertex : wing.points()) {
        const auto side = static_cast<std::size_t>(vertex.surface - 1);
        const auto span = side % 2 * (n / 2) + static_cast<std::size_t>(vertex.span);
        result.push_back(
            record.at("vertices_m").at(side / 2).at(vertex.chord).at(span).get<Position>());
    }
    return result;
}

void verify_original_loads(const c::CaseWingGeometry& wing, const c::HarmonicLoadBreakdown& loads_,
                           const Json& record, const Json& shared, std::size_t drive, std::size_t m,
                           std::size_t n) {
    const auto points = independent_points(wing, record, n);
    const auto density = shared.at("density_kg_m3").get<long double>();
    const auto omega = shared.at("omega_rad_s").get<long double>();
    const auto flow = shared.at("velocity_m_s").get<std::array<long double, 3>>();
    const auto origin = shared.at("moment_origin_m").get<Position>();
    const auto& contact = take(wing.global()).get();
    const auto retained = contact.geometry();
    REQUIRE(retained);
    const auto& geometry = retained->get();
    std::array<ComplexVector, 2> force{}, moment{};
    std::vector<std::size_t> area_count(wing.cells().size()), edge_count(wing.cells().size());
    std::set<std::tuple<a::PhysicalFaceId, a::FacetId, a::PointId, std::optional<a::EdgeId>>> seen;
    const auto point = [&](a::PointId id) -> const Position& {
        return points.at(static_cast<std::size_t>(id.value() - 1));
    };
    const auto vector = [](const Position& value) {
        return std::array<long double, 3>{value[0], value[1], value[2]};
    };
    constexpr ComplexVector shift{Complex{.33L, .08L}, Complex{-.18L, .06L}, Complex{.25L, -.03L}};
    constexpr ComplexVector rotation{Complex{.02L, .1L}, Complex{.05L, -.03L},
                                     Complex{-.12L, .03L}};
    std::array<Complex, 2> work{};
    for (const auto& maybe : loads_.original.values().first(loads_.original_count)) {
        const auto& term = require_value(maybe);
        const auto row = static_cast<std::size_t>(term.face.value() - 1);
        const auto& cell = wing.cells()[row];
        const auto w = static_cast<std::size_t>((cell.surface - 1) / 2);
        REQUIRE(term.original_surface == cell.surface);
        REQUIRE((term.facet == cell.facets[0] || term.facet == cell.facets[1]));
        const auto canonical_facet = test_geometry::take(geometry.facet_points(term.facet));
        REQUIRE(seen.emplace(term.face, term.facet, term.point, term.canonical_edge).second);
        const auto width = n / 2 + 1;
        const auto patch = static_cast<std::size_t>(cell.surface - 1);
        const auto corner_ordinal = patch * (m + 1) * width + cell.chord * width + cell.span + 1;
        const std::array corners{a::PointId{corner_ordinal}, a::PointId{corner_ordinal + 1},
                                 a::PointId{corner_ordinal + width + 1},
                                 a::PointId{corner_ordinal + width}};
        const auto facet = term.facet == cell.facets[0]
                               ? std::array{corners[0], corners[2], corners[1]}
                               : std::array{corners[0], corners[3], corners[2]};
        const auto owner = [&](a::PointId id) {
            return wing.points()[static_cast<std::size_t>(id.value() - 1)].canonical;
        };
        CHECK(canonical_facet == std::array{owner(facet[0]), owner(facet[1]), owner(facet[2])});
        CHECK(term.canonical == owner(term.point));
        CHECK(std::ranges::find(facet, term.point) != facet.end());
        const auto gamma =
            complex_value(record.at("gamma").at(reference_index(cell, m, n)).at(drive));
        ComplexVector expected{};
        if (term.canonical_edge) {
            ++edge_count[row];
            const auto edge = contact.uvlm_load_edge(*term.canonical_edge, capacity);
            REQUIRE(edge);
            CHECK_FALSE(edge->trailing);
            const auto vertex =
                wing.points()[static_cast<std::size_t>(term.point.value() - 1)].canonical;
            CHECK((edge->endpoints[0] == vertex || edge->endpoints[1] == vertex));
            std::optional<std::size_t> side;
            for (std::size_t i = 0; i < facet.size(); ++i) {
                const auto raw = test_geometry::take(geometry.facet_edges(term.facet))[i];
                const auto bound_edge = contact.uvlm_load_edge(raw, capacity);
                REQUIRE(bound_edge);
                if (bound_edge->edge == *term.canonical_edge)
                    side = i;
            }
            REQUIRE(side);
            const auto first = facet[*side], last = facet[(*side + 1) % 3];
            const auto first_owner =
                wing.points()[static_cast<std::size_t>(first.value() - 1)].canonical;
            CHECK(term.edge_sign == (first_owner == edge->endpoints[0] ? -1 : 1));
            const auto direction = cross(flow, vector(subtract(point(first), point(last))));
            for (std::size_t i = 0; i < 3; ++i)
                expected[i] = density * gamma * direction[i] / 2.L;
        } else {
            ++area_count[row];
            CHECK(term.edge_sign == 0);
            const auto direction = cross(vector(subtract(point(facet[1]), point(facet[0]))),
                                         vector(subtract(point(facet[2]), point(facet[0]))));
            for (std::size_t i = 0; i < 3; ++i)
                expected[i] = Complex{0, density * omega} * gamma * direction[i] / 6.L;
        }
        const auto actual = loads(term.force_real, term.force_imaginary);
        long double scale = 0;
        for (std::size_t i = 0; i < actual.size(); ++i)
            scale += std::norm(complex_value(record.at("dual").at(w).at(i).at(drive)));
        REQUIRE(scale > 0);
        for (std::size_t i = 0; i < actual.size(); ++i)
            CHECK(std::abs(actual[i] - expected[i]) < 1e-9L * std::sqrt(scale));
        const auto arm = vector(subtract(point(term.point), origin));
        add(force[w], actual);
        add(moment[w], cross(arm, actual));
        const auto angular = cross(rotation, arm);
        for (std::size_t i = 0; i < actual.size(); ++i)
            work[w] += actual[i] * std::conj(shift[i] + angular[i]);
    }
    for (std::size_t i = 0; i < wing.cells().size(); ++i) {
        CHECK(area_count[i] == 6);
        CHECK(edge_count[i] == (wing.cells()[i].chord + 1 == m ? 6 : 8));
    }
    for (std::size_t w = 0; w < force.size(); ++w) {
        const auto& group = *loads_.groups.values()[w];
        compare_load(force[w], loads(group.totals.force_real, group.totals.force_imaginary));
        compare_load(moment[w], loads(group.totals.moment_real, group.totals.moment_imaginary));
        Complex virtual_work{};
        long double scale = 0;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto f = complex_value(record.at("dual").at(w).at(i).at(drive));
            const auto mm = complex_value(record.at("dual").at(w).at(i + 3).at(drive));
            virtual_work += f * std::conj(shift[i]) + mm * std::conj(rotation[i]);
            scale += std::norm(f * shift[i]) + std::norm(mm * rotation[i]);
        }
        CHECK(std::abs(work[w] - virtual_work) < 1e-9L * std::sqrt(scale));
    }
    add(force[0], force[1]);
    add(moment[0], moment[1]);
    compare_load(force[0], loads(loads_.total.force_real, loads_.total.force_imaginary));
    compare_load(moment[0], loads(loads_.total.moment_real, loads_.total.moment_imaginary));
}

void verify_rotated_shared_edge(const c::CaseWingGeometry& prepared,
                                const c::DiscreteHarmonicCirculation& solved) {
    const auto& result = require_value(solved.drive_loads.values().front());
    const auto& global = take(prepared.global()).get();
    using Key = std::pair<a::EdgeId, a::PointId>;
    struct Pair {
        std::array<ComplexVector, 2> origin;
        std::array<int, 2> sign{};
        std::array<unsigned, 2> count{};
    };
    std::map<Key, Pair> matching;
    for (const auto& maybe : result.original.values().first(result.original_count)) {
        const auto& term = require_value(maybe);
        if (!term.canonical_edge || term.original_surface > 2)
            continue;
        const auto point =
            prepared.points()[static_cast<std::size_t>(term.point.value() - 1)].canonical;
        auto& pair = matching[{*term.canonical_edge, point}];
        const auto side = static_cast<std::size_t>(term.original_surface - 1);
        add(pair.origin[side], loads(term.force_real, term.force_imaginary));
        pair.sign[side] += term.edge_sign;
        ++pair.count[side];
    }
    unsigned cancelling = 0;
    for (const auto& [key, pair] : matching) {
        if (pair.count != std::array{1U, 1U})
            continue;
        const auto edge = global.uvlm_load_edge(key.first, capacity);
        REQUIRE(edge);
        CHECK_FALSE(edge->trailing);
        CHECK(pair.sign[0] == -pair.sign[1]);
        const auto& first = pair.origin[0];
        const auto& second = pair.origin[1];
        const auto scale = std::abs(first[1]);
        REQUIRE(scale > 1e-3L);
        CHECK(std::abs(first[1] + second[1]) < 1e-9L * scale);
        ++cancelling;
    }
    CHECK(cancelling == 4);
}

void run_harmonic(const Json& reference, std::array<int, 3> selected, bool controls,
                  bool rotated_shared = false, HarmonicCore core = HarmonicCore::Baseline,
                  bool decimal_wake = false) {
    CAPTURE(selected);
    const auto found = std::ranges::find_if(
        reference.at("records"), [&](const auto& record) { return record.at("case") == selected; });
    REQUIRE(found != reference.at("records").end());
    const auto& ref = *found;
    const auto [dihedral, chord, span] = selected;
    const auto m = static_cast<std::size_t>(chord), n = static_cast<std::size_t>(span);
    auto source_bytes = frozen(dihedral, chord, span);
    if (core == HarmonicCore::Small) {
        constexpr std::string_view baseline = R"("core_radius":0.00001)";
        const auto at = source_bytes.find(baseline);
        REQUIRE(at != std::string::npos);
        REQUIRE(source_bytes.find(baseline, at + baseline.size()) == std::string::npos);
        source_bytes.replace(at, baseline.size(), R"("core_radius":1e-7)");
    }
    if (rotated_shared) {
        auto tilted = tokens::parse(source_bytes);
        for (std::size_t i = 0; i < 2; ++i) {
            auto& frame = graph(tilted, i).field("frame");
            frame.set("rotation", tokens::parse("[[0.6,0,0.8],[0,1,0],[-0.8,0,0.6]]"));
        }
        source_bytes = tilted.wire();
    }
    if (decimal_wake) {
        auto decimal = tokens::parse(source_bytes);
        auto& flow = decimal.field("flow");
        flow.field("uniform").set("value", tokens::parse("[1,0,0]"));
        flow.field("reference").set("speed", tokens::parse("1"));
        auto& analysis = decimal.field("analysis");
        analysis.field("speed").set("value", tokens::parse("1"));
        auto& wake = analysis.field("wake");
        wake.field("convection").field("velocity").set("value", tokens::parse("[1,0,0]"));
        wake.field("retention").set("duration", tokens::parse("0.1"));
        wake.field("retention").set("distance", tokens::parse("0.1"));
        source_bytes = decimal.wire();
    }
    const auto source = read(source_bytes);
    Run run;
    auto caps = limits();
    caps.geometry.max_steps = 4'000'000;
    const c::CaseWingStraightWake terminal{};
    const auto prepared = take(c::CaseWingGeometry::prepare(
        source, run.context, {}, projection(core::Precision::Binary64), caps, *run.geometry,
        *run.global, run.motion, run.memory, nullptr, terminal));
    REQUIRE(prepared.wake_bands().size() == 2 * n);
    if (decimal_wake) {
        using Rational = structure::ExactRational;
        const auto own = [&](std::string_view numerator, std::string_view denominator) {
            return take(Rational::from_integer_pair(numerator, denominator, exact(), run.memory));
        };
        const auto closure = prepared.straight_wake();
        const auto& wake = require_value(closure);
        const auto tenth = own("1", "10");
        const auto rounded = take(Rational::from_binary64(0.1, exact(), run.memory));
        CHECK(wake.displacement_metres[0] == tenth);
        CHECK_FALSE(wake.displacement_metres[0] == rounded);
        CHECK(wake.displacement_metres[1].sign() == 0);
        CHECK(wake.velocity_metres_per_second[0] == own("1", "1"));
        const auto owned_geometry = take(prepared.global()).get().geometry();
        REQUIRE(owned_geometry);
        const auto& owned = owned_geometry->get();
        const auto retained_x = [&](a::PointId id) {
            const auto words = owned.point_words(id, a::Configuration::Current);
            REQUIRE(words);
            const auto as_rational = [&](double word) {
                return take(Rational::from_binary64(word, exact(), run.memory));
            };
            if (const auto* single = std::get_if<a::SingleWord>(&(*words)[0]))
                return as_rational(single->value);
            const auto pair = std::get<a::DoubleWord>((*words)[0]);
            return take(as_rational(pair.high).add(as_rational(pair.low), exact(), run.memory));
        };
        const auto root_x = own("3", "2"), physical_end = own("8", "5");
        unsigned root_ends = 0;
        for (const auto& band : prepared.wake_bands()) {
            for (std::size_t i = 0; i < band.front.size(); ++i) {
                if (retained_x(band.front[i]) != root_x)
                    continue;
                const auto terminal_x = retained_x(band.terminal[i]);
                const auto error = take(terminal_x.subtract(physical_end, exact(), run.memory));
                CHECK(error.sign() != 0);
                const auto bound = own("1", "17592186044416"); // Declared position budget 2^-44 m.
                const auto negative = take(Rational{}.subtract(bound, exact(), run.memory));
                CHECK(std::is_gteq(take(error.compare(negative, exact(), run.memory))));
                CHECK(std::is_lteq(take(error.compare(bound, exact(), run.memory))));
                ++root_ends;
            }
        }
        CHECK(root_ends > 0);

        // Even a different decimal that rounds to the same binary64 must fail.
        const std::array asserted{own("100000000000000000001", "1000000000000000000000"),
                                  Rational{}, Rational{}};
        reject(c::CaseWingGeometry::prepare(
                   source, run.context, {}, projection(core::Precision::Binary64), caps,
                   *run.geometry, *run.global, run.motion, run.memory, nullptr,
                   c::CaseWingStraightWake{std::span<const Rational, 3>{asserted}}),
               StaleGeneration);
    }
    const auto count = prepared.cells().size();
    REQUIRE(count == 2 * m * n);
    auto ages = ref.at("panel_starts_seconds").get<std::vector<double>>();
    // Use two Gauss16 panels per base interval. The recorded Gauss48 reference has four.
    for (std::size_t i = 1; i < ages.size() / 2; ++i)
        ages[i] = ages[2 * i];
    ages.resize(ages.size() / 2);
    const auto omega = reference.at("omega_rad_s").get<double>();
    const double speed = decimal_wake ? 1.0 : reference.at("velocity_m_s").at(0).get<double>();
    if (decimal_wake)
        ages = {0.0, 0.025, 0.05, 0.075};
    std::vector<std::size_t> order;
    std::array<std::vector<c::HarmonicCirculationRhs>, 4> drive;
    std::array<long double, 4> rhs_squared{};
    for (const auto& cell : prepared.cells()) {
        order.push_back(reference_index(cell, m, n));
        const auto w = static_cast<std::size_t>((cell.surface - 1) / 2);
        const auto nz = word(cell.normal[2]);
        const auto x = word(cell.position[0]);
        const double pitch_axis = w == 0 ? .375 : 5.25;
        for (std::size_t i = 0; i < drive.size(); ++i) {
            const auto value =
                i / 2 != w ? Complex{}
                           : (i % 2 == 0 ? Complex{0., omega * nz}
                                         : Complex{-speed * nz, -omega * (x - pitch_axis) * nz});
            if (!rotated_shared && !decimal_wake) {
                const auto expected = complex_value(ref.at("rhs").at(order.back()).at(i));
                CHECK(std::abs(value - expected) < 1e-12L);
            }
            rhs_squared[i] += std::norm(value);
            drive[i].push_back({cell.face, a::SingleWord{static_cast<double>(value.real())},
                                a::SingleWord{static_cast<double>(value.imag())}});
        }
    }
    const auto& contact = take(prepared.global()).get();
    for (const auto& band : prepared.wake_bands()) {
        const auto patch = contact.uvlm_quad(band.facet, capacity);
        REQUIRE(patch);
        const auto& attachment = require_value(patch->attachment);
        CHECK(attachment.edge == band.trailing_edge);
        CHECK(attachment.bound_face == band.bound_face);
        CHECK(patch->corners ==
              std::array{band.front[0], band.front[1], band.terminal[1], band.terminal[0]});
    }
    const std::vector<double> scales(count, 20.);
    const std::vector<ls::UnitDimensions> gamma_units(count, {2, 0, -1, 0, 0, 0, 0});
    const std::vector<ls::UnitDimensions> velocity_units(count, {1, 0, -1, 0, 0, 0, 0});
    const double min_rhs = static_cast<double>(std::sqrt(*std::ranges::min_element(rhs_squared)));
    c::DiscreteCirculationRequest solving{
        {scales, scales, gamma_units, velocity_units, harmonic_context(run.context)},
        {static_cast<core::Index>(count), 4, static_cast<core::Index>(2 * n), 5, metadata},
        {ls::Norm::L2, 1e-12, 0., 1e-12, core::ObservationId{20}, core::ObservationId{21}},
        core::RhsGeneration{3},
        core::NumericalGeneration{4},
        6e-9,
        1e-13,
        .99e-11 * min_rhs / 20.0,
        0.};
    solving.certified_closed_contour = true;
    solving.contour_workers = 2;
    const c::DiscreteNonpenetrationLimits action{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {caps.geometry,
         {numerics::linear::EstimateAdmission{65536}, 1000000000},
         UINT64_C(150000000000)},
        UINT64_C(150000000000),
        UINT64_C(70000000000000)};
    const c::CaseWingHarmonicRequest input{{{c::CaseWingHarmonicGroup{1, 2}, {3, 4}}},
                                           {drive[0], drive[1], drive[2], drive[3]},
                                           omega,
                                           ages,
                                           16 * ages.size()};
    const auto budget = projection(core::Precision::TwoWord);
    const c::CaseWingHarmonicProjection loading{
        budget.representation, budget.exact, budget.position[0], budget.velocity, budget.position};
    const auto solve = [&](const io::SiCase& c, const c::CaseWingGeometry& geometry,
                           const c::CaseWingHarmonicRequest& request) {
        return c::solve_case_wing_harmonic(c, geometry, run.context, request, loading, caps.chart,
                                           action, solving, run.memory);
    };
    if (controls) {
        auto wrong = tokens::parse(source_bytes);
        auto& wake = wrong.field("analysis").field("wake");
        wake.set("core_radius", tokens::parse("0.00002"));
        auto newer = read(wrong.wire());
        reject(solve(newer, prepared, input), StaleGeneration);
        auto observed = input;
        observed.observations[0].moment_observation = 4;
        reject(solve(source, prepared, observed), InvalidInput);
        auto wrong_rows = drive[0];
        std::swap(wrong_rows[0].face, wrong_rows[n / 2].face);
        auto reordered = input;
        reordered.drives[0] = wrong_rows;
        reject(solve(source, prepared, reordered), InvalidInput);
        using Rational = structure::ExactRational;
        const std::array other_endpoint{
            take(Rational::from_integer_pair("127", "1", exact(), run.memory)), Rational{},
            Rational{}};
        reject(c::CaseWingGeometry::prepare(
                   source, run.context, {}, projection(core::Precision::Binary64), caps,
                   *run.geometry, *run.global, run.motion, run.memory, nullptr,
                   c::CaseWingStraightWake{std::span<const Rational, 3>{other_endpoint}}),
               StaleGeneration);
    }
    const auto result = take(solve(source, prepared, input));
    const auto& solved = result.solved;
    REQUIRE(solved.drive_loads.size() == 4);
    if (rotated_shared) {
        verify_rotated_shared_edge(prepared, solved);
        return;
    }
    REQUIRE(solved.residual.size() == count * 4);
    REQUIRE(solved.original_coefficients.size() == count * count);
    REQUIRE(solved.physical_values().shape().rows == static_cast<core::Index>(count));
    REQUIRE(solved.physical_values().shape().columns == 4);
    if (decimal_wake) {
        for (std::size_t drive_index = 0; drive_index < drive.size(); ++drive_index) {
            long double residual = 0;
            for (std::size_t i = 0; i < count; ++i) {
                const auto& row = require_value(solved.residual.values()[drive_index * count + i]);
                CHECK(row.face == prepared.cells()[i].face);
                residual +=
                    std::norm(Complex{std::abs(center(row.real)) + radius(row.real),
                                      std::abs(center(row.imaginary)) + radius(row.imaginary)});
            }
            CHECK(std::sqrt(residual / rhs_squared[drive_index]) < 1e-11L);
        }
        return;
    }
    const auto& circulation =
        std::get<numerics::TwoWord<std::complex<double>>>(solved.physical_values().storage());
    long double dropped = 0, coefficient_scale = 0, max_row = 0;
    const auto ideal = ideal_harmonic_loads(selected, reference);
    Json metrics{{"case", selected}, {"drives", Json::array()}};
    for (std::size_t i = 0; i < count; ++i) {
        long double diff = 0, scale = 0;
        for (std::size_t j = 0; j < count; ++j) {
            const auto expected = complex_value(ref.at("A").at(order[i]).at(order[j]));
            const auto& actual = solved.original_coefficients.values()[i * count + j];
            const auto error = [](const a::ContourInterval& bounds, long double expectation) {
                return std::max(std::abs(bounds.lower - expectation),
                                std::abs(bounds.upper - expectation));
            };
            diff += std::norm(Complex{error(actual.real, expected.real()),
                                      error(actual.imaginary, expected.imag())});
            scale += std::norm(expected);
            if (order[i] / (m * n) != order[j] / (m * n))
                dropped += std::norm(expected);
        }
        REQUIRE(scale > 0);
        const auto row_error = std::sqrt(diff / scale);
        CHECK(row_error < 1e-9L);
        max_row = std::max(max_row, row_error);
        coefficient_scale += scale;
    }
    // A solver omitting the other wing's action would fail the same matrix criterion.
    const auto omitted = std::sqrt(dropped / coefficient_scale);
    CHECK(omitted > 1e-9L);
    metrics["max_coefficient_row_relative"] = max_row;
    metrics["omitted_other_wing_relative"] = omitted;
    for (std::size_t drive_index = 0; drive_index < 4; ++drive_index) {
        CAPTURE(drive_index);
        long double diff = 0, scale = 0, residual = 0;
        for (std::size_t i = 0; i < count; ++i) {
            const auto row = drive_index * count + i;
            const auto expected = complex_value(ref.at("gamma").at(order[i]).at(drive_index));
            const Complex actual =
                Complex{circulation.hi.values()[row]} + Complex{circulation.lo.values()[row]};
            diff += std::norm(actual - expected);
            scale += std::norm(expected);
            const auto& value = require_value(solved.residual.values()[row]);
            CHECK(value.face == prepared.cells()[i].face);
            residual +=
                std::norm(Complex{std::abs(center(value.real)) + radius(value.real),
                                  std::abs(center(value.imaginary)) + radius(value.imaginary)});
        }
        const auto circulation_relative = std::sqrt(diff / scale);
        const auto original_relative = std::sqrt(residual / rhs_squared[drive_index]);
        CHECK(circulation_relative < 1e-9L);
        CHECK(original_relative < 1e-11L);
        Json drive_record{{"circulation_relative", circulation_relative},
                          {"all_rows_residual_relative", original_relative},
                          {"wing_loads", Json::array()}};
        const auto& load = require_value(solved.drive_loads.values()[drive_index]);
        REQUIRE(load.groups.size() == 2);
        for (std::size_t wing = 0; wing < 2; ++wing) {
            const auto& got = require_value(load.groups.values()[wing]);
            CHECK(got.id == wing);
            ComplexVector force{}, moment{};
            for (std::size_t i = 0; i < 3; ++i) {
                force[i] = complex_value(ref.at("dual").at(wing).at(i).at(drive_index));
                moment[i] = complex_value(ref.at("dual").at(wing).at(i + 3).at(drive_index));
            }
            const auto compare = [&](const auto& real, const auto& imaginary,
                                     const ComplexVector& expectation) {
                long double numerator = 0, denominator = 0;
                const auto value = loads(real, imaginary);
                for (std::size_t i = 0; i < value.size(); ++i) {
                    numerator += std::norm(Complex{
                        std::abs(value[i].real() - expectation[i].real()) + radius(real[i]),
                        std::abs(value[i].imag() - expectation[i].imag()) + radius(imaginary[i])});
                    denominator += std::norm(expectation[i]);
                }
                REQUIRE(denominator > 0);
                const auto relative = std::sqrt(numerator / denominator);
                CHECK(relative < 1e-9L);
                return relative;
            };
            drive_record["wing_loads"].push_back(
                {{"force_relative",
                  compare(got.totals.force_real, got.totals.force_imaginary, force)},
                 {"moment_relative",
                  compare(got.totals.moment_real, got.totals.moment_imaginary, moment)},
                 {"ideal_fz_relative", compare_ideal_harmonic_load(
                                           got.totals.force_real[2], got.totals.force_imaginary[2],
                                           ideal.at(wing).at(0).at(drive_index))},
                 {"ideal_my_relative",
                  compare_ideal_harmonic_load(got.totals.moment_real[1],
                                              got.totals.moment_imaginary[1],
                                              ideal.at(wing).at(1).at(drive_index))}});
        }
        verify_original_loads(prepared, load, ref, reference, drive_index, m, n);
        metrics["drives"].push_back(std::move(drive_record));
    }
    std::cout << "V-MULTI " << metrics.dump() << '\n';
}
} // namespace

TEST_CASE("Typed two-wing Case solves all four finite-core harmonic drives",
          "[PHY-02][UW-D05][UW-D06][V-MULTI][verification]") {
    run_harmonic(harmonic_reference(UVLAS_VMULTI_SMALL_FIXTURE), {0, 2, 8}, true);
}

TEST_CASE("Typed finite harmonic wake keeps the exact decimal Case endpoint",
          "[PHY-02][UW-D05][UW-D06][V-MULTI][verification][negative]") {
    run_harmonic(harmonic_reference(UVLAS_VMULTI_SMALL_FIXTURE), {0, 2, 8}, false, false,
                 HarmonicCore::Baseline, true);
}

TEST_CASE("A tilted shared edge carries opposite nonzero original harmonic forces",
          "[PHY-02][UW-D05][UW-D06][V-MULTI][verification]") {
    run_harmonic(harmonic_reference(UVLAS_VMULTI_SMALL_FIXTURE), {0, 2, 8}, false, true);
}

#ifdef UVLAS_VMULTI_FORMAL_FIXTURE
#define UVLAS_VMULTI_TEST(D, M, N)                                                                 \
    TEST_CASE("Typed V-MULTI d" #D "/m" #M "/n" #N,                                                \
              "[.vmulti-harmonic][d" #D "m" #M "n" #N "][V-MULTI][verification]") {                \
        run_harmonic(harmonic_reference(UVLAS_VMULTI_FORMAL_FIXTURE), {D, M, N}, false);           \
    }
UVLAS_VMULTI_TEST(0, 4, 16)
UVLAS_VMULTI_TEST(0, 8, 32)
UVLAS_VMULTI_TEST(5, 2, 8)
UVLAS_VMULTI_TEST(5, 4, 16)
UVLAS_VMULTI_TEST(5, 8, 32)
#undef UVLAS_VMULTI_TEST
#endif

#ifdef UVLAS_VMULTI_SMALL_CORE_FIXTURES
#define UVLAS_VMULTI_SMALL_CORE_TEST(D, M, N)                                                      \
    TEST_CASE("Typed V-MULTI small core d" #D "/m" #M "/n" #N,                                     \
              "[.vmulti-small-core][d" #D "-m" #M "-n" #N "][V-MULTI][verification]") {            \
        const auto path = std::filesystem::path{UVLAS_VMULTI_SMALL_CORE_FIXTURES} /                \
                          "d" #D "-m" #M "-n" #N "-reference.json";                                \
        run_harmonic(harmonic_reference(path.string().c_str(), HarmonicCore::Small), {D, M, N},    \
                     false, false, HarmonicCore::Small);                                           \
    }
UVLAS_VMULTI_SMALL_CORE_TEST(0, 2, 8)
UVLAS_VMULTI_SMALL_CORE_TEST(0, 4, 16)
UVLAS_VMULTI_SMALL_CORE_TEST(0, 8, 32)
UVLAS_VMULTI_SMALL_CORE_TEST(5, 2, 8)
UVLAS_VMULTI_SMALL_CORE_TEST(5, 4, 16)
UVLAS_VMULTI_SMALL_CORE_TEST(5, 8, 32)
#undef UVLAS_VMULTI_SMALL_CORE_TEST
#endif

namespace {
tokens::JsonToken translating_pair() {
    auto input = tokens::root("aerodynamic_prescribed_transient");
    const auto fixed = tokens::parse(frozen(0, 2, 8));
    const auto attachment = surface(input).field("attachment");
    input.set("model", fixed.field("model"));
    input.set("flow", fixed.field("flow"));
    input.field("analysis").set("wake", fixed.field("analysis").field("wake"));
    input.field("analysis")
        .set("intervals",
             tokens::parse(R"([{"start":0,"end":1,"step":0.015625,"restart":"initial"}])"));
    for (const unsigned k : {0U, 1U}) {
        surface(input, k).set("attachment", attachment);
        surface(input, k)
            .field("attachment")
            .field("motion")
            .set(
                "translation",
                tokens::parse(
                    R"({"kind":"polynomial","origin":0,"scale":1,"domain":[0,1],"coefficients":[[0,0,0],[0,0,0.0625]]})"));
    }

    return input;
}
} // namespace

TEST_CASE("Transient two-wing Case derives the right circulation rate and loads at wake birth",
          "[.wing-start][V-MULTI][UW-D03][UW-D06][verification][negative]") {
    auto input = translating_pair();
    Run run;
    const auto caps = limits();

    const auto format = projection(core::Precision::TwoWord);
    a::UniformFlowWorkspace flow_workspace;
    a::SharedP1Workspace shared;
    auto local = take(a::LocalPacketWorkspace::create(run.memory));
    auto kernel = take(a::P1Workspace::create(run.memory));
    const std::vector<double> scales(32, 20.);
    const std::vector<ls::UnitDimensions> gamma_units(32, {2, 0, -1, 0, 0, 0, 0});
    const std::vector<ls::UnitDimensions> velocity_units(32, {1, 0, -1, 0, 0, 0, 0});
    const c::DiscreteCirculationRequest solving{
        {scales, scales, gamma_units, velocity_units, harmonic_context(run.context)},
        {32, 4, 16, 5, metadata},
        {ls::Norm::L2, 1e-28, 0., 1e-26, core::ObservationId{20}, core::ObservationId{21}},
        core::RhsGeneration{3},
        core::NumericalGeneration{4},
        6e-9,
        1e-13,
        1e-12,
        0.};
    const c::DiscreteNonpenetrationLimits action{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {caps.geometry,
         {numerics::linear::EstimateAdmission{65536}, 1000000000},
         UINT64_C(150000000000)},
        UINT64_C(150000000000),
        UINT64_C(70000000000000)};

    auto derivative = solving;
    derivative.rhs_generation = core::RhsGeneration{8};
    derivative.retained_generation = core::NumericalGeneration{9};
    const a::SingleWord z{0.};

    const auto parent = require_value(run.context.diagnostics.parent);
    const auto solve = [&](const io::SiCase& source, core::AcceptedStateId id,
                           const c::DiscreteCirculationRequest& tangent,
                           const c::CaseWingLimits& bounds,
                           const c::DiscreteNonpenetrationLimits& budget) {
        return c::solve_case_wing_start(source, run.context, id, stamp, format, bounds, budget,
                                        solving, tangent, {z, z, z}, *run.geometry, *run.global,
                                        run.motion, flow_workspace, shared, *local, *kernel,
                                        run.memory);
    };
    const auto source = read(input.wire());
    reject(solve(source, core::AcceptedStateId{99}, derivative, caps, action), StaleGeneration);
    reject(solve(source, parent, solving, caps, action), StaleGeneration);
    auto small = action;
    small.steps = 0;
    reject(solve(source, parent, derivative, caps, small), ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    REQUIRE(stop.request_stop());
    reject(solve(source, parent, derivative, limits(stop.get_token()), action), Cancelled);
    const auto first = take(solve(source, parent, derivative, caps, action));
    const c::CaseFlowClockQuery skipped{stamp, 0, 2, p::RequestedSide::Automatic};
    auto later = run.context;
    later.current = core::GeometryGeneration{later.current.value() + 1};
    later.time = 2. / 64;
    reject(c::advance_case_wing(source, later, parent, skipped, std::cref(first), format, caps,
                                action, solving, {z, z, z}, *run.geometry, *run.global, run.motion,
                                flow_workspace, shared, *local, *kernel, run.memory),
           StaleGeneration);
    input.field("analysis")
        .field("wake")
        .field("convection")
        .field("velocity")
        .set("value", tokens::parse("[10,0,0]"));
    const auto slower = take(solve(read(input.wire()), parent, derivative, caps, action));
    surface(input, 0)
        .field("attachment")
        .field("motion")
        .field("translation")
        .set("coefficients", tokens::parse("[[0,0,0],[0,0,0.0625],[0,0,1]]"));
    reject(solve(read(input.wire()), parent, derivative, caps, action), Unsupported);
    // Independent A42 complex-step rates and vector loads. Vary only the
    // prescribed wake speed (20 or 10 m/s), retaining the ambient at 20 m/s.
    // Keep the A42 comparison limits in m^2/s^2, N and N m, respectively.
    const auto check = [](const c::CaseWingStart& start, const std::array<double, 32>& rates,
                          const Position& force, const Position& moment) {
        REQUIRE(start.wing().cells().size() == rates.size());
        REQUIRE(start.wing().trailing_bands().size() == 16);
        REQUIRE(start.wing().wake_bands().empty());
        REQUIRE(start.loads().facet_count() == 64);
        REQUIRE(start.loads().edge_count() == 68);
        const auto& dense =
            std::get<numerics::TwoWord<double>>(start.rate().solution().values().storage());
        REQUIRE(dense.hi.values().size() == rates.size());
        REQUIRE(dense.lo.values().size() == rates.size());
        std::array<bool, 32> seen{};
        for (std::size_t i = 0; i < rates.size(); ++i) {
            const auto index = reference_index(start.wing().cells()[i], 2, 8);
            REQUIRE(index < rates.size());
            REQUIRE_FALSE(seen[index]);
            seen[index] = true;
            CAPTURE(i, index);
            CHECK(std::abs(dense.hi.values()[i] + dense.lo.values()[i] - rates[index]) < 1e-12);
        }
        for (std::size_t i = 0; i < 3; ++i) {
            const auto f = start.loads().total_force()[i];
            const auto m = start.loads().total_moment()[i];
            CAPTURE(i);
            CHECK(std::abs(center(f) - force[i]) + radius(f) < 1e-10);
            CHECK(std::abs(center(m) - moment[i]) + radius(m) < 1e-10);
        }
    };
    check(first, {-1.4582498417344376,   -1.6424869985637336,   -1.6214154541631742,
                  -1.3685026725568235,   -1.3685026725568237,   -1.6214154541631782,
                  -1.642486998563742,    -1.4582498417344387,   -4.294676694975856,
                  -4.695736782215574,    -4.66318582342025,     -4.689164158911076,
                  -4.689164158911079,    -4.663185823420273,    -4.695736782215591,
                  -4.2946766949758555,   -0.015282437459727233, -0.022150201074439633,
                  -0.030197001626908186, -0.033585981703739304, -0.033585981703739325,
                  -0.03019700162690828,  -0.022150201074439674, -0.01528243745972725,
                  -0.024403627350728912, -0.03175904954438974,  -0.03839055775950964,
                  -0.04084100152042727,  -0.0408410015204273,   -0.0383905577595097,
                  -0.03175904954438975,  -0.024403627350728922},
          {-0.02326573794098066, -7.020290957724284e-18, -33.781904683766946},
          {-5.337483927059239e-14, 60.22446716389005, -4.900681997087778e-17});
    check(slower, {-0.7291249208359346,   -0.821243499341095,    -0.8107077265380769,
                   -0.6842513352427975,   -0.6842513352427979,   -0.8107077265380787,
                   -0.8212434993410987,   -0.7291249208359352,   -2.147338347643013,
                   -2.3478683916571415,   -2.3315929119869017,   -2.344582079085025,
                   -2.344582079085028,    -2.3315929119869128,   -2.3478683916571494,
                   -2.1473383476430126,   -0.007640175861404542, -0.011073416296441268,
                   -0.015095878206885158, -0.016789847538730803, -0.016789847538730814,
                   -0.015095878206885191, -0.011073416296441293, -0.0076401758614045474,
                   -0.012201124339779528, -0.015878420309095257, -0.01919361914775982,
                   -0.020418513179721882, -0.020418513179721896, -0.019193619147759838,
                   -0.01587842030909526,  -0.01220112433977953},
          {-0.02326573794098066, -7.020290957724284e-18, -21.012199394356795},
          {-1.7239898744692006e-14, 35.0351800196038, -4.900681997087778e-17});
}

TEST_CASE("Transient prescribed wake keeps the released rows and retires the oldest one",
          "[.wing-start][V-MULTI][UW-D03][UW-D06][UW-D08][verification][negative]") {
    auto input = translating_pair();
    input.field("analysis")
        .field("wake")
        .field("retention")
        .set("duration", tokens::parse("0.03125"));
    input.field("analysis")
        .field("wake")
        .field("retention")
        .set("distance", tokens::parse("0.625"));
    const auto source = read(input.wire());
    Run run;
    const auto cap = limits();
    const auto clock = take(c::prepare_case_reference_clock(
        source, stamp, cap.clock, cap.clock_event_work, run.memory, {}, run.context.diagnostics));
    const auto format = core::Precision::TwoWord;
    const c::WakeTransportLimits budget{cap.clock, 36, capacity, 2048, format};
    const c::CaseFlowClockQuery initial{stamp, 0, 0, p::RequestedSide::Right};
    auto parent = take(run.prepare(source, initial, cap, format));
    REQUIRE(parent.material_points().empty());
    const auto release = [&](c::CaseFlowClockQuery query, const c::CaseWingLimits& bounds) {
        return c::CaseWingGeometry::prepare_released(source, run.context, query, projection(format),
                                                     bounds, *run.geometry, *run.global, run.motion,
                                                     run.memory);
    };
    reject(release(initial, cap), Unsupported);
    for (std::uint64_t step = 1; step <= 3; ++step) {
        CAPTURE(step);
        run.context.time = static_cast<double>(step) / 64;
        run.context.current = core::GeometryGeneration{run.context.current.value() + 1};
        const c::CaseFlowClockQuery address{stamp, 0, step, p::RequestedSide::Automatic};
        const auto before = run.memory.allocated_bytes();
        auto wing = take(release(address, cap));
        const auto count = std::min(step, UINT64_C(2));
        REQUIRE(wing.wake_bands().size() == count * 16);
        REQUIRE(wing.material_points().size() == count * 18);
        const auto& previous = take(parent.global()).get();
        const auto& current = take(wing.global()).get();
        const c::WakeTransportClock clocks{clock, clock, address};
        const c::WakeMaterialSnapshot old{previous, parent.material_points()};
        const c::WakeMaterialSnapshot next{current, wing.material_points()};
        const auto transition = take(c::prepare_wake_material_transition(
            source, clocks, old, next, a::ReleaseEpoch{step}, budget, run.memory));
        const auto allocated = run.memory.allocated_bytes() - before;
        UNSCOPED_INFO("release step " << step << " planned payload bytes " << allocated);
        REQUIRE(transition.size() == count * 18);
        REQUIRE(transition.retired_count() == (step == 3 ? 18U : 0U));
        for (std::size_t i = 0; i < transition.retired_count(); ++i)
            CHECK(take(transition.retired(i)).release.epoch == a::ReleaseEpoch{1});
        const auto geometry = current.geometry();
        REQUIRE(geometry);
        for (const auto& particle : wing.material_points()) {
            const auto epoch = particle.release.epoch.value();
            REQUIRE(epoch <= step);
            REQUIRE(epoch > step - count);
            const auto point =
                geometry->get().point_words(particle.point, a::Configuration::Current);
            REQUIRE(point);
            const auto& te =
                wing.points()[static_cast<std::size_t>(particle.release.point.value() - 1)];
            const auto age = static_cast<double>(step + 1 - epoch) / 64;
            const auto dx = std::get<a::DoubleWord>((*point)[0]);
            const auto dz = std::get<a::DoubleWord>((*point)[2]);
            CHECK(std::abs(dx.high + dx.low - word(te.position[0]) - 20 * age) < 1e-13);
            CHECK(std::abs(dz.high + dz.low - word(te.position[2]) + word(te.velocity[2]) * age) <
                  1e-13);
        }
        parent = std::move(wing);
    }
}

TEST_CASE("Two prescribed releases switch from Taylor to real BDF2 history",
          "[.wing-march][V-MULTI][UW-D03][UW-D05][UW-D08][verification][negative]") {
    auto input = translating_pair();
    input.field("analysis")
        .field("wake")
        .field("retention")
        .set("duration", tokens::parse("0.015625"));
    input.field("analysis")
        .field("wake")
        .field("retention")
        .set("distance", tokens::parse("0.3125"));
    const auto source = read(input.wire());
    Run run;
    const auto caps = limits();

    const auto format = projection(core::Precision::TwoWord);
    a::UniformFlowWorkspace flow_workspace;
    a::SharedP1Workspace shared;
    auto local = take(a::LocalPacketWorkspace::create(run.memory));
    auto kernel = take(a::P1Workspace::create(run.memory));
    const std::vector<double> scales(32, 20.);
    const std::vector<ls::UnitDimensions> gamma_units(32, {2, 0, -1, 0, 0, 0, 0});
    const std::vector<ls::UnitDimensions> velocity_units(32, {1, 0, -1, 0, 0, 0, 0});
    const c::DiscreteCirculationRequest solving{
        {scales, scales, gamma_units, velocity_units, harmonic_context(run.context)},
        {32, 4, 16, 5, metadata},
        {ls::Norm::L2, 1e-28, 0., 1e-26, core::ObservationId{20}, core::ObservationId{21}},
        core::RhsGeneration{3},
        core::NumericalGeneration{4},
        6e-9,
        1e-13,
        1e-12,
        0.};
    const c::DiscreteNonpenetrationLimits action{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {caps.geometry,
         {numerics::linear::EstimateAdmission{65536}, 1000000000},
         UINT64_C(150000000000)},
        UINT64_C(150000000000),
        UINT64_C(70000000000000)};

    auto derivative = solving;
    derivative.rhs_generation = core::RhsGeneration{8};
    derivative.retained_generation = core::NumericalGeneration{9};
    const a::SingleWord z{0.};

    const auto parent = require_value(run.context.diagnostics.parent);

    const auto first = take(
        c::solve_case_wing_start(source, run.context, parent, stamp, format, caps, action, solving,
                                 derivative, {z, z, z}, *run.geometry, *run.global, run.motion,
                                 flow_workspace, shared, *local, *kernel, run.memory));
    const auto advance = [&](std::uint64_t step, c::CaseWingParent prior,
                             core::AcceptedStateId id) {
        run.context.current = core::GeometryGeneration{50 + step};
        run.context.time = static_cast<double>(step) / 64;
        auto request = solving;
        request.scales.context = harmonic_context(run.context);
        request.rhs_generation = core::RhsGeneration{30 + step};
        request.retained_generation = core::NumericalGeneration{30 + step};
        const c::CaseFlowClockQuery address{stamp, 0, step, p::RequestedSide::Automatic};
        return c::advance_case_wing(source, run.context, id, address, prior, format, caps, action,
                                    request, {z, z, z}, *run.geometry, *run.global, run.motion,
                                    flow_workspace, shared, *local, *kernel, run.memory);
    };
    reject(advance(2, std::cref(first), parent), StaleGeneration);
    reject(advance(1, std::cref(first), core::AcceptedStateId{99}), StaleGeneration);
    const auto before = run.memory.allocated_bytes();
    const auto one_step = take(advance(1, std::cref(first), parent));
    const auto middle = run.memory.allocated_bytes();
    const auto two_steps = take(advance(2, std::cref(one_step), parent));
    UNSCOPED_INFO("release bytes " << middle - before << " "
                                   << run.memory.allocated_bytes() - middle);
    REQUIRE(one_step.wake().retired_history().empty());
    REQUIRE(two_steps.wake().retired_history().size() == 16);
    REQUIRE(one_step.loads().bdf2_history().size() == 32);
    REQUIRE(two_steps.loads().bdf2_history().size() == 32);
    for (std::size_t i = 0; i < 32; ++i) {
        const auto first_rate = take(one_step.loads().bdf2_history().row(i));
        const auto second_rate = take(two_steps.loads().bdf2_history().row(i));
        REQUIRE(std::holds_alternative<c::InitialCirculationRate>(first_rate.older));
        REQUIRE(std::holds_alternative<a::ScalarWords>(second_rate.older));
        const auto same = [](a::ScalarWords lhs, a::ScalarWords rhs) {
            const auto a0 = std::get<a::DoubleWord>(lhs);
            const auto a1 = std::get<a::DoubleWord>(rhs);
            return a0.high == a1.high && a0.low == a1.low;
        };
        CHECK(same(first_rate.current, second_rate.previous));
        CHECK(same(first_rate.previous, std::get<a::ScalarWords>(second_rate.older)));
    }
    const auto compare_step = [](const c::CaseWingStep& state, const std::array<double, 32>& gamma,
                                 const std::array<double, 32>& rates, const Position& front_force,
                                 const Position& front_moment, const Position& rear_force,
                                 const Position& rear_moment) {
        const auto& wing = state.wing();
        const auto& loads_at_step = state.loads();
        REQUIRE(loads_at_step.edge_count() == 68);
        REQUIRE(loads_at_step.facet_count() == 64);
        for (std::size_t i = 0; i < gamma.size(); ++i) {
            const auto row = take(loads_at_step.bdf2_history().row(i));
            const auto words = std::get<a::DoubleWord>(row.current);
            const auto index = reference_index(wing.cells()[i], 2, 8);
            REQUIRE(index < gamma.size());
            CAPTURE(i, index);
            CHECK(std::abs(words.high + words.low - gamma[index]) < 1e-12);
            CHECK(std::abs(center(row.rate) - rates[index]) + radius(row.rate) < 1e-12);
        }
        // Accumulate each wing independently. Include the force and position
        // enclosure radii in both the direct sum and its cross product.
        using Vector = std::array<long double, 3>;
        std::array<Vector, 2> force{}, moment{}, df{}, dm{};
        const auto add = [&](const auto& row, a::PointId point) {
            const auto j = static_cast<std::size_t>(point.value() - 1);
            REQUIRE(j < wing.points().size());
            const auto w = static_cast<std::size_t>((wing.points()[j].surface - 1) / 2);
            REQUIRE(w < 2);
            const auto product = [&](std::size_t k, std::size_t l, std::size_t axis,
                                     long double sign) {
                const auto x = row.position[k];
                const auto f = row.force[l];
                moment[w][axis] += sign * center(x) * center(f);
                dm[w][axis] +=
                    std::abs(center(x)) * radius(f) + radius(x) * (std::abs(center(f)) + radius(f));
            };
            for (std::size_t k = 0; k < 3; ++k) {
                force[w][k] += center(row.force[k]);
                df[w][k] += radius(row.force[k]);
                product((k + 1) % 3, (k + 2) % 3, k, 1);
                product((k + 2) % 3, (k + 1) % 3, k, -1);
            }
        };
        for (std::size_t i = 0; i < loads_at_step.edge_count(); ++i) {
            const auto edge = take(loads_at_step.edge(i));
            add(edge, edge.endpoints[0]);
        }
        for (std::size_t i = 0; i < loads_at_step.facet_count(); ++i) {
            const auto facet = take(loads_at_step.facet(i));
            add(facet, facet.vertices[0]);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            CAPTURE(k);
            CHECK(std::abs(force[0][k] - front_force[k]) + df[0][k] < 1e-10);
            CHECK(std::abs(force[1][k] - rear_force[k]) + df[1][k] < 1e-10);
            CHECK(std::abs(moment[0][k] - front_moment[k]) + dm[0][k] < 1e-10);
            CHECK(std::abs(moment[1][k] - rear_moment[k]) + dm[1][k] < 1e-10);
        }
    };
    compare_step(one_step,
                 {-0.04595989819645528,    -0.061634664026430606,   -0.07940704594435168,
                  -0.0852329227801363,     -0.08523292278013632,    -0.07940704594435165,
                  -0.06163466402643054,    -0.0459598981964553,     -0.05062292393688301,
                  -0.06829708678112496,    -0.085203813720711,      -0.09521246230295217,
                  -0.09521246230295222,    -0.08520381372071095,    -0.06829708678112491,
                  -0.05062292393688299,    -0.00028340321221666964, -0.0004345187851162329,
                  -0.0006319905634159597,  -0.0007244964772962459,  -0.0007244964772962461,
                  -0.0006319905634159604,  -0.0004345187851162332,  -0.00028340321221666964,
                  -0.000297200566086497,   -0.00044570624966452227, -0.0006052015102028303,
                  -0.0006761013851744923,  -0.0006761013851744923,  -0.0006052015102028305,
                  -0.00044570624966452205, -0.00029720056608649687},
                 {-0.2881639474586659,   -0.4447301705233798,   -0.5587431320840517,
                  -0.46628672322561715,  -0.46628672322562104,  -0.5587431320840431,
                  -0.44473017052337926,  -0.28816394745866813,  -0.21426088823226985,
                  -0.6834046709967705,   -1.1029451837875346,   -1.1763909867276867,
                  -1.176390986727689,    -1.1029451837875275,   -0.6834046709967696,
                  -0.2142608882322694,   -0.009275522596237682, -0.014457907013187497,
                  -0.02050855036367443,  -0.022868154920836145, -0.02286815492083615,
                  -0.02050855036367442,  -0.014457907013187518, -0.009275522596237665,
                  -0.009314103140468266, -0.015953566224110594, -0.022529483469301687,
                  -0.024923130019682938, -0.02492313001968291,  -0.022529483469301715,
                  -0.015953566224110597, -0.009314103140468238},
                 {-0.03500918121261805, -4.662069341687669e-18, -20.381333355799764},
                 {2.388367281724868e-14, 31.331567734551196, -4.119968255444917e-17},
                 {-1.9674507721970194e-06, -1.3565762045869654e-22, -0.1309461570109753},
                 {1.3010426069826053e-18, 0.7381555285369188, 3.970466940254533e-22});
    compare_step(two_steps,
                 {-0.04882847481554233,    -0.06516884487889549,    -0.08292621240461366,
                  -0.08804170369062997,    -0.08804170369062998,    -0.08292621240461372,
                  -0.06516884487889547,    -0.04882847481554236,    -0.056682911775068213,
                  -0.07619150824853876,    -0.0935487843640648,     -0.10310323673643768,
                  -0.1031032367364377,     -0.09354878436406476,    -0.07619150824853875,
                  -0.05668291177506826,    -0.00035484829323032793, -0.0005418018502067151,
                  -0.0007734848277076608,  -0.000875773149054308,   -0.0008757731490543083,
                  -0.0007734848277076614,  -0.0005418018502067158,  -0.00035484829323032793,
                  -0.00039690931609400257, -0.0005979074233586386,  -0.0007992582288265294,
                  -0.0008804561307987591,  -0.000880456130798759,   -0.0007992582288265302,
                  -0.0005979074233586388,  -0.0003969093160940024},
                 {0.06371293400960476,    0.08270986143178694,    0.11864363953672896,
                  0.11386971909395127,    0.1138697190939526,     0.11864363953671875,
                  0.08270986143178272,    0.06371293400960498,    0.20544091277428633,
                  0.25255989316312766,    0.3437288500705875,     0.4161433431131336,
                  0.41614334311313605,    0.34372885007058906,    0.2525598931631259,
                  0.20544091277427934,    -0.0012198140019440973, -0.0017881717318838555,
                  -0.0017144323129604632, -0.0013021785645387016, -0.0013021785645387068,
                  -0.001714432312960439,  -0.0017881717318838728, -0.001219814001944099,
                  -0.0024000677287762985, -0.0040002823425333445, -0.004721190871522948,
                  -0.004503511986630763,  -0.004503511986630756,  -0.004721190871522979,
                  -0.004000282342533383,  -0.0024000677287762976},
                 {-0.03770628404643403, 5.095750210681871e-18, -14.29996970731395},
                 {-2.6242896744577138e-14, 20.45723623253081, 2.6454533008646308e-17},
                 {-2.883648169389288e-06, 2.779326858178173e-22, -0.09179045695840578},
                 {-4.843673205578991e-17, 0.5091698533986679, 3.65282958503417e-21});
}
