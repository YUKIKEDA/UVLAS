#include "exact_polynomial_detail.hpp"
#include "pg_partition_geometry.hpp"
#include "pg_partition_snapshot.hpp"
#include "pg_partition_test_support.hpp"

#include <boost/multiprecision/cpp_int.hpp>
#include <nlohmann/json.hpp>

#include <algorithm>
#include <fstream>
#include <limits>
#include <set>
#include <thread>
#include <tuple>
#include <type_traits>

namespace {
using namespace partition_test;
using Oracle = boost::multiprecision::cpp_rational;
using Json = nlohmann::json;
[[nodiscard]] Oracle actual(const ExactRational& value) {
    return Oracle{detail::ExactFactory::value(value)};
}
[[nodiscard]] Oracle fraction(const Json& value) {
    return Oracle{value.at(0).get<std::string>()} / Oracle{value.at(1).get<std::string>()};
}
[[nodiscard]] Oracle determinant(const PgPartitionPoint& a, const PgPartitionPoint& b,
                                 const PgPartitionPoint& c) {
    return (actual(b.s) - actual(a.s)) * (actual(c.t) - actual(a.t)) -
           (actual(b.t) - actual(a.t)) * (actual(c.s) - actual(a.s));
}
[[nodiscard]] PgIntegrationPartition prepare(Fixture& f) {
    core::ResourcePlan plan{cap};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    return take(PgIntegrationPartition::prepare(f.request(), limits(), workspace, plan));
}
void require_code(Fixture& f, core::FailureCode code) {
    core::ResourcePlan plan{cap};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto result = PgIntegrationPartition::prepare(f.request(), limits(), workspace, plan);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == code);
}
[[nodiscard]] PgPartitionPoint json_point(Fixture& f, const Json& value) {
    return {f.r(value.at(0).at(0).get_ref<const std::string&>(),
                value.at(0).at(1).get_ref<const std::string&>()),
            f.r(value.at(1).at(0).get_ref<const std::string&>(),
                value.at(1).at(1).get_ref<const std::string&>())};
}
void check_topology(const PgIntegrationPartition& result, const std::array<Oracle, 3>& total) {
    const auto vertices = take(result.vertices());
    const auto pieces = take(result.pieces());
    const auto triangles = take(result.triangles());
    const auto edges = take(result.edges());
    const auto sources = take(result.sources());
    const auto indices = take(result.edge_source_indices());
    const auto layers = take(result.layers());
    const auto horizontal = take(result.horizontal_faces());
    const auto volumes = take(result.volumes());
    REQUIRE(horizontal.size() == triangles.size() * layers.size() * 2);
    REQUIRE(volumes.size() == triangles.size() * layers.size());
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        CHECK(volumes[i].triangle == static_cast<core::Index>(i / layers.size()));
        CHECK(volumes[i].layer == static_cast<core::Index>(i % layers.size()));
        CHECK(horizontal[2 * i].triangle == volumes[i].triangle);
        CHECK(horizontal[2 * i + 1].triangle == volumes[i].triangle);
        CHECK(horizontal[2 * i].layer == volumes[i].layer);
        CHECK(horizontal[2 * i + 1].layer == volumes[i].layer);
        CHECK(horizontal[2 * i].side == PgPartitionFaceSide::Lower);
        CHECK(horizontal[2 * i + 1].side == PgPartitionFaceSide::Upper);
    }
    Oracle boundary_area2 = 0;
    std::size_t external = 0;
    for (const auto& edge : edges) {
        REQUIRE(edge.vertices[0] >= 0);
        REQUIRE(edge.vertices[1] > edge.vertices[0]);
        REQUIRE(static_cast<std::size_t>(edge.vertices[1]) < vertices.size());
        bool domain = false;
        for (core::Index j = 0; j < edge.source_count; ++j) {
            const auto source = indices[static_cast<std::size_t>(edge.first_source + j)];
            REQUIRE(source >= 0);
            REQUIRE(static_cast<std::size_t>(source) < sources.size());
            domain = domain || std::holds_alternative<PgPartitionDomainSource>(
                                   sources[static_cast<std::size_t>(source)].descriptor);
        }
        CHECK(edge.external == (edge.left.has_value() != edge.right.has_value()));
        CHECK(edge.external == domain);
        // A missing side uses an invalid index, never a fabricated valid piece.
        if (const auto left_piece = edge.left; left_piece.has_value()) {
            CHECK(static_cast<std::size_t>(left_piece.value_or(core::Index{-1})) < pieces.size());
        }
        if (const auto right_piece = edge.right; right_piece.has_value()) {
            CHECK(static_cast<std::size_t>(right_piece.value_or(core::Index{-1})) < pieces.size());
        }
        if (edge.external) {
            ++external;
            const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
            const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
            const Oracle moment = actual(a.s) * actual(b.t) - actual(a.t) * actual(b.s);
            boundary_area2 += edge.left ? moment : -moment;
        }
    }
    CHECK(boundary_area2 == 2 * total[0]);
    const auto lateral = take(result.lateral_faces());
    CHECK(lateral.size() == external * layers.size());
    std::set<std::pair<core::Index, core::Index>> unique;
    for (const auto& face : lateral) {
        REQUIRE(face.edge >= 0);
        REQUIRE(static_cast<std::size_t>(face.edge) < edges.size());
        const auto& edge = edges[static_cast<std::size_t>(face.edge)];
        CHECK(edge.external);
        CHECK(face.canonical_direction == edge.left.has_value());
        CHECK(unique.emplace(face.edge, face.layer).second);
    }
}

void check_source_provenance(const PgIntegrationPartition& result) {
    const auto vertices = take(result.vertices());
    const auto points = take(result.source_points());
    const auto sources = take(result.sources());
    const auto indices = take(result.edge_source_indices());
    const auto within = [](const PgPartitionPoint& a, const PgPartitionPoint& b,
                           const PgPartitionPoint& p) {
        return determinant(a, b, p) == 0 &&
               (actual(p.s) - actual(a.s)) * (actual(p.s) - actual(b.s)) <= 0 &&
               (actual(p.t) - actual(a.t)) * (actual(p.t) - actual(b.t)) <= 0;
    };
    for (const auto& edge : take(result.edges())) {
        const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
        std::vector<core::Index> expected;
        for (std::size_t i = 0; i < sources.size(); ++i) {
            const auto& ids = sources[i].endpoints;
            const auto& first = points[static_cast<std::size_t>(ids[0])];
            const auto& last = points[static_cast<std::size_t>(ids[1])];
            if (within(first, last, a) && within(first, last, b))
                expected.push_back(static_cast<core::Index>(i));
        }
        const auto recorded = indices.subspan(static_cast<std::size_t>(edge.first_source),
                                              static_cast<std::size_t>(edge.source_count));
        CHECK(std::ranges::equal(recorded, expected));
    }
}

template <class T>
concept RvalueVertices = requires(const T&& value) { std::move(value).vertices(); };
static_assert(!RvalueVertices<PgIntegrationPartition>);
static_assert(!std::is_default_constructible_v<PgIntegrationPartition>);
static_assert(!std::is_copy_constructible_v<PgIntegrationPartition>);
} // namespace

TEST_CASE("PG integration partition matches independent all-cell moments and full topology",
          "[SH-D07][SH-D03][N4-02][N4-08][verification]") {
    std::ifstream stream{UVLAS_PG_PARTITION_FIXTURE};
    REQUIRE(stream.good());
    const Json fixture = Json::parse(stream);
    REQUIRE(fixture.at("cases").size() == 12);
    std::size_t comparisons = 0;
    for (const auto& entry : fixture.at("cases")) {
        const auto name = entry.at("name").get<std::string>();
        const auto n = entry.at("n").get<core::Index>();
        CAPTURE(name, n);
        Fixture f{n};
        f.domain.clear();
        for (const auto& p : entry.at("domain"))
            f.domain.push_back(json_point(f, p));
        const auto result = prepare(f);
        const auto cells = take(result.activity_map());
        const auto pieces = take(result.pieces());
        const auto vertices = take(result.vertices());
        const auto triangles = take(result.triangles());
        REQUIRE(cells.size() == static_cast<std::size_t>(4 * n * n));
        std::vector<std::array<Oracle, 3>> observed(cells.size());
        for (const auto& tri : triangles) {
            REQUIRE(tri.piece >= 0);
            REQUIRE(static_cast<std::size_t>(tri.piece) < pieces.size());
            const auto& piece = pieces[static_cast<std::size_t>(tri.piece)];
            const auto& a = vertices[static_cast<std::size_t>(tri.vertices[0])];
            const auto& b = vertices[static_cast<std::size_t>(tri.vertices[1])];
            const auto& c = vertices[static_cast<std::size_t>(tri.vertices[2])];
            const Oracle twice = determinant(a, b, c);
            CHECK(twice > 0);
            CHECK(actual(tri.twice_area) == twice);
            auto& value =
                observed[static_cast<std::size_t>(piece.cell.first * 2 * n + piece.cell.second)];
            value[0] += twice / 2;
            value[1] += twice * (actual(a.s) + actual(b.s) + actual(c.s)) / 6;
            value[2] += twice * (actual(a.t) + actual(b.t) + actual(c.t)) / 6;
        }
        std::array<Oracle, 3> total{};
        for (std::size_t i = 0; i < cells.size(); ++i) {
            const auto& expected = entry.at("cells").at(i);
            CHECK(cells[i].cell.first == expected.at("cell").at(0).get<core::Index>());
            CHECK(cells[i].cell.second == expected.at("cell").at(1).get<core::Index>());
            CHECK(actual(cells[i].area) == fraction(expected.at("moments").at(0)));
            CHECK(cells[i].active == (fraction(expected.at("moments").at(0)) > 0));
            CHECK((cells[i].components != 0) == cells[i].active);
            for (std::size_t j = 0; j < 3; ++j) {
                CHECK(observed[i][j] == fraction(expected.at("moments").at(j)));
                total[j] += observed[i][j];
                ++comparisons;
            }
        }
        for (std::size_t j = 0; j < 3; ++j)
            CHECK(total[j] == fraction(entry.at("total_moments").at(j)));
        if (name == "two-components" && n == 1)
            CHECK(cells[2].components == 2);
        check_topology(result, total);
        CHECK(result.validate_for(f.request()));
        CHECK(result.preparation().observed_numeric_operations <=
              result.preparation().numeric_operations);
        CHECK(result.preparation().observed_topology_visits <=
              result.preparation().topology_visits);
        CHECK(result.preparation().observed_value_bits <= result.preparation().value_bits);
    }
    CHECK(comparisons == 1008);
}

TEST_CASE("PG partition preserves continuous different-gradient thickness and partial named traces",
          "[SH-D07][SH-D03][N4-02][N4-08][verification][property]") {
    for (const auto n : {core::Index{1}, core::Index{2}, core::Index{4}}) {
        Fixture f{n};
        f.heights[1] = f.r("2");
        f.heights[2] = f.r("2");
        f.heights[3] = f.r("2");
        f.named.push_back({f.r("1", "4"), f.r("0")});
        f.named.push_back({f.r("3", "4"), f.r("0")});
        f.names.push_back({"partial", f.named});
        const auto cut_a = PgPartitionPoint{f.r("1", "10"), f.r("4", "5")};
        const auto cut_b = PgPartitionPoint{f.r("9", "10"), f.r("1", "5")};
        f.refinements.push_back({std::numeric_limits<std::uint64_t>::max(), 7, cut_a, cut_b});
        const auto result = prepare(f);
        const auto thickness = take(result.thickness());
        REQUIRE(thickness.values.size() == 4);
        for (std::size_t i = 0; i < 4; ++i)
            CHECK(actual(thickness.values[i]) == actual(f.heights[i]));
        const auto sources = take(result.sources());
        const auto edges = take(result.edges());
        const auto vertices = take(result.vertices());
        const auto traces = take(result.edge_traces());
        const auto pieces = take(result.pieces());
        bool saw_cut = false, saw_shared_thickness = false;
        for (const auto& source : sources)
            if (const auto* cut = std::get_if<PgPartitionRefinementSource>(&source.descriptor)) {
                saw_cut = true;
                CHECK(cut->id == std::numeric_limits<std::uint64_t>::max());
                CHECK(cut->version == 7);
            }
        CHECK(saw_cut);
        if (n == 1) {
            const auto before = take(result.identity());
            f.refinements[0].version = 8;
            const auto changed = prepare(f);
            CHECK(take(changed.identity()) != before);
            const auto stale = result.validate_for(f.request());
            REQUIRE_FALSE(stale);
            CHECK(stale.error().code == core::FailureCode::StaleGeneration);
            CHECK(mathematical_payload(changed, false) == mathematical_payload(result, false));
            CHECK(mathematical_payload(changed) != mathematical_payload(result));
            f.refinements[0].version = 7;
        }
        for (const auto& edge : edges)
            if (edge.left && edge.right) {
                const auto a = pieces[static_cast<std::size_t>(*edge.left)].thickness_triangle;
                const auto b = pieces[static_cast<std::size_t>(*edge.right)].thickness_triangle;
                if (a != b) {
                    saw_shared_thickness = true;
                    for (const auto i : edge.vertices)
                        CHECK(actual(vertices[static_cast<std::size_t>(i)].s) ==
                              actual(vertices[static_cast<std::size_t>(i)].t));
                }
            }
        CHECK(saw_shared_thickness);
        Oracle length = 0;
        for (const auto& trace : traces) {
            const auto& edge = edges[static_cast<std::size_t>(trace.edge)];
            const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
            const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
            CHECK(actual(a.t) == 0);
            CHECK(actual(b.t) == 0);
            CHECK(trace.canonical_direction);
            length += actual(b.s) - actual(a.s);
        }
        CHECK(length == Oracle{1} / 2);
        CHECK_FALSE(traces.empty());
        const auto names = take(result.boundaries());
        const auto text = take(result.boundary_text());
        REQUIRE(names.size() == 1);
        CHECK(std::string_view{text.data(), text.size()} == "partial");
        check_topology(result, {Oracle{1}, Oracle{1} / 2, Oracle{1} / 2});
    }
}

TEST_CASE("PG partition uses one common split at thickness T-junctions and material interfaces",
          "[SH-D07][SH-D03][verification]") {
    Fixture f{2};
    f.thickness.push_back({f.r("1", "2"), f.r("1", "2")});
    f.triangles = {{0, 1, 2}, {0, 4, 3}, {4, 2, 3}};
    f.heights[0] = f.r("1");
    f.heights[1] = f.r("2");
    f.heights[2] = f.r("4");
    f.heights[3] = f.r("3");
    f.heights.push_back(f.r("5", "2"));
    const auto result = prepare(f);
    check_topology(result, {Oracle{1}, Oracle{1} / 2, Oracle{1} / 2});
    const auto pieces = take(result.pieces());
    std::array<bool, 3> used{};
    for (const auto& piece : pieces) {
        REQUIRE(piece.thickness_triangle >= 0);
        REQUIRE(piece.thickness_triangle < 3);
        used[static_cast<std::size_t>(piece.thickness_triangle)] = true;
    }
    CHECK(std::all_of(used.begin(), used.end(), [](bool x) { return x; }));
}

TEST_CASE("PG partition returns exact closed-cell zero contacts without activating them",
          "[SH-D07][SH-D03][verification][negative]") {
    Fixture f;
    f.domain[2] = {f.r("1"), f.r("1", "2")};
    f.domain[3] = {f.r("0"), f.r("1", "2")};
    const auto result = prepare(f);
    const auto cells = take(result.activity_map());
    const auto contacts = take(result.contacts());
    const auto vertices = take(result.vertices());
    REQUIRE(cells.size() == 4);
    CHECK(cells[0].active);
    CHECK_FALSE(cells[1].active);
    CHECK(cells[2].active);
    CHECK_FALSE(cells[3].active);
    CHECK_FALSE(contacts.empty());
    for (const auto& contact : contacts) {
        CHECK(contact.cell.second == 1);
        CHECK(actual(vertices[static_cast<std::size_t>(contact.vertices[0])].t) == Oracle{1} / 2);
        CHECK(actual(vertices[static_cast<std::size_t>(contact.vertices[1])].t) == Oracle{1} / 2);
    }
}

TEST_CASE("PG partition rejects every malformed geometry family without repairing input",
          "[SH-D07][N4-08][negative]") {
    SECTION("self crossing") {
        Fixture f;
        std::swap(f.domain[1], f.domain[2]);
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("zero edge") {
        Fixture f;
        f.domain[1] = f.point("0", "0");
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("outside square") {
        Fixture f;
        f.domain[1].s = f.r("2");
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("folded collinear boundary") {
        Fixture f;
        f.domain.insert(f.domain.begin() + 1, {f.r("1", "2"), f.r("0")});
        f.domain.insert(f.domain.begin() + 2, {f.r("1", "4"), f.r("0")});
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("thickness overlap") {
        Fixture f;
        f.triangles.push_back(f.triangles[0]);
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("thickness missing") {
        Fixture f;
        f.triangles.pop_back();
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("thickness zero") {
        Fixture f;
        f.heights[0] = f.r("0");
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("degenerate thickness") {
        Fixture f;
        f.thickness[2] = f.point("2", "0");
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("bad thickness index") {
        Fixture f;
        f.triangles[0][0] = -1;
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("layer gap") {
        Fixture f;
        const auto middle = f.r("0");
        f.layers.pop_back();
        f.layers.push_back({core::LayerId{29}, middle, f.zeta[2]});
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("duplicate layer identity") {
        Fixture f;
        f.layers[1].id = core::LayerId{11};
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("named boundary through interior") {
        Fixture f;
        f.named.push_back(f.point("0", "0"));
        f.named.push_back(f.point("1", "1"));
        f.names.push_back({"invalid", f.named});
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("invalid UTF8 name") {
        Fixture f;
        f.named.push_back(f.point("0", "0"));
        f.named.push_back(f.point("1", "0"));
        const std::string bad{"bad\xc0"};
        f.names.push_back({bad, f.named});
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("named foldback") {
        Fixture f;
        f.named.push_back(f.point("0", "0"));
        f.named.push_back(f.point("1", "0"));
        f.named.push_back({f.r("1", "2"), f.r("0")});
        f.names.push_back({"fold", f.named});
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("zero refinement") {
        Fixture f;
        const auto p = f.point("0", "0");
        f.refinements.push_back({0, 0, p, p});
        require_code(f, core::FailureCode::InvalidInput);
    }
    SECTION("jump on duplicated seam vertices") {
        Fixture f;
        f.thickness.clear();
        f.heights.clear();
        for (const auto& p : std::array<std::array<std::string_view, 2>, 6>{
                 {{"0", "0"}, {"1", "0"}, {"1", "1"}, {"0", "0"}, {"1", "1"}, {"0", "1"}}}) {
            f.thickness.push_back(f.point(p[0], p[1]));
            f.heights.push_back(f.r("1"));
        }
        f.triangles = {{0, 1, 2}, {3, 4, 5}};
        const auto epsilon =
            take(ExactRational::from_decimal("1e-400", exact_limits(), f.input_plan));
        f.heights[3] = take(f.heights[3].add(epsilon, exact_limits(), f.input_plan));
        require_code(f, core::FailureCode::GeometryInvalid);
    }
}

TEST_CASE(
    "PG partition ownership content identity and workspace parallelism survive caller destruction",
    "[SH-D07][N4-02][N4-08][property][negative]") {
    Fixture f;
    const auto original = prepare(f);
    const auto original_id = take(original.identity());
    const auto original_payload = mathematical_payload(original);
    auto second = prepare(f);
    CHECK(take(second.identity()) == original_id);
    auto moved = std::move(second);
    // NOLINTBEGIN(bugprone-use-after-move): verify documented moved-from query failures.
    CHECK_FALSE(second.identity());
    CHECK_FALSE(second.vertices());
    CHECK_FALSE(second.validate_for(f.request()));
    // NOLINTEND(bugprone-use-after-move)
    CHECK(take(moved.identity()) == original_id);
    f.heights[0] = f.r("2");
    CHECK_FALSE(original.validate_for(f.request()));
    CHECK(take(original.identity()) == original_id);
    f.heights[0] = f.r("1");
    CHECK(original.validate_for(f.request()));
    core::Workspace busy{core::PlannedBuffer<std::byte>{}};
    auto lease = take(busy.acquire());
    core::ResourcePlan rejected{cap};
    const auto reentrant = PgIntegrationPartition::prepare(f.request(), limits(), busy, rejected);
    REQUIRE_FALSE(reentrant);
    CHECK(reentrant.error().code == core::FailureCode::InvalidInput);
    CHECK(rejected.allocated_bytes() == 0);
    std::array<std::optional<PgPartitionIdentity>, 2> parallel;
    std::array<std::string, 2> payloads;
    const auto worker = [&](std::size_t i) {
        core::ResourcePlan plan{cap};
        core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
        const auto result = PgIntegrationPartition::prepare(f.request(), limits(), workspace, plan);
        if (result) {
            parallel[i] = take(result->identity());
            payloads[i] = mathematical_payload(*result);
        }
    };
    std::thread left{worker, 0}, right{worker, 1};
    left.join();
    right.join();
    const auto& a = parallel[0];
    const auto& b = parallel[1];
    if (!a || !b) {
        FAIL("Both independent preparations must return an identity");
        return;
    }
    const auto left_id = *a;
    const auto right_id = *b;
    CHECK(left_id == original_id);
    CHECK(right_id == original_id);
    CHECK(payloads[0] == original_payload);
    CHECK(payloads[1] == original_payload);
    CHECK(mathematical_payload(original) == original_payload);
    const auto owned = []() {
        Fixture temporary;
        return prepare(temporary);
    }();
    CHECK(take(owned.activity_map()).size() == 4);
    CHECK(take(owned.thickness()).values.size() == 4);
    CHECK(take(owned.layers())[1].id == core::LayerId{29});
    CHECK(owned.graph());
}

TEST_CASE("PG preparation timing preserves the full mathematical payload",
          "[SH-D07][N4-02][N4-08][property]") {
    Fixture f;
    const auto unmeasured = prepare(f);
    auto enabled = limits();
    enabled.algebra.timing = ExactTimingMode::Enabled;
    core::ResourcePlan plan{cap};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto measured =
        take(PgIntegrationPartition::prepare(f.request(), enabled, workspace, plan));
    CHECK_FALSE(unmeasured.preparation().timings);
    const auto& timing = measured.preparation().timings;
    REQUIRE(timing.has_value());
    if (!timing)
        return;
    CHECK(timing->whole.calls == 1);
    CHECK(timing->input.calls == 1);
    CHECK(timing->intersections.calls == 1);
    CHECK(timing->planar.calls == 1);
    CHECK(timing->traces.calls == 1);
    CHECK(mathematical_payload(measured) == mathematical_payload(unmeasured));
    CHECK(take(measured.identity()) == take(unmeasured.identity()));
    CHECK(measured.preparation().observed_numeric_operations ==
          unmeasured.preparation().observed_numeric_operations);
}

TEST_CASE("PG incidence plan uses every adopted clipping and sorting term",
          "[SH-D07][N4-02][N4-08][property]") {
    Fixture f{4};
    incidence_fixture(f);
    const auto forecast = take(PgIntegrationPartition::plan(f.request(), limits()));
    // Independent integer substitution of the adopted contract: I=40,N=S=16,
    // M=66,C=1954,P=2145,U=8712,K=64,T=L=2,Nb=1,E=384,G=3,text=7.
    CHECK(forecast.clip_vertex_capacity == 8712);
    CHECK(forecast.numeric_operations == 7265977);
    CHECK(forecast.topology_visits == 171903843);
    constexpr auto practical = 48ULL * 1024ULL * 1024ULL * 1024ULL;
    CHECK(forecast.owned_payload_bytes < practical);
    core::ResourcePlan plan{practical};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto result =
        take(PgIntegrationPartition::prepare(f.request(), limits(), workspace, plan));
    CHECK(result.preparation().allocated_owned_payload_bytes <= forecast.owned_payload_bytes);
    CHECK(result.preparation().observed_numeric_operations < 178891);
    CHECK(result.preparation().observed_topology_visits <= forecast.topology_visits);
    CHECK(take(result.vertices()).size() == 135);
    CHECK(take(result.pieces()).size() == 31);
    CHECK(take(result.edges()).size() == 83);
    CHECK(take(result.triangles()).size() == 57);
    CHECK(result.validate_for(f.request()));
    check_source_provenance(result);
    // Check atomization without using the supporting-line incidence table.
    const auto vertices = take(result.vertices());
    for (const auto& edge : take(result.edges())) {
        REQUIRE(edge.vertices[0] >= 0);
        REQUIRE(edge.vertices[1] > edge.vertices[0]);
        const auto lower = static_cast<std::size_t>(edge.vertices[0]);
        const auto upper = static_cast<std::size_t>(edge.vertices[1]);
        REQUIRE(upper < vertices.size());
        const auto& a = vertices[lower];
        const auto& b = vertices[upper];
        for (std::size_t i = lower + 1; i < upper; ++i) {
            const auto& candidate = vertices[i];
            CHECK(determinant(a, b, candidate) != 0);
        }
    }
}

TEST_CASE("PG partition chooses the first noncollinear turn for the exact centroid",
          "[SH-D07][N4-02][N4-08][property]") {
    Fixture f;
    const auto request = f.request();
    const auto work = limits();
    core::ResourcePlan plan{cap};
    detail::PgPartitionData data;
    detail::PgPartitionScratch scratch;
    auto budget = detail::partition_budget(request, work);
    detail::PgPartitionAlgebra op{work, budget, plan};
    detail::PgPartitionGeometry geometry{data, scratch, op, request};
    data.vertices = take(plan.allocate<PgPartitionPoint>(5, detail::partition_operation));
    auto vertices = data.vertices.values();
    vertices[0] = f.point("0", "0");
    vertices[1] = f.point("0", "1");
    vertices[2] = {f.r("1", "2"), f.r("0")};
    vertices[3] = f.point("1", "0");
    vertices[4] = f.point("1", "1");
    constexpr std::array<detail::PgPartitionClipEdge, 5> contour{{
        {0, 0},
        {2, 0},
        {3, 1},
        {4, 2},
        {1, 3},
    }};
    const auto centroid = geometry.interior(contour);
    CHECK(determinant(vertices[0], vertices[2], vertices[3]) == 0);
    CHECK(determinant(vertices[2], vertices[3], vertices[4]) == Oracle{1} / 2);
    CHECK(actual(centroid.s) == Oracle{5} / 6);
    CHECK(actual(centroid.t) == Oracle{1} / 3);
}

TEST_CASE("PG partition requires complete external coverage of each named segment",
          "[SH-D07][N4-02][N4-08][property][negative]") {
    Fixture f{4};
    incidence_fixture(f);
    f.names.clear();
    const auto right = [&](std::string_view numerator) {
        return PgPartitionPoint{f.r("1"), f.r(numerator, "8")};
    };
    SECTION("two separate segments preserve length and orientation") {
        const std::array lower{right("0"), right("1")};
        const std::array upper{right("4"), right("3")};
        f.names.push_back({"lower", lower});
        f.names.push_back({"upper", upper});
        const auto result = prepare(f);
        const auto vertices = take(result.vertices());
        const auto edges = take(result.edges());
        const auto sources = take(result.sources());
        std::array<Oracle, 2> lengths{};
        for (const auto& trace : take(result.edge_traces())) {
            const auto& source = sources[static_cast<std::size_t>(trace.source)];
            const auto& named = std::get<PgPartitionNamedSource>(source.descriptor);
            REQUIRE(named.boundary >= 0);
            REQUIRE(named.boundary < 2);
            CHECK(trace.canonical_direction == (named.boundary == 0));
            const auto& edge = edges[static_cast<std::size_t>(trace.edge)];
            const auto& p = vertices[static_cast<std::size_t>(edge.vertices[0])];
            const auto& q = vertices[static_cast<std::size_t>(edge.vertices[1])];
            CHECK(edge.external);
            CHECK(actual(p.s) == 1);
            CHECK(actual(q.s) == 1);
            if (named.boundary == 0) {
                CHECK(actual(p.t) >= 0);
                CHECK(actual(q.t) <= Oracle{1} / 8);
            } else {
                CHECK(actual(p.t) >= Oracle{3} / 8);
                CHECK(actual(q.t) <= Oracle{1} / 2);
            }
            lengths[static_cast<std::size_t>(named.boundary)] += actual(q.t) - actual(p.t);
        }
        CHECK(lengths[0] == Oracle{1} / 8);
        CHECK(lengths[1] == Oracle{1} / 8);
    }
    SECTION("missing interior subsegment") {
        const std::array across_notch{right("0"), right("4")};
        f.names.push_back({"gapped", across_notch});
        require_code(f, core::FailureCode::GeometryInvalid);
    }
    SECTION("endpoint outside the square") {
        const std::array cropped{right("-1"), right("1")};
        f.names.push_back({"cropped", cropped});
        require_code(f, core::FailureCode::GeometryInvalid);
    }
}

TEST_CASE("PG partition checks each pair of affine heights on a shared supporting line",
          "[SH-D07][SH-D03][N4-02][N4-08][property][negative]") {
    Fixture f;
    using InputPoint = std::array<int, 3>;
    constexpr std::array<InputPoint, 8> quarters{{
        {0, 0, 4},
        {2, 0, 4},
        {2, 2, 5},
        {2, 4, 6},
        {0, 4, 4},
        {4, 0, 4},
        {4, 4, 4},
        {2, 4, 6},
    }};
    f.thickness.clear();
    f.heights.clear();
    for (const auto& p : quarters) {
        f.thickness.push_back({f.r(std::to_string(p[0]), "4"), f.r(std::to_string(p[1]), "4")});
        f.heights.push_back(f.r(std::to_string(p[2]), "4"));
    }
    f.triangles = {{0, 1, 2}, {0, 2, 4}, {2, 3, 4}, {1, 5, 7}, {5, 6, 7}};
    const auto result = prepare(f);
    const auto vertices = take(result.vertices());
    const auto pieces = take(result.pieces());
    std::set<std::pair<core::Index, core::Index>> seam_pairs;
    for (const auto& edge : take(result.edges())) {
        if (!edge.left || !edge.right)
            continue;
        const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
        if (actual(a.s) != Oracle{1} / 2 || actual(b.s) != Oracle{1} / 2)
            continue;
        const auto left = pieces[static_cast<std::size_t>(*edge.left)].thickness_triangle;
        const auto right = pieces[static_cast<std::size_t>(*edge.right)].thickness_triangle;
        seam_pairs.emplace(std::min(left, right), std::max(left, right));
    }
    const std::set<std::pair<core::Index, core::Index>> expected{{0, 3}, {2, 3}};
    CHECK(seam_pairs == expected);
    // The lower seam still has H(t)=1+t/2 on both sides. The upper
    // left trace agrees at t=1/2 and differs at t=1.
    f.heights[3] = f.r("2");
    require_code(f, core::FailureCode::GeometryInvalid);
}

TEST_CASE("PG partition preserves bounded provenance for source endpoints outside the square",
          "[SH-D07][N4-02][N4-08][property]") {
    Fixture f;
    const std::array<PgPartitionPoint, 6> endpoints{{{f.r("1", "2"), f.r("3", "2")},
                                                     {f.r("1", "2"), f.r("1", "4")},
                                                     {f.r("1", "2"), f.r("-1", "2")},
                                                     {f.r("1", "2"), f.r("3", "4")},
                                                     {f.r("1", "2"), f.r("2")},
                                                     {f.r("1", "2"), f.r("3")}}};
    f.refinements.push_back({23, 4, endpoints[0], endpoints[1]});
    f.refinements.push_back({23, 5, endpoints[2], endpoints[3]});
    f.refinements.push_back({23, 6, endpoints[4], endpoints[5]});
    const auto result = prepare(f);
    check_source_provenance(result);
    CHECK(result.validate_for(f.request()));
}
