#include "aero/geometry_snapshot_fixture.hpp"
#include "aero/local_geometry_bounds_private.hpp"
#include "aero/p1_interval_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "coupling/case_material_alias.hpp"
#include "coupling/case_material_chart.hpp"
#include "coupling/case_material_original_layout.hpp"
#include "coupling/case_material_reference.hpp"
#include "coupling/case_material_rows.hpp"
#include "coupling/case_material_surface_model.hpp"
#include "coupling/case_pg_bare_j1.hpp"
#include "coupling/case_pg_chart.hpp"
#include "coupling/case_pg_flat_aero_balance.hpp"
#include "coupling/case_pg_flat_endpoint.hpp"
#include "coupling/case_pg_j1_constraints.hpp"
#include "coupling/case_pg_j1_structure.hpp"
#include "coupling/case_pg_lateral_traction.hpp"
#include "coupling/case_pg_mixed_newton.hpp"
#include "coupling/case_pg_prescribed_pressure.hpp"
#include "coupling/case_pg_reference.hpp"
#include "coupling/case_pg_shell_material.hpp"
#include "coupling/case_pg_support_motion.hpp"
#include "coupling/case_uniform_flow_projection.hpp"
#include "coupling/fixed_bdf2_circulation.hpp"
#include "coupling/fixed_wake_transport.hpp"
#include "coupling/pg_aero_attachment.hpp"
#include "coupling/wake_position_gmres.hpp"
#include "coupling/wake_schur_gmres.hpp"
#include "coupling/wake_strength_transition.hpp"
#include "io/case_schema_test_adapter.hpp"
#include "structure/pg_conditioning_test_support.hpp"

#include <algorithm>
#include <bit>
#include <cmath>
#include <fstream>
#include <functional>
#include <iostream>
#include <iterator>
#include <string>
#include <uvlas/numerics/dense_solve.hpp>
#include <uvlas/structure/pg_flat_gram.hpp>
#include <uvlas/structure/pg_full_trace.hpp>
#include <uvlas/structure/pg_global_constraints.hpp>
#include <uvlas/structure/pg_sparse_chart.hpp>
#include <variant>

namespace {
using namespace uvlas;
using namespace uvlas::structure;
using namespace partition_test;
using namespace pg_conditioning_test;

PgPreparedPatch patch(Fixture& f, const PgReferenceFrame& frame, core::Workspace& ws,
                      core::ResourcePlan& plan) {
    const auto limits = query_limits();
    auto basis = make_basis(f, frame, ws, plan);
    auto gram = take(PgFlatGram::prepare(std::move(basis), 256, {limits, steps}, ws, plan));
    auto accepted =
        take(std::move(gram).generate_and_certify({320, 246}, {profile, steps, {}}, ws, plan));
    return take(PgPreparedPatch::prepare(std::move(accepted), limits, ws, plan));
}

const PgIntegrationPartition& partition(const PgPreparedPatch& patch) {
    return take(take(patch.conditioning().reference_basis())->source()).partition;
}

struct EdgeRange {
    core::Index edge{};
    ExactRational first, last;
    bool increasing = true;
};

std::vector<EdgeRange> vertical_edges(Fixture& fixture, const PgPreparedPatch& patch, const Q& s,
                                      const Q& scale) {
    const auto& part = partition(patch);
    const auto vertices = take(part.vertices());
    const auto edges = take(part.edges());
    std::vector<EdgeRange> result;
    for (std::size_t i = 0; i < edges.size(); ++i) {
        const auto& edge = edges[i];
        if (!edge.external)
            continue;
        const auto& a = vertices[static_cast<std::size_t>(edge.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(edge.vertices[1])];
        if (q(a.s) != s || q(b.s) != s)
            continue;
        const Q x = q(a.t) * scale, y = q(b.t) * scale;
        const auto lo = std::min(x, y), hi = std::max(x, y);
        result.push_back({static_cast<core::Index>(i), rat(fixture, numerator(lo), denominator(lo)),
                          rat(fixture, numerator(hi), denominator(hi)), x < y});
    }
    std::ranges::sort(result, [](const auto& a, const auto& b) { return q(a.first) < q(b.first); });
    return result;
}

std::vector<PgTraceEdgeSpan> edge_spans(std::span<const EdgeRange> ranges,
                                        const ExactRational& zero, const ExactRational& one,
                                        std::optional<core::Index> layer = {}) {
    std::vector<PgTraceEdgeSpan> result;
    result.reserve(ranges.size());
    for (const auto& edge : ranges)
        result.push_back({edge.edge, edge.first, edge.last, edge.increasing ? zero : one,
                          edge.increasing ? one : zero, layer});
    return result;
}

} // namespace

namespace {
using namespace uvlas;
namespace c = coupling::detail;
namespace p = aero::detail::pchip;
namespace a = uvlas::test::schema_adapter;
using enum p::JetOrder;
using enum p::RequestedSide;

constexpr std::uint64_t case_budget = std::uint64_t{1} << 48U;
constexpr p::PchipInputStamp stamp{p::PchipIssuerId{71}, p::PchipInputGeneration{8}};

structure::ExactLimits motion_exact_limits() noexcept {
    return {100000,
            100000,
            100000,
            64,
            64,
            100000,
            200000,
            structure::ExactEstimateAdmission{case_budget},
            structure::ExactTimingMode::Disabled};
}

const c::CaseMotionTimeLimits motion_limits{
    motion_exact_limits(),
    {{128, 100000, case_budget, 10000}, numerics::linear::EstimateAdmission{case_budget}},
    100,
    1000};

io::SiCase checked_case_wire(std::string_view wire, io::SourceId source = io::SourceId{19}) {
    core::ResourcePlan plan{case_budget};
    const io::InputLimits syntax{
        1000000, 256,     100000,  100000,
        1000000, 1000000, 1000000, {io::ParserAllocationMode::EstimateAdmission, case_budget}};
    std::optional<io::InputDiagnostic> parsing;
    const auto doc = take(io::read_input_document(
        std::as_bytes(std::span{wire.data(), wire.size()}), source, syntax, plan, parsing));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SchemaQuota::Count)> schema_caps{};
    schema_caps.fill(case_budget);
    io::SchemaDiagnostic schema_diagnostic;
    auto checked =
        io::validate_case_schema(doc, io::SchemaLimits{schema_caps}, plan, &schema_diagnostic);
    if (!checked)
        FAIL("Motion schema fixture at " << schema_diagnostic.path().value_or(""));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> si_caps{};
    si_caps.fill(case_budget);
    const io::SiLimits bounds{si_caps, motion_exact_limits()};
    const auto catalog = take(io::make_si_catalog(*checked, bounds, plan, nullptr));
    std::vector<io::SiRequirementRow> requirements;
    for (std::uint64_t i = 0; i < take(catalog.size()); ++i) {
        const auto entry = take(catalog.entry(i));
        requirements.push_back({entry.key,
                                {io::SiDecimalInput{"1"}, entry.recipe.dimensions},
                                io::SiDecimalInput{"1e-25"},
                                io::SiDecimalInput{"1e-25"}});
    }
    const auto request = take(io::make_si_request(catalog, requirements, bounds, plan, nullptr));
    return take(io::convert_case_to_si(*checked, catalog, request, bounds, plan, nullptr));
}

io::SiCase checked_case(const a::JsonToken& input) {
    return checked_case_wire(input.wire());
}

const c::CasePgReferenceLimits& case_pg_reference_limits() {
    static const auto exact = partition_test::exact_limits();
    static const c::CasePgReferenceLimits limits{{exact, 64, {}},
                                                 {exact, 2000, 20000000, 100000, {}},
                                                 partition_test::limits(),
                                                 query_limits(),
                                                 100000,
                                                 {}};
    return limits;
}

io::schema::AeroAttachmentPrescribed attachment_field(const io::SiCase& source) {
    const auto root = take(take(source.source_case()).get().root());
    const auto model = root.model.record();
    const auto object = take(model.aero_surfaces.at(0)).record().attachment.record();
    if (const auto* motion = std::get_if<io::schema::AeroAttachmentPrescribed>(&object))
        return *motion;
    FAIL("Missing prescribed attachment");
}

a::JsonToken& motion_json(a::JsonToken& root) {
    return root.field("model")
        .field("aero_surfaces")
        .elements[0]
        .field("attachment")
        .field("motion");
}

} // namespace

TEST_CASE("An explicit Case PG shell owns its exact reference geometry in SI",
          "[V-PG][SH-D02][verification][negative]") {
    auto input = a::root();
    input.field("units").set("length", a::string("mm"));
    auto& model = input.field("model");
    auto& geometry = model.field("geometry").elements.front();
    geometry.set("reference_length", a::parse("2000"));
    geometry.set("frame",
                 a::parse(R"({"origin":[3000,-4000,5000],"rotation":[[0,0,1],[1,0,0],[0,1,0]]})"));
    geometry.set(
        "coefficients",
        a::parse(R"([{"powers":[0,0],"coefficient":{"numerator":"1","denominator":"4"}}])"));
    geometry.field("thickness").set("values", a::parse("[50,50,50,50]"));
    auto& layers = model.field("shells").elements.front().field("layers").elements;
    auto upper = layers.front();
    layers.front().set(
        "interval",
        a::parse(R"([{"numerator":"-1","denominator":"1"},{"numerator":"0","denominator":"1"}])"));
    upper.set("id", a::string("9"));
    upper.set(
        "interval",
        a::parse(R"([{"numerator":"0","denominator":"1"},{"numerator":"1","denominator":"1"}])"));
    layers.push_back(std::move(upper));

    core::ResourcePlan plan{profile};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto& limits = case_pg_reference_limits();
    const auto ready = [&] {
        const auto si = checked_case(input);
        return take(c::prepare_case_pg_reference(si, 1, limits, workspace, plan));
    }();
    const auto prepared = take(ready.source());
    const auto layer_data = take(prepared.partition.layers());
    REQUIRE(layer_data.size() == 2);
    CHECK(layer_data[0].id == core::LayerId{1});
    CHECK(layer_data[1].id == core::LayerId{9});
    CHECK(q(take(ready.frame()).length_metres) == 2);
    const auto volume = take(prepared.partition.volumes());
    REQUIRE_FALSE(volume.empty());
    Fixture values;
    const auto zero = values.r("0");
    const auto depth = values.r("1", "2");
    const auto at = take(ready.evaluate(PgReferenceVolumePoint{0, zero, zero, depth}, std::nullopt,
                                        limits.geometry, plan));
    CHECK(q(at.full_thickness_metres) == Q{1} / 20);
    // x = 3 + 2*(1/4) + zeta/40, y = -4 + 2*s, z = 5 + 2*t.
    CHECK(q(at.position_metres[0].rational) + q(at.position_metres[0].radical) ==
          Q{7} / 2 + q(at.zeta) / 40);
    CHECK(q(at.position_metres[1].rational) == -4 + 2 * q(at.s));
    CHECK(q(at.position_metres[2].rational) == 5 + 2 * q(at.t));

    const auto identity = take(ready.identity());
    const auto si = checked_case(input);
    auto reduced = limits;
    reduced.maximum_input_work = 1;
    const auto exhausted = c::prepare_case_pg_reference(si, 1, reduced, workspace, plan);
    REQUIRE_FALSE(exhausted);
    CHECK(exhausted.error().code == core::FailureCode::ResourceExceeded);
    const auto missing = c::prepare_case_pg_reference(si, 77, limits, workspace, plan);
    REQUIRE_FALSE(missing);
    CHECK(missing.error().code == core::FailureCode::InvalidInput);
    const auto stop = partition_test::requested_stop_token();
    auto cancelled = limits;
    cancelled.cancellation = stop;
    const auto entry_stop = c::prepare_case_pg_reference(si, 1, cancelled, workspace, plan);
    REQUIRE_FALSE(entry_stop);
    CHECK(entry_stop.error().code == core::FailureCode::Cancelled);
    cancelled.cancellation = {};
    cancelled.partition.cancellation = stop;
    const auto stage_stop = c::prepare_case_pg_reference(si, 1, cancelled, workspace, plan);
    REQUIRE_FALSE(stage_stop);
    CHECK(stage_stop.error().code == core::FailureCode::Cancelled);
    CHECK(take(ready.identity()) == identity);
}

namespace {
a::JsonToken material_chart_fixture() {
    auto wire = a::root("coupled_flutter");
    wire.field("units").set("length", a::string("m"));
    auto& model = wire.field("model");
    auto& geometry = model.field("geometry").elements.at(0);
    geometry.set("reference_length", a::parse("2"));
    geometry.set("frame", a::parse(R"({"origin":[3,-4,5],"rotation":[[1,0,0],[0,1,0],[0,0,1]]})"));
    geometry.set("degree", a::parse("[0,0]"));
    geometry.set("coefficients", a::parse("[]"));
    geometry.field("thickness").set("values", a::parse("[0.25,0.25,0.25,0.25]"));
    auto thin_geometry = a::parse(R"({
        "kind":"surface_graph","id":"2","reference_length":2,
        "frame":{"origin":[3.5,-4,4.9375],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},
        "x0":{"numerator":"0","denominator":"1"},
        "width":{"numerator":"1","denominator":"2"},
        "skew":{"numerator":"0","denominator":"1"},
        "degree":[0,1],"coefficients":[
          {"powers":[0,1],"coefficient":{"numerator":"1","denominator":"16"}}],
        "domain":[],"boundaries":[],"continuity":[]})");
    thin_geometry.set("domain", geometry.field("domain"));
    thin_geometry.set("boundaries", geometry.field("boundaries"));
    model.field("geometry").elements.push_back(std::move(thin_geometry));
    wire.field("numerics").field("patch").set("geometry_error", a::parse("0.000001"));
    auto& layers = model.field("shells").elements.at(0).field("layers").elements;
    auto upper_layer = layers.at(0);
    layers.at(0).set(
        "interval",
        a::parse(R"([{"numerator":"-1","denominator":"1"},{"numerator":"0","denominator":"1"}])"));
    upper_layer.set("id", a::string("9"));
    upper_layer.set(
        "interval",
        a::parse(R"([{"numerator":"0","denominator":"1"},{"numerator":"1","denominator":"1"}])"));
    layers.push_back(std::move(upper_layer));
    auto& surface = model.field("aero_surfaces").elements.at(0);
    surface.set("span", a::parse("[0,0.5,1]"));
    surface.set("geometry", a::string("2"));
    auto& attachment = surface.field("attachment");
    auto piece = a::parse(R"({
        "chord_cells":[0,1],"span_cells":[0,1],"layer":"1","side":"interior","terms":[
          {"powers":[0,0],"coefficient":[{"numerator":"1","denominator":"4"},
            {"numerator":"0","denominator":"1"},{"numerator":"-1","denominator":"2"}]},
          {"powers":[1,0],"coefficient":[{"numerator":"1","denominator":"2"},
            {"numerator":"0","denominator":"1"},{"numerator":"0","denominator":"1"}]},
          {"powers":[0,1],"coefficient":[{"numerator":"0","denominator":"1"},
            {"numerator":"1","denominator":"1"},{"numerator":"1","denominator":"1"}]}]})");
    auto other = piece;
    other.set("layer", a::string("9"));
    other.set("span_cells", a::parse("[1,2]"));
    auto map = a::parse(R"({"pieces":[]})");
    map.field("pieces").elements = {piece, other};
    attachment.set("material_map", map);
    return wire;
}
enum class MixedAdvection : std::uint8_t { Gust, Axial, Shifted };
enum class MaterialQuadWake : std::uint8_t {
    None,
    BareParent,
    FirstRow,
    SecondRow,
    ThirdRow,
    ReplaceRow,
    ReplaceAgain,
    SlidePair
};

Q mixed_wake_word(const aero::detail::ScalarWords& words);
using MixedCorrection = std::span<const c::NonpenetrationVector>;

template <class Use>
auto with_material_quad(core::ResourcePlan& plan, const std::optional<double>& disjoint_translation,
                        const aero::detail::GlobalTopology* reference_topology, Use action,
                        MaterialQuadWake wake = MaterialQuadWake::None,
                        MixedAdvection advection = MixedAdvection::Gust, double offset = 0.,
                        aero::detail::GeometryContext context = test_geometry::context(),
                        MixedCorrection shift = {}, std::uint64_t generation = 4) {
    namespace ae = uvlas::aero::detail;
    const bool disjoint = disjoint_translation.has_value();
    const bool with_te = wake != MaterialQuadWake::None;
    const bool third = wake == MaterialQuadWake::ThirdRow;
    const bool slide = wake == MaterialQuadWake::SlidePair;
    const bool terminal = third || slide || wake == MaterialQuadWake::ReplaceAgain;
    const bool replace =
        wake == MaterialQuadWake::ReplaceRow || wake == MaterialQuadWake::ReplaceAgain;
    const bool second = terminal || replace || wake == MaterialQuadWake::SecondRow;
    const bool growth = second || wake == MaterialQuadWake::FirstRow;
    std::optional<p::RationalView> exact_time;
    constexpr std::array<std::uint32_t, 1> one{1}, two{2}, four{4}, five{5}, fifteen{15};
    if (wake == MaterialQuadWake::BareParent) {
        context.time = 0.;
        context.current = core::GeometryGeneration{2};
        exact_time = p::RationalView{0, {}, one};
    } else if (second) {
        context.time = terminal ? 3.75 : 2.5;
        context.current = core::GeometryGeneration{generation};
        context.diagnostics.trial = core::TrialId{generation};
        exact_time = terminal ? p::RationalView{1, fifteen, four} : p::RationalView{1, five, two};
    } else if (growth) {
        exact_time = p::RationalView{1, five, four};
    }
    std::array ids{ae::PointId{101}, ae::PointId{102}, ae::PointId{103}, ae::PointId{104},
                   ae::PointId{105}, ae::PointId{106}, ae::PointId{107}, ae::PointId{108},
                   ae::PointId{109}, ae::PointId{110}, ae::PointId{111}, ae::PointId{112},
                   ae::PointId{113}, ae::PointId{114}, ae::PointId{115}, ae::PointId{116},
                   ae::PointId{117}, ae::PointId{118}, ae::PointId{119}, ae::PointId{120}};
    if (slide)
        std::copy(ids.begin() + 12, ids.end(), ids.begin() + 8);
    if (replace)
        std::copy_n(ids.begin() + (terminal ? 16 : 12), 4, ids.begin() + 8);
    const auto binding = test_geometry::binding();
    const std::array<ae::PointBinding, 20> bindings{
        binding, binding, binding, binding, binding, binding, binding, binding, binding, binding,
        binding, binding, binding, binding, binding, binding, binding, binding, binding, binding};
    const auto first = std::size_t{disjoint ? 6U : 1U};
    const auto last = std::size_t{disjoint ? 7U : 4U};
    const double y_end = disjoint ? 0. : -2.;
    const double old_x = third ? 7.5 : second && !replace ? 6.5 : 5.5;
    const double middle_x = third ? 6.5 : 5.5;
    const std::array<double, 60> xyz{
        3.75,   -4.,    4.9375,   3.75,  -3.,   5.,       3.75,     y_end,  5.0625, 4.5,
        -4.,    4.9375, 4.5,      -3.,   5.,    4.5,      y_end,    5.0625, 3.75,   -1.,
        5.,     4.5,    -1.,      5.,    old_x, -4.,      4.9375,   old_x,  -3.,    5.,
        old_x,  -1.,    5.,       old_x, 0.,    5.0625,   middle_x, -4.,    4.9375, middle_x,
        -3.,    5.,     middle_x, -1.,   5.,    middle_x, 0.,       5.0625, 5.5,    -4.,
        4.9375, 5.5,    -3.,      5.,    5.5,   -1.,      5.,       5.5,    0.,     5.0625};
    auto current = xyz;
    if (disjoint_translation)
        for (const auto i : {2U, 5U, 6U, 7U})
            current[3 * i + 2] += *disjoint_translation;
    if (growth && advection != MixedAdvection::Gust) {
        // U = 1 m/s, h = 5/4 s. The second prescribed release originates at x = 77/16.
        for (std::size_t i = 8; i < 12; ++i)
            current[3 * i] = second ? 7. : 5.75;
        if (second) {
            for (std::size_t i = 12; i < 16; ++i)
                current[3 * i] = i < 14 ? 5.75 : 6.0625;
            if (advection == MixedAdvection::Shifted)
                current[24] += .125;
        }
    } else if (second) {
        for (const auto i : {8U, 9U})
            current[3 * i + 2] += 1. / 8.;
        for (const auto i : {10U, 11U})
            current[3 * i + 2] += 3. / 8.;
        for (const auto i : {12U, 13U})
            current[3 * i + 2] += 1. / 32.;
        for (const auto i : {14U, 15U})
            current[3 * i + 2] += 1. / 2.;
    } else if (growth) {
        // These released particles are already distinct trial unknowns.
        // The PG and prescribed pose must leave their coordinates intact.
        current[3 * 8 + 2] += 1. / 16.;
        current[3 * 9 + 2] += 1. / 16.;
        current[3 * 10 + 2] += 5. / 16.;
        current[3 * 11 + 2] += 5. / 16.;
    }
    if (second && offset != 0.) {
        for (std::size_t i = 8; i < 16; ++i) {
            const auto index = static_cast<double>(i + 1);
            current[3 * i] += offset * index / 32.;
            current[3 * i + 1] -= offset * index / 64.;
            current[3 * i + 2] += offset / 8.;
        }
    }
    if (!shift.empty()) {
        REQUIRE(second);
        REQUIRE(shift.size() == 16);
        for (std::size_t i = 8; i < shift.size(); ++i) {
            for (std::size_t k = 0; k < 3; ++k) {
                auto& coordinate = current[3 * i + k];
                const Q moved = Q{coordinate} + mixed_wake_word(shift[i][k]);
                coordinate = moved.convert_to<double>();
                REQUIRE(abs(Q{coordinate} - moved) < Q{1} / 1000000000000);
            }
        }
    }
    constexpr auto band = ae::BandId{12};
    constexpr std::array faces{ae::PhysicalFaceId{17}, ae::PhysicalFaceId{8}};
    std::vector face_data{ae::FaceInput{faces[0], band}, ae::FaceInput{faces[1], band}};
    std::vector roles{ae::FaceRoleInput{faces[0], ae::AeroFaceRole::Bound},
                      ae::FaceRoleInput{faces[1], ae::AeroFaceRole::Bound}};
    const std::array<std::array<std::size_t, 2>, 10> links{{{0, 1},
                                                            {1, 4},
                                                            {4, 3},
                                                            {3, 0},
                                                            {0, 4},
                                                            {first, 2},
                                                            {2, 5},
                                                            {5, last},
                                                            {first, 5},
                                                            {last, first}}};
    std::vector<ae::EdgeInput> edges;
    std::vector<ae::EdgeBindingInput> edge_roles;
    const auto edge_count = disjoint ? links.size() : links.size() - 1;
    for (std::size_t i = 0; i < edge_count; ++i) {
        const ae::EdgeId id{i + 1};
        edges.emplace_back(id, std::array{ids[links[i][0]], ids[links[i][1]]});
        edge_roles.emplace_back(id, ae::CanonicalEdge{});
    }
    constexpr auto facet_left = ae::FacetId{200}, facet_right = ae::FacetId{202};
    std::vector quads{
        ae::QuadInput{faces[0],
                      {ids[0], ids[1], ids[4], ids[3]},
                      {edges[0].id, edges[1].id, edges[2].id, edges[3].id},
                      edges[4].id,
                      {facet_left, ae::FacetId{201}}},
        ae::QuadInput{faces[1],
                      {ids[first], ids[2], ids[5], ids[last]},
                      {edges[5].id, edges[6].id, edges[7].id, disjoint ? edges[9].id : edges[1].id},
                      edges[8].id,
                      {facet_right, ae::FacetId{203}}}};
    std::vector bands{band};
    const auto add_wake = [&](std::uint64_t face_id, std::uint64_t band_id, std::uint64_t facet_id,
                              ae::EdgeId leading, std::array<ae::PointId, 4> corners) {
        const ae::PhysicalFaceId face{face_id};
        const ae::BandId wake_band{band_id};
        face_data.emplace_back(face, wake_band);
        bands.push_back(wake_band);
        roles.push_back({face, ae::AeroFaceRole::Wake});
        const auto add_edge = [&](ae::PointId from, ae::PointId to) {
            const ae::EdgeId id{edges.size() + 1};
            edges.emplace_back(id, std::array{from, to});
            edge_roles.emplace_back(id, ae::CanonicalEdge{});
            return id;
        };
        const std::array outline{leading, add_edge(corners[1], corners[2]),
                                 add_edge(corners[2], corners[3]),
                                 add_edge(corners[3], corners[0])};
        const auto diagonal = add_edge(corners[0], corners[2]);
        quads.emplace_back(face, corners, outline, diagonal,
                           std::array{ae::FacetId{facet_id}, ae::FacetId{facet_id + 1}});
        return outline[2];
    };
    if (third) {
        const auto left = add_wake(71, 13, 300, ae::EdgeId{3}, {ids[3], ids[4], ids[17], ids[16]});
        const auto right = add_wake(72, 14, 302, ae::EdgeId{8}, {ids[7], ids[5], ids[19], ids[18]});
        const auto mid_left = add_wake(73, 15, 304, left, {ids[16], ids[17], ids[13], ids[12]});
        const auto mid_right = add_wake(74, 16, 306, right, {ids[18], ids[19], ids[15], ids[14]});
        add_wake(75, 17, 308, mid_left, {ids[12], ids[13], ids[9], ids[8]});
        add_wake(76, 18, 310, mid_right, {ids[14], ids[15], ids[11], ids[10]});
    } else if (second && !replace) {
        const auto left = add_wake(71, 13, 300, ae::EdgeId{3}, {ids[3], ids[4], ids[13], ids[12]});
        const auto right = add_wake(72, 14, 302, ae::EdgeId{8}, {ids[7], ids[5], ids[15], ids[14]});
        add_wake(73, 15, 304, left, {ids[12], ids[13], ids[9], ids[8]});
        add_wake(74, 16, 306, right, {ids[14], ids[15], ids[11], ids[10]});
    } else if (growth) {
        add_wake(71, 13, 300, ae::EdgeId{3}, {ids[3], ids[4], ids[9], ids[8]});
        add_wake(72, 14, 302, ae::EdgeId{8}, {ids[7], ids[5], ids[11], ids[10]});
    }
    const std::array trailing{ae::TrailingEdgeInput{ae::EdgeId{3}, {ids[3], ids[4]}},
                              ae::TrailingEdgeInput{ae::EdgeId{8}, {ids[7], ids[5]}}};
    const std::span<const ae::TrailingEdgeInput> releases =
        with_te ? std::span{trailing} : std::span<const ae::TrailingEdgeInput>{};
    const auto count = third                ? ids.size()
                       : second && !replace ? std::size_t{16}
                       : growth             ? std::size_t{12}
                       : disjoint           ? 8U
                                            : 6U;
    const ae::GeometryInput input{std::span{ids}.first(count),
                                  std::span{bindings}.first(count),
                                  ae::SinglePositions{std::span{xyz}.first(3 * count)},
                                  ae::SinglePositions{std::span{current}.first(3 * count)},
                                  edges,
                                  face_data,
                                  bands,
                                  {},
                                  quads,
                                  ae::SingleWord{.125},
                                  context,
                                  exact_time};
    auto geometry_work = test_geometry::workspace(plan);
    const auto owned = test_geometry::take(
        ae::prepare_owned_geometry(input, test_geometry::limits(), *geometry_work, plan));
    const ae::GlobalLimits bounds{steps, numerics::linear::EstimateAdmission{4096}};
    auto global = take(ae::GlobalWorkspace::create(plan, bounds.metadata));
    const auto check = [&](const ae::GlobalTopology& topology) {
        auto contact = ae::check_global_geometry(topology, owned, bounds, *global, plan);
        if (!contact)
            throw std::runtime_error("Case panel fixture contact failed");
        return action(input, topology, std::move(*contact), bounds, *geometry_work, *global);
    };
    if (reference_topology)
        return check(*reference_topology);
    const auto topology = ae::build_global_topology(
        owned, ae::GlobalTopologyInput{roles, edge_roles, releases}, bounds, *global, plan);
    if (!topology)
        throw std::runtime_error("Case panel fixture topology failed");
    return check(*topology);
}

uvlas::aero::detail::GlobalContactState
material_quad_contact(core::ResourcePlan& plan, std::optional<double> disjoint_translation = {},
                      const aero::detail::GlobalTopology* reference_topology = nullptr,
                      aero::detail::GeometryContext context = test_geometry::context()) {
    return with_material_quad(
        plan, disjoint_translation, reference_topology,
        [](const auto&, const auto&, auto contact, const auto&, auto&, auto&) { return contact; },
        MaterialQuadWake::None, MixedAdvection::Gust, 0., context);
}

enum class ExternalTestAttachment : std::uint8_t { Prescribed, Fixed };

struct MixedMaterialTest {
    ExternalTestAttachment attachment;
    double translation, velocity;
    std::span<const c::CaseMaterialSurfaceModel* const> foreign_models;
    const c::PgAeroTrial* stage{};
    const io::SiCase* other_case{};
};

constexpr double mixed_step = 0x1p-16;
struct MixedWakeNumerics;
struct MixedWakeContinuation {
    const c::WakeTransportClock& clock;
    const c::CaseMixedAeroWake& release;
    const c::PgAeroTrial& stage;
    const c::CaseMaterialSurfaceModel& routes;
    const c::PgAeroTrial* plus{};
    const c::PgAeroTrial* minus{};
    const c::PgAeroTrial* corrected{};
    std::function<c::PgAeroTrial(MixedCorrection, std::uint64_t, double, double)> update;
    std::function<c::PgAeroMotion(const c::PgAeroTrial&, double, double)> project;
    std::function<c::CaseMaterialSurfaceModel(const c::PgAeroTrial&)> bind_loads;
    std::function<c::PgWakeDirection(const c::PgAeroTrial&, double, double,
                                     std::span<const c::PgWakeIncrement>)>
        compose;
    std::function<void(const c::DiscreteKnownLoads&, const c::CaseMaterialSurfaceModel&,
                       const MixedWakeNumerics&)>
        balance;
    bool iterate;
    bool coupled;
    bool kinematic;
    bool displacement;
    std::function<void(const c::PgMixedHistory&, const MixedWakeNumerics&,
                       const c::FreeWakeTrialLimits&, const c::DiscreteNonpenetrationInput&)>
        dynamic;
};

enum class PressureCheck : std::uint8_t { None, Upper, Lower, Twice };
struct MixedWakeBirthProof {
    const c::WakeTransportClock& clock;
    const c::CaseMixedAeroWake& birth;
    const c::PgAeroTrial* initial{};
    const c::PgAeroTrial& current;
    const c::CaseMaterialSurfaceModel& current_routes;
    const MixedWakeContinuation* continuation{};
    MixedAdvection advection{MixedAdvection::Gust};
    bool accelerating_prescribed{};
    const c::CaseStructuralSupport& support;
    const c::CaseStructuralSupportSample* support_sample{};
    const c::CasePgChart* fixed{};
    std::function<void(const c::PgMixedHistory&, const MixedWakeNumerics&,
                       const c::FreeWakeTrialLimits&)>
        first_solve{};
    PressureCheck pressure{PressureCheck::None};
};

Q mixed_wake_word(const aero::detail::ScalarWords& words) {
    namespace ae = aero::detail;
    if (const auto* scalar = std::get_if<ae::SingleWord>(&words))
        return Q{scalar->value};
    const auto& pair = std::get<ae::DoubleWord>(words);
    return Q{pair.high} + Q{pair.low};
}

std::pair<Q, Q> mixed_wake_envelope(const aero::detail::ScaledEnclosure& value) {
    const Q unit{std::scalbn(1., value.exponent())};
    return {mixed_wake_word(value.center()) * unit, Q{value.radius()} * unit};
}

void verify_mixed_wake_trapezoid(const c::FreeWakeTrial& trial,
                                 const c::DiscreteNonpenetrationInput& parent,
                                 const c::DiscreteNonpenetrationInput& current,
                                 std::span<const c::WakeMaterialPoint> released) {
    namespace ae = aero::detail;
    if (!trial.trapezoid) {
        FAIL("New material must use trapezoidal transport");
        return;
    }
    if (parent.wake.empty())
        CHECK_FALSE(trial.bdf2);
    const auto& time_step = *trial.trapezoid;
    const auto& parent_velocity = take(time_step.parent_free_velocity()).get();
    const auto& current_velocity = take(time_step.free_velocity()).get();
    const auto parent_geometry = parent.contact.geometry();
    const auto current_geometry = current.contact.geometry();
    if (!parent_geometry || !current_geometry)
        FAIL("Both solved endpoints retain the geometry used for transport");
    const auto& before = parent_geometry->get();
    const auto& after = current_geometry->get();
    const auto parent_source = take(parent_velocity.source());
    const auto current_source = take(current_velocity.source());
    CHECK(parent_source.geometry == before.context());
    CHECK(parent_source.stamp == parent.trial_stamp);
    CHECK(parent_source.parent == parent.history.parent);
    CHECK(current_source.geometry == after.context());
    CHECK(current_source.stamp == current.trial_stamp);
    CHECK(current_source.parent == current.history.parent);
    REQUIRE(time_step.size() == released.size());
    REQUIRE(parent_velocity.size() == released.size());
    REQUIRE(current_velocity.size() == released.size());
    for (std::size_t i = 0; i < released.size(); ++i) {
        CAPTURE(i);
        const auto row = take(time_step.row(i));
        const auto previous_speed = take(parent_velocity.row(i));
        const auto trial_speed = take(current_velocity.row(i));
        const auto origin = released[i].release.point;
        const auto particle = released[i].point;
        CHECK(row.release == released[i].release);
        CHECK_FALSE(row.prescribed_position);
        CHECK(previous_speed.particle == origin);
        CHECK(previous_speed.owner == origin);
        CHECK(previous_speed.source_facets == 2 * test_geometry::take(before.counts()).quads);
        if (parent.wake.empty())
            CHECK_FALSE(previous_speed.includes_wake_quadrature);
        CHECK(trial_speed.particle == particle);
        CHECK(trial_speed.owner == particle);
        CHECK(trial_speed.source_facets == 2 * test_geometry::take(after.counts()).quads);
        const auto origin_xyz =
            test_geometry::take(before.point_words(origin, ae::Configuration::Current));
        const auto particle_xyz =
            test_geometry::take(after.point_words(particle, ae::Configuration::Current));
        for (std::size_t axis = 0; axis < origin_xyz.size(); ++axis) {
            CAPTURE(axis);
            const auto [before_center, before_error] =
                mixed_wake_envelope(previous_speed.velocity[axis]);
            const auto [after_center, after_error] =
                mixed_wake_envelope(trial_speed.velocity[axis]);
            const auto [center, error] = mixed_wake_envelope(row.residual[axis]);
            const Q independent =
                (mixed_wake_word(particle_xyz[axis]) - mixed_wake_word(origin_xyz[axis])) * 4 / 5 -
                (before_center + after_center) / 2;
            const Q radius = error + (before_error + after_error) / 2;
            CHECK(radius < Q{1} / 1000000000);
            CHECK(abs(center - independent) <= radius);
        }
    }
}

void verify_mixed_wake_bdf2(const c::FreeWakeTrial& trial,
                            const c::DiscreteNonpenetrationInput& initial,
                            const c::DiscreteNonpenetrationInput& previous,
                            const c::DiscreteNonpenetrationInput& current,
                            std::span<const c::WakeMaterialPoint> retained,
                            std::span<const c::WakeMaterialPoint> origins = {}) {
    namespace ae = aero::detail;
    if (!trial.bdf2) {
        FAIL("Existing material needs the same-interval BDF2 stencil");
        return;
    }
    const auto initial_geometry = initial.contact.geometry();
    const auto previous_geometry = previous.contact.geometry();
    const auto current_geometry = current.contact.geometry();
    if (!initial_geometry || !previous_geometry || !current_geometry)
        FAIL("The BDF2 stencil must retain actual geometry at each clock node");
    const auto& bdf2 = *trial.bdf2;
    const auto& velocity = take(bdf2.free_velocity()).get();
    CHECK(take(velocity.source()).geometry == current_geometry->get().context());
    CHECK(take(velocity.source()).stamp == current.trial_stamp);
    REQUIRE(bdf2.size() == retained.size());
    REQUIRE((origins.empty() || origins.size() == retained.size()));
    REQUIRE(velocity.size() == retained.size());
    const auto point = [](const auto& geometry, ae::PointId id) {
        return test_geometry::take(geometry.get().point_words(id, ae::Configuration::Current));
    };
    for (std::size_t i = 0; i < retained.size(); ++i) {
        CAPTURE(i);
        const auto row = take(bdf2.row(i));
        const auto speed = take(velocity.row(i));
        CHECK(row.release == retained[i].release);
        CHECK(speed.owner == retained[i].point);
        const auto x0 = point(*initial_geometry,
                              origins.empty() ? retained[i].release.point : origins[i].point);
        const auto x1 = point(*previous_geometry, retained[i].point);
        const auto x2 = point(*current_geometry, retained[i].point);
        for (std::size_t axis = 0; axis < x2.size(); ++axis) {
            CAPTURE(axis);
            const auto [speed_center, speed_error] = mixed_wake_envelope(speed.velocity[axis]);
            const auto [center, error] = mixed_wake_envelope(row.residual[axis]);
            const Q independent = (3 * mixed_wake_word(x2[axis]) - 4 * mixed_wake_word(x1[axis]) +
                                   mixed_wake_word(x0[axis])) *
                                      2 / 5 -
                                  speed_center;
            CHECK(error + speed_error < Q{1} / 1000000000);
            CHECK(abs(center - independent) <= error + speed_error);
        }
    }
}

// The physical residual is evaluated separately through a fresh coupled action.
class WakeAlgebraicOnly final : public numerics::linear::ConsumerEvaluator<double> {
public:
    [[nodiscard]] numerics::SupportedPrecision supported_precision() const noexcept override {
        return numerics::SupportedPrecision::Binary64AndTwoWord;
    }
    [[nodiscard]] core::Result<core::ErrorCertificate>
    assess(const numerics::PrecisionBuffer<double>&, const numerics::PrecisionBuffer<double>&,
           const numerics::linear::Context&, const numerics::linear::ConsumerCheck& check,
           core::CertificateContext expected) const override {
        FAIL_CHECK("No additional algebraic consumers requested");
        return core::ErrorCertificate::unevaluated(expected, check.budget);
    }
};

// Small explicit Schur reference only. One unknown for each material coordinate.
constexpr std::size_t wake_order = 24;
auto retained_solution(const numerics::linear::Solution<double>& solution, std::size_t order) {
    namespace ae = aero::detail;
    std::vector<ae::ScalarWords> result;
    result.reserve(order);
    const auto& storage = solution.values().storage();
    if (const auto* one = std::get_if<numerics::Binary64<double>>(&storage)) {
        for (std::size_t i = 0; i < order; ++i)
            result.emplace_back(ae::SingleWord{one->values.values()[i]});
    } else {
        const auto& stored = std::get<numerics::TwoWord<double>>(storage);
        for (std::size_t i = 0; i < order; ++i)
            result.emplace_back(ae::DoubleWord{stored.hi.values()[i], stored.lo.values()[i]});
    }
    return result;
}

auto wake_linear_context(const aero::detail::GeometryContext& geometry) {
    return numerics::linear::Context{
        {geometry.fingerprint, geometry.model, geometry.current, core::ChartGeneration{1},
         core::SparsityGeneration{2}, core::NumericalGeneration{81}, core::ScaleGeneration{82},
         geometry.precision, core::Precision::Binary64, core::WakePolicyGeneration{5},
         core::TimeIntervalGeneration{6}, core::BackendGeneration{7}},
        geometry.diagnostics.trial.value_or(core::TrialId{0}),
        core::ScopeId{83},
        core::ScopeId{84},
        geometry.time};
}
auto solve_wake_schur(std::span<const double> jacobian, std::span<const double> rhs,
                      const aero::detail::GeometryContext& geometry, core::ResourcePlan& plan) {
    namespace ls = numerics::linear;
    namespace ae = aero::detail;
    constexpr core::Index n = wake_order;
    const auto context = wake_linear_context(geometry);
    std::array<double, wake_order> scale{};
    scale.fill(1.);
    std::array<ls::UnitDimensions, wake_order> position{}, velocity{};
    position.fill({1, 0, 0, 0, 0, 0, 0});
    velocity.fill({1, 0, -1, 0, 0, 0, 0});
    const ls::Scales scales{scale, scale, position, velocity, context};
    const ls::Limits limits{n, 1, 0, 5, ls::EstimateAdmission{1U << 20U}};
    const ls::Accuracy accuracy{ls::Norm::Infinity,     1e-24, 0., 1e-22, core::ObservationId{85},
                                core::ObservationId{86}};
    constexpr auto operation = core::Operation::SolveLinear;
    const auto matrix = take(numerics::DenseReal::copy({n, n, n}, jacobian, plan, operation));
    auto source = take(numerics::DenseReal::copy({n, 1, n}, rhs, plan, operation));
    const auto right = take(numerics::PrecisionBuffer<double>::binary64(
        std::move(source), core::NumericalGeneration{87}));
    const ls::DenseOperator op{matrix, context};
    auto prepared = take(ls::DensePrepared::prepare(op, scales, limits, plan));
    const WakeAlgebraicOnly algebraic;
    const ls::Precision<double> precision{
        ls::RetainedPrecision{core::NumericalGeneration{88}}, {}, algebraic};
    const auto solved = take(ls::solve_linear(op, ls::Rhs{right, context, core::RhsGeneration{89}},
                                              scales, precision, accuracy, limits, prepared, plan));
    const auto reference = retained_solution(solved, wake_order);
    // Material order alternates retained BDF2 and newly detached trapezoid points.
    std::array<double, wake_order / 3> factors{};
    for (std::size_t i = 0; i < factors.size(); ++i)
        factors[i] = i % 2 == 0 ? 5. / 6. : 5. / 4.;
    auto key = context.cache;
    key.matrix = core::NumericalGeneration{91};
    const ls::FixedPreconditionerIdentity identity{context, key};
    auto projected = std::vector<double>(jacobian.begin(), jacobian.end());
    const auto system = take(c::WakeSchurSystem::prepare(projected, factors, identity, plan));
    std::ranges::fill(projected, 0.);
    factors.fill(0.);
    check_failure(c::WakeSchurSystem::prepare(jacobian, factors, identity, plan),
                  core::FailureCode::InvalidInput);
    std::array<double, wake_order> x{}, hi{}, lo{}, errors{}, lower{}, preconditioned{};
    for (std::size_t j = 0; j < wake_order; ++j)
        x[j] = (static_cast<double>(j) + 1.) / 32.;
    const auto held = plan.allocated_bytes();
    REQUIRE(system.apply_word(x, hi, lo, errors));
    REQUIRE(system.absolute_action_lower(x, lower));
    REQUIRE(system.apply(x, preconditioned));
    CHECK(plan.allocated_bytes() == held);
    for (std::size_t i = 0; i < wake_order; ++i) {
        Q action = 0, denominator = 0;
        for (std::size_t j = 0; j < wake_order; ++j) {
            const Q term = Q{jacobian[j * wake_order + i]} * Q{x[j]};
            action += term;
            denominator += abs(term);
        }
        CHECK(abs(action - Q{hi[i]} - Q{lo[i]}) <= Q{errors[i]});
        CHECK(lower[i] > 0.);
        CHECK(Q{lower[i]} <= denominator);
        const Q inverse = (i / 3) % 2 == 0 ? Q{5} / 6 : Q{5} / 4;
        CHECK(abs(Q{preconditioned[i]} - inverse * Q{x[i]}) < Q{1e-15});
    }
    x[0] = -1.;
    check_failure(system.absolute_action_lower(x, lower), core::FailureCode::InvalidInput);
    check_failure(system.apply_word({}, hi, lo, errors), core::FailureCode::InvalidInput);
    check_failure(system.apply(x, {}), core::FailureCode::InvalidInput);
    x[0] = std::numeric_limits<double>::infinity();
    check_failure(system.apply(x, preconditioned), core::FailureCode::Nonfinite);
    const ls::GmresLimits gmres{n, 1, ls::EstimateAdmission{1U << 20U}};
    auto workspace = ls::GmresPrepared::prepare(system, system, scales, gmres, plan);
    REQUIRE(workspace);
    const ls::Precision<double> retain{
        ls::RetainedPrecision{core::NumericalGeneration{92}}, {}, algebraic};
    const auto run = [&](const ls::GmresLimits& budget) {
        return ls::solve_linear(system, system, ls::Rhs{right, context, core::RhsGeneration{89}},
                                scales, retain, accuracy, budget, *workspace, plan);
    };
    auto insufficient = gmres;
    insufficient.maximum_operator_actions = 1;
    const auto rejected = run(insufficient);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().diagnostics().stop == ls::GmresStopReason::OperatorLimit);
    const auto iterative = run(gmres);
    if (!iterative) {
        FAIL("GMRES failure " << static_cast<int>(iterative.error().diagnostics().stop)
                              << " actions " << iterative.error().diagnostics().operator_actions);
    }
    const auto counts = iterative->diagnostics();
    CHECK(counts.stop == ls::GmresStopReason::Qualified);
    CHECK(counts.operator_actions <= 512);
    CHECK(counts.operator_actions == counts.forward_actions + counts.absolute_actions);
    CHECK(counts.absolute_actions > 0);
    CHECK(counts.preconditioner_actions > 0);
    CHECK(counts.total_action_callbacks == counts.operator_actions + counts.preconditioner_actions);
    const auto answer = retained_solution(iterative->solution(), wake_order);
    for (std::size_t i = 0; i < wake_order; ++i)
        CHECK(abs(mixed_wake_word(answer[i]) - mixed_wake_word(reference[i])) < Q{1e-22});
    return answer;
}

auto solve_joint_wake(const c::WakePositionAction& system, const c::FreeWakeTrial& trial,
                      core::ResourcePlan& plan, std::optional<double> velocity_error,
                      const c::FreeWakeTrial* imposed) {
    namespace ls = numerics::linear;
    const auto n = wake_order + 2 + (velocity_error ? 1U : 0U);
    const auto order = static_cast<core::Index>(n);
    REQUIRE(system.order() == order);
    const auto context = system.context();
    std::vector<double> scale(n, 1.), rhs(n);
    if (velocity_error)
        rhs.back() = -*velocity_error;
    for (std::size_t j = 0; j < wake_order; ++j) {
        const auto row = take(trial.material_row(j / 3));
        const auto [value, radius] = mixed_wake_envelope(
            imposed ? take(imposed->material_correction(j / 3, 10000)).defect[j % 3]
                    : row.residual[j % 3]);
        rhs[j + 2] = -value.convert_to<double>();
        REQUIRE(abs(value + Q{rhs[j + 2]}) + radius < Q{1} / 1000000000000);
    }
    std::vector<ls::UnitDimensions> variable(n), velocity(n);
    std::ranges::fill(variable, ls::UnitDimensions{1, 0, 0, 0, 0, 0, 0});
    variable[0] = variable[1] = {2, 0, -1, 0, 0, 0, 0};
    std::ranges::fill(velocity, ls::UnitDimensions{1, 0, -1, 0, 0, 0, 0});
    if (velocity_error)
        variable.back() = velocity.back();
    const ls::Scales scales{scale, scale, variable, velocity, context};
    constexpr auto operation = core::Operation::SolveLinear;
    const auto pack = [&](const auto& values) {
        auto source = take(numerics::DenseReal::copy({order, 1, order}, values, plan, operation));
        return take(numerics::PrecisionBuffer<double>::binary64(std::move(source),
                                                                core::NumericalGeneration{87}));
    };
    const auto right = pack(rhs);
    const WakeAlgebraicOnly algebraic;
    const ls::Precision<double> precision{
        ls::RetainedPrecision{core::NumericalGeneration{92}}, {}, algebraic};
    const ls::Accuracy accuracy{ls::Norm::Infinity,     1e-24, 0., 1e-22, core::ObservationId{85},
                                core::ObservationId{86}};
    const ls::GmresLimits gmres{order, 1, ls::EstimateAdmission{1U << 20U}};
    auto workspace = ls::GmresPrepared::prepare(system, system, scales, gmres, plan);
    REQUIRE(workspace);
    const auto iterative =
        ls::solve_linear(system, system, ls::Rhs{right, context, core::RhsGeneration{89}}, scales,
                         precision, accuracy, gmres, *workspace, plan);
    if (!iterative) {
        FAIL("joint solve stop " << static_cast<int>(iterative.error().diagnostics().stop)
                                 << " actions "
                                 << iterative.error().diagnostics().operator_actions);
    }
    CHECK(iterative->diagnostics().stop == ls::GmresStopReason::Qualified);
    const auto counts = iterative->diagnostics();
    CHECK(counts.operator_actions == counts.forward_actions + counts.absolute_actions);
    CHECK(counts.absolute_actions > 0);
    CHECK(counts.preconditioner_actions > 0);
    const auto answer = retained_solution(iterative->solution(), n);
    // Only the independent LU comparison probes unit vectors. Retain both words
    // and radii for a separate rational residual check.
    std::vector<double> matrix_values(n * n);
    std::vector<Q> centers(n * n), widths(n * n);
    std::vector<double> x(n), hi(n), lo(n), errors(n), lower(n);
    const auto held = plan.allocated_bytes();
    for (std::size_t j = 0; j < n; ++j) {
        x[j] = 1.;
        REQUIRE(system.apply_word(x, hi, lo, errors));
        x[j] = 0.;
        for (std::size_t i = 0; i < n; ++i) {
            const auto index = j * n + i;
            matrix_values[index] = hi[i];
            centers[index] = Q{hi[i]} + Q{lo[i]};
            widths[index] = Q{errors[i]};
            REQUIRE(abs(Q{lo[i]}) + widths[index] < Q{1} / 1000000000000);
        }
    }
    for (std::size_t j = 0; j < n; ++j)
        x[j] = (static_cast<double>(j) + 1.) / 32.;
    REQUIRE(system.apply_word(x, hi, lo, errors));
    REQUIRE(system.absolute_action_lower(x, lower));
    std::vector<double> preconditioned(n);
    REQUIRE(system.apply(x, preconditioned));
    CHECK(plan.allocated_bytes() == held);
    for (std::size_t i = 0; i < n; ++i) {
        Q action = 0, denominator = 0, radius = 0;
        for (std::size_t j = 0; j < n; ++j) {
            const Q term = centers[j * n + i] * Q{x[j]};
            action += term;
            denominator += abs(term);
            radius += widths[j * n + i] * Q{x[j]};
        }
        CHECK(abs(action - Q{hi[i]} - Q{lo[i]}) <= radius + Q{errors[i]});
        CHECK(lower[i] >= 0.);
        CHECK(Q{lower[i]} <= denominator + radius);
        const Q factor = i < 2 || i >= wake_order + 2 ? Q{1}
                         : ((i - 2) / 3) % 2 == 0     ? Q{5} / 6
                                                      : Q{5} / 4;
        CHECK(abs(Q{preconditioned[i]} - factor * Q{x[i]}) < Q{1e-15});
    }
    check_failure(system.apply_word({}, hi, lo, errors), core::FailureCode::InvalidInput);
    check_failure(system.apply(x, {}), core::FailureCode::InvalidInput);
    x[2] = -1.;
    check_failure(system.absolute_action_lower(x, lower), core::FailureCode::InvalidInput);
    x[2] = std::numeric_limits<double>::infinity();
    check_failure(system.apply_word(x, hi, lo, errors), core::FailureCode::Nonfinite);
    check_failure(system.apply(x, preconditioned), core::FailureCode::Nonfinite);
    const auto matrix =
        take(numerics::DenseReal::copy({order, order, order}, matrix_values, plan, operation));
    const ls::DenseOperator op{matrix, context};
    const ls::Limits limits{order, 1, 0, 5, ls::EstimateAdmission{1U << 20U}};
    auto prepared = take(ls::DensePrepared::prepare(op, scales, limits, plan));
    const auto lu = [&](const auto& b, core::RhsGeneration generation) {
        const auto result = take(ls::solve_linear(op, ls::Rhs{b, context, generation}, scales,
                                                  precision, accuracy, limits, prepared, plan));
        return retained_solution(result, n);
    };
    const auto first = lu(right, core::RhsGeneration{89});
    // Correct the binary64 matrix rounding once with the two-word residual.
    std::vector<double> remainder(n);
    for (std::size_t i = 0; i < n; ++i) {
        Q residual = Q{rhs[i]};
        for (std::size_t j = 0; j < n; ++j)
            residual -= centers[j * n + i] * mixed_wake_word(first[j]);
        remainder[i] = residual.convert_to<double>();
    }
    const auto second = lu(pack(remainder), core::RhsGeneration{90});
    const auto reference = [&](std::size_t i) -> Q {
        return mixed_wake_word(first[i]) + mixed_wake_word(second[i]);
    };
    for (std::size_t i = 0; i < n; ++i) {
        CAPTURE(i);
        CHECK(abs(mixed_wake_word(answer[i]) - reference(i)) < Q{1e-22});
        for (const bool direct : {false, true}) {
            Q residual = Q{rhs[i]}, radius = 0;
            for (std::size_t j = 0; j < n; ++j) {
                const Q component = direct ? reference(j) : mixed_wake_word(answer[j]);
                residual -= centers[j * n + i] * component;
                radius += widths[j * n + i] * abs(component);
            }
            CHECK(abs(residual) + radius <= Q{1e-24});
        }
    }
    if (velocity_error) {
        CHECK(abs(mixed_wake_word(answer.back()) + Q{*velocity_error}) < Q{1e-22});
        CHECK(abs(centers[(n - 1) * n]) < Q{1e-22});
        CHECK(abs(centers[(n - 1) * n + 1]) > Q{1} / 2);
    }
    return answer;
}
struct MixedWakeNumerics {
    const c::DiscreteKnownFlowInput& parent_flow;
    const c::DiscreteVectorLoadInput& load;
    const c::DiscreteNonpenetrationLimits& action;
    const c::DiscreteCirculationRequest& request;
    aero::detail::SharedP1Workspace& shared;
    aero::detail::LocalPacketWorkspace& local;
    aero::detail::P1Workspace& kernel;
    const PgPreparedPatch& patch;
    const PgReferenceLimits& preparation;
    const PgPreparedReferenceProjection& projection;
    const PgVolumePositionLimits& apply;
};

struct OriginalWakeWork {
    using Axes = std::array<std::pair<Q, Q>, 3>;
    std::vector<c::DiscreteOriginalLoadContribution> loads;
    std::vector<Axes> work;
};

OriginalWakeWork original_wake_work(const c::DiscreteKnownLoads& loads,
                                    const c::CaseMaterialSurfaceModel& routes,
                                    const MixedWakeNumerics& resources, bool differential,
                                    core::ResourcePlan& plan) {
    namespace ae = aero::detail;
    OriginalWakeWork result;
    REQUIRE(loads.original_count() == 24);
    result.loads.reserve(loads.original_count());
    if (differential)
        result.work.resize(loads.original_count());
    std::size_t structural = 0;
    for (std::size_t i = 0; i < loads.original_count(); ++i) {
        const auto item = take(differential ? loads.original_direction(i) : loads.original(i));
        result.loads.push_back(item);
        if (!differential)
            continue;
        auto force = routes.pullback_direction(loads, i, resources.patch, resources.projection,
                                               resources.preparation, resources.apply, plan);
        if (item.face == ae::PhysicalFaceId{8}) {
            check_failure(force, core::FailureCode::Unsupported);
            continue;
        }
        REQUIRE(item.face == ae::PhysicalFaceId{17});
        REQUIRE(force);
        REQUIRE(force->surface.surface_id == 1);
        REQUIRE(force->force.size() == resources.patch.translation().size());
        ++structural;
        for (std::size_t j = 0; j < force->force.size(); ++j) {
            const auto& coefficient = force->force.values()[j];
            if (!coefficient)
                FAIL("Missing structural load coefficient");
            const Q multiplier = q(resources.patch.reference_coordinates()[j][0]) -
                                 3 * q(resources.patch.translation()[j]);
            for (std::size_t k = 0; k < 3; ++k) {
                const auto [value, radius] = mixed_wake_envelope((*coefficient)[k]);
                auto& pair = result.work[i][k];
                pair.first += multiplier * value;
                pair.second += abs(multiplier) * radius;
            }
        }
    }
    if (differential)
        REQUIRE(structural == 12);
    return result;
}

void verify_original_wake_work(const OriginalWakeWork& up, const OriginalWakeWork& down,
                               const OriginalWakeWork& tangent, double step) {
    namespace ae = aero::detail;
    const Q tolerance = Q{1} / 1000000000;
    REQUIRE(up.loads.size() == tangent.loads.size());
    REQUIRE(down.loads.size() == tangent.loads.size());
    REQUIRE(tangent.work.size() == tangent.loads.size());
    std::array<Q, 3> difference{}, uncertainty{};
    bool edge_active = false, area_active = false;
    for (std::size_t i = 0; i < tangent.loads.size(); ++i) {
        CAPTURE(i);
        const auto& item = tangent.loads[i];
        for (const auto* endpoint : {&up.loads[i], &down.loads[i]}) {
            REQUIRE(item.face == endpoint->face);
            REQUIRE(item.facet == endpoint->facet);
            REQUIRE(item.local_vertex == endpoint->local_vertex);
            REQUIRE(item.canonical == endpoint->canonical);
            REQUIRE(item.edge == endpoint->edge);
        }
        for (std::size_t k = 0; k < 3; ++k) {
            const auto [a, da] = mixed_wake_envelope(up.loads[i].force[k]);
            const auto [b, db] = mixed_wake_envelope(down.loads[i].force[k]);
            const auto [value, radius] = mixed_wake_envelope(item.force[k]);
            const Q reference = (a - b) / (2 * Q{step});
            const Q bound = (da + db) / (2 * Q{step});
            const Q force_error = abs(value - reference) + radius + bound;
            CHECK(force_error < tolerance);
            if (item.face != ae::PhysicalFaceId{17})
                continue;
            const bool leading =
                item.canonical == ae::PointId{101} || item.canonical == ae::PointId{102};
            const Q displacement = leading ? Q{3} / 4 : Q{3} / 2;
            const auto& [work, width] = tangent.work[i][k];
            const Q residual = work - displacement * reference;
            const Q error = width + displacement * bound;
            const Q contribution_error = abs(residual) + error;
            CHECK(contribution_error < 2 * tolerance);
            difference[k] += residual;
            uncertainty[k] += error;
            if (abs(reference) > bound + tolerance) {
                if (item.edge)
                    edge_active = true;
                else
                    area_active = true;
            }
        }
    }
    CHECK(edge_active);
    CHECK(area_active);
    for (std::size_t k = 0; k < 3; ++k) {
        const Q total_error = abs(difference[k]) + uncertainty[k];
        CHECK(total_error < 2 * tolerance);
    }
}

class J1AlgebraicOnly final : public numerics::linear::ConsumerEvaluator<double> {
public:
    [[nodiscard]] numerics::SupportedPrecision supported_precision() const noexcept override {
        return numerics::SupportedPrecision::Binary64AndTwoWord;
    }
    [[nodiscard]] core::Result<core::ErrorCertificate>
    assess(const numerics::PrecisionBuffer<double>&, const numerics::PrecisionBuffer<double>&,
           const numerics::linear::Context&, const numerics::linear::ConsumerCheck& check,
           core::CertificateContext context) const override {
        return core::ErrorCertificate::unevaluated(context, check.budget);
    }
};

c::CasePgBareJ1State verify_flat_j1_solution(c::CasePgBareJ1System&& model,
                                             const c::CasePgBareJ1Aero& inputs,
                                             const c::DiscreteCirculationRequest& aero,
                                             core::ResourcePlan& plan) {
    namespace ls = numerics::linear;
    const auto layout = take(model.rows()).layout;
    const auto a = layout.acceleration;
    const auto g = layout.circulation;
    const auto original_constraints = layout.constraint;
    const auto order = a + g + original_constraints;
    const std::vector<double> unit(order, 1.);
    constexpr ls::UnitDimensions acceleration{1, 0, -2, 0, 0, 0, 0};
    constexpr ls::UnitDimensions circulation_rate{2, 0, -2, 0, 0, 0, 0};
    constexpr ls::UnitDimensions force{1, 1, -2, 0, 0, 0, 0};
    std::vector<ls::UnitDimensions> unknown(order, force), residual(order, acceleration);
    std::fill_n(unknown.begin(), a, acceleration);
    std::fill_n(unknown.begin() + static_cast<std::ptrdiff_t>(a), g, circulation_rate);
    std::fill_n(residual.begin(), a, force);
    const ls::Scales scales{unit, unit, unknown, residual, model.circulation_context()};
    const ls::Limits limits{static_cast<core::Index>(order), 1, 0, 4,
                            ls::EstimateAdmission{1U << 28U}};
    const J1AlgebraicOnly evaluator;
    const ls::Precision<double> precision{
        ls::RetainedPrecision{aero.retained_generation}, {}, evaluator};
    const ls::Accuracy algebraic{
        ls::Norm::Infinity, 1e-12, 1e-12, 1e-10, core::ObservationId{91}, core::ObservationId{92}};
    constexpr c::J1InitialAccuracy physical{1e-8, 1e-7, 1e-7, 0.};
    const auto accept = [&](const ls::Scales& source, std::uint64_t maximum_work) {
        return c::solve_case_pg_bare_j1(
            std::move(model),
            {source, precision, algebraic, limits, physical, aero.rhs_generation, maximum_work},
            plan);
    };
    auto foreign_scales = scales;
    foreign_scales.context.trial = core::TrialId{9001};
    check_failure(accept(foreign_scales, 50'000'000), core::FailureCode::StaleGeneration);
    auto foreign_interval = scales;
    foreign_interval.context.cache.interval = core::TimeIntervalGeneration{9001};
    check_failure(accept(foreign_interval, 50'000'000), core::FailureCode::StaleGeneration);
    auto foreign_wake = scales;
    foreign_wake.context.cache.wake = core::WakePolicyGeneration{9001};
    check_failure(accept(foreign_wake, 50'000'000), core::FailureCode::StaleGeneration);
    check_failure(accept(scales, 0), core::FailureCode::ResourceExceeded);
    CHECK(model.position().high.size() == a);
    CHECK(model.circulation().size() == g);
    auto accepted = take(accept(scales, 50'000'000));
    const auto& initial = accepted.initial();
    const auto& solved = accepted.derivatives();
    const auto rows = take(initial.rows());
    const auto initial_trial = take(inputs.trial.startup_state());
    const auto same_words = [](const auto& lhs, const auto& rhs) {
        return lhs.representation == rhs.representation && std::ranges::equal(lhs.high, rhs.high) &&
               std::ranges::equal(lhs.low, rhs.low);
    };
    CHECK(same_words(initial.position(), initial_trial.position));
    CHECK(same_words(initial.velocity(), initial_trial.velocity));
    const auto origin = take(inputs.loads.source());
    CHECK(initial.start_id() == inputs.boundary.history.parent);
    CHECK(initial.origin().stamp == origin.stamp);
    CHECK(initial.origin().geometry == origin.geometry);
    const auto& circulation = take(inputs.loads.circulation()).get();
    const auto& gamma = take(circulation.solution()).get().values().storage();
    const auto* held = std::get_if<numerics::TwoWord<double>>(&gamma);
    if (!held)
        FAIL("The supplied circulation contains two retained words");
    REQUIRE(initial.circulation().size() == g);
    for (std::size_t i = 0; i < g; ++i) {
        const auto& row = initial.circulation()[i];
        CHECK(row.face == take(circulation.row(i)).face);
        const auto* pair = std::get_if<aero::detail::DoubleWord>(&row.words);
        if (!pair)
            FAIL("The accepted circulation must keep both supplied words");
        CHECK(pair->high == held->hi.values()[i]);
        CHECK(pair->low == held->lo.values()[i]);
    }
    REQUIRE(solved.original_residual.size() == order);
    const auto solution_word = [&](std::size_t i) -> Q {
        const auto& words = solved.solved.values().storage();
        if (const auto* pair = std::get_if<numerics::TwoWord<double>>(&words))
            return Q{pair->hi.values()[i]} + Q{pair->lo.values()[i]};
        return Q{std::get<numerics::Binary64<double>>(words).values.values()[i]};
    };
    if (!rows.cartesian_constraints || !rows.independent_constraints)
        FAIL("The original shell constraints and independent order must be available");
    REQUIRE(rows.cartesian_mass);
    const auto& support = *rows.cartesian_constraints;
    const auto acceleration_rows = support.offsets.size() - 1;
    REQUIRE(3 * acceleration_rows == original_constraints);
    REQUIRE(g == 2);
    REQUIRE(solved.original_multipliers.size() == original_constraints);
    std::vector<Q> unknown_value;
    unknown_value.reserve(a + g);
    for (std::size_t i = 0; i < a + g; ++i)
        unknown_value.push_back(solution_word(i));

    // The homogeneous fixture has density 2 kg/m³ and reference length 2 m.
    // Its conditioned mass is exactly 16 I. No projected mass is needed here.
    std::vector<Q> replay(order), uncertainty(order);
    const auto apply = [&](std::size_t i, const c::J1Enclosures& values, std::size_t entry,
                           const Q& factor) {
        const auto* coefficient = values.value(entry);
        if (coefficient == nullptr)
            FAIL("A full Case block cannot omit an original coefficient");
        const auto [center, radius] = mixed_wake_envelope(*coefficient);
        replay[i] += center * factor;
        uncertainty[i] += radius * abs(factor);
    };
    for (std::size_t i = 0; i < a; ++i) {
        replay[i] = 16 * unknown_value[i];
        apply(i, rows.force, i, Q{-1});
        for (std::size_t k = 0; k < g; ++k)
            apply(i, rows.noncirculatory_load, i * g + k, -unknown_value[a + k]);
    }
    for (std::size_t k = 0; k < g; ++k) {
        apply(a + k, rows.known_derivative, k, Q{1});
        for (std::size_t i = 0; i < a; ++i)
            apply(a + k, rows.velocity_derivative, k * a + i, unknown_value[i]);
        for (std::size_t j = 0; j < g; ++j)
            apply(a + k, rows.circulation_derivative, k * g + j, unknown_value[a + j]);
    }
    for (std::size_t row = 0; row < acceleration_rows; ++row) {
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto original = 3 * row + axis;
            const auto words = solved.original_multipliers.values()[original];
            const Q lambda = Q{words[0]} + Q{words[1]};
            const auto residual_row = a + g + original;
            apply(residual_row, rows.acceleration_rhs, original, Q{-1});
            for (std::size_t k = support.offsets[row]; k < support.offsets[row + 1]; ++k) {
                const auto column = 3 * support.columns[k] + axis;
                apply(column, support.coefficients, k, lambda);
                apply(residual_row, support.coefficients, k, unknown_value[column]);
            }
        }
    }
    std::array<Q, 3> maximum{};
    for (std::size_t i = 0; i < order; ++i) {
        CAPTURE(i);
        const auto& enclosure = solved.original_residual.values()[i];
        if (!enclosure)
            FAIL("Every original J1 residual must be enclosed");
        const auto [center, radius] = mixed_wake_envelope(*enclosure);
        CHECK(abs(replay[i] - center) + uncertainty[i] <= radius);
        const Q upper = abs(center) + radius;
        CHECK(upper <= Q{1, 10'000'000});
        auto& record = maximum[i < a ? 0U : (i < a + g ? 1U : 2U)];
        record = std::max(record, upper);
    }
    // Without the nascent strip, the original nonpenetration rows cannot balance.
    const std::array birth{Q{"-2049559378154069449707/12500000000000000000000"},
                           Q{"85143353921448792832921/1000000000000000000000000"}};
    for (std::size_t k = 0; k < g; ++k)
        CHECK(abs(replay[a + k] - birth[k]) - uncertainty[a + k] > Q{8, 100});
    SUCCEED("J1 original rows " << a << ", " << g << ", " << original_constraints
                                << " independent constraints "
                                << rows.independent_constraints->size() << " upper bounds "
                                << maximum[0].convert_to<double>() << ", "
                                << maximum[1].convert_to<double>() << ", "
                                << maximum[2].convert_to<double>());
    return accepted;
}

c::CasePgBareJ1State
verify_assembled_bare_j1(const io::SiCase& typed, const MixedWakeBirthProof& proof,
                         const PgPreparedPatch& patch, const c::CasePgBareJ1Aero& aero,
                         const c::BareMaterialJ1Rows& aero_rows,
                         const c::DiscreteCirculationRequest& request, core::ResourcePlan& plan) {
    namespace ae = aero::detail;
    Fixture fixture;
    auto exact = query_limits();
    exact.maximum_scalar_operations = 300'000'000;
    exact.maximum_partition_visits = 100'000'000;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    const auto shell =
        take(c::CasePgMaterialPatch::from_support(proof.support, numerics::PatchId{1}, patch, 1));
    const auto volumes = take(::partition(patch).volumes());
    std::vector<PgOwnedDiscreteVolumePoint> rule;
    rule.reserve(volumes.size());
    for (std::size_t i = 0; i < volumes.size(); ++i)
        rule.push_back({static_cast<core::Index>(i), fixture.r("1", "3"), fixture.r("1", "3"),
                        fixture.r("1", "2"), fixture.r("1", "2")});
    const auto volume = take(c::CasePgShellVolume::prepare(typed, shell, rule, exact, plan));
    const auto width = fixture.r("1", "100000000000000000000");
    const auto midpoint = fixture.r("1", "2");
    const auto one = fixture.r("1");
    const std::array nodes{PgLineQuadratureNode{midpoint, one}};
    const c::CasePgLateralTractionRule side{nodes, nodes};
    const c::CasePgLateralTractionAccuracy lateral_accuracy{
        120, width, c::CasePgLateralTractionSumMode::ExactFlatWhenRational};
    const c::CasePgLateralTractionLimits side_limits{exact, 1, 64, 2, 2, 128};
    const PgShellVolumeResolution elastic{100, width, width, width};
    const PgShellViscousVolumeResolution viscous{100, width, width};
    const c::CasePgJ1StructureProjection projection{65536, 5'000'000};
    constexpr c::CasePgJ1ConstraintLimits constraints{1e-9, 1e-9, 65536, 120'000, 2'000'000};
    const c::CaseUniformFlowLimits gravity{motion_exact_limits(), motion_limits.curve, 100};
    const c::CasePgJ1ShellForceLimits force_limits{
        elastic, viscous, exact, lateral_accuracy, side_limits, gravity, projection};
    ae::UniformFlowWorkspace load_curves;
    c::CasePgBareJ1Shell shell_input{
        typed,
        shell,
        volume,
        proof.clock.clock,
        proof.fixed ? decltype(c::CasePgBareJ1Shell::support){c::CasePgBareJ1Chart{*proof.fixed}}
                    : decltype(c::CasePgBareJ1Shell::support){c::CasePgBareJ1MovingSupport{
                          proof.support, *proof.support_sample}},
        side,
        std::nullopt,
        force_limits,
        constraints,
        load_curves};
    auto mass = take(c::project_case_pg_j1_flat_mass(shell, volume, exact, projection, plan));
    const auto entries = mass.matrix().lower.size();
    const auto third = fixture.r("1", "3"), two = fixture.r("2"), four = fixture.r("4");
    const c::CasePgPressureLimits caps{exact, 1e-25, 1e-12, 65536, 20'000'000};
    std::vector<c::CasePgPressurePoint> chosen;
    if (proof.pressure != PressureCheck::None) {
        const auto state = take(proof.initial->startup_state());
        const auto faces = take(::partition(patch).horizontal_faces());
        const auto layers = take(::partition(patch).layers());
        std::vector<double> high(state.position.high.size()), low(state.position.low.size());
        for (std::size_t j = 0; j < high.size(); j += 3) {
            high[j + 2] = state.position.high[j];
            if (!low.empty())
                low[j + 2] = state.position.low[j];
        }
        const c::CasePgPressureDirection delta{take(patch.info()).identity,
                                               {state.position.representation, high, low}};
        const auto evaluate = [&](std::span<const c::CasePgPressurePoint> samples,
                                  const c::CasePgPressureLimits& limits) {
            return c::evaluate_case_pg_startup_pressure(
                typed, shell, proof.clock.clock, *proof.initial, samples, delta, limits, plan);
        };
        const auto invalid = [&](const c::CasePgBareJ1Shell& input, core::FailureCode code) {
            check_failure(c::assemble_case_pg_bare_j1(aero, input, std::move(mass), 20'000, plan),
                          code);
            // NOLINTNEXTLINE(bugprone-use-after-move): rejection must preserve the mass owner.
            REQUIRE(mass.matrix().lower.size() == entries);
        };
        invalid(shell_input, core::FailureCode::Unsupported);
        check_failure(c::evaluate_case_pg_j1_shell_force(
                          typed, shell, proof.clock.clock, *proof.initial, volume, mass, side,
                          std::nullopt, force_limits, load_curves, plan),
                      core::FailureCode::Unsupported);
        for (const auto mode : {PressureCheck::Upper, PressureCheck::Lower, PressureCheck::Twice}) {
            CAPTURE(mode);
            std::vector<c::CasePgPressurePoint> samples;
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const auto& face = faces[i];
                const bool lower = face.side == PgPartitionFaceSide::Lower && face.layer == 0;
                const bool upper = face.side == PgPartitionFaceSide::Upper &&
                                   std::cmp_equal(face.layer + 1, layers.size());
                if (mode == PressureCheck::Lower ? lower : upper)
                    samples.push_back(
                        {PgReferenceHorizontalPoint{static_cast<core::Index>(i), third, third},
                         mode == PressureCheck::Twice ? four : two, midpoint});
            }
            REQUIRE(samples.size() == 8);
            if (mode != proof.pressure) {
                auto wrong = shell_input;
                wrong.pressure.emplace(c::CasePgJ1PressureRule{samples, caps});
                invalid(wrong, core::FailureCode::InvalidInput);
                check_failure(evaluate(samples, caps), core::FailureCode::InvalidInput);
            } else {
                chosen = std::move(samples);
            }
        }
        shell_input.pressure.emplace(c::CasePgJ1PressureRule{chosen, caps});
        // The unit direction is delta_z = x. For upper pressure p the
        // resultant is -4p e_z and its variation is +4p e_x.
        const Q load = proof.pressure == PressureCheck::Lower
                           ? -8
                           : (proof.pressure == PressureCheck::Twice ? 16 : 8);
        const auto check_action = [&](std::span<const c::CasePgPressurePoint> samples) {
            const auto action = take(evaluate(samples, caps));
            const auto verify = [&](const auto& values, std::size_t selected, const Q& expected) {
                REQUIRE(values.size() == 3 * patch.translation().size());
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    Q center{}, radius{};
                    for (std::size_t j = 0; j < patch.translation().size(); ++j) {
                        const auto& value = values.values()[3 * j + axis];
                        REQUIRE(value);
                        const auto [mid, err] = mixed_wake_envelope(*value);
                        const auto& w = q(patch.translation()[j]);
                        center += mid * w;
                        radius += err * abs(w);
                    }
                    const Q target = axis == selected ? expected : Q{};
                    CHECK(abs(center - target) + radius < Q{1, 1'000'000'000});
                }
            };
            verify(action.newtons, 2, -load);
            verify(action.directional_newtons, 0, load);
            return action.reference_work;
        };
        const auto used = check_action(chosen);
        if (proof.pressure == PressureCheck::Upper) {
            auto short_work = exact;
            short_work.maximum_scalar_operations = used.scalar_operations - 1;
            const c::CasePgPressureLimits reduced{
                short_work, caps.derivative_error, caps.force_error_newtons,
                caps.maximum_rational_bits, caps.maximum_interval_steps};
            check_failure(evaluate(chosen, reduced), core::FailureCode::ResourceExceeded);
            check_failure(evaluate(std::span{chosen}.first(chosen.size() - 1), caps),
                          core::FailureCode::InvalidInput);
            auto duplicate = chosen;
            duplicate.pop_back();
            duplicate.push_back(chosen.front());
            check_failure(evaluate(duplicate, caps), core::FailureCode::InvalidInput);
            const auto loc = std::get<PgReferenceHorizontalPoint>(chosen.back().location);
            duplicate.pop_back();
            duplicate.push_back({loc, two, one});
            check_failure(evaluate(duplicate, caps), core::FailureCode::InvalidInput);
            duplicate.pop_back();
            duplicate.push_back(
                {PgReferenceHorizontalPoint{loc.face, midpoint, third}, two, midpoint});
            check_failure(evaluate(duplicate, caps), core::FailureCode::InvalidInput);
            const auto sixth = fixture.r("1", "6"), twothirds = fixture.r("2", "3");
            std::vector<c::CasePgPressurePoint> quadratic;
            for (const auto& item : chosen) {
                const auto index = std::get<PgReferenceHorizontalPoint>(item.location).face;
                for (int i = 0; i < 3; ++i)
                    quadratic.push_back(
                        {PgReferenceHorizontalPoint{index, i == 0 ? twothirds : sixth,
                                                    i == 1 ? twothirds : sixth},
                         two, sixth});
            }
            check_action(quadratic);
        }
    }
    const auto shell_force = take(c::evaluate_case_pg_j1_shell_force(
        typed, shell, proof.clock.clock, *proof.initial, volume, mass, side, shell_input.pressure,
        force_limits, load_curves, plan));

    if (proof.pressure != PressureCheck::None) {
        REQUIRE(shell_force.pressure_interval_steps > 0);
        // Rebuild the individual rows outside the combined force evaluator. A
        // permutation can preserve the resultant but change the work of a mode.
        const auto applied = take(c::CasePgLateralTraction::evaluate_startup(
            typed, shell, proof.clock.clock, *proof.initial, side, lateral_accuracy, side_limits,
            plan));
        const auto internal =
            take(volume.elastic_from_trial(shell, *proof.initial, elastic, exact, plan));
        const auto damping =
            take(volume.viscous_from_trial(typed, shell, *proof.initial, viscous, exact, plan));
        const auto normal = take(c::evaluate_case_pg_prescribed_pressure(
            shell, *proof.initial, chosen, std::nullopt, caps, plan));
        const auto weights = patch.translation();
        std::vector<Q> center(weights.size()), radius(weights.size());
        std::size_t slot{};
        for (std::size_t i = 0; i < weights.size(); ++i) {
            for (std::size_t j = 0; j <= i; ++j) {
                const auto* entry = mass.matrix().lower.value(slot++);
                if (!entry)
                    FAIL("The complete lower triangle must be present");
                const auto [m, r] = mixed_wake_envelope(*entry);
                center[i] += m * q(weights[j]);
                radius[i] += r * abs(q(weights[j]));
                if (i != j) {
                    center[j] += m * q(weights[i]);
                    radius[j] += r * abs(q(weights[i]));
                }
            }
        }
        REQUIRE(slot == entries);
        REQUIRE(normal.newtons.size() == 3 * weights.size());
        REQUIRE(shell_force.newtons.size() == normal.newtons.size());
        REQUIRE(applied.newtons.size() == weights.size());
        REQUIRE(internal.internal_force_newtons.size() == weights.size());
        REQUIRE(damping.internal_force_newtons.size() == weights.size());
        constexpr std::array acceleration{3, -4, 5};
        for (std::size_t row = 0; row < normal.newtons.size(); ++row) {
            const auto col = row / 3, axis = row % 3;
            const auto& traction = applied.newtons.values()[col][axis];
            const auto& stiffness = internal.internal_force_newtons.values()[col][axis];
            const auto& drag = damping.internal_force_newtons.values()[col][axis];
            const auto& extra = normal.newtons.values()[row];
            const auto& combined = shell_force.newtons.values()[row];
            if (!extra || !combined)
                FAIL("Both pressure and combined force must carry every row");
            const auto [f, rf] = mixed_wake_envelope(*extra);
            const auto [y, ry] = mixed_wake_envelope(*combined);
            const Q external = f + center[col] * acceleration[axis];
            const Q width_bound = rf + radius[col] * std::abs(acceleration[axis]);
            const Q lo =
                external - width_bound + q(traction.lower) - q(stiffness.upper) - q(drag.upper);
            const Q hi =
                external + width_bound + q(traction.upper) - q(stiffness.lower) - q(drag.lower);
            CHECK(y - ry <= hi);
            CHECK(y + ry >= lo);
        }
    }

    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source cancelled;
    REQUIRE(cancelled.request_stop());
    const auto assemble = [&](const std::stop_token& stop = {}) {
        return c::assemble_case_pg_bare_j1(aero, shell_input, std::move(mass), 20'000, plan, stop);
    };
    check_failure(assemble(cancelled.get_token()), core::FailureCode::Cancelled);
    CHECK(mass.matrix().lower.size() == entries);
    auto model = take(assemble());
    CHECK(model.patch() == take(patch.info()).identity);
    CHECK(model.chart() ==
          (proof.fixed ? take(proof.fixed->chart().identity()) : proof.support_sample->chart()));
    CHECK(model.clock().side == p::RequestedSide::Right);
    const auto rows = take(model.rows());
    CHECK(rows.layout.acceleration == aero_rows.acceleration_columns);
    CHECK(rows.layout.circulation == aero_rows.bound.faces.size());
    CHECK(rows.layout.constraint == 3 * proof.support_sample->rows());
    REQUIRE(rows.cartesian_mass);
    REQUIRE(rows.cartesian_constraints);
    REQUIRE(rows.independent_constraints);
    REQUIRE(rows.force.size() == shell_force.newtons.size());
    REQUIRE(rows.force.size() == aero_rows.circulatory_force.size());
    for (std::size_t i = 0; i < rows.force.size(); ++i) {
        const auto* combined = rows.force.value(i);
        const auto& structural = shell_force.newtons.values()[i];
        const auto& circulation = aero_rows.circulatory_force.values()[i];
        if (!combined || !structural || !circulation)
            FAIL("The same-trial original block must supply every force row");
        const auto [force, radius] = mixed_wake_envelope(*combined);
        const auto [material_force, material_radius] = mixed_wake_envelope(*structural);
        const auto [aero_force, aero_radius] = mixed_wake_envelope(*circulation);
        CHECK(force - radius <= material_force - material_radius + aero_force - aero_radius);
        CHECK(force + radius >= material_force + material_radius + aero_force + aero_radius);
        CHECK(radius < Q{1, 1'000'000'000});
    }
    if (proof.pressure != PressureCheck::None) {
        // The other applied forces are 2 kg times (3,-4,5) m/s² and a
        // lateral resultant (9/2,-9,27/2) N. Internal work vanishes on translations.
        const Q pressure = proof.pressure == PressureCheck::Lower
                               ? 8
                               : (proof.pressure == PressureCheck::Twice ? -16 : -8);
        const std::array<Q, 3> expected{Q{21, 2}, Q{-17}, Q{47, 2} + pressure};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            Q total{}, radius{};
            for (std::size_t col = 0; col < patch.translation().size(); ++col) {
                const auto row = 3 * col + axis;
                const auto* combined = rows.force.value(row);
                const auto& circulation = aero_rows.circulatory_force.values()[row];
                if (!combined || !circulation)
                    FAIL("A missing original row invalidates the resultant");
                const auto [full, rf] = mixed_wake_envelope(*combined);
                const auto [air, ra] = mixed_wake_envelope(*circulation);
                const auto& t = q(patch.translation()[col]);
                total += t * (full - air);
                radius += abs(t) * (rf + ra);
            }
            CHECK(abs(total - expected[axis]) + radius < Q{1, 1'000'000'000});
        }
    }
    return verify_flat_j1_solution(std::move(model), aero, request, plan);
}

struct MixedWakeLoads {
    c::DiscreteKnownLoads first;
    std::optional<c::DiscreteKnownLoads> second;
};

void verify_mixed_position_action(const c::FreeWakeTrial& trial,
                                  std::span<const c::WakeMaterialPoint> frontier,
                                  const c::DiscreteFreeWakeDirection& perturbation,
                                  std::span<const c::NonpenetrationVector> seeds, bool axial) {
    check_failure(trial.material_position_dual(frontier.size()), core::FailureCode::InvalidInput);
    REQUIRE(frontier.size() == 8);
    REQUIRE(seeds.size() == frontier.size());
    Q forward{}, transpose{}, error{}, fluid{};
    for (std::size_t i = 0; i < frontier.size(); ++i) {
        CAPTURE(i);
        const auto row = take(trial.material_row(i));
        const auto dual = take(trial.material_position_dual(i));
        CHECK(dual.release == frontier[i].release);
        if (!row.direction) {
            FAIL("A differentiated transport row must own its tangent");
            return;
        }
        const bool retained = i % 2 == 0;
        // The two stencils have step 5/4 s. Order is current, previous, older.
        const auto weights = retained ? std::array{6, -8, 2} : std::array{4, -4, 0};
        const auto column = static_cast<std::size_t>(frontier[i].point.value() - 101);
        REQUIRE(column < perturbation.displacements.size());
        REQUIRE(perturbation.points[column] == frontier[i].point);
        const auto& dx = perturbation.displacements[column];
        for (std::size_t axis = 0; axis < 3; ++axis) {
            CAPTURE(axis);
            const auto seed = mixed_wake_word(seeds[i][axis]);
            const auto shift = mixed_wake_word(dx[axis]);
            const auto [value, radius] = mixed_wake_envelope((*row.direction)[axis]);
            if (axial)
                CHECK(abs(value - Q{weights[0]} * shift / 5) + radius < Q{1} / 1000000000);
            forward += seed * value;
            error += abs(seed) * radius;
            for (std::size_t time = 0; time < 3; ++time) {
                const auto [weight, width] = mixed_wake_envelope(dual.stencil[time][axis]);
                CHECK(abs(weight - Q{weights[time]} * seed / 5) <= width);
                CHECK(width < Q{1} / 1000000000);
                if (time == 0) {
                    transpose += shift * weight;
                    error += abs(shift) * width;
                }
            }
        }
    }
    // Parent geometry, circulation, strengths and ambient parameters stay fixed.
    // Add each current fluid pullback once, including the moving query.
    if (!trial.trapezoid || !trial.bdf2) {
        FAIL("Both transport stencils must own their current velocity pullbacks");
        return;
    }
    for (const auto* part : std::array{&*trial.trapezoid, &*trial.bdf2}) {
        const auto& velocity = take(part->free_velocity()).get();
        REQUIRE(velocity.point_count() == perturbation.points.size());
        for (std::size_t i = 0; i < velocity.point_count(); ++i) {
            const auto point = take(velocity.point_dual(i));
            CHECK(point.point == perturbation.points[i]);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto shift = mixed_wake_word(perturbation.displacements[i][axis]);
                const auto [weight, radius] = mixed_wake_envelope(point.position[axis]);
                fluid += shift * weight;
                error += abs(shift) * radius;
            }
        }
    }
    CHECK(error < Q{1} / 1000000000);
    CHECK(abs(forward - transpose - fluid) <= error);
    if (!axial)
        CHECK(abs(fluid) > error);
}

MixedWakeLoads verify_mixed_wake_trial(const io::SiCase& typed, const MixedWakeBirthProof& proof,
                                       const c::DiscreteNonpenetrationInput& source,
                                       const c::DiscreteKnownLoads& initial_loads,
                                       const MixedWakeNumerics& resources,
                                       core::ResourcePlan& plan) {
    namespace ae = aero::detail;
    constexpr std::array faces{ae::PhysicalFaceId{17}, ae::PhysicalFaceId{8}};
    const auto bind_words = [&](const c::DiscreteKnownLoads& loads,
                                std::array<c::DiscreteCollocation, 2>& rows) {
        const auto& solved = take(loads.circulation()).get();
        const auto& gamma = take(solved.solution()).get().values().storage();
        const auto coefficient = [&](std::size_t column) -> ae::ScalarWords {
            if (const auto* binary = std::get_if<numerics::Binary64<double>>(&gamma))
                return ae::SingleWord{binary->values.values()[column]};
            const auto& paired = std::get<numerics::TwoWord<double>>(gamma);
            return ae::DoubleWord{paired.hi.values()[column], paired.lo.values()[column]};
        };
        for (std::size_t column = 0; column < rows.size(); ++column) {
            const auto face = take(solved.row(column)).face;
            REQUIRE((face == faces[0] || face == faces[1]));
            rows[face == faces[0] ? 0 : 1].circulation = coefficient(column);
        }
    };
    REQUIRE(source.collocations.size() == 2);
    std::array initial_rows{source.collocations[0], source.collocations[1]};
    bind_words(initial_loads, initial_rows);
    auto initial = source;
    initial.collocations = initial_rows;
    std::optional<c::CasePgBareJ1State> startup;
    if (proof.initial != nullptr) {
        const auto initial_flow = take(proof.initial->known_flow_time());
        CHECK(initial_flow.time.sign == 0);
        CHECK(initial_flow.side == p::RequestedSide::Right);
        const c::DiscreteFreeWakeLimits initial_limits{resources.action, 2};
        const std::array<ae::ScalarWords, 1> midpoint_fraction{ae::SingleWord{.5}};
        core::ResourcePlan birth_memory{profile};
        const auto replay = [&](const c::PgAeroTrial& stage, std::uint64_t max_steps,
                                const std::stop_token& stop = {}) {
            return initial_loads.bare_known_time_derivative(stage, max_steps, resources.shared,
                                                            resources.local, resources.kernel,
                                                            birth_memory, stop);
        };
        constexpr auto time_replay_work = UINT64_C(1000000000000);
        const auto known_rate = take(replay(*proof.initial, time_replay_work));
        REQUIRE(known_rate.rows.size() == 2);
        const auto old_source = take(initial_loads.source());
        CHECK(known_rate.source.context == old_source.context);
        CHECK(known_rate.source.geometry == old_source.geometry);
        CHECK(known_rate.source.stamp == old_source.stamp);
        CHECK(known_rate.used_steps > 0);
        // Direct differentiated finite-core filaments and one-sided high-precision
        // differences of the original fixed-circulation residual.
        const Q scale_j1{"1000000000000000000000000"};
        const Q prescribed_acceleration =
            proof.accelerating_prescribed ? -Q{"76145368841773113395584"} / scale_j1 : Q{0};
        const std::array d{Q{"-241754229393913873804600"} / scale_j1 + prescribed_acceleration,
                           Q{"233646127930075679302100"} / scale_j1};
        const std::array geometry_rate{Q{"2155809188354468983"} / scale_j1,
                                       Q{"-12124916955152217832"} / scale_j1};
        const std::array field_time{Q{"-241756385203102228273500"} / scale_j1,
                                    Q{"233658252847030831519900"} / scale_j1};
        const auto encloses_rate = [](const ae::ScaledEnclosure& value, const Q& expected) {
            const auto [center, radius] = mixed_wake_envelope(value);
            CHECK(abs(center - expected) <= radius + Q{1} / Q{"1000000000000000000000"});
            CHECK(radius < Q{1} / 10000000);
        };
        for (std::size_t i = 0; i < d.size(); ++i) {
            const auto& row = known_rate.rows.values()[i];
            if (!row)
                FAIL("Both retained physical rows must own their known time derivative");
            CHECK(row->face == faces[1 - i]);
            encloses_rate(row->value, d[i]);
            encloses_rate(row->bound_induction_rate, geometry_rate[i]);
            encloses_rate(row->field_time_rate, field_time[i]);
            encloses_rate(row->normal_rate, Q{0});
            encloses_rate(row->field_advection, Q{0});
            encloses_rate(row->boundary_acceleration, i == 0 ? prescribed_acceleration : Q{0});
        }
        check_failure(replay(*proof.initial, 1), core::FailureCode::ResourceExceeded);
        check_failure(replay(proof.current, time_replay_work), core::FailureCode::StaleGeneration);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stopped_replay;
        REQUIRE(stopped_replay.request_stop());
        check_failure(replay(*proof.initial, time_replay_work, stopped_replay.get_token()),
                      core::FailureCode::Cancelled);

        const auto initial_geometry = initial.contact.geometry();
        if (!initial_geometry)
            FAIL("The exact retained bare geometry is required");
        const auto& geometry = initial_geometry->get();
        auto other_definition = test_geometry::take(initial_rows[0].query.definition());
        other_definition.id = ae::QueryId{991};
        auto other_query = test_geometry::take(ae::resolve_query(
            geometry, other_definition, geometry.context(), resources.parent_flow.coordinate_limits,
            resources.parent_flow.coordinates, birth_memory));
        const auto& nominal = initial_rows[0];
        const std::array changed_boundary{
            c::DiscreteCollocation{nominal.facet, other_query,
                                   std::get<c::ExplicitCollocationTangents>(nominal.tangents),
                                   nominal.velocity, nominal.circulation,
                                   nominal.circulation_direction},
            initial_rows[1]};
        auto changed_input = initial;
        changed_input.collocations = changed_boundary;
        const auto wrong_site = take(c::solve_discrete_known_loads(
            changed_input, resources.load, resources.parent_flow, std::monostate{},
            resources.action, resources.request, resources.shared, resources.local,
            resources.kernel, birth_memory));
        check_failure(wrong_site.bare_known_time_derivative(*proof.initial, time_replay_work,
                                                            resources.shared, resources.local,
                                                            resources.kernel, birth_memory),
                      core::FailureCode::StaleGeneration);
        const auto bound_operator = [&](std::uint64_t steps, const std::stop_token& stop = {}) {
            return initial_loads.bare_bound_operator(steps, resources.shared, resources.local,
                                                     resources.kernel, birth_memory, stop);
        };
        const auto coefficients = take(bound_operator(UINT64_C(1000000000000)));
        const auto coefficient_source = take(initial_loads.source());
        CHECK(coefficients.source.context == coefficient_source.context);
        CHECK(coefficients.source.geometry == coefficient_source.geometry);
        CHECK(coefficients.source.stamp == coefficient_source.stamp);
        REQUIRE(coefficients.faces.size() == 2);
        CHECK(coefficients.faces.values()[0] == faces[1]);
        CHECK(coefficients.faces.values()[1] == faces[0]);
        REQUIRE(coefficients.coefficients.size() == 4);
        // Independent analytic finite-core line integrals at the retained queries and normals.
        const std::array bound_reference{Q{"-1041172122161729362808/1000000000000000000000"},
                                         Q{"1791749168244709852/1000000000000000000000"},
                                         Q{"2283519381855773645/1000000000000000000000"},
                                         Q{"-991950706439504263148/1000000000000000000000"}};
        for (std::size_t i = 0; i < bound_reference.size(); ++i) {
            const auto& coefficient = coefficients.coefficients.values()[i];
            if (!coefficient)
                FAIL("The original coefficient must be present");
            const auto [center, radius] = mixed_wake_envelope(*coefficient);
            CHECK(abs(center - bound_reference[i]) <= radius + Q{1} / Q{"1000000000000000000000"});
            CHECK(radius < Q{1} / 100000000);
        }
        check_failure(bound_operator(1), core::FailureCode::ResourceExceeded);
        const c::MaterialWakeBirthLimits gauss_limits{
            resources.action, 32, 1024, UINT64_C(1000000000000), core::Precision::TwoWord, 1e-8};
        const auto birth =
            [&](const c::PgAeroTrial& stage, const c::DiscreteNonpenetrationInput& endpoint,
                const c::MaterialWakeBirthLimits& caps, const std::stop_token& stop = {}) {
                return stage.material_wake_birth(endpoint, resources.parent_flow, initial_loads,
                                                 caps, resources.shared, resources.local,
                                                 resources.kernel, birth_memory, stop);
            };
        const auto contribution = take(birth(*proof.initial, initial, gauss_limits));
        CHECK(contribution.samples == 1024);
        CHECK(contribution.used_steps > 1000000);
        REQUIRE(contribution.rows.size() == 2);
        REQUIRE(contribution.terms.size() == 4);
        const auto short_nodes = [&] {
            auto caps = gauss_limits;
            --caps.maximum_samples;
            return birth(*proof.initial, initial, caps);
        };
        check_failure(short_nodes(), core::FailureCode::ResourceExceeded);
        auto tight = gauss_limits;
        tight.maximum_absolute_error_mps2 = 1e-12;
        check_failure(birth(*proof.initial, initial, tight),
                      core::FailureCode::PrecisionUnresolved);
        auto nonbare = initial;
        nonbare.wake_extent = c::DiscreteWakeExtent::Complete;
        check_failure(birth(*proof.initial, nonbare, gauss_limits), core::FailureCode::Unsupported);
        auto changed = initial_rows;
        changed[0].circulation = ae::SingleWord{99};
        auto stale = initial;
        stale.collocations = changed;
        check_failure(birth(*proof.initial, stale, gauss_limits),
                      core::FailureCode::StaleGeneration);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stopped;
        REQUIRE(stopped.request_stop());
        check_failure(bound_operator(UINT64_C(1000000000000), stopped.get_token()),
                      core::FailureCode::Cancelled);
        check_failure(birth(*proof.initial, initial, gauss_limits, stopped.get_token()),
                      core::FailureCode::Cancelled);
        const auto verify_birth = [&](const c::MaterialWakeBirthValue& value, const Q& reference) {
            const auto [center, radius] = mixed_wake_envelope(value.continuum);
            // The independent 92-digit line-integral reference is rounded here
            // at a scale well inside the supplied continuum enclosure.
            CHECK(abs(center - reference) <= radius + Q{1} / Q{"1000000000000000000000"});
            CHECK(radius < Q{1} / 100000000);
            const auto [finite, finite_radius] = mixed_wake_envelope(value.finite_dyadic_rule);
            const auto [node, node_radius] = mixed_wake_envelope(value.node_projection_bound);
            const auto [tail, tail_radius] = mixed_wake_envelope(value.continuum_remainder_bound);
            CHECK(finite_radius < Q{1} / 100000000);
            CHECK(node + node_radius >= 0);
            CHECK(node + node_radius < Q{1} / Q{"1000000000000000000000000"});
            CHECK(tail + tail_radius >= 0);
            CHECK(tail + tail_radius < Q{2} / Q{"1000000000000000"});
            CHECK(abs(center - finite) <= radius + finite_radius);
        };
        constexpr std::array expected_edges{ae::EdgeId{3}, ae::EdgeId{3}, ae::EdgeId{8},
                                            ae::EdgeId{8}};
        constexpr std::array expected_faces{ae::PhysicalFaceId{8}, ae::PhysicalFaceId{17}};
        const std::array expected_terms{Q{"20629356864435080841961/100000000000000000000000000"},
                                        Q{"3442231857100248229409/40000000000000000000000"},
                                        Q{"-8208552191048495339249/50000000000000000000000"},
                                        Q{"-18248850121148258046083/20000000000000000000000000"}};
        for (std::size_t i = 0; i < expected_terms.size(); ++i) {
            const auto& item = contribution.terms.values()[i];
            if (!item)
                FAIL("Every trailing-edge and face pair must have an owned term");
            const auto& term = *item;
            CHECK(term.edge == expected_edges[i]);
            CHECK(term.target == expected_faces[i % expected_faces.size()]);
            verify_birth(term.value, expected_terms[i]);
        }
        const std::array expected_rows{Q{"-2049559378154069449707/12500000000000000000000"},
                                       Q{"85143353921448792832921/1000000000000000000000000"}};
        for (std::size_t i = 0; i < expected_rows.size(); ++i) {
            const auto& item = contribution.rows.values()[i];
            if (!item)
                FAIL("Every original aero row must own a birth term");
            const auto& row = *item;
            CHECK(row.face == expected_faces[i]);
            verify_birth(row.value, expected_rows[i]);
        }
        const auto assemble_rows = [&](const c::DiscreteNonpenetrationInput& input,
                                       const c::MaterialWakeBirthLimits& limits,
                                       const std::stop_token& stop = {}) {
            core::ResourcePlan memory{profile};
            return proof.initial->bare_material_j1_rows(
                typed, input, resources.parent_flow, initial_loads, limits, resources.shared,
                resources.local, resources.kernel, memory, stop);
        };
        const auto assembled = take(assemble_rows(initial, gauss_limits));
        if (proof.accelerating_prescribed || proof.fixed) {
            REQUIRE(proof.support_sample != nullptr);
            const c::CasePgBareJ1Aero joint{*proof.initial,  initial,         resources.parent_flow,
                                            initial_loads,   gauss_limits,    resources.shared,
                                            resources.local, resources.kernel};
            startup.emplace(verify_assembled_bare_j1(typed, proof, resources.patch, joint,
                                                     assembled, resources.request, plan));
        }
        CHECK(assembled.used_steps > contribution.used_steps);
        REQUIRE(assembled.bound.faces.size() == expected_faces.size());
        REQUIRE(assembled.known_derivative.size() == expected_faces.size());
        for (std::size_t i = 0; i < expected_faces.size(); ++i) {
            const auto& total = assembled.known_derivative.values()[i];
            CHECK(assembled.bound.faces.values()[i] == expected_faces[i]);
            if (!total)
                FAIL("Every aero row in the initial block requires the complete derivative");
            encloses_rate(*total, d[i] + expected_rows[i]);
        }
        REQUIRE(assembled.bound.coefficients.size() == bound_reference.size());
        for (std::size_t i = 0; i < bound_reference.size(); ++i) {
            const auto& coefficient = assembled.bound.coefficients.values()[i];
            if (!coefficient)
                FAIL("The material birth must retain the bare bound operator");
            encloses_rate(*coefficient, bound_reference[i]);
        }
        // The PG panel is an oriented 3/4 by 1 rectangle on z = (y + 83)/16.
        // The oriented children (0,2,1) and (0,3,2) point along (0,-1,16).
        // The supplied vertex words include the projection of that nominal rectangle.
        // The prescribed panel supplies neither a structural velocity nor a structural load.
        CHECK(assembled.patch == take(resources.patch.info()).identity);
        const auto shift = resources.patch.translation();
        const auto reference = resources.patch.reference_coordinates();
        REQUIRE(reference.size() == shift.size());
        const auto columns = assembled.acceleration_columns;
        REQUIRE(columns == 3 * shift.size());
        const auto b = assembled.velocity_derivative.values();
        const auto h = assembled.noncirculatory_load.values();
        REQUIRE(b.size() == 2 * columns);
        REQUIRE(h.size() == 2 * columns);
        const std::array expected_b{Q{0}, Q{"62378286155180534493663/1000000000000000000000000"},
                                    Q{"-998052578482888551898606/1000000000000000000000000"}};
        // Independent exact triangle integrals: area vector times the mean of
        // the three nominal vertices for the affine virtual displacement.
        constexpr std::array vertex_ids{ae::PointId{101}, ae::PointId{102}, ae::PointId{105},
                                        ae::PointId{104}};
        const std::array nominal_vertices{
            std::array{Q{15, 4}, Q{-4}, Q{79, 16}}, std::array{Q{15, 4}, Q{-3}, Q{5}},
            std::array{Q{9, 2}, Q{-3}, Q{5}}, std::array{Q{9, 2}, Q{-4}, Q{79, 16}}};
        std::array<std::array<Q, 3>, 4> actual{};
        for (std::size_t v = 0; v < vertex_ids.size(); ++v) {
            const auto coordinates = test_geometry::take(
                geometry.point_words(vertex_ids[v], ae::Configuration::Current));
            for (std::size_t axis = 0; axis < 3; ++axis)
                actual[v][axis] = mixed_wake_word(coordinates[axis]);
        }
        // Contract virtual translations and an affine virtual displacement directly
        // with the original facet forces, bypassing the prepared PG transfer.
        using Bounds = std::pair<Q, Q>;
        std::array<Bounds, 3> expected_force{};
        Bounds expected_force_work{};
        Q excluded_force{};
        for (std::size_t i = 0; i < initial_loads.original_count(); ++i) {
            const auto original = take(initial_loads.original(i));
            if (!original.edge)
                continue;
            if (original.face != expected_faces[1]) {
                for (const auto& force : original.force)
                    excluded_force += abs(mixed_wake_envelope(force).first);
                continue;
            }
            const auto vertex = std::ranges::find(vertex_ids, original.canonical);
            REQUIRE(vertex != vertex_ids.end());
            const auto& position =
                nominal_vertices[static_cast<std::size_t>(vertex - vertex_ids.begin())];
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto [center, radius] = mixed_wake_envelope(original.force[axis]);
                expected_force[axis].first += center;
                expected_force[axis].second += radius;
                expected_force_work.first += position[axis] * center;
                expected_force_work.second += abs(position[axis]) * radius;
            }
        }
        CHECK(excluded_force > Q{1, 1000});
        REQUIRE(assembled.circulatory_force.size() == columns);
        Bounds force_work{};
        std::array<Q, 3> expected_h{};
        Q affine_h_reference{};
        const std::array triangles{std::array<std::size_t, 3>{0, 2, 1},
                                   std::array<std::size_t, 3>{0, 3, 2}};
        for (const auto& triangle : triangles) {
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto j = (axis + 1) % 3, k = (axis + 2) % 3;
                const auto first = triangle[0], second = triangle[1], third = triangle[2];
                const Q area = ((actual[second][j] - actual[first][j]) *
                                    (actual[third][k] - actual[first][k]) -
                                (actual[second][k] - actual[first][k]) *
                                    (actual[third][j] - actual[first][j])) /
                               2;
                expected_h[axis] += area;
                affine_h_reference +=
                    area *
                    (nominal_vertices[first][axis] + nominal_vertices[second][axis] +
                     nominal_vertices[third][axis]) /
                    3;
            }
        }
        Q affine_b{}, affine_h{}, affine_b_radius{}, affine_h_radius{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            Q b_value{}, h_value{}, b_radius{}, h_radius{};
            Bounds force{};
            for (std::size_t j = 0; j < shift.size(); ++j) {
                const auto column = 3 * j + axis;
                const auto& pg_b = b[columns + column];
                const auto& pg_h = h[2 * column + 1];
                const auto& prescribed_b = b[column];
                const auto& prescribed_h = h[2 * column];
                if (!pg_b || !pg_h || !prescribed_b || !prescribed_h)
                    FAIL("Both original face blocks must be complete");
                const auto [bc, br] = mixed_wake_envelope(*pg_b);
                const auto [hc, hr] = mixed_wake_envelope(*pg_h);
                const auto [prescribed_bc, prescribed_br] = mixed_wake_envelope(*prescribed_b);
                const auto [prescribed_hc, prescribed_hr] = mixed_wake_envelope(*prescribed_h);
                CHECK(prescribed_bc == 0);
                CHECK(prescribed_br == 0);
                CHECK(prescribed_hc == 0);
                CHECK(prescribed_hr == 0);
                const auto translation = q(shift[j]);
                b_value += bc * translation;
                h_value += hc * translation;
                b_radius += br * abs(translation);
                h_radius += hr * abs(translation);
                const auto coordinate = q(reference[j][axis]);
                const auto& qc = assembled.circulatory_force.values()[column];
                if (!qc)
                    FAIL("Every original PG column must have a circulatory force entry");
                const auto [fc, fr] = mixed_wake_envelope(*qc);
                force.first += fc * translation;
                force.second += fr * abs(translation);
                force_work.first += fc * coordinate;
                force_work.second += fr * abs(coordinate);
                affine_b += bc * coordinate;
                affine_h += hc * coordinate;
                affine_b_radius += br * abs(coordinate);
                affine_h_radius += hr * abs(coordinate);
            }
            CHECK(abs(b_value - expected_b[axis]) <= b_radius + Q{1, 1'000'000'000'000'000LL});
            CHECK(abs(h_value - expected_h[axis]) <= h_radius);
            CHECK(b_radius < Q{1, 100'000'000});
            CHECK(h_radius < Q{1, 100'000'000});
            CHECK(abs(force.first - expected_force[axis].first) <=
                  force.second + expected_force[axis].second);
            CHECK(force.second < Q{1, 100'000'000});
        }
        CHECK(abs(expected_force_work.first) > Q{1, 1000});
        CHECK(abs(force_work.first - expected_force_work.first) <=
              force_work.second + expected_force_work.second);
        CHECK(force_work.second < Q{1, 100'000'000});
        const Q affine_b_reference{"-5177397750879984362974017/1000000000000000000000000"};
        CHECK(abs(affine_b - affine_b_reference) <=
              affine_b_radius + Q{1, 1'000'000'000'000'000LL});
        CHECK(abs(affine_h - affine_h_reference) <= affine_h_radius);
        CHECK(affine_b_radius < Q{1, 100'000'000});
        CHECK(affine_h_radius < Q{1, 100'000'000});
        auto short_work = gauss_limits;
        short_work.maximum_steps = 1;
        check_failure(assemble_rows(initial, short_work), core::FailureCode::ResourceExceeded);
        check_failure(assemble_rows(stale, gauss_limits), core::FailureCode::StaleGeneration);
        auto window_input = a::root("coupled_transient");
        window_input.field("analysis")
            .field("wake")
            .set("retention",
                 a::parse(
                     R"({"kind":"closed_window","duration":1,"distance":1,"error_budget":0.01})"));
        const auto window = checked_case(window_input);
        core::ResourcePlan window_memory{profile};
        check_failure(proof.initial->bare_material_j1_rows(
                          window, initial, resources.parent_flow, initial_loads, gauss_limits,
                          resources.shared, resources.local, resources.kernel, window_memory),
                      core::FailureCode::StaleGeneration);
        check_failure(assemble_rows(initial, gauss_limits, stopped.get_token()),
                      core::FailureCode::Cancelled);

        for (std::size_t i = 0; i < proof.initial->trailing_edge_count(); ++i) {
            const auto edge = take(proof.initial->trailing_edge_slip(
                i, initial, resources.parent_flow, initial_loads, initial_limits, resources.shared,
                resources.local, resources.kernel, birth_memory));
            const auto bare_velocity = take(c::evaluate_discrete_free_wake_velocity(
                initial, resources.parent_flow, edge.motion.points, nullptr, {}, initial_limits,
                resources.shared, resources.local, resources.kernel, birth_memory));
            for (std::size_t j = 0; j < edge.motion.points.size(); ++j) {
                const auto point = take(bare_velocity.row(j));
                CHECK(point.source_facets == 4);
                CHECK_FALSE(point.includes_wake_quadrature);
            }
            const auto interior = take(proof.initial->sample_trailing_edge_slip(
                i, initial, resources.parent_flow, initial_loads, midpoint_fraction, 1,
                resources.action, resources.shared, resources.local, resources.kernel,
                birth_memory));
            REQUIRE(interior.rows.size() == 1);
            const auto& sample = interior.rows.values().front();
            if (!sample)
                FAIL("The right-sided initial edge must own its interior result");
            const auto [fluid, fluid_radius] = mixed_wake_envelope(sample->fluid[2]);
            const auto [value, radius] = mixed_wake_envelope(sample->slip[2]);
            const Q boundary = i == 0 ? Q{0} : Q{1} / 4;
            CHECK(abs(value - fluid + boundary) <= radius + fluid_radius);
            CHECK(radius + fluid_radius < Q{1} / 100000000);
        }
    }
    std::array current_rows{take(proof.current.collocation(0)), take(proof.current.collocation(1))};
    const std::array panels{
        c::DiscreteWakePanel{ae::FacetId{300}, c::AttachedWakeFront{}, ae::P1StrengthId{81}},
        c::DiscreteWakePanel{ae::FacetId{302}, c::AttachedWakeFront{}, ae::P1StrengthId{82}}};
    const auto& contact = take(proof.current.contact()).get();
    const c::DiscreteNonpenetrationInput draft{contact,
                                               current_rows,
                                               panels,
                                               {source.history.parent, {}},
                                               {713, 3},
                                               source.flow_stamp,
                                               p::RequestedSide::Automatic};
    const auto derive = [&](const c::DiscreteNonpenetrationInput& preceding) {
        return c::derive_wake_strength_transition(
            typed, proof.clock, {preceding, proof.birth.parent.points}, initial_loads,
            {draft, proof.birth.points}, proof.birth.epoch, proof.birth.limits, plan);
    };
    const auto transition = take(derive(initial));
    REQUIRE(transition.history().size() == 2);
    REQUIRE(transition.parents().size() == 2);
    REQUIRE(transition.history_material().size() == 2);
    constexpr std::array starts{ae::PointId{104}, ae::PointId{108}};
    constexpr std::array ends{ae::PointId{105}, ae::PointId{106}};
    const auto words = [](const ae::ScalarWords& value) {
        const auto bits = [](double word) { return std::bit_cast<std::uint64_t>(word); };
        if (const auto* binary = std::get_if<ae::SingleWord>(&value))
            return std::array<std::uint64_t, 3>{1, bits(binary->value), 0};
        const auto& paired = std::get<ae::DoubleWord>(value);
        return std::array<std::uint64_t, 3>{2, bits(paired.high), bits(paired.low)};
    };
    const bool axial = proof.advection != MixedAdvection::Gust;
    if (!axial)
        REQUIRE(words(initial_rows[0].circulation) != words(initial_rows[1].circulation));
    for (std::size_t i = 0; i < transition.history().size(); ++i) {
        CHECK(transition.history()[i].id == ae::P1StrengthId{81 + i});
        CHECK(transition.parents()[i].id == ae::P1StrengthId::bound(faces[i]));
        CHECK_FALSE(transition.parents()[i].reversed);
        const auto& history = transition.history_material()[i];
        CHECK(history.from == starts[i]);
        CHECK(history.to == ends[i]);
        CHECK(history.epoch == proof.birth.epoch);
        CHECK(words(transition.history()[i].strength) == words(initial_rows[i].circulation));
    }
    const auto& trial_material = take(proof.current.wake_material()).get();
    CHECK(transition.material().binding().current_geometry ==
          trial_material.binding().current_geometry);

    struct VelocityColumn {
        std::array<c::WakeKinematicVelocity, 2> rows;
        std::vector<c::EdgeMidpointVelocity> edges;
        const c::PgAeroMotion* geometry{};
        const c::PgWakeDirection* joint{};
    };
    const auto solve_at = [&](const c::PgAeroTrial& stage,
                              const c::DiscreteNonpenetrationInput& boundary,
                              const c::DiscreteKnownFlowInput& ambient, std::uint64_t step,
                              const c::FixedBdf2Circulation* stencil = nullptr,
                              const c::DiscreteFreeWakeDirection* tangent = nullptr,
                              const VelocityColumn* motion = nullptr,
                              std::span<const c::Bdf2HistoryDirection> prior = {},
                              bool history_dual = false) {
        const auto geometry = boundary.contact.geometry();
        if (!geometry)
            FAIL("Loads must use the checked mixed geometry");
        const auto context = geometry->get().context();
        auto request = resources.request;
        request.scales.context.cache.geometry = context.current;
        request.scales.context.time = context.time;
        request.scales.context.trial = context.diagnostics.trial.value_or(core::TrialId{0});
        request.rhs_generation = core::RhsGeneration{4 + step};
        request.retained_generation = core::NumericalGeneration{31 + step};
        auto spec = resources.load;
        spec.stamp = boundary.trial_stamp;
        spec.circulation = request.retained_generation;
        std::vector<c::EdgeMidpointVelocity> edges;
        edges.reserve(stage.midpoint_count());
        for (std::size_t i = 0; i < stage.midpoint_count(); ++i)
            edges.push_back(take(stage.midpoint(i)));
        spec.edges = edges;
        if (stencil) {
            spec.fixed_bdf2 = stencil;
            spec.rates = {};
        }
        if (history_dual) {
            const c::NonpenetrationVector zero{ae::SingleWord{0.}, ae::SingleWord{0.},
                                               ae::SingleWord{0.}};
            const c::DiscreteLoadSampleWeights none{zero, zero};
            const std::vector<c::DiscreteLoadSampleWeights> edge_weights(edges.size(), none);
            const std::vector<c::DiscreteLoadSampleWeights> facet_weights(4, none);
            const std::vector<c::NonpenetrationVector> point_weights(8, zero);
            const c::DiscreteVectorLoadWeights weights{
                spec.stamp,
                spec.circulation,
                edge_weights,
                facet_weights,
                point_weights,
                c::NonpenetrationVector{ae::SingleWord{0.}, ae::SingleWord{0.}, ae::SingleWord{1.}},
                zero};
            auto transpose = request;
            constexpr numerics::linear::UnitDimensions gamma{-2, 0, 1, 0, 0, 0, 0},
                speed{-1, 0, 1, 0, 0, 0, 0};
            const std::array dual_gamma{gamma, gamma}, dual_speed{speed, speed};
            transpose.scales.unknown_units = dual_speed;
            transpose.scales.residual_units = dual_gamma;
            transpose.scales.context.cache.matrix = core::NumericalGeneration{70};
            transpose.scales.context.cache.scales = core::ScaleGeneration{71};
            transpose.scales.context.unknown_layout = core::ScopeId{72};
            transpose.scales.context.residual_layout = core::ScopeId{73};
            transpose.rhs_generation = core::RhsGeneration{74};
            transpose.retained_generation = core::NumericalGeneration{75};
            return c::solve_discrete_known_loads(
                boundary, spec, ambient,
                c::KnownLoadAdjoint{weights, transpose, c::Bdf2HistoryPullback::Include,
                                    c::KnownWakeSensitivity::Include},
                resources.action, request, resources.shared, resources.local, resources.kernel,
                plan);
        }
        if (tangent) {
            const auto& zero = tangent->uniform_flow;
            const auto site = [&](std::size_t index) {
                if (motion && motion->geometry) {
                    REQUIRE(motion->geometry->rows.size() == faces.size());
                    REQUIRE(motion->geometry->rows.values()[index]);
                    return *motion->geometry->rows.values()[index];
                }
                const auto query =
                    test_geometry::take(boundary.collocations[index].query.definition());
                const auto position = std::holds_alternative<ae::FreePoint>(query.definition)
                                          ? std::optional{zero}
                                          : std::nullopt;
                return c::CirculationCollocationDirection{faces[index],
                                                          position,
                                                          {zero, zero},
                                                          motion ? motion->rows[index].response
                                                                 : zero};
            };
            const std::array drows{site(1), site(0)};
            const c::DiscreteCirculationDirection variation{tangent->points, tangent->displacements,
                                                            drows, zero};
            auto speeds = edges;
            if (motion)
                speeds = motion->edges;
            else
                for (auto& speed : speeds)
                    speed.velocity = zero;
            const auto state = motion && motion->joint
                                   ? take(motion->joint->loads(spec.circulation))
                                   : c::DiscreteImplicitVectorLoadDirection{
                                         spec.stamp, spec.circulation, variation, speeds, {}};
            auto linear = request;
            linear.rhs_generation = core::RhsGeneration{53};
            linear.retained_generation = core::NumericalGeneration{54};
            return c::solve_discrete_known_loads(
                boundary, spec, ambient,
                c::KnownLoadTangent{state, tangent->flow_time, linear, prior, tangent->history},
                resources.action, request, resources.shared, resources.local, resources.kernel,
                plan);
        }
        return c::solve_discrete_known_loads(boundary, spec, ambient, std::monostate{},
                                             resources.action, request, resources.shared,
                                             resources.local, resources.kernel, plan);
    };
    const auto solve = [&](const c::PgAeroTrial& stage,
                           const c::DiscreteNonpenetrationInput& boundary,
                           const c::DiscreteKnownFlowInput& ambient, std::uint64_t step,
                           const c::FixedBdf2Circulation* stencil = nullptr,
                           const c::DiscreteFreeWakeDirection* tangent = nullptr,
                           const VelocityColumn* motion = nullptr) {
        return take(solve_at(stage, boundary, ambient, step, stencil, tangent, motion));
    };
    auto current = draft;
    current.history = {source.history.parent, transition.history()};
    auto current_flow = resources.parent_flow;
    current_flow.time = take(proof.current.known_flow_time());
    std::optional<c::FixedBdf2Circulation> first_stencil;
    if (startup) {
        const auto prepare = [&](const c::WakeTransportClock& clock,
                                 const c::WakeTransportLimits& caps) {
            return c::FixedBdf2Circulation::prepare_bare_start(clock, transition.material(),
                                                               *startup, caps, plan);
        };
        auto other_clock = proof.clock;
        ++other_clock.destination.step;
        check_failure(prepare(other_clock, proof.birth.limits), core::FailureCode::StaleGeneration);
        auto short_work = proof.birth.limits;
        short_work.maximum_steps = 0;
        check_failure(prepare(proof.clock, short_work), core::FailureCode::ResourceExceeded);
        first_stencil.emplace(take(prepare(proof.clock, proof.birth.limits)));
        auto foreign_parent = current;
        foreign_parent.history.parent = core::AcceptedStateId{1009};
        check_failure(solve_at(proof.current, foreign_parent, current_flow, 1, &*first_stencil),
                      core::FailureCode::StaleGeneration);
    }
    auto current_loads = take(solve_at(proof.current, current, current_flow, 1,
                                       first_stencil ? &*first_stencil : nullptr));
    bind_words(current_loads, current_rows);
    if (startup) {
        const auto& derivative = startup->derivatives();
        const auto& storage = derivative.solved.values().storage();
        const auto* held = std::get_if<numerics::TwoWord<double>>(&storage);
        if (!held)
            FAIL("The qualified initial solution must retain two words");
        const auto initial_gamma = startup->initial().circulation();
        const auto first_geometry = current.contact.geometry();
        if (!first_geometry)
            FAIL("The first BDF2 endpoint must use its checked geometry");
        const auto& solved_geometry = first_geometry->get();
        const auto density = mixed_wake_word(resources.load.density);
        REQUIRE(current_loads.bdf2_rate_count() == initial_gamma.size());
        const auto& retained_start = take(current_loads.bdf2_history()).get();
        const auto h = take(retained_start.step_seconds());
        REQUIRE(h.numerator.size() == 1);
        REQUIRE(h.denominator.size() == 1);
        CHECK(Q{h.numerator[0], h.denominator[0]} ==
              q(proof.clock.clock.intervals.values().front().step));
        std::array sample{take(retained_start.row(0)), take(retained_start.row(1))};
        REQUIRE(retained_start.verify(h, sample, 4096, 100000));
        const auto initial_derivative = std::get<c::InitialCirculationRate>(sample[0].older).value;
        sample[0].older = initial_derivative;
        check_failure(retained_start.verify(h, sample, 4096, 100000),
                      core::FailureCode::StaleGeneration);
        REQUIRE(initial_gamma.size() == faces.size());
        const auto seed = [&](std::size_t i, double gamma, double rate) {
            return c::Bdf2HistoryDirection{initial_gamma[i].face, ae::SingleWord{gamma},
                                           c::InitialCirculationRate{ae::SingleWord{rate}}};
        };
        const std::array history_seed{seed(0, .5, -.25), seed(1, -.25, .125)};
        std::optional<c::DiscreteKnownLoads> history_tangent, history_reverse;
        if (!proof.first_solve) {
            REQUIRE(first_stencil);
            const c::NonpenetrationVector zero{ae::SingleWord{0.}, ae::SingleWord{0.},
                                               ae::SingleWord{0.}};
            std::vector<ae::PointId> ids;
            ids.reserve(12);
            for (std::uint64_t i = 0; i < 12; ++i)
                ids.emplace_back(101 + i);
            const std::vector<c::NonpenetrationVector> displacements(ids.size(), zero);
            const c::DiscreteFreeWakeDirection fixed{ids,  displacements,      {},
                                                     zero, ae::SingleWord{0.}, ae::SingleWord{0.}};
            history_tangent.emplace(take(solve_at(proof.current, current, current_flow, 1,
                                                  &*first_stencil, &fixed, nullptr, history_seed)));
            history_reverse.emplace(take(solve_at(proof.current, current, current_flow, 1,
                                                  &*first_stencil, nullptr, nullptr, {}, true)));

            // A past wake strength is independent of the BDF2 samples in this block.
            // At fixed geometry the solve is affine and force is at most quadratic.
            // Symmetric differences therefore have no truncation term.
            const auto columns = current.history.columns;
            REQUIRE(columns.size() == 2);
            const auto change_strength = [&](std::size_t index, const Q& delta) {
                std::array shifted{columns[0], columns[1]};
                const Q target = mixed_wake_word(shifted[index].strength) + delta;
                const auto high = target.convert_to<double>();
                shifted[index].strength =
                    ae::DoubleWord{high, (target - high).convert_to<double>()};
                CHECK(abs(mixed_wake_word(shifted[index].strength) - target) < Q{1e-30});
                auto moved = current;
                moved.history.columns = shifted;
                return take(solve_at(proof.current, moved, current_flow, 1, &*first_stencil));
            };
            const auto response = [&](const auto& samples) {
                auto varying = fixed;
                varying.history = samples;
                return solve_at(proof.current, current, current_flow, 1, &*first_stencil, &varying);
            };
            CHECK_FALSE(current_loads.wake_strength_dual(0));
            CHECK_FALSE(history_reverse->wake_strength_dual(columns.size()));
            const Q tolerance{1, 1'000'000'000};
            for (std::size_t col = 0; col < columns.size(); ++col) {
                CAPTURE(col);
                std::array directions{columns[0], columns[1]};
                directions[col].strength = ae::DoubleWord{1., 0.};
                directions[1 - col].strength = ae::SingleWord{0.};
                const auto plus = change_strength(col, Q{1, 4});
                const auto minus = change_strength(col, Q{-1, 4});
                const auto derived = take(response(directions));
                const auto dual = take(history_reverse->wake_strength_dual(col));
                REQUIRE(dual.id == columns[col].id);
                auto endpoint_rows = current_rows;
                for (std::size_t i = 0; i < faces.size(); ++i) {
                    const auto bound_seed = take(derived.bound_tangent(i));
                    const auto high = take(plus.bdf2_rate(i));
                    const auto low = take(minus.bdf2_rate(i));
                    REQUIRE(bound_seed.face == high.face);
                    REQUIRE(bound_seed.face == low.face);
                    const Q difference =
                        2 * (mixed_wake_word(high.current) - mixed_wake_word(low.current));
                    CHECK(abs(difference - mixed_wake_word(bound_seed.direction)) < tolerance);
                    const auto k = faces[0] == bound_seed.face ? 0U : 1U;
                    REQUIRE(bound_seed.face == faces[k]);
                    endpoint_rows[k].circulation_direction = bound_seed.direction;
                }
                const auto compare = [&](const auto& left, const auto& right, const auto& value) {
                    const auto [positive, up] = mixed_wake_envelope(left);
                    const auto [negative, down] = mixed_wake_envelope(right);
                    const auto [production, width] = mixed_wake_envelope(value);
                    Q difference = 2 * (positive - negative);
                    CHECK(abs(difference - production) + 2 * (up + down) + width < tolerance);
                    return difference;
                };
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    CAPTURE(axis);
                    const Q dforce =
                        compare(take(plus.total_force())[axis], take(minus.total_force())[axis],
                                take(derived.force_direction())[axis]);
                    compare(take(plus.total_moment())[axis], take(minus.total_moment())[axis],
                            take(derived.moment_direction())[axis]);
                    if (axis == 2) {
                        REQUIRE(abs(dforce) > tolerance);
                        compare(take(plus.total_force())[axis], take(minus.total_force())[axis],
                                dual.value);
                    }
                }
                auto endpoint = current;
                endpoint.collocations = endpoint_rows;
                auto varying = fixed;
                varying.history = directions;
                const auto check_endpoint = [&] {
                    return derived.verify_wake_endpoint(endpoint, &varying, resources.action.steps,
                                                        plan);
                };
                REQUIRE(check_endpoint());
                directions[col].strength = ae::DoubleWord{1., 0x1p-60};
                check_failure(check_endpoint(), core::FailureCode::StaleGeneration);
                directions[col].strength = ae::DoubleWord{1., 0.};
                REQUIRE(check_endpoint());
                if (col == 0) {
                    check_failure(response(std::span{directions}.first(1)),
                                  core::FailureCode::InvalidInput);
                    std::swap(directions[0], directions[1]);
                    check_failure(response(directions), core::FailureCode::InvalidInput);
                }
            }
            const c::ReleasedLoadHistory supplied{transition, current, current_loads};
            const auto steps = resources.action.steps;
            const auto release =
                take(c::released_load_direction(supplied, history_seed, steps, plan));
            REQUIRE(release.size() == columns.size());
            const auto pull = take(c::pullback_released_load_history(
                {transition, current, *history_reverse}, core::Precision::TwoWord, steps, plan));
            REQUIRE(pull.size() == history_seed.size());
            CHECK_FALSE(
                c::pullback_released_load_history(supplied, core::Precision::TwoWord, steps, plan));
            check_failure(c::released_load_direction(supplied, history_seed, 0, plan),
                          core::FailureCode::ResourceExceeded);
            // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop.
            std::stop_source cancel;
            cancel.request_stop();
            check_failure(c::pullback_released_load_history({transition, current, *history_reverse},
                                                            core::Precision::TwoWord, steps, plan,
                                                            cancel.get_token()),
                          core::FailureCode::Cancelled);
            auto swapped = history_seed;
            std::swap(swapped[0], swapped[1]);
            check_failure(c::released_load_direction(supplied, swapped, steps, plan),
                          core::FailureCode::InvalidInput);
            auto stale = current;
            stale.history.parent = core::AcceptedStateId{1009};
            check_failure(c::released_load_direction({transition, stale, current_loads},
                                                     history_seed, steps, plan),
                          core::FailureCode::StaleGeneration);
            auto shared = fixed;
            shared.history = release.values();
            const auto joint = take(solve_at(proof.current, current, current_flow, 1,
                                             &*first_stencil, &shared, nullptr, history_seed));
            // Use the panel order, not the production transfer or its transpose.
            // The 3/4 m chord times 1 m span is verified below from both triangles.
            std::array<Q, 2> expected_gamma{};
            const Q projected_density = density * Q{3, 4};
            REQUIRE(density == 1);
            Q expected_force = projected_density * (Q{-19, 40} + Q{19, 80});
            Q dual_product{}, dual_width{}, release_radius{};
            for (std::size_t col = 0; col < columns.size(); ++col) {
                const auto index = history_seed[0].face == faces[col] ? 0U : 1U;
                const auto& input = history_seed[index];
                REQUIRE(input.face == faces[col]);
                REQUIRE(release.values()[col].id == columns[col].id);
                CHECK(words(release.values()[col].strength) == words(input.previous));
                const Q gamma_step = mixed_wake_word(input.previous);
                const Q rate_step =
                    mixed_wake_word(std::get<c::InitialCirculationRate>(input.older).value);
                const auto plus = change_strength(col, Q{1, 4});
                const auto minus = change_strength(col, Q{-1, 4});
                for (std::size_t row = 0; row < expected_gamma.size(); ++row) {
                    expected_gamma[row] += 2 * gamma_step *
                                           (mixed_wake_word(take(plus.bdf2_rate(row)).current) -
                                            mixed_wake_word(take(minus.bdf2_rate(row)).current));
                }
                const auto [high, up] = mixed_wake_envelope(take(plus.total_force())[2]);
                const auto [low, down] = mixed_wake_envelope(take(minus.total_force())[2]);
                const Q wake = 2 * (high - low);
                expected_force += gamma_step * wake;
                release_radius += abs(gamma_step) * 2 * (up + down);
                REQUIRE(pull.values()[index]);
                const auto& output = *pull.values()[index];
                REQUIRE(output.face == input.face);
                const auto [last, width] = mixed_wake_envelope(output.previous);
                const auto [prior, spread] =
                    mixed_wake_envelope(std::get<c::InitialRateCovector>(output.older).value);
                CHECK(abs(last - (wake - projected_density * 6 / 5)) + width + 2 * (up + down) <
                      tolerance);
                CHECK(abs(prior + projected_density / 2) + spread < tolerance);
                dual_product += gamma_step * last + rate_step * prior;
                dual_width += abs(gamma_step) * width + abs(rate_step) * spread;
            }
            for (std::size_t row = 0; row < expected_gamma.size(); ++row) {
                const auto bound = take(joint.bound_tangent(row));
                REQUIRE(bound.face == history_seed[row].face);
                CHECK(abs(mixed_wake_word(bound.direction) - expected_gamma[row]) < tolerance);
            }
            const auto [actual_force, actual_width] =
                mixed_wake_envelope(take(joint.force_direction())[2]);
            CHECK(abs(actual_force - expected_force) + actual_width + release_radius < tolerance);
            CHECK(abs(actual_force - dual_product) + actual_width + dual_width < tolerance);
            // Hold all induced-strength directions fixed while changing only
            // the earlier sample consumed by the trial's time derivative.
            const c::DiscreteFreeWakeDirection parent_variation{std::span{ids}.first(8),
                                                                std::span{displacements}.first(8),
                                                                {},
                                                                zero,
                                                                ae::SingleWord{0.},
                                                                ae::SingleWord{0.}};
            const c::FreeWakeTrialLimits transport_caps{
                proof.birth.limits,
                proof.birth.limits,
                {resources.action, proof.birth.points.size()}};
            auto past_rows = initial_rows;
            auto past = initial;
            past.collocations = past_rows;
            auto end_rows = current_rows;
            auto end = current;
            end.collocations = end_rows;
            auto direction = history_seed;
            direction[0].previous = ae::DoubleWord{.5, 0.};
            direction[1].previous = ae::DoubleWord{-.25, 0.};
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const auto k = direction[i].face == faces[0] ? 0U : 1U;
                past_rows[k].circulation_direction = direction[i].previous;
            }
            const auto traces = take(c::released_load_direction(supplied, direction, steps, plan));
            auto at_release = fixed;
            at_release.history = traces.values();
            const auto solve_history = [&] {
                return take(solve_at(proof.current, current, current_flow, 1, &*first_stencil,
                                     &at_release, nullptr, direction));
            };
            const auto matching = solve_history();
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const auto bound = take(matching.bound_tangent(i));
                const auto k = bound.face == faces[0] ? 0U : 1U;
                end_rows[k].circulation_direction = bound.direction;
            }
            const auto transport = [&](const c::DiscreteKnownLoads& loads) {
                return c::evaluate_free_wake_trial(
                    typed, proof.clock,
                    {{past, proof.birth.parent.points}, resources.parent_flow, &parent_variation},
                    {{end, proof.birth.points}, current_flow, &fixed}, {}, proof.birth.epoch, {},
                    {initial_loads, loads}, transport_caps, resources.shared, resources.local,
                    resources.kernel, plan);
            };
            const std::array bound_input{
                c::FrozenWakeTrace{ae::P1StrengthId::bound(direction[0].face),
                                   direction[0].previous},
                c::FrozenWakeTrace{ae::P1StrengthId::bound(direction[1].face),
                                   direction[1].previous}};
            const auto checked_steps =
                take(matching.verify_previous_circulation(initial_loads, bound_input, true, steps));
            REQUIRE(checked_steps > 0);
            check_failure(matching.verify_previous_circulation(initial_loads, bound_input, true,
                                                               checked_steps - 1),
                          core::FailureCode::ResourceExceeded);
            check_failure(matching.verify_previous_circulation(initial_loads, bound_input, true,
                                                               steps, cancel.get_token()),
                          core::FailureCode::Cancelled);
            check_failure(
                matching.verify_previous_circulation(initial_loads, bound_input, false, steps),
                core::FailureCode::InvalidInput);
            check_failure(matching.verify_previous_circulation(initial_loads, {}, true, steps),
                          core::FailureCode::StaleGeneration);
            check_failure(matching.verify_previous_circulation(
                              initial_loads, std::span{bound_input}.first(1), true, steps),
                          core::FailureCode::StaleGeneration);
            auto shuffled = bound_input;
            std::swap(shuffled[0], shuffled[1]);
            check_failure(
                matching.verify_previous_circulation(initial_loads, shuffled, true, steps),
                core::FailureCode::StaleGeneration);
            check_failure(
                matching.verify_previous_circulation(current_loads, bound_input, true, steps),
                core::FailureCode::StaleGeneration);
            REQUIRE(transport(matching));
            direction[0].previous = ae::DoubleWord{.5, 0x1p-60};
            const auto changed = solve_history();
            REQUIRE(changed.verify_wake_endpoint(end, &at_release, steps, plan));
            check_failure(transport(changed), core::FailureCode::StaleGeneration);
            REQUIRE(transport(matching));
        }
        for (std::size_t i = 0; i < initial_gamma.size(); ++i) {
            const auto measured = take(current_loads.bdf2_rate(i));
            const auto j = measured.face == faces[0] ? 0U : 1U;
            REQUIRE(measured.face == faces[j]);
            REQUIRE(measured.face == initial_gamma[i].face);
            const auto k = derivative.layout.acceleration + i;
            const Q initial_rate = Q{held->hi.values()[k]} + Q{held->lo.values()[k]};
            const Q gamma0 = mixed_wake_word(initial_rows[j].circulation);
            const Q gamma1 = mixed_wake_word(current_rows[j].circulation);
            CHECK(mixed_wake_word(measured.current) == gamma1);
            CHECK(mixed_wake_word(measured.previous) == gamma0);
            CHECK(mixed_wake_word(std::get<c::InitialCirculationRate>(measured.older).value) ==
                  initial_rate);
            const Q older_taylor = gamma0 - Q{5, 4} * initial_rate;
            const Q independent = (3 * gamma1 - 4 * gamma0 + older_taylor) * Q{2, 5};
            const auto [center, radius] = mixed_wake_envelope(measured.rate);
            CHECK(initial_rate != 0);
            CHECK(abs(center - independent) <= radius);
            CHECK(radius < Q{1, 10'000'000});

            Q vertical_area{0};
            for (std::size_t child = 0; child < 2; ++child) {
                const auto facet = take(current_loads.facet(2 * i + child));
                REQUIRE(facet.face == measured.face);
                std::array<std::array<Q, 3>, 3> coordinates;
                for (std::size_t vertex = 0; vertex < coordinates.size(); ++vertex) {
                    const auto xyz = test_geometry::take(solved_geometry.point_words(
                        facet.vertices[vertex], ae::Configuration::Current));
                    for (std::size_t axis = 0; axis < xyz.size(); ++axis)
                        coordinates[vertex][axis] = mixed_wake_word(xyz[axis]);
                }
                const auto& [x, y, z] = coordinates;
                for (std::size_t axis = 0; axis < facet.force.size(); ++axis) {
                    const auto u = (axis + 1) % 3, v = (axis + 2) % 3;
                    const Q doubled_area =
                        (y[u] - x[u]) * (z[v] - x[v]) - (y[v] - x[v]) * (z[u] - x[u]);
                    const auto [force, error] = mixed_wake_envelope(facet.force[axis]);
                    CHECK(abs(force - density * independent * doubled_area / 2) <= error);
                    CHECK(error < Q{1, 10'000'000});
                    if (axis == 2)
                        vertical_area += doubled_area / 2;
                    if (history_tangent) {
                        const auto variation =
                            take(history_tangent->facet_direction(2 * i + child));
                        const auto [value, width] = mixed_wake_envelope(variation.force[axis]);
                        const Q increment = i == 0 ? Q{-19, 40} : Q{19, 80};
                        CHECK(abs(value - density * doubled_area * increment / 2) <= width);
                        CHECK(width < Q{1, 10'000'000});
                    }
                }
            }
            if (history_reverse) {
                REQUIRE(abs(vertical_area - Q{3, 4}) < Q{1, 100'000'000'000'000LL});
                const auto item = take(history_reverse->history_dual(i));
                REQUIRE(item.face == measured.face);
                const auto [last, width] = mixed_wake_envelope(item.previous);
                const auto [old, spread] =
                    mixed_wake_envelope(std::get<c::InitialRateCovector>(item.older).value);
                CHECK(abs(last + density * vertical_area * 6 / 5) <= width);
                CHECK(abs(old + density * vertical_area / 2) <= spread);
                CHECK(width < Q{1, 10'000'000});
                CHECK(spread < Q{1, 10'000'000});
            }
        }
    }
    if (proof.initial != nullptr) {
        core::ResourcePlan operator_memory{profile};
        check_failure(current_loads.bare_bound_operator(UINT64_C(1000000000000), resources.shared,
                                                        resources.local, resources.kernel,
                                                        operator_memory),
                      core::FailureCode::Unsupported);
        const c::DiscreteFreeWakeLimits slip_limits{resources.action, 2};
        core::ResourcePlan slip_memory{profile};
        const auto slip = [&](std::size_t i, const auto& endpoint, const auto& field,
                              const auto& loads, const auto& limits) {
            return proof.current.trailing_edge_slip(i, endpoint, field, loads, limits,
                                                    resources.shared, resources.local,
                                                    resources.kernel, slip_memory);
        };
        const std::array<ae::ScalarWords, 3> fractions{ae::SingleWord{.25}, ae::SingleWord{.5},
                                                       ae::SingleWord{.75}};
        const auto interior = [&](std::size_t i, std::span<const ae::ScalarWords> parameters,
                                  std::uint64_t maximum_samples) {
            return proof.current.sample_trailing_edge_slip(
                i, current, current_flow, current_loads, parameters, maximum_samples,
                resources.action, resources.shared, resources.local, resources.kernel, slip_memory);
        };
        for (std::size_t i = 0; i < proof.current.trailing_edge_count(); ++i) {
            const auto on_edge = take(slip(i, current, current_flow, current_loads, slip_limits));
            const auto fluid = take(c::evaluate_discrete_free_wake_velocity(
                current, current_flow, on_edge.motion.points, nullptr, {}, slip_limits,
                resources.shared, resources.local, resources.kernel, slip_memory));
            for (std::size_t j = 0; j < on_edge.motion.points.size(); ++j) {
                const auto sample = take(fluid.row(j));
                REQUIRE(sample.owner == on_edge.motion.points[j]);
                for (std::size_t axis = 0; axis < on_edge.slip[j].size(); ++axis) {
                    const auto [fluid_value, fluid_radius] =
                        mixed_wake_envelope(sample.velocity[axis]);
                    const auto [retained_value, retained_radius] =
                        mixed_wake_envelope(on_edge.fluid[j][axis]);
                    CHECK(retained_value == fluid_value);
                    CHECK(retained_radius == fluid_radius);
                    const Q boundary_velocity = i == 1 && axis == 2 ? Q{1} / 4 : Q{0};
                    const auto [center, radius] = mixed_wake_envelope(on_edge.slip[j][axis]);
                    CHECK(abs(center - (fluid_value - boundary_velocity)) <= radius + fluid_radius);
                    CHECK(radius + fluid_radius < Q{1} / 100000000);
                }
            }
            const auto samples = take(interior(i, fractions, fractions.size()));
            REQUIRE(samples.rows.size() == fractions.size());
            CHECK(samples.motion.points == on_edge.motion.points);
            bool nonlinear = false;
            const std::size_t canonical_start = on_edge.motion.transfer.wake_sign == 1 ? 0 : 1;
            for (std::size_t j = 0; j < fractions.size(); ++j) {
                const auto& entry = samples.rows.values()[j];
                if (!entry)
                    FAIL("Every admitted trailing-edge point needs a velocity result");
                const auto& row = *entry;
                const Q t = mixed_wake_word(fractions[j]);
                CHECK(mixed_wake_word(row.canonical_fraction) == t);
                for (std::size_t axis = 0; axis < row.fluid.size(); ++axis) {
                    const auto [fluid_value, fluid_radius] = mixed_wake_envelope(row.fluid[axis]);
                    const auto [value, radius] = mixed_wake_envelope(row.slip[axis]);
                    const Q boundary = i == 1 && axis == 2 ? Q{1} / 4 : Q{0};
                    CHECK(abs(value - (fluid_value - boundary)) <= radius + fluid_radius);
                    CHECK(radius + fluid_radius < Q{1} / 100000000);
                    const auto [left, left_error] =
                        mixed_wake_envelope(on_edge.fluid[canonical_start][axis]);
                    const auto [right, right_error] =
                        mixed_wake_envelope(on_edge.fluid[1 - canonical_start][axis]);
                    const Q affine = left * (1 - t) + right * t;
                    const Q affine_error = left_error * (1 - t) + right_error * t;
                    nonlinear |= abs(fluid_value - affine) > fluid_radius + affine_error;
                }
            }
            CHECK(nonlinear);
            if (i == 1) {
                auto short_steps = slip_limits;
                REQUIRE(on_edge.used_steps > 0);
                short_steps.action.steps = on_edge.used_steps - 1;
                check_failure(slip(i, current, current_flow, current_loads, short_steps),
                              core::FailureCode::ResourceExceeded);
            }
        }
        check_failure(interior(0, fractions, fractions.size() - 1),
                      core::FailureCode::ResourceExceeded);
        const std::array repeated{fractions[1], fractions[1]};
        check_failure(interior(0, repeated, repeated.size()), core::FailureCode::InvalidInput);
        const std::array endpoint_fraction{ae::ScalarWords{ae::SingleWord{0}}};
        check_failure(interior(0, endpoint_fraction, 1), core::FailureCode::InvalidInput);
        check_failure(c::evaluate_discrete_trailing_edge_velocity(
                          current, current_flow, ae::EdgeId{1}, fractions, fractions.size(),
                          resources.action, resources.shared, resources.local, resources.kernel,
                          slip_memory),
                      core::FailureCode::InvalidInput);
        check_failure(slip(0, current, current_flow, initial_loads, slip_limits),
                      core::FailureCode::StaleGeneration);
        auto changed_rows = current_rows;
        changed_rows[0].circulation = ae::SingleWord{99};
        auto changed_current = current;
        changed_current.collocations = changed_rows;
        check_failure(slip(0, changed_current, current_flow, current_loads, slip_limits),
                      core::FailureCode::StaleGeneration);
        auto changed_flow = current_flow;
        changed_flow.time.side = ae::pchip::RequestedSide::Left;
        check_failure(slip(0, current, changed_flow, current_loads, slip_limits),
                      core::FailureCode::StaleGeneration);
    }
    const c::FreeWakeTrialLimits transport_limits{
        proof.birth.limits, proof.birth.limits, {resources.action, proof.birth.points.size()}};
    const auto evaluate = [&](const c::CheckedFreeWakeLoads& checked) {
        return c::evaluate_free_wake_trial(
            typed, proof.clock, {{initial, proof.birth.parent.points}, resources.parent_flow, {}},
            {{current, proof.birth.points}, current_flow, {}}, {}, proof.birth.epoch, {}, checked,
            transport_limits, resources.shared, resources.local, resources.kernel, plan);
    };
    check_failure(evaluate({current_loads, initial_loads}), core::FailureCode::StaleGeneration);
    const auto same_trial = take(evaluate({initial_loads, current_loads}));
    verify_mixed_wake_trapezoid(same_trial, initial, current, proof.birth.points);

    if (proof.first_solve) {
        REQUIRE(startup);
        proof.first_solve({{{initial, proof.birth.parent.points}, resources.parent_flow, {}},
                           initial_loads,
                           std::cref(*startup),
                           panels},
                          resources, transport_limits);
    }

    const auto verify_order = [&](const c::FreeWakeTrial& trial,
                                  std::span<const c::WakeMaterialPoint> points, bool second_step) {
        check_failure(trial.material_row(points.size()), core::FailureCode::InvalidInput);
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto row = take(trial.material_row(i));
            CHECK(row.release == points[i].release);
            if (!axial)
                continue;
            for (std::size_t axis = 0; axis < row.residual.size(); ++axis) {
                CAPTURE(second_step, i, axis);
                const auto [center, radius] = mixed_wake_envelope(row.residual[axis]);
                // At constant axial speed, only the displaced old particle
                // changes rate: 3 (1/8 m) / (2 * 5/4 s) = 3/20 m/s.
                const bool displaced = second_step && proof.advection == MixedAdvection::Shifted &&
                                       points[i].point == ae::PointId{109} && axis == 0;
                const Q expected = displaced ? Q{3} / 20 : Q{0};
                CHECK(abs(center - expected) + radius < Q{1} / 1000000000);
            }
        }
    };
    verify_order(same_trial, proof.birth.points, false);
    check_failure(same_trial.material_position_dual(0), core::FailureCode::InvalidInput);

    std::optional<c::DiscreteKnownLoads> second_loads;
    if (const auto* next = proof.continuation) {
        const auto frontier = next->release.points;
        REQUIRE(frontier.size() == 8);
        const auto& continued = take(next->stage.wake_material()).get();
        REQUIRE(continued.size() == frontier.size());
        CHECK(continued.binding().parent_geometry == trial_material.binding().current_geometry);
        for (std::size_t i = 0; i < frontier.size(); ++i) {
            const auto row = take(continued.row(i));
            CHECK(row.current.point == frontier[i].point);
            CHECK(row.current.release == frontier[i].release);
            CHECK(row.current.wake_facet == frontier[i].wake_facet);
            if (i % 2 == 0) {
                if (row.parent) {
                    const auto& previous = proof.birth.points[i / 2];
                    CHECK(row.parent->point == previous.point);
                    CHECK(row.parent->release == previous.release);
                    CHECK(row.parent->wake_facet == previous.wake_facet);
                } else {
                    FAIL("A retained point must keep the preceding material owner");
                }
            } else {
                CHECK_FALSE(row.parent);
            }
        }
        check_failure(continued.row(frontier.size()), core::FailureCode::InvalidInput);
        std::array next_rows{take(next->stage.collocation(0)), take(next->stage.collocation(1))};
        const std::array next_panels{
            c::DiscreteWakePanel{ae::FacetId{300}, c::AttachedWakeFront{}, ae::P1StrengthId{91}},
            c::DiscreteWakePanel{ae::FacetId{302}, c::AttachedWakeFront{}, ae::P1StrengthId{92}},
            c::DiscreteWakePanel{ae::FacetId{304}, ae::P1StrengthId{91}, ae::P1StrengthId{111}},
            c::DiscreteWakePanel{ae::FacetId{306}, ae::P1StrengthId{92}, ae::P1StrengthId{112}}};
        const auto& contact_next = take(next->stage.contact()).get();
        c::DiscreteNonpenetrationInput boundary{contact_next,
                                                next_rows,
                                                next_panels,
                                                {source.history.parent, {}},
                                                {714, 4},
                                                source.flow_stamp,
                                                p::RequestedSide::Automatic};
        auto next_flow = current_flow;
        next_flow.time = take(next->stage.known_flow_time());
        const auto next_transition = take(c::derive_wake_strength_transition(
            typed, next->clock, {current, proof.birth.points}, current_loads, {boundary, frontier},
            next->release.epoch, next->release.limits, plan));
        REQUIRE(next_transition.history().size() == 4);
        REQUIRE(next_transition.history_material().size() == 4);
        bool retained_low_word = false;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const auto newest = next_transition.history()[i];
            const auto older = next_transition.history()[i + 2];
            CHECK(newest.id == ae::P1StrengthId{91 + i});
            CHECK(older.id == ae::P1StrengthId{111 + i});
            CHECK(words(newest.strength) == words(current_rows[i].circulation));
            CHECK(words(older.strength) == words(transition.history()[i].strength));
            CHECK(next_transition.history_material()[i].epoch == next->release.epoch);
            CHECK(next_transition.history_material()[i + 2].epoch == proof.birth.epoch);
            const auto* pair = std::get_if<ae::DoubleWord>(&older.strength);
            retained_low_word |= pair != nullptr && pair->low != 0.;
        }
        CHECK(retained_low_word == !axial);
        const auto& solved_first = take(current_loads.circulation()).get();
        const auto& solved_initial = take(initial_loads.circulation()).get();
        const auto stencil = take(c::FixedBdf2Circulation::prepare_free_wake(
            next->clock, trial_material, continued, solved_first, solved_initial,
            source.history.parent, next->release.limits, plan));
        boundary.history = {source.history.parent, next_transition.history()};
        auto new_loads = take(solve_at(next->stage, boundary, next_flow, 2, &stencil));
        bind_words(new_loads, next_rows);
        REQUIRE(new_loads.bdf2_rate_count() == faces.size());
        const auto& retained_next = take(new_loads.bdf2_history()).get();
        const std::array next_rates{take(retained_next.row(0)), take(retained_next.row(1))};
        REQUIRE(retained_next.verify(take(retained_next.step_seconds()), next_rates, 4096, 100000));
        std::array<bool, faces.size()> checked_rate{};
        for (std::size_t i = 0; i < checked_rate.size(); ++i) {
            const auto measured = take(new_loads.bdf2_rate(i));
            const auto [center, radius] = mixed_wake_envelope(measured.rate);
            const auto j = measured.face == faces[0] ? 0U : 1U;
            REQUIRE(measured.face == faces[j]);
            CHECK_FALSE(checked_rate[j]);
            checked_rate[j] = true;
            CHECK(mixed_wake_word(measured.current) == mixed_wake_word(next_rows[j].circulation));
            CHECK(mixed_wake_word(measured.previous) ==
                  mixed_wake_word(current_rows[j].circulation));
            CHECK(mixed_wake_word(std::get<ae::ScalarWords>(measured.older)) ==
                  mixed_wake_word(initial_rows[j].circulation));
            const Q rate = (3 * mixed_wake_word(next_rows[j].circulation) -
                            4 * mixed_wake_word(current_rows[j].circulation) +
                            mixed_wake_word(initial_rows[j].circulation)) *
                           2 / 5;
            if (axial) {
                CHECK(mixed_wake_word(initial_rows[j].circulation) == 0);
                CHECK(abs(mixed_wake_word(current_rows[j].circulation)) < Q{1} / 1000000000);
                CHECK(abs(mixed_wake_word(next_rows[j].circulation)) < Q{1} / 1000000000);
                CHECK(abs(rate) < Q{1} / 1000000000);
            } else
                CHECK(rate != 0);
            CHECK(abs(center - rate) <= radius);
        }

        const auto origin = [](const c::WakeMaterialPoint& row) {
            return c::WakeMaterialPoint{row.release, row.release.point, {}};
        };
        const std::array prebirth{origin(proof.birth.points[0]), origin(proof.birth.points[1]),
                                  origin(proof.birth.points[2]), origin(proof.birth.points[3])};
        if (!same_trial.trapezoid)
            FAIL("The first checked trial must supply the points' actual birth history");
        const c::WakeMaterialSnapshot older{initial.contact, prebirth, &*same_trial.trapezoid};
        const c::FreeWakeTrialLimits step_caps{
            next->release.limits, next->release.limits, {resources.action, frontier.size()}};
        if (next->dynamic) {
            next->dynamic({{{current, proof.birth.points}, current_flow, {}},
                           current_loads,
                           c::PgMixedEarlier{trial_material, older, solved_initial},
                           next_panels},
                          resources, step_caps, initial);
            return {std::move(current_loads), std::move(new_loads)};
        }
        {
            // At the second release only the new bands inherit the first-step
            // circulation. The previously detached coefficients are independent.
            const std::array parent_seed{
                c::Bdf2HistoryDirection{next_rates[0].face, ae::DoubleWord{.5, 0x1p-62},
                                        ae::ScalarWords{ae::SingleWord{-.25}}},
                c::Bdf2HistoryDirection{next_rates[1].face, ae::DoubleWord{-.25, 0x1p-63},
                                        ae::ScalarWords{ae::SingleWord{.125}}}};
            const auto steps = resources.action.steps;
            const auto mapped = take(c::released_load_direction(
                {next_transition, boundary, new_loads}, parent_seed, steps, plan));
            REQUIRE(mapped.size() == 4);
            check_failure(c::released_load_direction({transition, boundary, new_loads}, parent_seed,
                                                     steps, plan),
                          core::FailureCode::StaleGeneration);
            auto wrong_seed = parent_seed;
            wrong_seed[0].older = c::InitialCirculationRate{ae::SingleWord{-.25}};
            check_failure(c::released_load_direction({next_transition, boundary, new_loads},
                                                     wrong_seed, steps, plan),
                          core::FailureCode::InvalidInput);
            const auto backward = take(solve_at(next->stage, boundary, next_flow, 2, &stencil,
                                                nullptr, nullptr, {}, true));
            const auto sum = take(c::pullback_released_load_history(
                {next_transition, boundary, backward}, core::Precision::TwoWord, steps, plan));
            for (std::size_t col = 0; col < faces.size(); ++col) {
                const auto index = parent_seed[0].face == faces[col] ? 0U : 1U;
                REQUIRE(parent_seed[index].face == faces[col]);
                CHECK(mapped.values()[col].id == ae::P1StrengthId{91 + col});
                CHECK(words(mapped.values()[col].strength) == words(parent_seed[index].previous));
                CHECK(mapped.values()[col + 2].id == ae::P1StrengthId{111 + col});
                CHECK(mixed_wake_word(mapped.values()[col + 2].strength) == 0);
                REQUIRE(sum.values()[index]);
                const auto& row = *sum.values()[index];
                REQUIRE(row.face == faces[col]);
                const auto direct = take(backward.history_dual(index));
                const auto wake = take(backward.wake_strength_dual(col));
                REQUIRE(wake.id == ae::P1StrengthId{91 + col});
                const auto [combined, width] = mixed_wake_envelope(row.previous);
                const auto [time_part, time_width] = mixed_wake_envelope(direct.previous);
                const auto [induced, wake_width] = mixed_wake_envelope(wake.value);
                CHECK(abs(combined - time_part - induced) + width + time_width + wake_width <
                      Q{1, 1'000'000'000});
                CHECK(mixed_wake_envelope(std::get<ae::ScaledEnclosure>(row.older)) ==
                      mixed_wake_envelope(std::get<ae::ScaledEnclosure>(direct.older)));
            }
        }
        const auto evaluate_second = [&](const c::WakeMaterialSnapshot& origin_history) {
            return c::evaluate_free_wake_trial(
                typed, next->clock, {{current, proof.birth.points}, current_flow, {}},
                {{boundary, frontier}, next_flow, {}}, {&origin_history, {}}, next->release.epoch,
                {}, {current_loads, new_loads}, step_caps, resources.shared, resources.local,
                resources.kernel, plan);
        };
        const c::WakeMaterialSnapshot unwitnessed{initial.contact, prebirth};
        check_failure(evaluate_second(unwitnessed), core::FailureCode::InvalidInput);
        const auto vector = [](double a, double b, double z) -> c::NonpenetrationVector {
            return {ae::SingleWord{a}, ae::SingleWord{b}, ae::SingleWord{z}};
        };
        const auto zero = vector(0., 0., 0.);
        std::vector<ae::PointId> ids;
        std::vector<c::NonpenetrationVector> displacements, seeds;
        for (std::uint64_t i = 0; i < 16; ++i) {
            ids.emplace_back(101 + i);
            const auto q = static_cast<double>(i + 1);
            displacements.push_back(i < 8 ? zero : vector(q / 32., -q / 64., 1. / 8.));
            if (i < 8)
                seeds.push_back(vector(q / 8., (q - 4.) / 8., -q / 16.));
        }
        const std::array history_zero{zero, zero, zero, zero};
        const c::DiscreteFreeWakeDirection perturbation{
            ids, displacements, {}, zero, ae::SingleWord{0.}, ae::SingleWord{0.}};
        const auto differentiated = [&](std::span<const c::NonpenetrationVector> weights) {
            return c::evaluate_free_wake_trial(
                typed, next->clock, {{current, proof.birth.points}, current_flow, {}},
                {{boundary, frontier}, next_flow, &perturbation},
                {&older, {history_zero, history_zero}}, next->release.epoch, weights,
                {current_loads, new_loads}, step_caps, resources.shared, resources.local,
                resources.kernel, plan);
        };
        check_failure(differentiated(std::span{seeds}.first(7)), core::FailureCode::InvalidInput);
        const auto nominal = take(evaluate_second(older));
        check_failure(nominal.material_position_dual(0), core::FailureCode::InvalidInput);
        auto second = take(differentiated(seeds));
        for (std::size_t i = 0; i < frontier.size(); ++i) {
            const auto plain = take(nominal.material_row(i));
            const auto seeded = take(second.material_row(i));
            CHECK_FALSE(plain.direction);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                CHECK(mixed_wake_envelope(plain.residual[axis]) ==
                      mixed_wake_envelope(seeded.residual[axis]));
            }
        }
        verify_mixed_position_action(second, frontier, perturbation, seeds, axial);
        verify_order(second, frontier, true);
        const std::array new_material{frontier[1], frontier[3], frontier[5], frontier[7]};
        const std::array retained{frontier[0], frontier[2], frontier[4], frontier[6]};
        verify_mixed_wake_trapezoid(second, current, boundary, new_material);
        verify_mixed_wake_bdf2(second, initial, current, boundary, retained);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source interrupted;
        REQUIRE(interrupted.request_stop());
        const auto speed_column = [&](double amplitude, std::uint64_t generation) {
            const auto perturbed = next->update({}, generation, amplitude, 0.);
            const auto difference = [](const c::NonpenetrationVector& moved,
                                       const c::NonpenetrationVector& base) {
                auto result = moved;
                for (std::size_t k = 0; k < 3; ++k) {
                    const Q change = mixed_wake_word(moved[k]) - mixed_wake_word(base[k]);
                    const double high = change.convert_to<double>();
                    REQUIRE(Q{high} == change);
                    result[k] = ae::SingleWord{high};
                }
                return result;
            };
            const auto site = [&](std::size_t i) {
                const auto row = take(perturbed.collocation(i));
                const auto nominal_row = take(next->stage.collocation(i));
                REQUIRE(row.facet == nominal_row.facet);
                return c::WakeKinematicVelocity{row.facet,
                                                difference(row.velocity, nominal_row.velocity)};
            };
            VelocityColumn result{{site(0), site(1)}, {}};
            for (std::size_t i = 0; i < perturbed.midpoint_count(); ++i) {
                const auto edge = take(perturbed.midpoint(i));
                const auto base = take(next->stage.midpoint(i));
                REQUIRE(edge.edge == base.edge);
                result.edges.emplace_back(edge.edge, difference(edge.velocity, base.velocity));
            }
            for (const auto& value : result.rows[1].response)
                CHECK(mixed_wake_word(value) == 0);
            return result;
        };
        const auto structural_column = [&](const c::PgAeroTrial& stage,
                                           const c::PgAeroMotion& projected,
                                           std::vector<c::NonpenetrationVector>& shift) {
            REQUIRE(projected.vertices.size() == 4);
            for (const auto& entry : projected.vertices.values()) {
                REQUIRE(entry);
                const auto found = std::ranges::find(ids, entry->point);
                REQUIRE(found != ids.end());
                shift.at(static_cast<std::size_t>(found - ids.begin())) = entry->displacement;
            }
            REQUIRE(projected.rows.size() == faces.size());
            const auto row = [&](std::size_t i) {
                REQUIRE(projected.rows.values()[i]);
                const auto& item = *projected.rows.values()[i];
                REQUIRE(item.face == faces[i]);
                return c::WakeKinematicVelocity{take(stage.collocation(i)).facet, item.velocity};
            };
            VelocityColumn response{{row(0), row(1)}, {}, &projected};
            REQUIRE(stage.midpoint_count() == projected.midpoints.size());
            for (const auto& edge : projected.midpoints.values()) {
                REQUIRE(edge);
                response.edges.push_back(*edge);
            }
            return response;
        };
        std::optional<VelocityColumn> velocity_mode;
        if (next->kinematic)
            velocity_mode.emplace(speed_column(1., 41));
        struct SpeedResult {
            OriginalWakeWork original;
            std::array<Q, 2> circulation{};
            std::array<std::pair<Q, Q>, 3> force{};
        };
        const auto sample = [&](const c::PgAeroTrial& stage, MixedCorrection input = {},
                                std::optional<c::WakePositionAction>* system = nullptr,
                                std::span<const ae::ScalarWords> gamma = {},
                                const VelocityColumn* motion = nullptr,
                                SpeedResult* measured = nullptr) {
            std::array rows{take(stage.collocation(0)), take(stage.collocation(1))};
            const auto& moved = take(stage.contact()).get();
            const auto active = moved.geometry();
            REQUIRE(active);
            const auto generation = active->get().context().current.value();
            const c::DiscreteNonpenetrationInput data{moved,
                                                      rows,
                                                      next_panels,
                                                      boundary.history,
                                                      {714, generation},
                                                      boundary.flow_stamp,
                                                      boundary.flow_side};
            auto ambient = next_flow;
            ambient.time = take(stage.known_flow_time());
            const auto history = take(c::FixedBdf2Circulation::prepare_free_wake(
                next->clock, trial_material, take(stage.wake_material()).get(), solved_first,
                solved_initial, source.history.parent, next->release.limits, plan));
            auto tangent = perturbation;
            tangent.displacements = input;
            if (motion && motion->joint) {
                tangent = take(motion->joint->wake());
                REQUIRE(std::ranges::equal(tangent.points, ids));
                REQUIRE(tangent.displacements.size() == input.size());
                for (std::size_t index = 0; index < input.size(); ++index)
                    for (std::size_t k = 0; k < 3; ++k)
                        CHECK(mixed_wake_word(tangent.displacements[index][k]) ==
                              mixed_wake_word(input[index][k]));
            }
            const auto* delta = input.empty() ? nullptr : &tangent;
            auto loads = solve(stage, data, ambient, 2, &history, delta, motion);
            if (measured) {
                if (delta && &stage != &next->stage) {
                    check_failure(next->routes.pullback_direction(
                                      loads, 0, resources.patch, resources.projection,
                                      resources.preparation, resources.apply, plan),
                                  core::FailureCode::StaleGeneration);
                    const auto changed = next->bind_loads(stage);
                    measured->original = original_wake_work(loads, changed, resources, true, plan);
                    if (next->displacement && motion && motion->joint && generation == 80)
                        next->balance(loads, changed, resources);
                } else {
                    measured->original =
                        original_wake_work(loads, next->routes, resources, delta != nullptr, plan);
                }
                const auto force =
                    delta ? take(loads.force_direction()) : take(loads.total_force());
                for (std::size_t k = 0; k < 3; ++k)
                    measured->force[k] = mixed_wake_envelope(force[k]);
            }
            const auto& circulation = take(loads.circulation()).get();
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const auto [value, radius] =
                    mixed_wake_envelope(take(circulation.row(i)).original_residual);
                REQUIRE(abs(value) + radius < Q{1} / 100000000000);
                if (delta) {
                    const auto item = take(loads.bound_tangent(i));
                    REQUIRE(item.face == faces[1 - i]);
                    rows[1 - i].circulation_direction = item.direction;
                    if (!gamma.empty())
                        CHECK(abs(mixed_wake_word(gamma[i]) - mixed_wake_word(item.direction)) <
                              Q{1e-11});
                }
            }
            bind_words(loads, rows);
            if (measured) {
                for (std::size_t i = 0; i < rows.size(); ++i)
                    measured->circulation[i] = mixed_wake_word(delta ? rows[i].circulation_direction
                                                                     : rows[i].circulation);
            }
            if (system) {
                auto context = wake_linear_context(active->get().context());
                if (velocity_mode)
                    context.cache.matrix = core::NumericalGeneration{88};
                auto key = context.cache;
                key.matrix = core::NumericalGeneration{91};
                std::span<const c::WakeKinematicVelocity> mode{};
                std::optional<std::array<c::WakeKinematicVelocity, 2>> live;
                if (velocity_mode) {
                    const auto basis = next->project(stage, 0., 1.);
                    REQUIRE(basis.rows.size() == faces.size());
                    const auto entry = [&](std::size_t i) {
                        REQUIRE(basis.rows.values()[i]);
                        const auto& site = *basis.rows.values()[i];
                        REQUIRE(site.face == faces[i]);
                        return c::WakeKinematicVelocity{rows[i].facet, site.velocity};
                    };
                    live.emplace(std::array{entry(0), entry(1)});
                    mode = *live;
                }
                const auto build = [&](const auto& target_context, const auto& caps,
                                       const std::stop_token& stop = {}) {
                    return c::WakePositionAction::prepare(
                        data, ambient, loads, take(stage.wake_material()).get(), next->clock, caps,
                        {target_context, key}, resources.shared, resources.local, resources.kernel,
                        plan, stop, mode);
                };
                auto stale = context;
                stale.cache.geometry = core::GeometryGeneration{generation + 1};
                check_failure(build(stale, step_caps), core::FailureCode::StaleGeneration);
                auto limited = step_caps;
                limited.transport.maximum_particles = frontier.size() - 1;
                check_failure(build(context, limited), core::FailureCode::ResourceExceeded);
                check_failure(build(context, step_caps, interrupted.get_token()),
                              core::FailureCode::Cancelled);
                if (velocity_mode) {
                    mode = mode.first(1);
                    check_failure(build(context, step_caps), core::FailureCode::InvalidInput);
                    auto exchanged = *live;
                    std::ranges::reverse(exchanged);
                    mode = exchanged;
                    check_failure(build(context, step_caps), core::FailureCode::StaleGeneration);
                    if (generation == 44) {
                        const auto& unit = *live;
                        const std::array repeated{unit[0], unit[1], unit[0], unit[1]};
                        mode = repeated;
                        auto paired_context = context;
                        paired_context.cache.matrix = core::NumericalGeneration{89};
                        const auto paired = take(build(paired_context, step_caps));
                        REQUIRE(paired.order() == wake_order + 4);
                        std::array<double, wake_order + 4> coefficients{}, high_parts{},
                            low_parts{}, bounds{};
                        coefficients[wake_order + 2] = 1.;
                        coefficients[wake_order + 3] = -1.;
                        REQUIRE(paired.apply_word(coefficients, high_parts, low_parts, bounds));
                        for (std::size_t j = 0; j < coefficients.size(); ++j)
                            CHECK(abs(Q{high_parts[j]} + Q{low_parts[j]} - Q{coefficients[j]}) +
                                      Q{bounds[j]} <
                                  Q{1e-11});
                    }
                    mode = *live;
                }
                system->emplace(take(build(context, step_caps)));
            }
            auto transported = take(c::evaluate_free_wake_trial(
                typed, next->clock, {{current, proof.birth.points}, current_flow, {}},
                {{data, frontier}, ambient, delta},
                {&older, delta ? c::WakeTransportHistoryDirection{history_zero, history_zero}
                               : c::WakeTransportHistoryDirection{}},
                next->release.epoch, {}, {current_loads, loads}, step_caps, resources.shared,
                resources.local, resources.kernel, plan));
            return std::pair{std::array{mixed_wake_word(rows[0].circulation),
                                        mixed_wake_word(rows[1].circulation)},
                             std::move(transported)};
        };
        const Q tolerance = Q{1} / 1000000000;
        check_failure(nominal.material_correction(frontier.size(), 10000),
                      core::FailureCode::InvalidInput);
        check_failure(nominal.material_correction(0, 1), core::FailureCode::ResourceExceeded);
        check_failure(nominal.material_correction(0, 10000, interrupted.get_token()),
                      core::FailureCode::Cancelled);
        if (proof.advection != MixedAdvection::Axial) {
            auto shifts = displacements;
            const auto check_defect = [&](const c::FreeWakeTrial& trial, std::size_t i) {
                const auto row = take(trial.material_row(i));
                const auto result = take(trial.material_correction(i, 10000));
                CHECK(result.release == frontier[i].release);
                const Q factor = i % 2 == 0 ? Q{5} / 6 : Q{5} / 4;
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto [r, e] = mixed_wake_envelope(row.residual[k]);
                    const auto [j, w] = row.direction ? mixed_wake_envelope((*row.direction)[k])
                                                      : std::pair<Q, Q>{};
                    const auto [value, width] = mixed_wake_envelope(result.defect[k]);
                    const auto [delta, radius] = mixed_wake_envelope(result.displacement[k]);
                    CHECK(abs(value - (r + j)) + e + w <= width);
                    CHECK(abs(delta + factor * (r + j)) + factor * (e + w) <= radius);
                    CHECK(width < tolerance);
                    CHECK(radius < tolerance);
                }
                return result;
            };
            for (std::size_t i = 0; i < frontier.size(); ++i) {
                const auto result = check_defect(nominal, i);
                const auto pos = std::ranges::find(ids, frontier[i].point);
                REQUIRE(pos != ids.end());
                auto& target = shifts.at(static_cast<std::size_t>(pos - ids.begin()));
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto [delta, radius] = mixed_wake_envelope(result.displacement[k]);
                    const double hi = delta.convert_to<double>();
                    const Q remainder = delta - Q{hi};
                    target[k] = ae::DoubleWord{hi, remainder.convert_to<double>()};
                    REQUIRE(mixed_wake_word(target[k]) == delta);
                    if (axial) {
                        const Q expected =
                            frontier[i].point == ae::PointId{109} && k == 0 ? -Q{1} / 8 : Q{0};
                        CHECK(abs(delta - expected) + radius < tolerance);
                    }
                }
            }
            const auto action = [&](MixedCorrection input) {
                auto candidate = perturbation;
                candidate.displacements = input;
                const auto linear =
                    solve(next->stage, boundary, next_flow, 2, &stencil, &candidate);
                bool circulation_changes = false;
                for (std::size_t i = 0; i < faces.size(); ++i) {
                    const auto item = take(linear.bound_tangent(i));
                    REQUIRE(item.face == faces[1 - i]);
                    next_rows[1 - i].circulation_direction = item.direction;
                    circulation_changes |= abs(mixed_wake_word(item.direction)) > tolerance;
                }

                auto trial = take(c::evaluate_free_wake_trial(
                    typed, next->clock, {{current, proof.birth.points}, current_flow, {}},
                    {{boundary, frontier}, next_flow, &candidate},
                    {&older, {history_zero, history_zero}}, next->release.epoch, {},
                    {current_loads, linear}, step_caps, resources.shared, resources.local,
                    resources.kernel, plan));
                return std::pair{std::move(trial), circulation_changes};
            };
            const auto [updated, changed] = action(shifts);
            CHECK(changed == !axial);
            bool unresolved = false;
            for (std::size_t i = 0; i < frontier.size(); ++i) {
                const auto result = check_defect(updated, i);
                for (const auto& component : result.defect) {
                    const auto [value, radius] = mixed_wake_envelope(component);
                    if (axial)
                        CHECK(abs(value) + radius < tolerance);
                    unresolved |= abs(value) > tolerance + radius;
                }
            }
            CHECK(unresolved == !axial);
            if (next->iterate) {
                std::vector<c::NonpenetrationVector> cumulative(ids.size(), zero);
                std::optional<c::PgAeroTrial> advanced;
                std::optional<double> velocity_error;
                if (velocity_mode) {
                    const std::vector<c::NonpenetrationVector> fixed(ids.size(), zero);
                    constexpr double perturb = 1. / 16.;
                    SpeedResult high, low, derivative;
                    const auto upper =
                        sample(next->update({}, 42, perturb, 0.), {}, nullptr, {}, nullptr, &high);
                    const auto lower =
                        sample(next->update({}, 43, -perturb, 0.), {}, nullptr, {}, nullptr, &low);
                    const auto tangent =
                        sample(next->stage, fixed, nullptr, {}, &*velocity_mode, &derivative);
                    verify_original_wake_work(high.original, low.original, derivative.original,
                                              perturb);
                    for (std::size_t i = 0; i < faces.size(); ++i) {
                        const Q difference = (high.circulation[i] - low.circulation[i]) * 8;
                        CHECK(abs(difference - derivative.circulation[i]) < tolerance);
                    }
                    CHECK(abs(derivative.circulation[0]) > Q{1} / 100);
                    CHECK(abs(derivative.force[2].first) > Q{1} / 100);
                    const auto compare = [&](const auto& up, const auto& down, const auto& test) {
                        const Q error = abs((up.first - down.first) * 8 - test.first) +
                                        8 * (up.second + down.second) + test.second;
                        CHECK(error < tolerance);
                    };
                    for (std::size_t k = 0; k < 3; ++k)
                        compare(high.force[k], low.force[k], derivative.force[k]);
                    for (std::size_t i = 0; i < frontier.size(); ++i) {
                        const auto up = take(upper.second.material_row(i));
                        const auto down = take(lower.second.material_row(i));
                        const auto test = take(tangent.second.material_row(i));
                        REQUIRE(test.direction);
                        for (std::size_t k = 0; k < 3; ++k)
                            compare(mixed_wake_envelope(up.residual[k]),
                                    mixed_wake_envelope(down.residual[k]),
                                    mixed_wake_envelope((*test.direction)[k]));
                    }
                    const auto unit_speed = next->project(next->stage, 0., 1.);
                    REQUIRE(unit_speed.rows.size() == faces.size());
                    for (std::size_t i = 0; i < faces.size(); ++i) {
                        REQUIRE(unit_speed.rows.values()[i]);
                        const auto& actual = *unit_speed.rows.values()[i];
                        REQUIRE(actual.face == faces[i]);
                        for (std::size_t k = 0; k < 3; ++k)
                            CHECK(mixed_wake_word(actual.velocity[k]) ==
                                  mixed_wake_word(velocity_mode->rows[i].response[k]));
                    }
                    REQUIRE(unit_speed.midpoints.size() == velocity_mode->edges.size());
                    for (std::size_t i = 0; i < unit_speed.midpoints.size(); ++i) {
                        REQUIRE(unit_speed.midpoints.values()[i]);
                        const auto& edge = *unit_speed.midpoints.values()[i];
                        REQUIRE(edge.edge == velocity_mode->edges[i].edge);
                        for (std::size_t k = 0; k < 3; ++k)
                            CHECK(mixed_wake_word(edge.velocity[k]) ==
                                  mixed_wake_word(velocity_mode->edges[i].velocity[k]));
                    }
                    const auto deformation = next->project(next->stage, 1., 0.);
                    auto variation = fixed;
                    const auto structural = structural_column(next->stage, deformation, variation);
                    for (const auto& entry : deformation.vertices.values()) {
                        const bool leading =
                            entry->point == ae::PointId{101} || entry->point == ae::PointId{102};
                        CHECK(abs(mixed_wake_word(entry->displacement[2]) -
                                  (leading ? Q{3} / 4 : Q{3} / 2)) < tolerance);
                    }
                    SpeedResult shape;
                    const auto projected =
                        sample(next->stage, variation, nullptr, {}, &structural, &shape);
                    CHECK(abs(shape.circulation[0]) > Q{1} / 100);
                    CHECK(abs(shape.force[2].first) > Q{1} / 100);
                    for (const auto level : {0U, 1U}) {
                        CAPTURE(level);
                        const double h = level == 0 ? 0x1p-16 : 0x1p-17;
                        SpeedResult positive, negative;
                        const auto up = sample(next->update({}, 70 + 2 * level, 0., h), {}, nullptr,
                                               {}, nullptr, &positive);
                        const auto down = sample(next->update({}, 71 + 2 * level, 0., -h), {},
                                                 nullptr, {}, nullptr, &negative);
                        verify_original_wake_work(positive.original, negative.original,
                                                  shape.original, h);
                        const auto compare_shape = [&](const auto& left, const auto& right,
                                                       const auto& analytic) {
                            const Q distance =
                                abs((left.first - right.first) / (2 * Q{h}) - analytic.first) +
                                (left.second + right.second) / (2 * Q{h}) + analytic.second;
                            CHECK(distance < tolerance);
                        };
                        for (std::size_t i = 0; i < faces.size(); ++i)
                            compare_shape(std::pair{positive.circulation[i], Q{0}},
                                          std::pair{negative.circulation[i], Q{0}},
                                          std::pair{shape.circulation[i], Q{0}});
                        for (std::size_t k = 0; k < 3; ++k)
                            compare_shape(positive.force[k], negative.force[k], shape.force[k]);
                        for (std::size_t i = 0; i < frontier.size(); ++i) {
                            const auto up_row = take(up.second.material_row(i));
                            const auto down_row = take(down.second.material_row(i));
                            const auto shape_row = take(projected.second.material_row(i));
                            REQUIRE(shape_row.direction);
                            for (std::size_t k = 0; k < 3; ++k)
                                compare_shape(mixed_wake_envelope(up_row.residual[k]),
                                              mixed_wake_envelope(down_row.residual[k]),
                                              mixed_wake_envelope((*shape_row.direction)[k]));
                        }
                    }
                    velocity_error = 1. / 8.;
                    advanced.emplace(next->update({}, 44, *velocity_error, 0.));
                    const auto initial_speed = take(advanced->collocation(0));
                    CHECK(abs(mixed_wake_word(initial_speed.velocity[2])) > Q{1} / 16);
                    for (std::size_t k = 0; k < 3; ++k)
                        CHECK(abs(mixed_wake_word(initial_speed.velocity[k]) -
                                  Q{*velocity_error} *
                                      mixed_wake_word(velocity_mode->rows[0].response[k])) <
                              tolerance);
                }
                constexpr double initial_bend = 1. / 32.;
                if (next->displacement)
                    advanced.emplace(next->update({}, 80, 0., initial_bend));
                bool converged = false;
                for (std::uint64_t step = 0; step < 6; ++step) {
                    CAPTURE(step);
                    const auto& stage = advanced ? *advanced : next->stage;
                    const auto column = [&](std::size_t j) {
                        const auto pos = std::ranges::find(ids, frontier[j / 3].point);
                        REQUIRE(pos != ids.end());
                        return static_cast<std::size_t>(pos - ids.begin());
                    };
                    std::vector<c::NonpenetrationVector> direction(ids.size(), zero);
                    std::vector<ae::ScalarWords> correction, gamma;
                    std::optional<VelocityColumn> structural_step;
                    std::optional<c::PgAeroMotion> bending;
                    double endpoint_bend = 0., speed_change = 0.;
                    if (next->coupled) {
                        std::optional<c::WakePositionAction> system;
                        const auto state = sample(stage, {}, &system);
                        REQUIRE(system);
                        // With endpoint speed held at zero, eliminate D_h q = 0 exactly.
                        // Hold the two past positions fixed. Solve for the bound response
                        // to the imposed position increment before the remaining 26 columns.
                        std::optional<c::FreeWakeTrial> imposed;
                        SpeedResult lifted;
                        if (next->displacement && step == 0) {
                            const Q kinematic_residual = Q{6} * Q{initial_bend} / 5;
                            const Q dq = -Q{5} * kinematic_residual / 6;
                            const double bend_change = dq.convert_to<double>();
                            REQUIRE(Q{bend_change} == dq);
                            endpoint_bend = initial_bend + bend_change;
                            REQUIRE(kinematic_residual + Q{6} * Q{bend_change} / 5 == 0);
                            bending.emplace(next->project(stage, bend_change, 0.));
                            structural_step.emplace(structural_column(stage, *bending, direction));
                            auto projection =
                                sample(stage, direction, nullptr, {}, &*structural_step, &lifted);
                            CHECK(abs(lifted.circulation[0]) > tolerance);
                            // Differentiate along the actual eliminated correction at the
                            // displaced trial. The two endpoint increments are +/- 2^-16 m.
                            constexpr double fraction = 0x1p-11;
                            SpeedResult positive, negative;
                            (void)sample(
                                next->update({}, 90, 0., initial_bend + fraction * bend_change), {},
                                nullptr, {}, nullptr, &positive);
                            (void)sample(
                                next->update({}, 91, 0., initial_bend - fraction * bend_change), {},
                                nullptr, {}, nullptr, &negative);
                            verify_original_wake_work(positive.original, negative.original,
                                                      lifted.original, fraction);
                            imposed.emplace(std::move(projection.second));
                            bool changed_rhs = false;
                            for (std::size_t i = 0; i < frontier.size(); ++i) {
                                const auto row = take(imposed->material_row(i));
                                REQUIRE(row.direction);
                                REQUIRE(row.release == take(state.second.material_row(i)).release);
                                for (const auto& term : *row.direction) {
                                    const auto [value, radius] = mixed_wake_envelope(term);
                                    changed_rhs |= abs(value) > tolerance + radius;
                                }
                            }
                            CHECK(changed_rhs);
                        }
                        const auto joint =
                            solve_joint_wake(*system, state.second, plan, velocity_error,
                                             imposed ? &*imposed : nullptr);
                        if (velocity_error) {
                            const auto change = mixed_wake_word(joint.back()).convert_to<double>();
                            speed_change = change;
                            *velocity_error += change;
                            REQUIRE(std::abs(*velocity_error) < 1e-22);
                            structural_step.emplace(speed_column(change, 50 + step));
                        }
                        gamma.assign(joint.begin(), joint.begin() + 2);
                        if (imposed) {
                            for (std::size_t i = 0; i < faces.size(); ++i) {
                                const Q restored =
                                    mixed_wake_word(gamma[i]) + lifted.circulation[1 - i];
                                const auto high = restored.convert_to<double>();
                                const Q low = restored - Q{high};
                                gamma[i] = ae::DoubleWord{high, low.convert_to<double>()};
                                REQUIRE(abs(restored - mixed_wake_word(gamma[i])) < Q{1e-24});
                            }
                        }
                        correction.assign(joint.begin() + 2, joint.begin() + 2 + wake_order);
                    } else {
                        std::array<double, wake_order * wake_order> jacobian{};
                        std::array<double, wake_order> rhs{};
                        const auto project = [](const ae::ScaledEnclosure& component) {
                            const auto [value, radius] = mixed_wake_envelope(component);
                            const double rounded = value.convert_to<double>();
                            REQUIRE(abs(value - Q{rounded}) + radius < Q{1} / 1000000000000);
                            return rounded;
                        };
                        for (std::size_t j = 0; j < wake_order; ++j) {
                            CAPTURE(j);
                            auto& component = direction.at(column(j))[j % 3];
                            component = ae::SingleWord{1.};
                            const auto basis = sample(stage, direction);
                            component = ae::SingleWord{0.};
                            for (std::size_t i = 0; i < frontier.size(); ++i) {
                                const auto row = take(basis.second.material_row(i));
                                REQUIRE(row.release == frontier[i].release);
                                if (!row.direction)
                                    FAIL("Missing Schur column");
                                for (std::size_t k = 0; k < 3; ++k) {
                                    const auto index = 3 * i + k;
                                    jacobian[wake_order * j + index] = project((*row.direction)[k]);
                                    if (j == 0)
                                        rhs[index] = -project(row.residual[k]);
                                    else
                                        REQUIRE(rhs[index] == -project(row.residual[k]));
                                }
                            }
                        }
                        const auto geometry = take(stage.contact()).get().geometry();
                        REQUIRE(geometry);
                        correction =
                            solve_wake_schur(jacobian, rhs, geometry->get().context(), plan);
                        for (std::size_t i = 0; i < wake_order; ++i) {
                            Q defect = -Q{rhs[i]};
                            for (std::size_t j = 0; j < wake_order; ++j)
                                defect += Q{jacobian[wake_order * j + i]} *
                                          mixed_wake_word(correction[j]);
                            CHECK(abs(defect) <= Q{1e-24});
                        }
                    }
                    for (std::size_t j = 0; j < wake_order; ++j)
                        direction.at(column(j))[j % 3] = correction[j];
                    std::optional<c::PgWakeDirection> composite;
                    SpeedResult combined;
                    if (structural_step) {
                        std::vector<c::PgWakeIncrement> increments;
                        increments.reserve(frontier.size());
                        for (std::size_t i = 0; i < frontier.size(); ++i) {
                            increments.emplace_back(frontier[i].release, frontier[i].point,
                                                    direction.at(column(3 * i)));
                        }
                        const auto bend_change =
                            next->displacement && step == 0 ? endpoint_bend - initial_bend : 0.;
                        composite.emplace(
                            next->compose(stage, bend_change, speed_change, increments));
                        structural_step->joint = &*composite;
                    }
                    const bool measure = next->displacement && step == 0;
                    const auto full = sample(stage, direction, nullptr, gamma,
                                             structural_step ? &*structural_step : nullptr,
                                             measure ? &combined : nullptr);
                    if (measure) {
                        constexpr double fraction = 0x1p-16;
                        const auto probe = [&](double sign, std::uint64_t generation,
                                               SpeedResult& result) {
                            auto shift = direction;
                            for (auto& value : shift)
                                for (auto& component : value) {
                                    const Q scaled =
                                        mixed_wake_word(component) * Q{sign} * Q{fraction};
                                    const auto high = scaled.convert_to<double>();
                                    const Q low = scaled - Q{high};
                                    component = ae::DoubleWord{high, low.convert_to<double>()};
                                    REQUIRE(mixed_wake_word(component) == scaled);
                                }
                            const auto endpoint = next->update(
                                shift, generation, 0.,
                                initial_bend + sign * fraction * (endpoint_bend - initial_bend));
                            return sample(endpoint, {}, nullptr, {}, nullptr, &result);
                        };
                        SpeedResult positive, negative;
                        const auto upper = probe(1., 92, positive);
                        const auto lower = probe(-1., 93, negative);
                        verify_original_wake_work(positive.original, negative.original,
                                                  combined.original, fraction);
                        for (std::size_t i = 0; i < frontier.size(); ++i) {
                            const auto a = take(upper.second.material_row(i));
                            const auto b = take(lower.second.material_row(i));
                            const auto analytic = take(full.second.material_row(i));
                            if (!analytic.direction)
                                FAIL("Missing combined wake action");
                            for (std::size_t k = 0; k < 3; ++k) {
                                const auto [up, eu] = mixed_wake_envelope(a.residual[k]);
                                const auto [down, ed] = mixed_wake_envelope(b.residual[k]);
                                const auto [change, error] =
                                    mixed_wake_envelope((*analytic.direction)[k]);
                                const Q transport_error =
                                    abs((up - down) / (2 * Q{fraction}) - change) +
                                    (eu + ed) / (2 * Q{fraction}) + error;
                                CHECK(transport_error < tolerance);
                            }
                        }
                        for (std::size_t i = 0; i < faces.size(); ++i) {
                            const Q circulation_error =
                                abs((positive.circulation[i] - negative.circulation[i]) /
                                        (2 * Q{fraction}) -
                                    combined.circulation[i]);
                            CHECK(circulation_error < tolerance);
                        }
                    }
                    Q increment = 0;
                    for (std::size_t i = 0; i < wake_order; ++i) {
                        auto& carried = cumulative.at(column(i))[i % 3];
                        const Q change = mixed_wake_word(correction[i]);
                        increment = std::max(increment, Q{abs(change)});
                        const Q sum = mixed_wake_word(carried) + change;
                        const double hi = sum.convert_to<double>();
                        const Q remainder = sum - Q{hi};
                        carried = ae::DoubleWord{hi, remainder.convert_to<double>()};
                        REQUIRE(abs(mixed_wake_word(carried) - sum) < Q{1e-24});
                    }
                    const auto epoch_base = velocity_mode ? 60U : (next->displacement ? 82U : 5U);
                    advanced.emplace(next->update(cumulative, step + epoch_base,
                                                  velocity_error.value_or(0.), endpoint_bend));
                    if (next->displacement) {
                        const auto corrected = take(advanced->collocation(0));
                        const auto nominal_site = take(next->stage.collocation(0));
                        const auto corrected_query =
                            test_geometry::take(corrected.query.definition());
                        const auto reference_query =
                            test_geometry::take(nominal_site.query.definition());
                        REQUIRE(std::holds_alternative<ae::FreePoint>(corrected_query.definition));
                        const auto position_words = [](const ae::FreePoint& point) {
                            return std::visit(
                                [](const auto& value) {
                                    if constexpr (requires { value.high; })
                                        return std::pair{value.high, value.low};
                                    else
                                        return std::pair{value.words, std::array<double, 3>{}};
                                },
                                point.words);
                        };
                        CHECK(position_words(std::get<ae::FreePoint>(corrected_query.definition)) ==
                              position_words(std::get<ae::FreePoint>(reference_query.definition)));
                    }
                    if (velocity_mode) {
                        // All three structural positions are identical, so D_h q = 0.
                        const auto corrected = take(advanced->collocation(0));
                        for (const auto& speed : corrected.velocity)
                            CHECK(abs(mixed_wake_word(speed)) < tolerance);
                    }
                    const auto moved = sample(*advanced);
                    Q before = 0, after = 0;
                    for (std::size_t i = 0; i < frontier.size(); ++i) {
                        const auto result = check_defect(full.second, i);
                        const auto row = take(moved.second.material_row(i));
                        const auto initial_row = take(full.second.material_row(i));
                        for (std::size_t k = 0; k < 3; ++k) {
                            const auto [value, width] = mixed_wake_envelope(result.defect[k]);
                            REQUIRE(abs(value) + width < tolerance);
                            const auto [old_value, old_radius] =
                                mixed_wake_envelope(initial_row.residual[k]);
                            const auto [moved_value, radius] = mixed_wake_envelope(row.residual[k]);
                            before = std::max(before, Q{abs(old_value) - old_radius});
                            after = std::max(after, Q{abs(moved_value) + radius});
                        }
                    }
                    INFO("Trial " << step << " residuals " << before.convert_to<double>() << " / "
                                  << after.convert_to<double>() << " delta "
                                  << increment.convert_to<double>());
                    if (step == 0)
                        CHECK(after > tolerance);
                    Q gamma_change = 0;
                    for (std::size_t i = 0; i < faces.size(); ++i)
                        gamma_change =
                            std::max(gamma_change, Q{abs(moved.first[i] - full.first[i])});
                    if (after < tolerance && increment < tolerance && gamma_change < tolerance) {
                        converged = true;
                        const auto replay = sample(*advanced);
                        CHECK(replay.first == moved.first);
                        for (std::size_t i = 0; i < frontier.size(); ++i) {
                            const auto x = take(moved.second.material_row(i));
                            const auto y = take(replay.second.material_row(i));
                            for (std::size_t k = 0; k < 3; ++k)
                                CHECK(mixed_wake_envelope(x.residual[k]) ==
                                      mixed_wake_envelope(y.residual[k]));
                        }
                        break;
                    }
                    CHECK(after < before);
                }
                REQUIRE(converged);
                const auto original = sample(next->stage);
                for (std::size_t i = 0; i < frontier.size(); ++i) {
                    const auto x = take(original.second.material_row(i));
                    const auto y = take(nominal.material_row(i));
                    for (std::size_t k = 0; k < 3; ++k)
                        CHECK(mixed_wake_envelope(x.residual[k]) ==
                              mixed_wake_envelope(y.residual[k]));
                }
            }
            for (auto& row : next_rows)
                row.circulation_direction = ae::SingleWord{0.};
            if (axial) {
                if (!next->corrected)
                    FAIL("Expected the corrected trial geometry");
                const auto verify_corrected = [&](const c::PgAeroTrial& stage) {
                    const auto corrected = sample(stage);
                    for (const auto& gamma : corrected.first)
                        CHECK(abs(gamma) < tolerance);
                    for (std::size_t i = 0; i < frontier.size(); ++i) {
                        const auto result = take(corrected.second.material_row(i));
                        for (const auto& component : result.residual) {
                            const auto [value, radius] = mixed_wake_envelope(component);
                            CHECK(abs(value) + radius < tolerance);
                        }
                    }
                };
                verify_corrected(*next->corrected);
                verify_corrected(next->update(shifts, 5, 0., 0.));
            }
        }
        if (!axial) {
            if (!next->plus || !next->minus)
                FAIL("Both displaced Case stages are required");
            const auto solved = solve(next->stage, boundary, next_flow, 2, &stencil, &perturbation);
            const auto action = [&](const c::DiscreteFreeWakeDirection& d) {
                return c::evaluate_free_wake_trial(
                    typed, next->clock, {{current, proof.birth.points}, current_flow, {}},
                    {{boundary, frontier}, next_flow, &d}, {&older, {history_zero, history_zero}},
                    next->release.epoch, {}, {current_loads, solved}, step_caps, resources.shared,
                    resources.local, resources.kernel, plan);
            };
            check_failure(action(perturbation), core::FailureCode::StaleGeneration);
            check_failure(new_loads.bound_tangent(0), core::FailureCode::InvalidInput);
            check_failure(solved.bound_tangent(2), core::FailureCode::InvalidInput);
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const auto tangent = take(solved.bound_tangent(i));
                REQUIRE(tangent.face == faces[1 - i]);
                next_rows[1 - i].circulation_direction = tangent.direction;
            }
            const auto saved = next_rows[0].circulation_direction;
            const auto& pair = std::get<ae::DoubleWord>(saved);
            REQUIRE(pair.low != 0.);
            next_rows[0].circulation_direction = ae::DoubleWord{pair.high, 0.};
            check_failure(action(perturbation), core::FailureCode::StaleGeneration);
            next_rows[0].circulation_direction = saved;
            auto altered = perturbation;
            auto wrong_displacements = displacements;
            wrong_displacements.at(8) = displacements.at(9);
            wrong_displacements.at(9) = displacements.at(8);
            altered.displacements = wrong_displacements;
            check_failure(action(altered), core::FailureCode::StaleGeneration);
            altered = perturbation;
            altered.core_radius = ae::SingleWord{.25};
            check_failure(action(altered), core::FailureCode::StaleGeneration);
            altered = perturbation;
            altered.flow_time = ae::SingleWord{.25};
            check_failure(action(altered), core::FailureCode::StaleGeneration);
            altered = perturbation;
            altered.uniform_flow = vector(.125, 0., 0.);
            check_failure(action(altered), core::FailureCode::StaleGeneration);
            std::swap(ids[8], ids[9]);
            check_failure(action(perturbation), core::FailureCode::StaleGeneration);
            std::swap(ids[8], ids[9]);
            std::vector<c::FrozenWakeTrace> old_direction;
            for (const auto& column : boundary.history.columns)
                old_direction.push_back({column.id, ae::SingleWord{0.}});
            altered = perturbation;
            altered.history = old_direction;
            const auto used =
                take(solved.verify_wake_endpoint(boundary, &altered, 1'000'000, plan));
            REQUIRE(solved.verify_wake_endpoint(boundary, &altered, used, plan));
            check_failure(solved.verify_wake_endpoint(boundary, &altered, used - 1, plan),
                          core::FailureCode::ResourceExceeded);
            old_direction.front().strength = ae::SingleWord{.125};
            check_failure(solved.verify_wake_endpoint(boundary, &altered, used, plan),
                          core::FailureCode::StaleGeneration);
            const auto implicit = take(action(perturbation));

            const auto plus = sample(*next->plus);
            const auto minus = sample(*next->minus);
            const Q step = 2 * Q{mixed_step};
            const Q limit = Q{1} / 1000000000;
            for (std::size_t i = 0; i < faces.size(); ++i) {
                const Q slope = (plus.first[i] - minus.first[i]) / step;
                CHECK(abs(slope - mixed_wake_word(next_rows[i].circulation_direction)) < limit);
                CHECK(abs(slope) > limit);
            }
            bool detects_fixed = false;
            for (std::size_t i = 0; i < frontier.size(); ++i) {
                CAPTURE(i);
                const auto a = take(plus.second.material_row(i));
                const auto b = take(minus.second.material_row(i));
                const auto coupled = take(implicit.material_row(i));
                const auto fixed = take(second.material_row(i));
                if (!coupled.direction || !fixed.direction) {
                    FAIL("Expected both circulation treatments");
                    continue;
                }
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    CAPTURE(axis);
                    const auto [hi, rhi] = mixed_wake_envelope(a.residual[axis]);
                    const auto [lo, rlo] = mixed_wake_envelope(b.residual[axis]);
                    const auto [value, radius] = mixed_wake_envelope((*coupled.direction)[axis]);
                    const auto [partial, width] = mixed_wake_envelope((*fixed.direction)[axis]);
                    const Q slope = (hi - lo) / step;
                    CHECK(abs(slope - value) + radius + (rhi + rlo) / step < limit);
                    detects_fixed |= abs(slope - partial) > width + limit + (rhi + rlo) / step;
                }
            }
            CHECK(detects_fixed);
        }
        std::swap(second.bdf2, second.trapezoid);
        check_failure(second.material_correction(0, 10000), core::FailureCode::StaleGeneration);
        check_failure(second.material_row(0), core::FailureCode::StaleGeneration);
        check_failure(second.material_position_dual(0), core::FailureCode::StaleGeneration);
        check_failure(second.material_row(1), core::FailureCode::StaleGeneration);
        second.trapezoid.reset();
        check_failure(second.material_row(1), core::FailureCode::StaleGeneration);
        second_loads.emplace(std::move(new_loads));
    }

    if (axial)
        initial_rows[0].circulation = ae::SingleWord{1};
    else
        std::swap(initial_rows[0].circulation, initial_rows[1].circulation);
    check_failure(derive(initial), core::FailureCode::StaleGeneration);
    return {std::move(current_loads), std::move(second_loads)};
}

void verify_surface_original_loads(const io::SiCase& typed,
                                   const c::CaseMaterialSurfaceModel& material,
                                   const aero::detail::GlobalContactState& contact,
                                   const PgPreparedPatch& patch_ready,
                                   const PgReferenceLimits& preparation, core::ResourcePlan& plan,
                                   bool known_flow, const MixedMaterialTest* mixed = nullptr,
                                   const c::CaseMaterialSurfaceModel* stale = nullptr,
                                   const MixedWakeBirthProof* growth = nullptr) {
    namespace ae = aero::detail;
    namespace ls = numerics::linear;
    const auto owner = contact.geometry();
    if (!owner)
        FAIL("The material fixture needs the qualified geometry owner");
    const auto& geometry = owner->get();
    const auto vector = [](double x, double y, double z) -> c::NonpenetrationVector {
        return {ae::SingleWord{x}, ae::SingleWord{y}, ae::SingleWord{z}};
    };
    const auto zero = vector(0, 0, 0);
    const c::ExplicitCollocationTangents tangents{vector(1, 0, 0), vector(0, 1, 1. / 16.)};
    const auto geometry_limits = test_geometry::limits();
    auto geometry_work = test_geometry::workspace(plan);
    const auto point = [&](ae::QueryId id, double y, double z) {
        return test_geometry::take(
            ae::resolve_query(geometry, {id, ae::FreePoint{ae::FreeSingle{{4.125, y, z}}}},
                              geometry.context(), geometry_limits, *geometry_work, plan));
    };
    const bool axial = growth && growth->advection != MixedAdvection::Gust;
    const auto right_velocity = axial   ? vector(.25, 0, 0)
                                : mixed ? vector(0, 0, mixed->velocity)
                                        : zero;
    std::optional<ae::ResolvedQuery> left, right;
    const auto rows = [&] {
        if (mixed && mixed->stage)
            return std::array{take(mixed->stage->collocation(0)),
                              take(mixed->stage->collocation(1))};
        left.emplace(point(ae::QueryId{1}, -3.5, 4.96875));
        right.emplace(mixed ? point(ae::QueryId{2}, -.5, 5.03125 + mixed->translation)
                            : point(ae::QueryId{2}, -2.5, 5.03125));
        return std::array{c::DiscreteCollocation{ae::FacetId{200}, *left, tangents, zero,
                                                 ae::SingleWord{0}, ae::SingleWord{0}},
                          c::DiscreteCollocation{ae::FacetId{202}, *right, tangents, right_velocity,
                                                 ae::SingleWord{0}, ae::SingleWord{0}}};
    }();
    const std::array rates{
        c::BoundCirculationRate{ae::PhysicalFaceId{8}, ae::SingleWord{axial ? 0. : 1.}},
        c::BoundCirculationRate{ae::PhysicalFaceId{17}, ae::SingleWord{axial ? 0. : 2.}}};
    std::vector edges{c::EdgeMidpointVelocity{ae::EdgeId{1}, zero},
                      c::EdgeMidpointVelocity{ae::EdgeId{2}, zero},
                      c::EdgeMidpointVelocity{ae::EdgeId{3}, zero},
                      c::EdgeMidpointVelocity{ae::EdgeId{4}, zero},
                      c::EdgeMidpointVelocity{ae::EdgeId{6}, right_velocity},
                      c::EdgeMidpointVelocity{ae::EdgeId{7}, right_velocity},
                      c::EdgeMidpointVelocity{ae::EdgeId{8}, right_velocity}};
    if (mixed)
        edges.emplace_back(ae::EdgeId{10}, right_velocity);
    if (mixed && mixed->stage) {
        edges.clear();
        for (std::size_t i = 0; i < mixed->stage->midpoint_count(); ++i)
            edges.push_back(take(mixed->stage->midpoint(i)));
    }
    if (growth)
        std::erase_if(edges, [](const auto& edge) {
            return edge.edge == ae::EdgeId{3} || edge.edge == ae::EdgeId{8};
        });
    const ae::P1ActionStamp trial = growth ? ae::P1ActionStamp{712, 2} : ae::P1ActionStamp{713, 3};
    constexpr core::NumericalGeneration retained{31};
    c::DiscreteVectorLoadInput load_spec{trial, retained, edges, rates, ae::SingleWord{1}, zero};
    load_spec.retention = c::DiscreteLoadRetention::OriginalRows;
    const c::CaseUniformFlowLimits uniform{motion_exact_limits(), motion_limits.curve, 100};
    ae::UniformFlowWorkspace flow_work;
    constexpr std::array<std::uint32_t, 1> one{1}, four{4}, five{5}, billion{1000000000};
    const p::RationalView instant{1, five, four}, unit{1, one, one}, error{1, one, billion},
        no_relative{0, {}, one};
    const auto flow_time = [&] {
        if (mixed && mixed->stage)
            return take(mixed->stage->known_flow_time());
        if (growth) {
            const auto time = test_geometry::take(geometry.exact_time());
            if (!time)
                FAIL("First-release parent needs the exact start of the Case clock");
            return c::CaseUniformFlowQuery{stamp, *time, p::RequestedSide::Right};
        }
        return c::CaseUniformFlowQuery{stamp, instant};
    }();
    c::DiscreteNonpenetrationInput boundary{
        contact, rows, {}, {core::AcceptedStateId{2}, {}}, trial, flow_time.stamp, flow_time.side};
    if (growth)
        boundary.wake_extent = c::DiscreteWakeExtent::InitialUnreleased;
    const c::CaseFlowComponentBudget component{unit, error, no_relative};
    const std::array budgets{component, component, component};

    const c::DiscreteNonpenetrationLimits limits{
        {core::Precision::TwoWord, 1e-12},
        {core::Precision::TwoWord, 1e-12, 1e-12},
        {geometry_limits,
         {ls::EstimateAdmission{65536}, UINT64_C(1000000000)},
         UINT64_C(32000000000)},
        1000000,
        UINT64_C(1000000000000)};
    const auto context = geometry.context();
    const ls::Context solve_context{
        {context.fingerprint, context.model, context.current, core::ChartGeneration{1},
         core::SparsityGeneration{2}, core::NumericalGeneration{3}, core::ScaleGeneration{4},
         context.precision, core::Precision::Binary64, core::WakePolicyGeneration{5},
         core::TimeIntervalGeneration{6}, core::BackendGeneration{7}},
        core::TrialId{3},
        core::ScopeId{8},
        core::ScopeId{9},
        context.time};
    constexpr std::array scale{1., 1.};
    constexpr ls::UnitDimensions gamma_unit{2, 0, -1, 0, 0, 0, 0},
        velocity_unit{1, 0, -1, 0, 0, 0, 0};
    constexpr std::array gamma_units{gamma_unit, gamma_unit};
    constexpr std::array velocity_units{velocity_unit, velocity_unit};
    const ls::Limits dense{2, 1, 0, 5, ls::EstimateAdmission{1U << 20U}};
    const ls::Accuracy accuracy{ls::Norm::Infinity,     1e-24, 0., 1e-22, core::ObservationId{20},
                                core::ObservationId{21}};
    const c::DiscreteCirculationRequest request{
        {scale, scale, gamma_units, velocity_units, solve_context},
        dense,
        accuracy,
        core::RhsGeneration{4},
        retained,
        1e-13,
        1e-13,
        1e-11,
        0.};
    ae::SharedP1Workspace shared;
    auto local = take(ae::LocalPacketWorkspace::create(plan));
    auto kernel = take(ae::P1Workspace::create(plan));
    const PgPreparedReferenceProjection projection{
        core::Precision::TwoWord, 1e-13, 1e-13, 1e-13, 1e-13, 1e-13};
    const PgVolumePositionLimits apply{steps, 1e-9, {}};
    const auto encode = [](const ae::ScaledEnclosure& value) {
        const auto mantissa = std::visit(
            [](const auto& word) -> Q {
                if constexpr (std::is_same_v<std::remove_cvref_t<decltype(word)>, ae::SingleWord>)
                    return Q{word.value};
                else
                    return Q{word.high} + Q{word.low};
            },
            value.center());
        const Q exponent{std::scalbn(1., value.exponent())};
        return std::pair<Q, Q>{mantissa * exponent, Q{value.radius()} * exponent};
    };
    const auto verify_loads = [&](const auto& loads, const c::CaseMaterialSurfaceModel& routes,
                                  bool material_start = false) {
        std::size_t checked = 0;
        std::array<bool, 2> edge_checked{};
        for (std::size_t index = 0; index < loads.original_count(); ++index) {
            const auto load = take(loads.original(index));
            if (mixed)
                for (const auto* foreign : mixed->foreign_models)
                    check_failure(foreign->load_route(loads, index),
                                  core::FailureCode::StaleGeneration);
            const auto routed = take(routes.load_route(loads, index));
            if (axial)
                for (const auto& component_force : load.force) {
                    const auto [center, radius] = encode(component_force);
                    CHECK(abs(center) + radius < Q{1} / 1000000000);
                }
            const bool on_left = load.facet == ae::FacetId{200} && load.local_vertex == 2;
            const bool on_right = load.facet == ae::FacetId{202} && load.local_vertex == 0;
            if (!on_left && !on_right)
                continue;
            // At the common point the two exterior edges each contribute
            // half of their own force. Ignore the shared interior edge.
            if (load.edge &&
                (mixed || !known_flow || *load.edge != (on_left ? ae::EdgeId{1} : ae::EdgeId{6})))
                continue;
            CAPTURE(index, on_left);
            CHECK(load.canonical == ae::PointId{mixed && on_right ? 107U : 102U});
            if (mixed && on_right) {
                if (mixed->attachment == ExternalTestAttachment::Prescribed) {
                    REQUIRE(std::holds_alternative<c::CasePrescribedAeroLoadRoute>(routed));
                    CHECK(std::get<c::CasePrescribedAeroLoadRoute>(routed).surface == 2);
                } else {
                    REQUIRE(std::holds_alternative<c::CaseFixedAeroLoadRoute>(routed));
                    CHECK(std::get<c::CaseFixedAeroLoadRoute>(routed).surface == 2);
                }
                if (!axial) {
                    const auto [component_force, component_radius] = encode(load.force[2]);
                    if (material_start)
                        CHECK(abs(component_force) > component_radius);
                    else
                        CHECK(abs(component_force) > Q{1} / 100);
                }
                check_failure(routes.pullback(loads, index, patch_ready, projection, preparation,
                                              apply, plan),
                              core::FailureCode::Unsupported);
                ++checked;
                continue;
            }
            REQUIRE(std::holds_alternative<c::CaseStructuralAeroLoadRoute>(routed));
            const auto& destination = std::get<c::CaseStructuralAeroLoadRoute>(routed);
            CHECK(destination.corner.original.face == load.face);
            CHECK(destination.corner.original.facet == load.facet);
            CHECK(destination.corner.original.local_vertex == load.local_vertex);
            CHECK(destination.corner.original.canonical == load.canonical);
            CHECK(destination.patch == take(patch_ready.info()).identity);
            const auto result = take(
                routes.pullback(loads, index, patch_ready, projection, preparation, apply, plan));
            CHECK(result.surface.surface_id == (on_left ? 1U : 2U));
            CHECK(result.original_site.span_knot == (on_left ? 1 : 0));
            CHECK(result.patch == take(patch_ready.info()).identity);
            REQUIRE(result.force.size() == patch_ready.translation().size());
            for (std::size_t axis = 0; axis < load.force.size(); ++axis) {
                Q work{}, radius{};
                for (std::size_t column = 0; column < result.force.size(); ++column) {
                    const auto& row = result.force.values()[column];
                    if (!row) {
                        FAIL("The routed force must own each structure column");
                        return;
                    }
                    const auto [center, width] = encode((*row)[axis]);
                    const auto z = q(patch_ready.translation()[column]);
                    work += z * center;
                    radius += abs(z) * width;
                }
                const auto [expected, tolerance] = encode(load.force[axis]);
                CHECK(abs(work - expected) <= radius + tolerance + Q{1e-9});
                if (load.edge) {
                    const auto edge = take(loads.edge(on_left ? 0U : 4U));
                    REQUIRE(edge.edge == *load.edge);
                    const auto [force, width] = encode(edge.force[axis]);
                    if (axis == 2)
                        REQUIRE(abs(force) > width + Q{1e-8});
                    CHECK(abs(2 * work - force) <= 2 * radius + width + Q{2e-9});
                } else if (!axial && axis == 2) {
                    REQUIRE(abs(expected) > Q{1} / 100);
                }
            }
            if (load.edge) {
                const auto side = on_left ? 0U : 1U;
                CHECK_FALSE(edge_checked[side]);
                edge_checked[side] = true;
            } else {
                ++checked;
            }
        }
        CHECK(checked == 2);
        CHECK(edge_checked[0] == (known_flow && !mixed));
        CHECK(edge_checked[1] == (known_flow && !mixed));
        check_failure(routes.load_route(loads, loads.original_count()),
                      core::FailureCode::InvalidInput);
        const auto invalid = routes.pullback(loads, loads.original_count(), patch_ready, projection,
                                             preparation, apply, plan);
        REQUIRE_FALSE(invalid);
        CHECK(invalid.error().code == core::FailureCode::InvalidInput);
    };
    if (known_flow) {
        constexpr auto representation = core::Precision::TwoWord;
        const c::CaseKnownFlowLimits known_limits{uniform, 2048, 50'000};
        const auto known =
            take(c::prepare_case_known_flow(typed, stamp, {}, flow_work, known_limits, plan));
        const std::array gradient{component, component, component, component, component,
                                  component, component, component, component};
        const c::DiscreteKnownFlowInput flow{
            known,          known,
            flow_time,      {representation, budgets, budgets, gradient},
            known_limits,   geometry_limits,
            *geometry_work, flow_work};
        const auto loads =
            take(c::solve_discrete_known_loads(boundary, load_spec, flow, std::monostate{}, limits,
                                               request, shared, *local, *kernel, plan));
        const auto source = take(loads.source());
        CHECK(source.context == geometry.context());
        CHECK(source.geometry == test_geometry::take(geometry.identity()));
        CHECK(source.stamp == trial);
        if (mixed && mixed->other_case) {
            const auto alternate = take(c::prepare_case_known_flow(*mixed->other_case, stamp, {},
                                                                   flow_work, known_limits, plan));
            const c::DiscreteKnownFlowInput other{alternate,       alternate,    flow_time,
                                                  flow.projection, known_limits, geometry_limits,
                                                  *geometry_work,  flow_work};
            const auto foreign =
                take(c::solve_discrete_known_loads(boundary, load_spec, other, std::monostate{},
                                                   limits, request, shared, *local, *kernel, plan));
            check_failure(material.load_route(foreign, 0), core::FailureCode::StaleGeneration);
            check_failure(
                material.pullback(foreign, 0, patch_ready, projection, preparation, apply, plan),
                core::FailureCode::StaleGeneration);
        }
        if (stale)
            check_failure(
                stale->pullback(loads, 0, patch_ready, projection, preparation, apply, plan),
                core::FailureCode::StaleGeneration);
        if (!growth && (!mixed || !mixed->stage)) {
            // At fixed geometry the circulation is affine, so all force samples
            // are at most quadratic in this velocity and rate perturbation.
            const auto count = mixed ? 8U : 6U;
            std::vector<ae::PointId> point_ids;
            point_ids.reserve(count);
            for (unsigned j = 0; j < count; ++j)
                point_ids.emplace_back(101U + j);
            const std::vector<c::NonpenetrationVector> fixed_points(count, zero);
            const std::array sites{c::CirculationCollocationDirection{
                                       rates[0].face, zero, {zero, zero}, vector(0, 0, -.5)},
                                   c::CirculationCollocationDirection{
                                       rates[1].face, zero, {zero, zero}, vector(0, 0, 1.)}};
            const c::DiscreteCirculationDirection variation{point_ids, fixed_points, sites, zero};
            auto edge_direction = edges;
            for (auto& edge : edge_direction)
                edge.velocity = vector(0, 0, .25);
            const std::array rate_direction{
                c::BoundCirculationRate{rates[0].face, ae::SingleWord{-1.}},
                c::BoundCirculationRate{rates[1].face, ae::SingleWord{1.}}};
            const c::DiscreteImplicitVectorLoadDirection direction{trial, retained, variation,
                                                                   edge_direction, rate_direction};
            auto tangent = request;
            tangent.rhs_generation = core::RhsGeneration{53};
            tangent.retained_generation = core::NumericalGeneration{54};
            const c::KnownLoadTangent derivative{direction, ae::SingleWord{0.}, tangent};
            const auto action = [&](const c::DiscreteVectorLoadInput& spec) {
                return take(c::solve_discrete_known_loads(boundary, spec, flow, derivative, limits,
                                                          request, shared, *local, *kernel, plan));
            };
            const auto linear = action(load_spec);
            REQUIRE(linear.original_count() == 28);
            check_failure(loads.original_direction(0), core::FailureCode::InvalidInput);
            check_failure(material.pullback_direction(loads, 0, patch_ready, projection,
                                                      preparation, apply, plan),
                          core::FailureCode::InvalidInput);
            check_failure(linear.original_direction(linear.original_count()),
                          core::FailureCode::InvalidInput);
            if (stale)
                check_failure(stale->pullback_direction(linear, 0, patch_ready, projection,
                                                        preparation, apply, plan),
                              core::FailureCode::StaleGeneration);
            if (mixed)
                for (const auto* alternate : mixed->foreign_models)
                    check_failure(alternate->pullback_direction(linear, 0, patch_ready, projection,
                                                                preparation, apply, plan),
                                  core::FailureCode::StaleGeneration);
            auto aggregate = load_spec;
            aggregate.retention = c::DiscreteLoadRetention::Aggregates;
            const auto reduced = action(aggregate);
            CHECK(reduced.original_count() == 0);
            check_failure(reduced.original_direction(0), core::FailureCode::InvalidInput);
            const auto shifted = [&](double amount) {
                auto displaced_rows = rows;
                displaced_rows[0].velocity = vector(0, 0, amount);
                displaced_rows[1].velocity =
                    vector(0, 0, (mixed ? mixed->velocity : 0.) - .5 * amount);
                auto trial_boundary = boundary;
                trial_boundary.collocations = displaced_rows;
                auto trial_edges = edges;
                for (auto& edge : trial_edges) {
                    const auto speed = mixed_wake_word(edge.velocity[2]).convert_to<double>();
                    edge.velocity = vector(0, 0, speed + .25 * amount);
                }
                auto trial_rates = rates;
                trial_rates[0].rate = ae::SingleWord{1. - amount};
                trial_rates[1].rate = ae::SingleWord{2. + amount};
                auto spec = load_spec;
                spec.edges = trial_edges;
                spec.rates = trial_rates;
                return take(c::solve_discrete_known_loads(trial_boundary, spec, flow,
                                                          std::monostate{}, limits, request, shared,
                                                          *local, *kernel, plan));
            };
            const auto up = shifted(1. / 16.);
            const auto down = shifted(-1. / 16.);
            const Q tolerance = Q{1} / 1000000000;
            std::array<Q, 3> sum{}, width{};
            std::array<Q, 2> shared_load{};
            Q structural_work = 0, aerodynamic_work = 0, work_radius = 0;
            std::size_t transferred = 0, shared_rows = 0;
            for (std::size_t i = 0; i < linear.original_count(); ++i) {
                CAPTURE(i);
                const auto row = take(linear.original_direction(i));
                const auto high = take(up.original(i));
                const auto low = take(down.original(i));
                for (const auto& original : {high, low, take(linear.original(i))}) {
                    REQUIRE(row.face == original.face);
                    REQUIRE(row.facet == original.facet);
                    REQUIRE(row.local_vertex == original.local_vertex);
                    REQUIRE(row.canonical == original.canonical);
                    REQUIRE(row.edge == original.edge);
                }
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto [force, radius] = encode(row.force[k]);
                    const auto [positive, a_radius] = encode(high.force[k]);
                    const auto [negative, b_radius] = encode(low.force[k]);
                    const Q discrepancy =
                        abs(force - 8 * (positive - negative)) + radius + 8 * (a_radius + b_radius);
                    CHECK(discrepancy < tolerance);
                    sum[k] += force;
                    width[k] += radius;
                }
                if (row.edge == ae::EdgeId{2} && !mixed) {
                    ++shared_rows;
                    if (row.canonical == ae::PointId{102})
                        shared_load[row.face == rates[0].face ? 0U : 1U] =
                            encode(row.force[2]).first;
                }
                auto response = material.pullback_direction(linear, i, patch_ready, projection,
                                                            preparation, apply, plan);
                if (mixed && row.face == rates[0].face) {
                    check_failure(response, core::FailureCode::Unsupported);
                    continue;
                }
                REQUIRE(response);
                ++transferred;
                REQUIRE(response->surface.surface_id == (row.face == rates[0].face ? 2U : 1U));
                REQUIRE(response->force.size() == patch_ready.translation().size());
                Q work{}, radius{};
                for (std::size_t j = 0; j < response->force.size(); ++j) {
                    const auto& item = response->force.values()[j];
                    REQUIRE(item);
                    const auto [center, error_radius] = encode((*item)[2]);
                    const Q displacement = q(patch_ready.reference_coordinates()[j][0]) -
                                           3 * q(patch_ready.translation()[j]);
                    work += displacement * center;
                    radius += abs(displacement) * error_radius;
                }
                // In the virtual displacement field z = x - 3 m the front
                // and rear vertices move by 3/4 and 3/2 m, respectively.
                const bool leading = row.canonical == ae::PointId{101} ||
                                     row.canonical == ae::PointId{102} ||
                                     row.canonical == ae::PointId{103};
                const Q shift = leading ? Q{3} / 4 : Q{3} / 2;
                const auto [positive, a_radius] = encode(high.force[2]);
                const auto [negative, b_radius] = encode(low.force[2]);
                const Q work_error = abs(work - shift * 8 * (positive - negative)) + radius +
                                     shift * 8 * (a_radius + b_radius);
                CHECK(work_error < 2 * tolerance);
                structural_work += work;
                aerodynamic_work += shift * 8 * (positive - negative);
                work_radius += radius + shift * 8 * (a_radius + b_radius);
            }
            const Q total_work_error = abs(structural_work - aerodynamic_work) + work_radius;
            CHECK(total_work_error < 2 * tolerance);
            CHECK(transferred == (mixed ? 14U : 28U));
            CHECK(shared_rows == (mixed ? 0U : 4U));
            if (!mixed) {
                CHECK(abs(shared_load[0]) > tolerance);
                CHECK(abs(shared_load[1]) > tolerance);
                CHECK(abs(shared_load[0] - shared_load[1]) > tolerance);
            }
            const auto total = take(linear.force_direction());
            const auto without_rows = take(reduced.force_direction());
            for (std::size_t k = 0; k < 3; ++k) {
                const auto [value, radius] = encode(total[k]);
                CHECK(abs(value - sum[k]) + width[k] + radius < tolerance);
                CHECK(encode(total[k]) == encode(without_rows[k]));
            }
        }
        verify_loads(loads, material);
        if (growth) {
            const MixedWakeNumerics transport{flow,        load_spec,  limits,  request,
                                              shared,      *local,     *kernel, patch_ready,
                                              preparation, projection, apply};
            const auto wake_loads =
                verify_mixed_wake_trial(typed, *growth, boundary, loads, transport, plan);
            check_failure(material.load_route(wake_loads.first, 0),
                          core::FailureCode::StaleGeneration);
            verify_loads(wake_loads.first, growth->current_routes,
                         growth->accelerating_prescribed || growth->fixed != nullptr);
            if (growth->continuation) {
                if (!wake_loads.second) {
                    FAIL("The second transport stage must own its original loads");
                    return;
                }
                const auto& second = *wake_loads.second;
                check_failure(growth->current_routes.load_route(second, 0),
                              core::FailureCode::StaleGeneration);
                check_failure(growth->continuation->routes.load_route(wake_loads.first, 0),
                              core::FailureCode::StaleGeneration);
                verify_loads(second, growth->continuation->routes);
            }
        }
    } else {
        const auto field =
            take(c::prepare_case_uniform_flow(typed, stamp, {}, flow_work, uniform, plan));
        auto sampled = take(c::evaluate_case_uniform_flow(field, field, {stamp, instant}, flow_work,
                                                          uniform.flow, plan));
        auto ambient = take(c::project_case_uniform_flow(
            std::move(sampled), {core::Precision::TwoWord, budgets, budgets, {4096, case_budget}}));
        const auto loads = take(c::solve_discrete_circulation_loads(
            boundary, load_spec, std::move(ambient), limits, request, *geometry_work, shared,
            *local, *kernel, plan));
        verify_loads(loads, material);
    }
}
} // namespace

TEST_CASE("Case material chart owns the selected PG and preserves both sides at a shared vertex",
          "[verification][negative][AE-02][SH-D02][FD-06][V-MULTI]") {
    auto wire = material_chart_fixture();
    auto& model = wire.field("model");
    auto& surface = model.field("aero_surfaces").elements.at(0);
    auto& attachment = surface.field("attachment");
    core::ResourcePlan plan{profile};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const c::CaseMaterialChartLimits limits{case_pg_reference_limits(), query_limits(), 8};
    const auto [ready, thin] = [&] {
        const auto si = checked_case(wire);
        return std::pair{take(c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan)),
                         take(c::CaseReferenceSurface::prepare(si, 2, limits.chart, plan))};
    }();
    CHECK(take(ready.identity()).shell_id == 1);
    CHECK(take(ready.identity()).surface_id == 1);
    const auto left = take(ready.vertex(0, 1, 0, limits.chart, plan));
    const auto right = take(ready.vertex(0, 1, 1, limits.chart, plan));
    CHECK(left.material == right.material);
    CHECK(q(left.material[0]) == Q{3} / 8);
    CHECK(q(left.material[1]) == Q{1} / 2);
    CHECK(q(left.material[2]) == 0);
    CHECK(left.layer == core::LayerId{1});
    CHECK(right.layer == core::LayerId{9});
    CHECK(left.side == c::CaseMaterialSide::Upper);
    CHECK(right.side == c::CaseMaterialSide::Lower);
    const auto collocation = take(ready.collocation(0, 1, limits.chart, plan));
    CHECK(q(collocation.aerodynamic[0]) == Q{3} / 4);
    CHECK(q(collocation.aerodynamic[1]) == Q{3} / 4);
    CHECK(q(collocation.material[0]) == Q{5} / 8);
    CHECK(q(collocation.material[2]) == Q{1} / 4);
    CHECK(q(collocation.chord_tangent[0]) == Q{1} / 2);
    CHECK(q(collocation.span_tangent[1]) == 1);
    CHECK(q(collocation.span_tangent[2]) == 1);
    CHECK(collocation.side == c::CaseMaterialSide::Interior);
    const auto located =
        take(c::qualify_case_material_collocation_reference(ready, thin, 0, 1, limits.chart, plan));
    const auto scalar = [](const PgReferenceScalar& value) {
        return q(value.rational) + q(value.radical);
    };
    CHECK(q(located.reference.g) == 1);
    CHECK(q(located.reference.s) == Q{5} / 8);
    CHECK(q(located.reference.t) == Q{3} / 4);
    CHECK(q(located.reference.zeta) == Q{1} / 4);
    // The flat support gives X = (3+2s, -4+2t, 5+zeta/8).
    CHECK(scalar(located.reference.position_metres[0]) == Q{17} / 4);
    CHECK(scalar(located.reference.position_metres[1]) == Q{-5} / 2);
    CHECK(scalar(located.reference.position_metres[2]) == Q{161} / 32);
    if (!located.tangents) {
        FAIL("The PG collocation must carry its exact tangent pair");
        return;
    }
    CHECK(scalar((*located.tangents)[0][0]) == 1);
    CHECK(scalar((*located.tangents)[0][1]) == 0);
    CHECK(scalar((*located.tangents)[0][2]) == 0);
    CHECK(scalar((*located.tangents)[1][0]) == 0);
    CHECK(scalar((*located.tangents)[1][1]) == 2);
    CHECK(scalar((*located.tangents)[1][2]) == Q{1} / 8);
    const auto left_reference =
        take(c::qualify_case_material_vertex_reference(ready, thin, 0, 1, 0, limits.chart, plan));
    const auto right_reference =
        take(c::qualify_case_material_vertex_reference(ready, thin, 0, 1, 1, limits.chart, plan));
    CHECK_FALSE(left_reference.tangents);
    CHECK_FALSE(right_reference.tangents);
    CHECK(std::get<PgReferenceHorizontalMeasure>(left_reference.reference.measure).side ==
          PgPartitionFaceSide::Upper);
    CHECK(std::get<PgReferenceHorizontalMeasure>(right_reference.reference.measure).side ==
          PgPartitionFaceSide::Lower);
    CHECK(left_reference.reference.partition_record != right_reference.reference.partition_record);
    CHECK(scalar(left_reference.reference.position_metres[2]) ==
          scalar(right_reference.reference.position_metres[2]));

    CHECK(q(take(ready.vertex(1, 2, 1, limits.chart, plan)).aerodynamic[0]) == 1);
    const auto misplaced = ready.vertex(0, 2, 0, limits.chart, plan);
    REQUIRE_FALSE(misplaced);
    CHECK(misplaced.error().code == core::FailureCode::InvalidInput);
    const auto wrong = [&](core::FailureCode expected) {
        const auto si = checked_case(wire);
        const auto failure = c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan);
        REQUIRE_FALSE(failure);
        CHECK(failure.error().code == expected);
    };
    SECTION("The owned quad derives both original seam roles") {
        namespace ae = uvlas::aero::detail;
        constexpr std::array faces{ae::PhysicalFaceId{17}, ae::PhysicalFaceId{8}};
        constexpr auto facet_left = ae::FacetId{200}, facet_right = ae::FacetId{202};
        const auto contact = material_quad_contact(plan);
        const auto layout = take(c::CaseMaterialOriginalLayout::prepare(ready, thin, contact, faces,
                                                                        limits.chart, plan));
        const auto old_left = take(layout.corner(facet_left, 2));
        const auto old_right = take(layout.corner(facet_right, 0));
        CHECK(old_left.face == faces[0]);
        CHECK(old_right.face == faces[1]);
        CHECK(old_left.canonical == ae::PointId{102});
        CHECK(old_right.canonical == ae::PointId{102});
        CHECK(old_left.site.chord_column == 0);
        CHECK(old_left.site.span_knot == 1);
        CHECK(old_left.site.original_span_cell == 0);
        CHECK(old_right.site.original_span_cell == 1);
        const auto arow = take(ready.vertex(old_left.site.chord_column, old_left.site.span_knot,
                                            old_left.site.original_span_cell, limits.chart, plan));
        const auto brow = take(ready.vertex(old_right.site.chord_column, old_right.site.span_knot,
                                            old_right.site.original_span_cell, limits.chart, plan));
        CHECK(arow.material == left.material);
        CHECK(arow.layer == left.layer);
        CHECK(arow.side == left.side);
        CHECK(brow.material == right.material);
        CHECK(brow.layer == right.layer);
        CHECK(brow.side == right.side);
        check_failure(c::CaseMaterialOriginalLayout::prepare(
                          ready, thin, contact, std::array{faces[1], faces[0]}, limits.chart, plan),
                      core::FailureCode::GeometryInvalid);
        check_failure(c::CaseMaterialOriginalLayout::prepare(
                          ready, thin, contact, std::array{faces[0], faces[0]}, limits.chart, plan),
                      core::FailureCode::InvalidInput);
        check_failure(layout.corner(facet_right, 3), core::FailureCode::InvalidInput);
    }
    SECTION("Legacy syntax needs an explicit map at physical preparation") {
        attachment.erase("material_map");
        wrong(core::FailureCode::InvalidInput);
    }
    SECTION("A constant shift on only one side cannot match the seam") {
        attachment.field("material_map")
            .field("pieces")
            .elements.at(1)
            .field("terms")
            .elements.at(0)
            .field("coefficient")
            .elements.at(0)
            .set("numerator", a::string("2"));
        wrong(core::FailureCode::GeometryInvalid);
    }
    SECTION("A point on the wrong layer side cannot qualify") {
        attachment.field("material_map")
            .field("pieces")
            .elements.at(0)
            .set("side", a::string("upper"));
        wrong(core::FailureCode::GeometryInvalid);
    }
    SECTION("An outside corner proves that the full panel does not fit the support domain") {
        for (auto& row : attachment.field("material_map").field("pieces").elements) {
            auto& width = row.field("terms").elements.at(1).field("coefficient").elements.at(0);
            width.set("numerator", a::string("7"));
            width.set("denominator", a::string("8"));
        }
        // The centre is inside the PG square, while xi=1 maps to s=9/8.
        wrong(core::FailureCode::GeometryInvalid);
    }
    SECTION("A hidden zero Jacobian invalidates the entire panel") {
        // s = 1/4 + xi/2 - xi^2/2. The derivative vanishes at the panel centre.
        const auto quadratic = a::parse(R"({"powers":[2,0],"coefficient":[
          {"numerator":"-1","denominator":"2"},{"numerator":"0","denominator":"1"},
          {"numerator":"0","denominator":"1"}]})");
        for (auto& row : attachment.field("material_map").field("pieces").elements)
            row.field("terms").elements.push_back(quadratic);
        wrong(core::FailureCode::GeometryInvalid);
    }
    SECTION("The conditioned original row carries position velocity and transpose work") {
        const auto take_stage = [&](std::string_view stage, auto value) {
            if (!value) {
                CAPTURE(stage, plan.allocated_bytes(), static_cast<unsigned>(value.error().code));
                REQUIRE(value.has_value());
            }
            return take(std::move(value));
        };
        const auto si = checked_case(wire);
        auto physical =
            take_stage("Case PG reference",
                       c::prepare_case_pg_reference(si, 1, limits.support, workspace, plan));
        const auto original = take(physical.source());
        const PgRankPreparationLimits rank_limits{profile, steps, 128, {}};
        auto rank = take_stage("Local rank",
                               PgRankPreparation::prepare(original.dictionary, original.partition,
                                                          rank_limits, workspace, plan));
        auto basis = take_stage("Reference basis",
                                PgReferenceBasis::prepare(std::move(physical), std::move(rank),
                                                          rank_limits, workspace, plan));
        auto gram =
            take_stage("Flat Gram", PgFlatGram::prepare(std::move(basis), 256,
                                                        {limits.chart, steps}, workspace, plan));
        auto accepted =
            take_stage("Conditioning", std::move(gram).generate_and_certify(
                                           {320, 246}, {profile, steps, {}}, workspace, plan));
        const auto prepared =
            take_stage("Prepared patch", PgPreparedPatch::prepare(std::move(accepted), limits.chart,
                                                                  workspace, plan));
        const auto patch_id = take(prepared.info()).identity;
        constexpr auto max_error = 1e-9;
        for (const auto precision : {core::Precision::Binary64, core::Precision::TwoWord}) {
            CAPTURE(static_cast<int>(precision));
            const PgPreparedReferenceProjection projection{precision, 1e-13, 1e-13,
                                                           1e-13,     1e-13, 1e-13};
            const auto rows =
                take_stage("Collocation rows",
                           c::CaseMaterialRows::prepare(ready, thin, prepared,
                                                        c::CaseMaterialCollocationSite{0, 1},
                                                        projection, 1e-13, limits.chart, plan));
            namespace aero = uvlas::aero::detail;
            const c::CaseMaterialLoadKey original_key{aero::PhysicalFaceId{71}, aero::FacetId{81},
                                                      0, aero::PointId{91}};
            const c::CaseMaterialLoadKey other_key{original_key.face, original_key.facet, 1,
                                                   aero::PointId{92}};
            const auto original_vertex =
                take_stage("Original vertex row",
                           c::CaseMaterialRows::prepare(
                               ready, thin, prepared, c::CaseMaterialVertexSite{0, 1, 1},
                               projection, 1e-13, limits.chart, plan, original_key));
            const auto other_vertex = take_stage(
                "Other vertex row", c::CaseMaterialRows::prepare(
                                        ready, thin, prepared, c::CaseMaterialVertexSite{1, 1, 1},
                                        projection, 1e-13, limits.chart, plan, other_key));
            const bool paired = precision == core::Precision::TwoWord;
            const auto capacity =
                static_cast<core::Index>(prepared.reference_coordinates().size() * 3);
            const auto destination =
                take(PgVolumePositionResult::allocate(capacity, precision, plan));
            const auto memory = std::max(destination.workspace_bytes(), core::Index{65536});
            core::Workspace action_workspace{
                take(plan.allocate<std::byte>(memory, core::Operation::EvaluateStep))};
            std::vector<double> q_high, q_low, v_high, v_low;
            const std::array speed{Q{1}, Q{-2}, Q{3}};
            const auto append = [&](const Q& exact, std::vector<double>& high,
                                    std::vector<double>& low) {
                high.push_back(exact.convert_to<double>());
                if (paired) {
                    const auto first =
                        take(ExactRational::from_binary64(high.back(), limits.chart.algebra, plan));
                    const Q residual = exact - q(first);
                    low.push_back(residual.convert_to<double>());
                }
            };
            for (std::size_t j = 0; j < prepared.reference_coordinates().size(); ++j)
                for (std::size_t axis = 0; axis < speed.size(); ++axis) {
                    append(q(prepared.reference_coordinates()[j][axis]), q_high, q_low);
                    append(q(prepared.translation()[j]) * speed[axis], v_high, v_low);
                }
            const PgCartesianWords q_state{precision, q_high, q_low};
            const PgCartesianWords v_state{precision, v_high, v_low};
            const c::CaseMaterialActionLimits apply{steps, max_error, max_error, max_error, {}};
            const auto position =
                take_stage("Position and velocity", rows.evaluate(patch_id, q_state, v_state, apply,
                                                                  action_workspace, plan));
            const auto word = [](PgCartesianWords words, std::size_t index) {
                return words.high[index] + (words.low.empty() ? 0.0 : words.low[index]);
            };
            CHECK(std::abs(word(position.position.words(), 0) - 17. / 4.) < max_error);
            CHECK(std::abs(word(position.position.words(), 1) + 5. / 2.) < max_error);
            CHECK(std::abs(word(position.position.words(), 2) - 161. / 32.) < max_error);
            CHECK(std::abs(word(position.velocity.words(), 0) - 1.) < max_error);
            CHECK(std::abs(word(position.velocity.words(), 1) + 2.) < max_error);
            CHECK(std::abs(word(position.velocity.words(), 2) - 3.) < max_error);
            if (!position.tangents) {
                FAIL("Prepared rows must retain the collocation tangent pair");
                return;
            }
            CHECK(std::abs(word(position.tangents->words(), 0) - 1.) < max_error);
            CHECK(std::abs(word(position.tangents->words(), 4) - 2.) < max_error);
            CHECK(std::abs(word(position.tangents->words(), 5) - 1. / 8.) < max_error);
            const std::array force{0., 0., 2.};
            const std::array zero{0., 0., 0.};
            const PgCartesianWords loads{precision, force,
                                         paired ? std::span<const double>{zero}
                                                : std::span<const double>{}};
            const auto back = take_stage(
                "Original force", original_vertex.pullback(patch_id, loads, {steps, max_error, {}},
                                                           action_workspace, plan));
            CHECK(std::get<c::CaseMaterialVertexSite>(back.original_site).original_span_cell == 1);
            CHECK(back.surface.shell_id == 1);
            CHECK(back.patch == patch_id);
            const auto dual_words = back.force.words();
            double work = 0;
            for (std::size_t k = 0; k < dual_words.high.size(); ++k)
                work += word(dual_words, k) * word(v_state, k);
            CHECK(std::abs(work - 6.) < max_error);
            namespace interval = aero::p1;
            constexpr auto force_radius = 0x1p-35;
            aero::LocalRootScratch enclosure_scratch;
            const auto zero_force =
                aero::enclose_p1_value(interval::integer(0), precision, enclosure_scratch);
            const interval::Interval z_force{aero::decode_p1_word(2. - force_radius).lower,
                                             aero::decode_p1_word(2. + force_radius).upper};
            const c::DiscreteLoadVector enclosed_force{
                zero_force, zero_force,
                aero::enclose_p1_value(z_force, precision, enclosure_scratch)};
            const auto contribution = [&](const c::CaseMaterialLoadKey& key) {
                return c::DiscreteOriginalLoadContribution{
                    key.face, key.facet, key.local_vertex, key.canonical, {}, enclosed_force};
            };
            const auto first_load = contribution(original_key);
            const auto second_load = contribution(other_key);
            const auto enclosed =
                take_stage("Original force enclosure",
                           original_vertex.pullback_enclosed(patch_id, first_load,
                                                             {steps, max_error, {}}, plan));
            const auto second = take_stage(
                "Other force enclosure", other_vertex.pullback_enclosed(
                                             patch_id, second_load, {steps, max_error, {}}, plan));
            CHECK(second.original_site.chord_column == 1);
            const auto before_swap = plan.allocated_bytes();
            check_failure(original_vertex.pullback_enclosed(patch_id, second_load,
                                                            {steps, max_error, {}}, plan),
                          core::FailureCode::StaleGeneration);
            check_failure(
                other_vertex.pullback_enclosed(patch_id, first_load, {steps, max_error, {}}, plan),
                core::FailureCode::StaleGeneration);
            CHECK(plan.allocated_bytes() == before_swap);
            CHECK(enclosed.original_site.original_span_cell == 1);
            double center_work = 0., work_radius = 0.;
            const auto scaled = [](const aero::ScaledEnclosure& value) {
                const auto center = std::visit(
                    [](const auto& x) {
                        if constexpr (std::is_same_v<std::remove_cvref_t<decltype(x)>,
                                                     aero::SingleWord>)
                            return x.value;
                        else
                            return x.high + x.low;
                    },
                    value.center());
                return std::scalbn(center, value.exponent());
            };
            for (std::size_t column = 0; column < enclosed.force.size(); ++column) {
                const auto& row = enclosed.force.values()[column];
                if (!row) {
                    FAIL("A structural column force must hold its enclosure");
                    return;
                }
                for (std::size_t axis = 0; axis < row->size(); ++axis) {
                    const auto& value = (*row)[axis];
                    const auto motion = word(v_state, 3 * column + axis);
                    center_work += motion * scaled(value);
                    work_radius += std::abs(motion) * std::scalbn(value.radius(), value.exponent());
                }
            }
            CHECK(std::abs(center_work - 6.) < max_error);
            CHECK(work_radius >= 3 * force_radius);

            auto stale = patch_id;
            stale.bytes.front() ^= std::byte{1};
            check_failure(original_vertex.pullback(stale, loads, {steps, max_error, {}},
                                                   action_workspace, plan),
                          core::FailureCode::StaleGeneration);
        }
    }

    SECTION("Only the second triangle on the shared edge needs retained storage") {
        const auto check_shared_edge = [&](bool subdivide) {
            auto modified = wire;
            auto& thickness =
                modified.field("model").field("geometry").elements.at(0).field("thickness");
            auto knots = a::parse(R"([
              [{"numerator":"0","denominator":"1"},{"numerator":"0","denominator":"1"}],
              [{"numerator":"5","denominator":"8"},{"numerator":"0","denominator":"1"}],
              [{"numerator":"1","denominator":"1"},{"numerator":"0","denominator":"1"}],
              [{"numerator":"0","denominator":"1"},{"numerator":"1","denominator":"1"}],
              [{"numerator":"5","denominator":"8"},{"numerator":"1","denominator":"1"}],
              [{"numerator":"1","denominator":"1"},{"numerator":"1","denominator":"1"}]])");
            if (subdivide)
                knots.elements.push_back(a::parse(R"(
                  [{"numerator":"15","denominator":"16"},{"numerator":"1","denominator":"3"}])"));
            thickness.set("vertices", knots);
            thickness.set("triangles",
                          a::parse(subdivide ? "[[0,1,4],[0,4,3],[1,2,6],[2,5,6],[5,1,6],[1,5,4]]"
                                             : "[[0,1,4],[0,4,3],[1,2,5],[1,5,4]]"));
            thickness.set("values", a::parse(subdivide ? "[0.25,0.25,0.25,0.25,0.25,0.25,0.25]"
                                                       : "[0.25,0.25,0.25,0.25,0.25,0.25]"));
            const auto si = checked_case(modified);
            const auto support =
                take(c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan));
            const auto source = take(take(support.support())->source());
            const auto triangles = take(source.partition.triangles());
            const auto result = take(
                c::evaluate_case_material_collocation_reference(support, 0, 1, limits.chart, plan));
            CHECK(q(result.reference.s) == Q{5} / 8);
            CHECK(q(result.reference.t) == Q{3} / 4);
            REQUIRE(result.alternate_count == 1);
            CHECK(result.alternate.size() == 1);
            CHECK(result.alternate.values().front().partition_record !=
                  result.reference.partition_record);
            return triangles.size();
        };
        const auto original = check_shared_edge(false);
        CHECK(check_shared_edge(true) > original);
    }

    SECTION("Matching point position cannot hide an incorrect material tangent") {
        auto& independent = model.field("geometry").elements.at(1);
        independent.set("coefficients", a::parse(R"([
          {"powers":[0,0],"coefficient":{"numerator":"-3","denominator":"64"}},
          {"powers":[0,1],"coefficient":{"numerator":"1","denominator":"8"}}])"));
        const auto si = checked_case(wire);
        const auto new_ready = take(c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan));
        const auto new_thin = take(c::CaseReferenceSurface::prepare(si, 2, limits.chart, plan));
        const auto at_same_position = take(new_thin.evaluate(
            located.chart.aerodynamic[0], located.chart.aerodynamic[1], limits.chart, plan));
        CHECK(q(at_same_position.position[2]) == Q{161} / 32);
        const auto stale = c::qualify_case_material_collocation_reference(ready, new_thin, 0, 1,
                                                                          limits.chart, plan);
        REQUIRE_FALSE(stale);
        CHECK(stale.error().code == core::FailureCode::StaleGeneration);
        const auto mismatch = c::qualify_case_material_collocation_reference(new_ready, new_thin, 0,
                                                                             1, limits.chart, plan);
        REQUIRE_FALSE(mismatch);
        CHECK(mismatch.error().code == core::FailureCode::GeometryInvalid);
    }
    SECTION("The subdivision allowance distinguishes uncertainty from a proved domain") {
        const auto nonlinear = a::parse(R"([
          {"powers":[2,0],"coefficient":[{"numerator":"-1","denominator":"2"},
             {"numerator":"0","denominator":"1"},{"numerator":"0","denominator":"1"}]},
          {"powers":[3,0],"coefficient":[{"numerator":"1","denominator":"3"},
             {"numerator":"0","denominator":"1"},{"numerator":"0","denominator":"1"}]}])");
        // ds/dxi = (xi-1/2)^2 + 1/64. The degree-six whole-panel Bernstein
        // coefficients straddle zero, while the two half-panels certify positivity.
        for (auto& row : attachment.field("material_map").field("pieces").elements) {
            auto& terms = row.field("terms").elements;
            terms.at(1).field("coefficient").elements.at(0).set("numerator", a::string("17"));
            terms.at(1).field("coefficient").elements.at(0).set("denominator", a::string("64"));
            terms.insert(terms.end(), nonlinear.elements.begin(), nonlinear.elements.end());
        }
        const auto si = checked_case(wire);
        auto no_split = limits;
        no_split.maximum_subdivisions = 0;
        const auto unresolved = c::CaseMaterialChart::prepare(si, 1, no_split, workspace, plan);
        REQUIRE_FALSE(unresolved);
        CHECK(unresolved.error().code == core::FailureCode::PrecisionUnresolved);
        const auto proved = take(c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan));
        const auto right_mid = take(proved.collocation(0, 1, limits.chart, plan));
        CHECK(q(right_mid.chord_tangent[0]) == Q{5} / 64);
    }
}

namespace {
void check_frozen_curved_point(const PgReferenceGeometry& ready, const PgReferenceLimits& limits,
                               bool r4_interface, std::size_t shell, const Q& h, Fixture& fixture,
                               core::ResourcePlan& plan) {
    const Q s{3, 11}, t{5, 13};
    const auto depth = fixture.r("2", "3");
    const auto& partition = take(ready.source()).partition;
    const auto volumes = take(partition.volumes());
    const auto triangles = take(partition.triangles());
    const auto vertices = take(partition.vertices());
    std::optional<PgReferenceValue> observed;
    for (std::size_t i = 0; i < volumes.size(); ++i) {
        const auto& triangle = triangles[static_cast<std::size_t>(volumes[i].triangle)];
        const auto& a = vertices[static_cast<std::size_t>(triangle.vertices[0])];
        const auto& b = vertices[static_cast<std::size_t>(triangle.vertices[1])];
        const auto& c_ = vertices[static_cast<std::size_t>(triangle.vertices[2])];
        const Q ds = s - q(a.s), dt = t - q(a.t);
        const Q bs = q(b.s) - q(a.s), bt = q(b.t) - q(a.t);
        const Q cs = q(c_.s) - q(a.s), ct = q(c_.t) - q(a.t);
        const Q determinant = bs * ct - bt * cs;
        REQUIRE(determinant > 0);
        const Q u = (ds * ct - dt * cs) / determinant;
        const Q v = (bs * dt - bt * ds) / determinant;
        if (u <= 0 || v <= 0 || u + v >= 1)
            continue;
        REQUIRE_FALSE(observed);
        const auto coordinate_u = rat(fixture, numerator(u), denominator(u));
        const auto coordinate_v = rat(fixture, numerator(v), denominator(v));
        observed.emplace(take(ready.evaluate(
            PgReferenceVolumePoint{static_cast<core::Index>(i), coordinate_u, coordinate_v, depth},
            std::nullopt, limits, plan)));
    }
    if (!observed) {
        FAIL("The asymmetric frozen point must lie strictly inside one volume triangle");
        return;
    }
    const auto& point = *observed;
    CHECK(q(point.s) == s);
    CHECK(q(point.t) == t);
    CHECK(q(point.zeta) == Q{1} / 3);

    // Frozen R4 interface and R5 share these world-height coefficients, except
    // for the xy term. The formula does not read the Case chart's coefficient list.
    const Q x = r4_interface ? Q((Q{shell} + s) / 2) : s;
    const Q& y = t;
    const Q xy_coefficient = r4_interface ? Q{7, 100} : Q{0};
    const Q height = x * x / 5 + y * y / 10 + xy_coefficient * x * y + x * x * x / 30 -
                     y * y * y / 50 + x * x * y * y / 40;
    const Q fx = 2 * x / 5 + xy_coefficient * y + x * x / 10 + x * y * y / 20;
    const Q fy = y / 5 + xy_coefficient * x - 3 * y * y / 50 + x * x * y / 20;
    REQUIRE(fx != fy);
    const Q g = 1 + fx * fx + fy * fy;
    const Q z = r4_interface ? Q(h / 6) : Q(h * (1 + x / 10 + y / 20) / 6);
    CHECK(q(point.g) == g);
    const std::array<Q, 3> midsurface{x, y, height};
    const std::array<Q, 3> direction{-fx, -fy, Q{1}};
    for (std::size_t d = 0; d < direction.size(); ++d) {
        CAPTURE(shell, d);
        CHECK(point.normal[d].rational.sign() == 0);
        CHECK(q(point.normal[d].radical) == direction[d] / g);
        CHECK(q(point.position_metres[d].rational) == midsurface[d]);
        CHECK(q(point.position_metres[d].radical) == z * direction[d] / g);
    }
}
} // namespace

TEST_CASE("The frozen V-PG Case series prepares its physical PG references",
          "[.frozen-vpg][V-PG][FD-03][SH-D02][verification]") {
    std::ifstream manifest_file{"manifest.json", std::ios::binary};
    REQUIRE(manifest_file);
    const auto manifest = nlohmann::json::parse(manifest_file);
    const auto& cases = manifest.at("cases");
    REQUIRE(cases.size() == 34);
    const auto& limits = case_pg_reference_limits();
    Fixture sample;
    const auto third = sample.r("1", "3");
    const auto half = sample.r("1", "2");
    std::size_t prepared_shells = 0;
    std::size_t curved_points = 0;
    for (const auto& entry : cases) {
        const auto path = entry.at("case").get<std::string>();
        CAPTURE(path);
        std::ifstream case_file{path, std::ios::binary};
        REQUIRE(case_file);
        const std::string wire{std::istreambuf_iterator<char>{case_file},
                               std::istreambuf_iterator<char>{}};
        const auto si = checked_case_wire(wire);
        const auto& grid = entry.at("n");
        const auto count = grid.is_array() ? grid.size() : 1;
        const auto& thickness = entry.at("h");
        const Q h = q(sample.r(thickness.at("numerator").get<std::string>(),
                               thickness.at("denominator").get<std::string>()));
        for (std::size_t shell = 0; shell < count; ++shell) {
            core::ResourcePlan plan{profile};
            core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
            const auto result =
                c::prepare_case_pg_reference(si, shell + 1, limits, workspace, plan);
            if (!result)
                UNSCOPED_INFO("Preparation failure " << static_cast<unsigned>(result.error().code));
            REQUIRE(result);
            const auto& ready = *result;
            const auto source = take(ready.source());
            CHECK(take(source.graph.view()).n ==
                  (grid.is_array() ? grid.at(shell) : grid).get<core::Index>());
            const auto volumes = take(source.partition.volumes());
            const auto triangles = take(source.partition.triangles());
            REQUIRE_FALSE(volumes.empty());
            Q area = 0;
            for (const auto& triangle : triangles)
                area += q(triangle.twice_area) / 2;
            CHECK(area == (path.starts_with("r5-") ? Q{4} / 5 : Q{1}));
            const auto at = take(
                ready.evaluate(PgReferenceVolumePoint{static_cast<core::Index>(volumes.size() / 2),
                                                      third, third, half},
                               std::nullopt, limits.geometry, plan));
            const auto variable = entry.at("variable").get<bool>();
            const Q expected = variable ? h * (1 + q(at.s) / 10 + q(at.t) / 20) : h;
            CHECK(q(at.full_thickness_metres) == expected);
            CHECK(at.layer == core::LayerId{shell + 1});
            const bool r4_interface = path.starts_with("r4-interface-");
            if (r4_interface || path.starts_with("r5-taper-")) {
                check_frozen_curved_point(ready, limits.geometry, r4_interface, shell, h, sample,
                                          plan);
                ++curved_points;
            }
            ++prepared_shells;
        }
    }
    CHECK(prepared_shells == 36);
    CHECK(curved_points == 8);
}

TEST_CASE("Case chart entry points retain the original support rows",
          "[V-PG][SH-D05][SH-D07][CN-D03][J1-D03][verification][case-pg-chart-entry]") {
    auto input = a::root();
    const auto verify = [](const c::CasePgChart& prepared) {
        const auto selected = take(prepared.shell_reference(numerics::PatchId{1}, 1));
        const auto& original = prepared.chart().original();
        REQUIRE(original.sources().size() == 1);
        const auto& support = original.sources().front();
        CHECK(support.id == PgConstraintId{1});
        CHECK(support.kind == PgTraceKind::Support);
        CHECK(support.left == numerics::PatchId{1});
        CHECK(support.first_row == 0);
        REQUIRE(support.rows > 0);
        REQUIRE(static_cast<std::size_t>(support.rows) == original.original_rows().size());
        const auto coordinates = selected.patch().reference_coordinates();
        bool nonzero = false;
        for (core::Index row = 0; row < support.rows; ++row) {
            const auto& metadata = original.original_rows()[static_cast<std::size_t>(row)];
            CHECK(metadata.source == 0);
            std::array<Q, 3> value{};
            for (const auto& term : take(original.row(row))) {
                const auto& point = coordinates[static_cast<std::size_t>(term.column)];
                for (std::size_t axis = 0; axis < point.size(); ++axis)
                    value[axis] += q(term.coefficient) * q(point[axis]);
            }
            for (std::size_t axis = 0; axis < value.size(); ++axis) {
                CHECK(value[axis] == q(metadata.prescribed[axis]));
                nonzero = nonzero || value[axis] != 0;
            }
        }
        CHECK(nonzero);
    };

    Fixture f;
    constexpr std::size_t plane_order = 7;
    const auto plane_weight = f.r("1", "7"), depth_weight = f.r("1", "3");
    std::array<ExactRational, plane_order> coordinates;
    std::vector<PgLineQuadratureNode> line;
    line.reserve(coordinates.size());
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        coordinates[i] = rat(f, I{2 * i + 1}, I{2 * plane_order});
        line.push_back({coordinates[i], plane_weight});
    }
    const auto quarter = f.r("1", "4"), half = f.r("1", "2"), three_quarters = f.r("3", "4");
    const std::array depth{PgLineQuadratureNode{quarter, depth_weight},
                           PgLineQuadratureNode{half, depth_weight},
                           PgLineQuadratureNode{three_quarters, depth_weight}};
    const std::array rules{c::CasePgRuleBinding{1, PgVolumeProductRule{line, line, depth}}};
    auto arithmetic = query_limits();
    arithmetic.maximum_scalar_operations = 300'000'000;
    arithmetic.maximum_partition_visits = 100'000'000;
    auto exact = arithmetic;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    const c::CasePgChartLimits limits{
        case_pg_reference_limits(),
        {profile, steps, 128, {}},
        {768, 704},
        {arithmetic, steps},
        {768, 192},
        {profile, steps, {}},
        arithmetic,
        {motion_exact_limits(), 10'000, c::case_motion_frame_interval_scratch_bytes},
        {exact, 120'000},
        {exact, 1, 1, 500, 120'000},
        {exact, 300, 480, 70'000},
        100'000};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    core::ResourcePlan plan{profile};
    SECTION("Fixed support") {
        const auto source = checked_case(input);
        const auto prepared =
            take(c::prepare_case_pg_chart(source, rules, limits, workspace, plan));
        CHECK(prepared.motion() == nullptr);
        const auto material = take(prepared.material_patch(numerics::PatchId{1}, 1));
        const auto points = take(prepared.static_point_patch(numerics::PatchId{1}, 1));
        CHECK(&material.patch() == &points.patch());
        CHECK(material.source().source == points.source().source);
        verify(prepared);
    }
    const auto transient = [&] {
        input.set(
            "initial",
            a::parse(R"({"kind":"equilibrium","branch":"1","perturbation":{"kind":"none"}})"));
        auto& analysis = input.field("analysis");
        analysis.set("kind", a::string("transient"));
        analysis.erase("speed");
        input.field("numerics").field("scales").elements.push_back(a::scale("structural_velocity"));
    };
    SECTION("A fixed support during transient analysis") {
        transient();
        input.field("analysis")
            .set("intervals", a::parse(R"([{"start":0,"end":1,"step":1,"restart":"initial"}])"));
        const auto source = checked_case(input);
        const auto prepared =
            take(c::prepare_case_pg_chart(source, rules, limits, workspace, plan));
        REQUIRE(prepared.motion() == nullptr);
        REQUIRE_FALSE(prepared.static_source());
        const auto bound = take(prepared.material_patch(numerics::PatchId{1}, 1));
        CHECK(bound.source().source == take(take(source.source_case()).get().identity()).source);
        const auto denied = prepared.static_point_patch(numerics::PatchId{1}, 1);
        REQUIRE_FALSE(denied);
        CHECK(denied.error().code == core::FailureCode::Unsupported);
        const c::CaseFlowClockLimits clock_limits{
            {motion_exact_limits(), motion_limits.curve, 100}, 8, 8};
        const auto grid =
            take(c::prepare_case_reference_clock(source, stamp, clock_limits, case_budget, plan));
        const auto fixed_position = bound.patch().reference_coordinates();
        const std::vector<PgCartesianExactPosition> fixed_velocity(fixed_position.size());
        const auto id = take(prepared.chart().identity());
        constexpr c::CasePgJ1ConstraintLimits j1_limits{1e-10, 1e-10, 4096, 120'000, 2'000'000};
        const auto prepare = [&](c::CaseFlowClockQuery address) {
            return c::prepare_case_pg_j1_constraints(prepared, grid, address, nullptr,
                                                     {id, fixed_position}, {id, fixed_velocity},
                                                     j1_limits, plan);
        };
        CHECK(prepare({stamp, 0, 0, Right}));
        check_failure(prepare({stamp, 0, 1, Right}), core::FailureCode::InvalidInput);
        check_failure(prepare({stamp, 1, 0, Right}), core::FailureCode::InvalidInput);
        constexpr p::PchipInputStamp foreign{stamp.issuer, p::PchipInputGeneration{9}};
        check_failure(prepare({foreign, 0, 0, Right}), core::FailureCode::StaleGeneration);
    }
    SECTION("Time-dependent support") {
        transient();
        input.field("analysis")
            .set(
                "intervals",
                a::parse(
                    R"([{"start":0,"end":1,"step":1,"restart":"initial"},{"start":1,"end":2,"step":1,"restart":"event"}])"));
        input.field("model")
            .field("supports")
            .elements.at(0)
            .field("motion")
            .set(
                "translation",
                a::parse(
                    R"({"kind":"pchip","times":[0,1,2],"values":[[0,0,0],[1,-2,3],[3,-6,9]],"outside":{"kind":"reject"}})"));
        const c::CaseUniformFlowLimits uniform{motion_exact_limits(), motion_limits.curve, 100};
        const c::CaseClockedPrescribedLimits clocks{
            {{uniform, 8, 8}, {uniform, 2048, 50'000}},
            {limits.support_frame, motion_limits, 2048, 50'000},
            case_budget};
        const c::CaseStructuralSupportLimits support_limits{
            {clocks, 65'536, 2'000'000, 500}, {exact, exact, 500}, limits.trace, 1, 100'000, 1};
        p::CurveWorkspace motion_workspace;
        input.field("model")
            .field("supports")
            .elements[0]
            .field("motion")
            .set("events", a::parse("[0,1,2]"));
        input.field("model").field("materials").elements[0].set("density", a::parse("2"));
        for (auto& thickness : input.field("model")
                                   .field("geometry")
                                   .elements[0]
                                   .field("thickness")
                                   .field("values")
                                   .elements)
            thickness = a::parse("0.25");
        const auto source = checked_case(input);
        const auto prepared = take(c::prepare_case_pg_motion_chart(
            source, rules, limits, stamp, support_limits, workspace, motion_workspace, plan));
        const auto* motion = prepared.motion();
        REQUIRE(motion != nullptr);
        CHECK(motion->support().group_count() == 1);
        CHECK(&motion->support().chart() == &prepared.chart());
        verify(prepared);
        const auto denied = prepared.static_point_patch(numerics::PatchId{1}, 1);
        REQUIRE_FALSE(denied);
        CHECK(denied.error().code == core::FailureCode::Unsupported);
        const auto exhausted = prepared.material_patch(numerics::PatchId{1}, 0);
        REQUIRE_FALSE(exhausted);
        CHECK(exhausted.error().code == core::FailureCode::ResourceExceeded);
        const auto shell = take(prepared.material_patch(numerics::PatchId{1}, 1));
        const auto identity = take(shell.patch().info()).identity;
        const auto position = shell.patch().reference_coordinates();
        const auto translation = shell.patch().translation();
        const auto& original = prepared.chart().original();
        REQUIRE(prepared.chart().original().layout().size() == 1);
        CHECK(shell.source().source == motion->source().source);
        CHECK(take(prepared.shell_reference(numerics::PatchId{1}, 1)).columns().basis == identity);

        const std::array<std::uint32_t, 1> word{1};
        const std::array<std::uint32_t, 2> denom{0, 1U << 12U};
        const p::RationalView unit{1, word, word}, null{0, {}, word};
        const c::CaseFlowComponentBudget tol{unit, {1, word, denom}, null};
        std::array<c::CaseFlowComponentBudget, 36> pose{};
        std::array<c::CaseFlowComponentBudget, 9> rows{};
        pose.fill(tol);
        rows.fill(tol);
        const c::CasePgSupportProjection projection{core::Precision::TwoWord, pose, rows, rows};
        const auto event = [&](c::CaseFlowClockQuery node) {
            return take(c::evaluate_case_structural_pg_support(*motion, *motion, node, Second,
                                                               projection, motion_workspace,
                                                               support_limits.evaluation, plan));
        };
        const auto lhs = event({stamp, 0, 1, Left}), rhs = event({stamp, 1, 0, Right});
        REQUIRE(lhs.rows() == original.original_rows().size());
        REQUIRE(rhs.rows() == lhs.rows());
        CHECK(lhs.chart() == rhs.chart());
        CHECK(q(lhs.node().seconds) == 1);
        CHECK(q(rhs.node().seconds) == 1);
        CHECK(lhs.node().address.side == Left);
        CHECK(rhs.node().address.side == Right);

        const auto enclosed = [](const io::SiEnclosure& record, const Q& wanted) {
            const auto& x = std::get<io::ScaledTwoWord>(record);
            const auto scale = x.exponent2 >= 0 ? Q{I{1} << static_cast<unsigned>(x.exponent2)}
                                                : Q{1, I{1} << static_cast<unsigned>(-x.exponent2)};
            const Q center = (Q{x.high} + Q{x.low}) * scale;
            const Q radius = Q{x.radius} * scale;
            CHECK(center - radius <= wanted);
            CHECK(center + radius >= wanted);
        };
        const std::array<Q, 3> component{1, -2, 3};
        const auto dir = [&](const Q& rate) {
            std::vector<PgCartesianExactPosition> a(position.size());
            for (std::size_t col = 0; col < position.size(); ++col)
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const Q v = q(translation[col]) * component[axis] * rate;
                    a[col][axis] = rat(f, numerator(v), denominator(v));
                }
            return a;
        };
        const auto id = take(prepared.chart().identity());
        auto initial_position = dir(Q{1});
        for (std::size_t col = 0; col < initial_position.size(); ++col)
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const Q x = q(initial_position[col][axis]) + q(position[col][axis]);
                initial_position[col][axis] = rat(f, numerator(x), denominator(x));
            }
        const auto initial_velocity = dir(Q{4, 3});
        const auto clock = rhs.node().address;
        const auto grid = take(c::prepare_case_reference_clock(
            source, stamp, clocks.flow.clock_and_wake, clocks.maximum_event_work, plan));
        constexpr c::CasePgJ1ConstraintLimits j1_limits{1e-10, 1e-10, 4096, 120'000, 2'000'000};
        const auto prepare_j1 = [&](const c::CaseStructuralSupportSample& sample,
                                    std::span<const PgCartesianExactPosition> q0,
                                    std::span<const PgCartesianExactPosition> v0) {
            return c::prepare_case_pg_j1_constraints(prepared, grid, clock, &sample, {id, q0},
                                                     {id, v0}, j1_limits, plan);
        };
        const auto j1 = take(prepare_j1(rhs, initial_position, initial_velocity));
        CHECK(j1.chart() == id);
        CHECK(j1.clock().interval == clock.interval);
        const auto constraint_matrix = j1.matrix();
        REQUIRE(j1.acceleration() == 3 * position.size());
        REQUIRE(j1.acceleration_rhs().size() == 3 * rhs.rows());
        const auto pivots = prepared.chart().pivots();
        REQUIRE_FALSE(pivots.empty());
        REQUIRE(j1.independent().size() == 3 * pivots.size());
        REQUIRE(j1.independent().size() < j1.acceleration_rhs().size());
        for (std::size_t i = 0; i < pivots.size(); ++i)
            for (std::size_t axis = 0; axis < 3; ++axis)
                CHECK(j1.independent()[3 * i + axis] ==
                      3 * static_cast<std::size_t>(pivots[i].original_row) + axis);

        for (std::size_t row = 0; row < rhs.rows(); ++row) {
            Q rigid = 0;
            auto entry = constraint_matrix.offsets[row];
            for (const auto& term : take(original.row(static_cast<core::Index>(row)))) {
                const auto col = static_cast<std::size_t>(term.column);
                rigid += q(term.coefficient) * q(translation[col]);
                CHECK(constraint_matrix.columns[entry] == col);
                const auto* coefficient = constraint_matrix.coefficients.value(entry++);
                REQUIRE(coefficient);
                const auto [center, radius] = mixed_wake_envelope(*coefficient);
                CHECK(abs(center - q(term.coefficient)) <= radius);
            }
            CHECK(entry == constraint_matrix.offsets[row + 1]);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& retained = j1.acceleration_rhs()[3 * row + axis];
                if (!retained)
                    FAIL("Every acceleration constraint must retain its right-hand side");
                const auto [center, radius] = mixed_wake_envelope(*retained);
                CHECK(abs(center - rigid * component[axis] * Q{5, 3}) <= radius);
            }
        }
        check_failure(prepare_j1(lhs, initial_position, initial_velocity),
                      core::FailureCode::StaleGeneration);
        check_failure(prepare_j1(rhs, position, initial_velocity),
                      core::FailureCode::LinearUnconverged);
        const auto stopped_velocity = dir(Q{0});
        check_failure(prepare_j1(rhs, initial_position, stopped_velocity),
                      core::FailureCode::LinearUnconverged);
        const auto bound =
            take(j1.bind({{j1.acceleration(), 1, 0}, {}, {}, {}, {}, {}, {}, {}, {}}));
        CHECK(bound.layout.constraint == j1.acceleration_rhs().size());
        if (!bound.cartesian_constraints)
            FAIL("The bound initial system must use the original Cartesian CSR");
        CHECK(bound.cartesian_constraints->coefficients.size() ==
              constraint_matrix.coefficients.size());

        const auto aleft = dir(Q{1, 3}), aright = dir(Q{5, 3});
        const auto gleft = take(original.apply({original.layout(), aleft}, exact, workspace, plan));
        const auto gright =
            take(original.apply({original.layout(), aright}, exact, workspace, plan));
        unsigned active_rows = 0;
        for (std::size_t row = 0; row < lhs.rows(); ++row) {
            Q rigid = 0;
            for (const auto& term : take(original.row(static_cast<core::Index>(row))))
                rigid +=
                    q(term.coefficient) * q(translation[static_cast<std::size_t>(term.column)]);
            active_rows += rigid != 0;
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const Q l = rigid * component[axis] / 3, r = 5 * l;
                CHECK(q(gleft.values()[row][axis]) == l);
                CHECK(q(gright.values()[row][axis]) == r);
                const Q placement =
                    q(original.original_rows()[row].prescribed[axis]) + rigid * component[axis];
                const Q velocity = rigid * component[axis] * Q{4, 3};
                enclosed(lhs.original_rhs()[row * 3 + axis], placement);
                enclosed(rhs.original_rhs()[row * 3 + axis], placement);
                enclosed(lhs.original_rhs()[(lhs.rows() + row) * 3 + axis], velocity);
                enclosed(rhs.original_rhs()[(rhs.rows() + row) * 3 + axis], velocity);
                enclosed(lhs.original_rhs()[(2 * lhs.rows() + row) * 3 + axis], l);
                enclosed(rhs.original_rhs()[(2 * rhs.rows() + row) * 3 + axis], r);
            }
        }
        REQUIRE(active_rows > 0);

        // One centroid per actual partition triangle, used to check the original action.
        const auto& partition = ::partition(shell.patch());
        const auto volume = take(partition.volumes());
        const auto triangles = take(partition.triangles());
        const auto vertices = take(partition.vertices());
        REQUIRE_FALSE(volume.empty());
        REQUIRE(take(partition.layers()).size() == 1);
        std::vector<Q> physical_mass;
        Q sum_mass = 0;
        for (const auto& cell : volume) {
            const auto& triangle = triangles[static_cast<std::size_t>(cell.triangle)];
            const auto& v0 = vertices[static_cast<std::size_t>(triangle.vertices[0])];
            const auto& v1 = vertices[static_cast<std::size_t>(triangle.vertices[1])];
            const auto& v2 = vertices[static_cast<std::size_t>(triangle.vertices[2])];
            const Q twice = (q(v1.s) - q(v0.s)) * (q(v2.t) - q(v0.t)) -
                            (q(v2.s) - q(v0.s)) * (q(v1.t) - q(v0.t));
            REQUIRE(twice > 0);
            physical_mass.push_back(twice / 4); // Area × thickness(1/4 m) × density(2 kg/m³).
            sum_mass += physical_mass.back();
        }
        CHECK(sum_mass == Q{1, 2});
        const auto third = f.r("1", "3"), half_point = f.r("1", "2");
        std::vector<PgOwnedDiscreteVolumePoint> mass_rule;
        std::vector<PgReferencePoint> quadrature;
        for (std::size_t i = 0; i < volume.size(); ++i) {
            const auto index = static_cast<core::Index>(i);
            mass_rule.push_back(
                {index, f.r("1", "3"), f.r("1", "3"), f.r("1", "2"), f.r("1", "2")});
            quadrature.emplace_back(PgReferenceVolumePoint{index, third, third, half_point});
        }
        const auto material =
            take(c::CasePgShellVolume::prepare(source, shell, mass_rule, exact, plan));
        const auto width = f.r("1", "100000000000000000000");
        const auto mass = take(
            material.mass(shell, mass_rule, {identity, aright}, {100, width, width}, exact, plan));
        const auto points = take(shell.patch().evaluate_reference(quadrature, exact, plan));
        REQUIRE(points.column_count == aright.size());
        REQUIRE(q(mass.mass_kg.lower) <= Q{1, 2});
        REQUIRE(q(mass.mass_kg.upper) >= Q{1, 2});
        std::vector<PgCartesianExactPosition> lambda(rhs.rows());
        std::vector<std::array<Q, 3>> independent_dual(aright.size());
        for (std::size_t row = 0; row < lambda.size(); ++row) {
            const Q weight{row + 1, 17};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const Q value = weight * component[axis];
                lambda[row][axis] = rat(f, numerator(value), denominator(value));
            }
            for (const auto& t : take(original.row(static_cast<core::Index>(row))))
                for (std::size_t axis = 0; axis < 3; ++axis)
                    independent_dual[static_cast<std::size_t>(t.column)][axis] +=
                        q(t.coefficient) * weight * component[axis];
        }
        const auto dual = take(original.transpose(lambda, exact, workspace, plan));
        Q net_x = 0;
        for (std::size_t col = 0; col < aright.size(); ++col) {
            Q moment = 0;
            for (std::size_t j = 0; j < volume.size(); ++j) {
                const auto& shape = points.columns.values()[j * aright.size() + col].value;
                REQUIRE(q(points.points.values()[j].g) == 1);
                moment += (q(shape.rational) + q(shape.radical)) * physical_mass[j];
            }
            net_x += q(translation[col]) * moment * Q{5, 3};
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const Q expected = moment * component[axis] * Q{5, 3};
                const auto& row = mass.action_kg_metres.values()[col][axis];
                CHECK(q(row.lower) <= expected);
                CHECK(q(row.upper) >= expected);
                const Q actual_dual = q(dual.values()[col][axis]);
                const Q load = expected + independent_dual[col][axis];
                CHECK(actual_dual == independent_dual[col][axis]);
                CHECK(q(row.lower) + actual_dual - load <= 0);
                CHECK(q(row.upper) + actual_dual - load >= 0);
            }
        }
        CHECK(net_x == Q{5, 6});
        const PgShellMassMatrixResolution resolution{100, width, width};
        const auto prepared_mass =
            take(material.mass_matrix(shell, mass_rule, resolution, exact, plan));
        const auto& matrix = prepared_mass.assembled();
        REQUIRE(matrix.patch == identity);
        REQUIRE(matrix.order == aright.size());
        const auto triangle_entries = matrix.order * (matrix.order + 1) / 2;
        REQUIRE(matrix.lower_kg.size() == triangle_entries);
        constexpr c::CasePgJ1StructureProjection projection_limits{4096, 2'000'000};
        const auto j1_mass =
            take(c::project_case_pg_j1_mass(shell, prepared_mass, projection_limits, plan));
        const auto rows_with_mass = take(j1_mass.bind(bound));
        if (!rows_with_mass.cartesian_mass)
            FAIL("The physical Case mass must use the scalar J1 block");
        const auto& projected_mass = rows_with_mass.cartesian_mass->lower;
        CHECK(j1_mass.patch() == identity);
        CHECK(j1_mass.interval_steps() >= triangle_entries);
        REQUIRE(projected_mass.size() == triangle_entries);
        auto too_short = projection_limits;
        too_short.maximum_interval_steps = j1_mass.interval_steps() - 1;
        check_failure(c::project_case_pg_j1_mass(shell, prepared_mass, too_short, plan),
                      core::FailureCode::ResourceExceeded);
        check_failure(j1_mass.bind(rows_with_mass), core::FailureCode::InvalidInput);
        CHECK(q(matrix.mass_kg.lower) <= sum_mass);
        CHECK(q(matrix.mass_kg.upper) >= sum_mass);
        std::vector<Q> shape_values;
        shape_values.reserve(points.columns.size());
        for (const auto& shape : points.columns.values())
            shape_values.push_back(q(shape.value.rational) + q(shape.value.radical));
        std::size_t index = 0;
        for (std::size_t row = 0; row < matrix.order; ++row) {
            for (std::size_t col = 0; col <= row; ++col) {
                Q expected = 0;
                for (std::size_t sample = 0; sample < mass_rule.size(); ++sample) {
                    const auto offset = sample * matrix.order;
                    expected += shape_values[offset + row] * shape_values[offset + col] *
                                physical_mass[sample];
                }
                const auto& value = matrix.lower_kg.values()[index];
                const auto* projected = projected_mass.value(index++);
                if (projected == nullptr)
                    FAIL("Every original scalar mass entry requires an enclosure");
                const auto [center, radius] = mixed_wake_envelope(*projected);
                CAPTURE(row, col);
                CHECK(q(value.lower) <= expected);
                CHECK(q(value.upper) >= expected);
                CHECK(center - radius <= q(value.lower));
                CHECK(center + radius >= q(value.upper));
            }
        }
        const auto missing_volume = material.mass_matrix(
            shell, std::span<const PgOwnedDiscreteVolumePoint>{mass_rule}.subspan(1), resolution,
            exact, plan);
        REQUIRE_FALSE(missing_volume);
        CHECK(missing_volume.error().code == core::FailureCode::InvalidInput);
        CAPTURE(gleft.size(), mass.action_kg_metres.size(), active_rows);
        CHECK(take(original.info()).rows > 0);
    }
}

TEST_CASE("Clocked rigid PG supports preserve original rows and reaction power",
          "[SH-D05][SH-D06][N4-04][AE-07][verification][negative]") {
    auto input = a::root("aerodynamic_prescribed_transient");
    input.field("units").set("time", a::string("s"));
    input.field("units").set("length", a::string("m"));
    input.field("units").set("angle", a::string("deg"));
    input.field("analysis")
        .set(
            "intervals",
            a::parse(
                R"([{"start":0,"end":1,"step":1,"restart":"initial"},{"start":1,"end":2,"step":1,"restart":"event"}])"));
    auto& motion = motion_json(input);
    motion.set("origin", a::parse(R"({"origin":[1,2,3],"rotation":[[0,-1,0],[1,0,0],[0,0,1]]})"));
    motion.set(
        "translation",
        a::parse(
            R"({"kind":"pchip","times":[0,1,2],"values":[[0,0,0],[1,0,0],[3,0,0]],"outside":{"kind":"reject"}})"));
    motion.set(
        "rotation_vector",
        a::parse(
            R"({"kind":"pchip","times":[0,2],"values":[[0,0,0],[0,0,180]],"outside":{"kind":"reject"}})"));
    motion.set("events", a::parse("[0,1,2]"));

    core::ResourcePlan memory{profile};
    aero::detail::UniformFlowWorkspace flow_workspace;
    p::CurveWorkspace motion_workspace;
    const c::CaseUniformFlowLimits uniform{motion_exact_limits(), motion_limits.curve, 100};
    const c::CaseClockedPrescribedLimits clocks{
        {{uniform, 8, 8}, {uniform, 2048, 50'000}},
        {{motion_exact_limits(), 10'000, c::case_motion_frame_interval_scratch_bytes},
         motion_limits,
         2048,
         50'000},
        case_budget};
    const auto prepare_case = [&](const a::JsonToken& json) {
        const auto source = checked_case(json);
        return take(c::prepare_case_clocked_prescribed_inputs(source, attachment_field(source),
                                                              stamp, flow_workspace,
                                                              motion_workspace, clocks, memory));
    };
    const auto clock = prepare_case(input), current = prepare_case(input);
    auto other = input;
    motion_json(other).set(
        "rotation_vector",
        a::parse(
            R"({"kind":"pchip","times":[0,2],"values":[[0,0,0],[0,0,178]],"outside":{"kind":"reject"}})"));
    const auto changed = prepare_case(other);

    Fixture f;
    const auto zero = f.r("0"), one = f.r("1");
    std::array<ExactRational, 9> rotation;
    for (const auto i : {0U, 4U, 8U})
        rotation[i] = f.r("1");
    const std::array<ExactRational, 3> origin{f.r("2"), f.r("-1"), f.r("0")};
    core::Workspace work{core::PlannedBuffer<std::byte>{}};
    const auto model = patch(f, {rotation, origin, one}, work, memory);
    const auto ranges = vertical_edges(f, model, Q{0}, Q{1});
    const auto spans = edge_spans(ranges, zero, one);
    auto limits = query_limits();
    limits.maximum_scalar_operations = 300'000'000;
    limits.maximum_partition_visits = 100'000'000;
    const auto support = take(
        PgFullTrace::prepare_support(model, spans, take(model.info()).identity,
                                     model.reference_coordinates(), {limits, 30000}, work, memory));
    constexpr PgConstraintId support_id{71}, duplicate_id{17};
    const std::array patches{PgConstraintPatchBinding{numerics::PatchId{12}, model}};
    const std::array sources{PgConstraintTraceBinding{support_id, support, 0, {}},
                             PgConstraintTraceBinding{duplicate_id, support, 0, {}}};
    auto exact = limits;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    const auto new_chart = [&] {
        auto original = take(PgGlobalConstraints::prepare(
            patches, sources, {limits, 1, 2, 4096, 30000}, work, memory));
        return take(
            PgSparseChart::prepare(std::move(original), {exact, 140, 140, 12000}, work, memory));
    };
    auto chart = new_chart();
    const auto identity = take(chart.identity());
    const auto count = chart.original().original_rows().size();
    const PgRigidSupportLimits support_limits{exact, exact, count};
    const auto qualify = [&](PgSparseChart& parent, std::span<const PgConstraintId> selected,
                             const PgRigidSupportLimits& bound) {
        return PgRigidSupportRows::prepare(std::move(parent), patches, selected, bound, work,
                                           memory);
    };
    // At the rest configuration both declarations agree. Moving just one
    // cannot be certified for the same whole rotation as its fixed duplicate.
    check_failure(qualify(chart, std::array{support_id}, support_limits),
                  core::FailureCode::InvalidInput);
    auto short_rows = support_limits;
    --short_rows.maximum_original_rows;
    check_failure(qualify(chart, std::array{support_id, duplicate_id}, short_rows),
                  core::FailureCode::ResourceExceeded);
    CHECK(take(chart.identity()) == identity);
    const auto prepared =
        take(qualify(chart, std::array{support_id, duplicate_id}, support_limits));

    const std::array<std::uint32_t, 1> word{1};
    const std::array<std::uint32_t, 2> denom{0, 1U << 12U};
    const p::RationalView unit{1, word, word}, null{0, {}, word};
    const c::CaseFlowComponentBudget tolerance{unit, {1, word, denom}, null};
    std::array<c::CaseFlowComponentBudget, 36> pose{};
    std::array<c::CaseFlowComponentBudget, 9> components{};
    pose.fill(tolerance);
    components.fill(tolerance);
    const std::array vector{tolerance, tolerance, tolerance};
    const c::CaseKnownFlowProjection flow{core::Precision::TwoWord, vector, vector, components};
    const c::CasePgSupportProjection projection{core::Precision::TwoWord, pose, components,
                                                components};
    const c::CasePgSupportLimits row_limits{clocks, 2048, 2'000'000, count};
    const auto evaluate = [&](const c::CaseClockedPrescribedInputs& live,
                              c::CaseFlowClockQuery node, const c::CasePgSupportLimits& caps) {
        return c::evaluate_case_clocked_pg_support(prepared, clock, live, node, {null, null, null},
                                                   flow, {}, Second, projection, flow_workspace,
                                                   motion_workspace, caps, memory);
    };
    const auto left = take(evaluate(current, {stamp, 0, 1, Left}, row_limits));
    const auto right = take(evaluate(current, {stamp, 1, 0, Right}, row_limits));
    check_failure(evaluate(changed, {stamp, 1, 0, Right}, row_limits),
                  core::FailureCode::StaleGeneration);
    check_failure(evaluate(current, {stamp, 0, 1, Right}, row_limits),
                  core::FailureCode::InvalidInput);
    auto work_short = row_limits;
    work_short.maximum_row_work = 1;
    check_failure(evaluate(current, {stamp, 1, 0, Right}, work_short),
                  core::FailureCode::ResourceExceeded);
    REQUIRE(left.rows == count);
    REQUIRE(right.rows == count);
    REQUIRE(left.orders == 3);
    CHECK(right.chart == identity);
    const auto t = take(left.inputs.motion.time()).get().time();
    const auto tr = take(right.inputs.motion.time()).get().time();
    REQUIRE(t.numerator.size() == 1);
    REQUIRE(tr.numerator.size() == 1);
    CHECK(t.numerator.front() == 1);
    CHECK(tr.numerator.front() == 1);

    const auto dec = [](const ExactRational& value) {
        const auto x = q(value);
        return Dec(numerator(x).convert_to<std::string>()) /
               Dec(denominator(x).convert_to<std::string>());
    };
    const auto decode = [](const io::SiEnclosure& x) {
        const auto& w = std::get<io::ScaledTwoWord>(x);
        const auto exponent = static_cast<int>(w.exponent2);
        return std::array<Dec, 2>{ldexp(Dec(w.high) + Dec(w.low), exponent),
                                  ldexp(Dec(w.radius), exponent)};
    };
    const Dec omega = acos(Dec(-1)) / 2;
    // The moving frame origin is (1,3,3) at t=1. Its world velocity is
    // (0,4/3,0), since the fixed frame maps the local x axis to world y.
    auto gust = input;
    gust.field("flow").set("uniform", a::parse(R"({"kind":"constant","value":[1,0,0]})"));
    gust.field("flow").set(
        "gust",
        a::parse(
            R"({"kind":"sine","amplitude":{"kind":"constant","value":[5]},"direction":[0,0,1],"wavevector":[0,90,0],"angular_frequency":90,"phase":0,"origin":[1,3,3],"time_origin":1})"));
    const auto windy = prepare_case(gust);
    const std::array<std::uint32_t, 1> three_word{3};
    const p::RationalView three{1, three_word, word};
    for (const auto node :
         {c::CaseFlowClockQuery{stamp, 0, 1, Left}, c::CaseFlowClockQuery{stamp, 1, 0, Right}}) {
        const auto sample = take(c::evaluate_case_clocked_pg_support(
            prepared, windy, windy, node, {unit, three, three}, flow, {}, Second, projection,
            flow_workspace, motion_workspace, row_limits, memory));
        const auto& ambient = sample.inputs.ambient;
        CHECK(ambient.requested_side() == node.side);
        const auto [speed, sr] = decode(take(ambient.velocity(2)));
        const auto [dt, tradius] = decode(take(ambient.time_partial(2)));
        const auto [dy, yradius] = decode(take(ambient.spatial_partial(2, 1)));
        CHECK(abs(speed) <= sr);
        CHECK(abs(dt + 5 * omega) <= tradius + Dec{"1e-80"});
        CHECK(abs(dy - 5 * omega) <= yradius + Dec{"1e-80"});
        CHECK(abs(dt + dy * 4 / 3 - 5 * omega / 3) <= tradius + yradius * 4 / 3 + Dec{"1e-80"});
        const auto& baseline = node.side == Left ? left : right;
        REQUIRE(sample.rows == baseline.rows);
        REQUIRE(sample.orders == baseline.orders);
        const auto sample_rhs = sample.original_rhs.values();
        const auto base_rhs = baseline.original_rhs.values();
        REQUIRE(sample_rhs.size() == base_rhs.size());
        for (std::size_t i = 0; i < sample_rhs.size(); ++i)
            CHECK(decode(sample_rhs[i]) == decode(base_rhs[i]));
    }
    const auto ref = model.reference_coordinates();
    const auto unit_field = model.translation();
    const auto compare = [&](const c::CasePgSupportSample& result, const Dec& acceleration) {
        using Triple = std::array<Dec, 3>;
        std::vector<std::array<Triple, 3>> field(ref.size());
        for (std::size_t j = 0; j < ref.size(); ++j) {
            const auto b = dec(unit_field[j]);
            const Dec x = dec(ref[j][0]) - b, y = dec(ref[j][1]) - 2 * b;
            field[j][0] = {b - y, 3 * b + x, dec(ref[j][2])};
            field[j][1] = {-omega * x, (Dec(4) / 3) * b - omega * y, Dec{0}};
            field[j][2] = {omega * omega * y, acceleration * b - omega * omega * x, Dec{0}};
        }
        std::vector<Triple> force(ref.size());
        Dec power = 0, certified_power = 0, power_radius = 0;
        bool any = false;
        for (std::size_t row = 0; row < count; ++row) {
            std::array<Triple, 3> expected{};
            const auto terms = take(prepared.chart().original().row(static_cast<core::Index>(row)));
            const auto multiplier = [&](std::size_t axis) {
                return static_cast<int>((row + 2 * axis) % 5) - 2;
            };
            for (const auto& term : terms) {
                const auto column = static_cast<std::size_t>(term.column);
                const auto coefficient = dec(term.coefficient);
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    force[column][axis] += coefficient * multiplier(axis);
                    for (std::size_t d = 0; d < 3; ++d)
                        expected[d][axis] += coefficient * field[column][d][axis];
                }
            }
            for (std::size_t d = 0; d < 3; ++d)
                for (std::size_t axis = 0; axis < 3; ++axis) {
                    const auto encl =
                        decode(result.original_rhs.values()[(d * count + row) * 3 + axis]);
                    CHECK(abs(encl[0] - expected[d][axis]) <= encl[1] + Dec("1e-70"));
                    any = any || abs(expected[d][axis]) > Dec("1e-10");
                    if (d == 1) {
                        power += expected[d][axis] * multiplier(axis);
                        certified_power += encl[0] * multiplier(axis);
                        power_radius += encl[1] * std::abs(multiplier(axis));
                    }
                }
        }
        Dec direct = 0;
        for (std::size_t j = 0; j < field.size(); ++j)
            for (std::size_t axis = 0; axis < 3; ++axis)
                direct += force[j][axis] * field[j][1][axis];
        CHECK(any);
        CHECK(abs(direct) > Dec("1e-10"));
        CHECK(abs(power - direct) <= Dec("1e-70"));
        CHECK(abs(certified_power - direct) <= power_radius + Dec("1e-70"));
    };
    compare(left, Dec(1) / 3);
    compare(right, Dec(5) / 3);
    auto fixed_chart = new_chart();
    const auto fixed_rows = take(qualify(fixed_chart, {}, support_limits));
    const auto static_result = take(c::evaluate_case_clocked_pg_support(
        fixed_rows, clock, current, {stamp, 1, 0, Right}, {null, null, null}, flow, {}, Second,
        projection, flow_workspace, motion_workspace, row_limits, memory));
    REQUIRE(static_result.rows == count);
    REQUIRE(static_result.orders == 3);
    for (std::size_t row = 0; row < count; ++row) {
        const auto& old = fixed_rows.chart().original().original_rows()[row].prescribed;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto position = decode(static_result.original_rhs.values()[row * 3 + axis]);
            CHECK(abs(position[0] - dec(old[axis])) <= position[1] + Dec("1e-70"));
            for (std::size_t d = 1; d < 3; ++d) {
                const auto derivative =
                    decode(static_result.original_rhs.values()[(d * count + row) * 3 + axis]);
                CHECK(derivative[0] == 0);
                CHECK(derivative[1] == 0);
            }
        }
    }
}

TEST_CASE(
    "Distinct Case material hosts must agree after constraints and for each prescribed motion",
    "[verification][negative][AE-02][SH-D05][SH-D06][V-MULTI]") {
    auto wire = material_chart_fixture();
    auto& model = wire.field("model");
    auto& surface = model.field("aero_surfaces").elements.at(0);
    auto& attachment = surface.field("attachment");
    core::ResourcePlan plan{profile};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const c::CaseMaterialChartLimits limits{case_pg_reference_limits(), query_limits(), 8};

    auto& wire_thin = model.field("geometry").elements.at(1);
    wire_thin.set("frame",
                  a::parse(R"({"origin":[3,-4,4.9375],"rotation":[[1,0,0],[0,1,0],[0,0,1]]})"));
    wire_thin.set("width", a::parse(R"({"numerator":"1","denominator":"1"})"));
    auto boundary_map = attachment.field("material_map");
    for (auto& row : boundary_map.field("pieces").elements) {
        auto& terms = row.field("terms").elements;
        terms[0].field("coefficient").elements[0].set("numerator", a::string("0"));
        terms[0].field("coefficient").elements[0].set("denominator", a::string("1"));
        terms[1].field("coefficient").elements[0].set("denominator", a::string("1"));
    }
    attachment.set("material_map", boundary_map);
    auto other_shell = model.field("shells").elements.at(0);
    other_shell.set("id", a::string("2"));
    other_shell.field("layers").elements[0].set("id", a::string("11"));
    other_shell.field("layers").elements[1].set("id", a::string("12"));
    model.field("shells").elements.push_back(std::move(other_shell));
    auto other_surface = surface;
    other_surface.set("id", a::string("2"));
    auto& other_attachment = other_surface.field("attachment");
    other_attachment.set("host", a::string("2"));
    auto& other_map = other_attachment.field("material_map").field("pieces").elements;
    other_map[0].set("layer", a::string("11"));
    other_map[1].set("layer", a::string("12"));
    model.field("aero_surfaces").elements.push_back(std::move(other_surface));
    const auto si = checked_case(wire);
    const auto make_patch = [&](std::uint64_t shell) {
        auto reference =
            take(c::prepare_case_pg_reference(si, shell, limits.support, workspace, plan));
        const auto source = take(reference.source());
        const PgRankPreparationLimits rank_limits{profile, steps, 128, {}};
        auto rank = take(PgRankPreparation::prepare(source.dictionary, source.partition,
                                                    rank_limits, workspace, plan));
        auto basis = take(PgReferenceBasis::prepare(std::move(reference), std::move(rank),
                                                    rank_limits, workspace, plan));
        auto gram = take(
            PgFlatGram::prepare(std::move(basis), 256, {limits.chart, steps}, workspace, plan));
        auto conditioning = take(std::move(gram).generate_and_certify(
            {320, 246}, {profile, steps, {}}, workspace, plan));
        return take(
            PgPreparedPatch::prepare(std::move(conditioning), limits.chart, workspace, plan));
    };
    const auto pa = make_patch(1), pb = make_patch(2);
    const auto ca = take(c::CaseMaterialChart::prepare(si, 1, limits, workspace, plan));
    const auto cb = take(c::CaseMaterialChart::prepare(si, 2, limits, workspace, plan));
    const auto ts = take(c::CaseReferenceSurface::prepare(si, 2, limits.chart, plan));
    const auto ea =
        take(c::CaseMaterialAliasRow::prepare(ca, ts, pa, {1, 1, 0}, limits.chart, plan));
    const auto eb =
        take(c::CaseMaterialAliasRow::prepare(cb, ts, pb, {1, 1, 0}, limits.chart, plan));
    Fixture fixture;
    const auto zero = fixture.r("0"), one = fixture.r("1");
    const auto ra = vertical_edges(fixture, pa, Q{1}, Q{1});
    const auto rb = vertical_edges(fixture, pb, Q{1}, Q{1});
    const auto sa = edge_spans(ra, zero, one);
    const auto sb = edge_spans(rb, zero, one);
    auto arithmetic = limits.chart;
    arithmetic.maximum_scalar_operations = 300'000'000;
    arithmetic.maximum_partition_visits = 100'000'000;
    auto exact = arithmetic;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    constexpr PgConstraintId first{55}, second{56};
    const std::array patches{PgConstraintPatchBinding{numerics::PatchId{1}, pa},
                             PgConstraintPatchBinding{numerics::PatchId{2}, pb}};
    const auto make_chart = [&](std::span<const PgConstraintTraceBinding> selected) {
        auto original = take(PgGlobalConstraints::prepare(
            patches, selected, {arithmetic, 2, 2, 4096, 30000}, workspace, plan));
        return take(
            PgSparseChart::prepare(std::move(original), {exact, 320, 480, 30000}, workspace, plan));
    };
    const auto support = [&](std::span<const PgConstraintTraceBinding> selected,
                             std::span<const PgRigidSupportBinding> groups, std::size_t count) {
        auto chart = make_chart(selected);
        const PgRigidSupportLimits bounds{exact, exact, chart.original().original_rows().size()};
        return take(PgRigidSupportRows::prepare_groups(std::move(chart), patches, groups, count,
                                                       bounds, workspace, plan));
    };
    const auto check = [&](const PgRigidSupportRows& active) {
        return c::qualify_case_material_constraint_alias(ea, eb, active, exact, workspace, plan);
    };

    // Separate free coordinates at the same reference point do not define the same row.
    const auto free = support({}, {}, 0);
    check_failure(check(free), core::FailureCode::GeometryInvalid);

    const auto fa = take(PgFullTrace::prepare_support(pa, sa, take(pa.info()).identity,
                                                      pa.reference_coordinates(),
                                                      {arithmetic, 30000}, workspace, plan));
    const auto fb = take(PgFullTrace::prepare_support(pb, sb, take(pb.info()).identity,
                                                      pb.reference_coordinates(),
                                                      {arithmetic, 30000}, workspace, plan));
    const std::array fixed{PgConstraintTraceBinding{first, fa, 0, {}},
                           PgConstraintTraceBinding{second, fb, 1, {}}};
    const auto still = support(fixed, {}, 0);
    REQUIRE(check(still));
    const std::array shared_motion{PgRigidSupportBinding{first, 0},
                                   PgRigidSupportBinding{second, 0}};
    const auto shared = support(fixed, shared_motion, 1);
    REQUIRE(check(shared));
    const std::array separate_motions{PgRigidSupportBinding{first, 0},
                                      PgRigidSupportBinding{second, 1}};
    const auto separate = support(fixed, separate_motions, 2);
    check_failure(check(separate), core::FailureCode::GeometryInvalid);

    auto no_work = exact;
    no_work.maximum_scalar_operations = 0;
    check_failure(
        c::qualify_case_material_constraint_alias(ea, eb, shared, no_work, workspace, plan),
        core::FailureCode::ResourceExceeded);
    REQUIRE(check(shared));
}

namespace {
c::CasePgChart mixed_flat_chart(const io::SiCase& typed, core::Workspace& workspace,
                                core::ResourcePlan& plan, bool continuous = false) {
    Fixture f;
    constexpr std::size_t plane_order = 7;
    const auto plane_weight = f.r("1", "7"), depth_weight = f.r("1", "3");
    std::array<ExactRational, plane_order> coordinates;
    std::vector<PgLineQuadratureNode> line;
    line.reserve(coordinates.size());
    for (std::size_t i = 0; i < coordinates.size(); ++i) {
        coordinates[i] = rat(f, I{2 * i + 1}, I{2 * plane_order});
        line.push_back({coordinates[i], plane_weight});
    }
    const auto quarter = f.r("1", "4"), half = f.r("1", "2"), three_quarters = f.r("3", "4");
    const std::array depth{PgLineQuadratureNode{quarter, depth_weight},
                           PgLineQuadratureNode{half, depth_weight},
                           PgLineQuadratureNode{three_quarters, depth_weight}};
    const std::array rules{c::CasePgRuleBinding{1, PgVolumeProductRule{line, line, depth}}};
    auto arithmetic = query_limits();
    arithmetic.maximum_scalar_operations = 300'000'000;
    arithmetic.maximum_partition_visits = 100'000'000;
    auto exact = arithmetic;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    c::CasePgChartLimits limits{
        case_pg_reference_limits(),
        {profile, steps, 128, {}},
        {768, 704},
        {arithmetic, steps},
        {768, 192},
        {profile, steps, {}},
        arithmetic,
        {motion_exact_limits(), 10'000, c::case_motion_frame_interval_scratch_bytes},
        {exact, 120'000},
        {exact, 1, 1, 500, 120'000},
        {exact, 512, 960, 140'000},
        100'000};

    if (continuous) {
        limits.factor_grid = {320, 246};
        const std::array flat{c::CasePgRuleBinding{1, c::CasePgContinuousFlat{256}}};
        return take(c::prepare_case_pg_chart(typed, flat, limits, workspace, plan));
    }
    return take(c::prepare_case_pg_chart(typed, rules, limits, workspace, plan));
}

struct MixedEndpoint {
    c::PgFlatEndpoint owner;
    c::CaseStaticPgPointPatch bound;
    PgReferenceLimits work;
};

MixedEndpoint prepare_mixed_endpoint(const io::SiCase& typed, const c::CasePgChart& owner,
                                     const c::PgAeroState& candidate, PgReferenceLimits work,
                                     core::Workspace& workspace, core::ResourcePlan& plan) {
    work.maximum_scalar_operations = 700'000'000;
    work.maximum_partition_visits = 100'000'000;
    work.algebra.maximum_value_bits = 65'536;
    work.algebra.maximum_work_bits = 262'144;
    const auto rules = take(c::CasePgFlatQuadrature::prepare(typed, work, plan));
    const auto material = take(c::CasePgFlatPreparedPatch::prepare_unloaded_transient(
        typed, owner, numerics::PatchId{1}, 1, rules, work, plan));
    const std::array parts{material.trial_input()};
    const auto& bound = parts.front().bound;
    const auto& chart = owner.chart();
    const auto id = take(chart.identity());
    const auto reference = bound.patch().reference_coordinates();
    const auto free = chart.free_columns();
    const auto field = [&](std::size_t i) -> Q {
        return q(reference[i][0]) - 3 * q(bound.patch().translation()[i]);
    };
    Fixture f;
    const auto exact = [&](const Q& v) { return rat(f, numerator(v), denominator(v)); };
    const Q bend{1, 32};
    std::vector<PgCartesianExactPosition> now(free.size()), past(free.size()), zero(free.size()),
        direction(free.size());
    for (std::size_t j = 0; j < free.size(); ++j) {
        const auto i = static_cast<std::size_t>(free[j]);
        for (std::size_t k = 0; k < 3; ++k) {
            const Q offset = k == 2 ? Q{bend * field(i)} : Q{};
            now[j][k] = exact(q(reference[i][k]) + offset);
            past[j][k] = exact(q(reference[i][k]));
            direction[j][k] = exact(-offset);
        }
    }
    const auto t2 = f.r("5", "2"), t1 = f.r("5", "4"), t0 = f.r("0");
    const auto correction = take(c::PgFlatBdf2Correction::solve(
        owner, {t2, {id, now}, {id, zero}}, {t1, {id, past}, {id, zero}},
        {t0, {id, past}, {id, zero}}, {id, direction}, work, plan));
    const auto step = correction.step();
    for (const auto& velocity : step.delta_velocity.values)
        for (const auto& component : velocity)
            CHECK(component.sign() == 0);
    const c::PgFlatMomentumLimits limits{work, work, {work, work, 128, 100}, work};
    const c::PgFlatEndpointLimits caps{limits, work, work, 1e-12, 1e-12};
    auto context = candidate.context;
    const auto create = [&](core::ResourcePlan& memory) {
        return c::PgFlatEndpoint::prepare(owner, parts.front(), step, context, candidate.stamp,
                                          candidate.position.representation, caps, workspace,
                                          memory);
    };
    context.time = 1.25;
    check_failure(create(plan), core::FailureCode::StaleGeneration);
    context = candidate.context;
    core::ResourcePlan tiny{0};
    check_failure(create(tiny), core::FailureCode::ResourceExceeded);
    return {take(create(plan)), bound, work};
}

c::PgAeroState checked_mixed_state(const c::PgFlatEndpoint& endpoint,
                                   const c::PgAeroState& candidate, bool tangent) {
    const auto check = [&](const c::PgAeroState& input) {
        return tangent ? endpoint.direction(input) : endpoint.trial(input);
    };
    const auto retained = take(check(candidate));
    for (const bool speed : {false, true}) {
        auto changed = candidate;
        auto& field = speed ? changed.velocity : changed.position;
        const auto& canonical = speed ? retained.velocity : retained.position;
        REQUIRE(canonical.high.data() != field.high.data());
        REQUIRE(std::ranges::equal(canonical.high, field.high));
        std::vector<double> alternate(field.high.begin(), field.high.end());
        alternate.back() =
            std::nextafter(alternate.back(), std::numeric_limits<double>::infinity());
        field.high = alternate;
        check_failure(check(changed), core::FailureCode::StaleGeneration);
        field = canonical;
        field.low = alternate;
        check_failure(check(changed), core::FailureCode::StaleGeneration);
    }
    return retained;
}

void verify_mixed_dual(const c::CasePgChart& owner, c::PgFlatAeroBalance& balance,
                       const PgReferenceLimits& work, core::Workspace& workspace,
                       core::ResourcePlan& plan) {
    const auto reduce = [&](core::ResourcePlan& memory) {
        return c::reduce_pg_flat_aero_balance(owner, balance, work, work, workspace, memory);
    };
    Fixture f;
    core::ResourcePlan tiny{0};
    check_failure(reduce(tiny), core::FailureCode::ResourceExceeded);
    balance.chart.bytes.front() ^= std::byte{1};
    check_failure(reduce(plan), core::FailureCode::StaleGeneration);
    balance.chart.bytes.front() ^= std::byte{1};
    for (auto rows : {balance.residual.values(), balance.direction.values()}) {
        auto& last = rows.back()[2];
        auto saved = std::move(last);
        last = {f.r("2"), f.r("1")};
        check_failure(reduce(plan), core::FailureCode::InvalidInput);
        last = std::move(saved);
    }
    const auto reduced = take(reduce(plan));
    const auto& chart = owner.chart();
    const auto free = chart.free_columns();
    const auto size = balance.residual.size();
    REQUIRE(reduced.chart == balance.chart);
    REQUIRE(reduced.residual.size() == free.size());
    REQUIRE(reduced.direction.size() == free.size());
    // Independent reverse elimination of a unit load on each dependent coordinate.
    // The independent rows of J are the identity. Accumulate centers and absolute
    // radii separately in arbitrary-precision rationals, without any chart lifts.
    std::vector<PgCartesianExactPosition> unit(size);
    std::vector<std::vector<Q>> map(size, std::vector<Q>(free.size()));
    for (std::size_t j = 0; j < free.size(); ++j)
        map.at(static_cast<std::size_t>(free[j]))[j] = 1;
    bool negative = false;
    for (const auto& pivot : chart.pivots()) {
        const auto i = static_cast<std::size_t>(pivot.dependent_column);
        unit.at(i)[1] = f.r("1");
        const auto reverse = take(chart.transpose({balance.chart, unit}, work, workspace, plan));
        unit[i][1] = {};
        for (std::size_t j = 0; j < free.size(); ++j) {
            const auto& value = reverse.independent_force.values()[j];
            map[i][j] = q(value[1]);
            negative |= map[i][j] < 0;
        }
    }
    REQUIRE(negative);
    for (const bool tangent : {false, true}) {
        const auto input = tangent ? balance.direction.values() : balance.residual.values();
        const auto output = tangent ? reduced.direction.values() : reduced.residual.values();
        bool nonzero_radius = false;
        for (std::size_t j = 0; j < free.size(); ++j)
            for (std::size_t k = 0; k < 3; ++k) {
                Q center{}, radius{};
                for (std::size_t i = 0; i < size; ++i) {
                    if (map[i][j] == 0)
                        continue;
                    const auto lower = q(input[i][k].lower), upper = q(input[i][k].upper);
                    center += map[i][j] * (lower + upper) / 2;
                    radius += abs(map[i][j]) * (upper - lower) / 2;
                }
                nonzero_radius |= radius > 0;
                CHECK(q(output[j][k].lower) == center - radius);
                CHECK(q(output[j][k].upper) == center + radius);
            }
        CHECK(nonzero_radius);
    }
}

void verify_aero_momentum(MixedEndpoint&& endpoint, const c::CasePgChart& owner,
                          const c::DiscreteKnownLoads& loads,
                          const c::CaseMaterialSurfaceModel& routes,
                          const MixedWakeNumerics& resources, core::Workspace& workspace,
                          core::ResourcePlan& plan) {
    const auto& bound = endpoint.bound;
    const auto& work = endpoint.work;
    REQUIRE(&bound.patch() == &resources.patch);
    const auto reference = resources.patch.reference_coordinates();
    const auto free = owner.chart().free_columns();
    const auto field = [&](std::size_t i) -> Q {
        return q(reference[i][0]) - 3 * q(resources.patch.translation()[i]);
    };
    Fixture f;
    const Q bend{1, 32};
    auto response = std::move(endpoint.owner).release_momentum();
    for (std::size_t j = 0; j < free.size(); ++j) {
        const Q change = bend * field(static_cast<std::size_t>(free[j])) * 6 / 5;
        CHECK(q(response.kinematic.values()[j][2]) == change);
        CHECK(q(response.delta_kinematic.values()[j][2]) == -change);
    }
    const c::PgFlatAeroLimits caps{work, work, resources.apply, 24};
    const auto evaluate = [&](const c::PgFlatAeroLimits& budget) {
        return c::assemble_pg_flat_aero_balance(response, bound, routes, loads,
                                                resources.projection, budget, plan);
    };
    auto limited = caps;
    --limited.maximum_contributions;
    check_failure(evaluate(limited), core::FailureCode::ResourceExceeded);
    response.seconds = f.r("5", "4");
    check_failure(evaluate(caps), core::FailureCode::StaleGeneration);
    response.seconds = f.r("5", "2");
    const auto identity = take(bound.patch().info()).identity;
    REQUIRE(response.single_shell == identity);
    auto wrong = identity;
    wrong.bytes.front() ^= std::byte{1};
    response.single_shell = wrong;
    check_failure(evaluate(caps), core::FailureCode::StaleGeneration);
    response.single_shell = identity;
    auto balance = take(evaluate(caps));
    verify_mixed_dual(owner, balance, work, workspace, plan);
    CHECK(balance.structural_count == 12);
    CHECK(balance.external_count == 12);
    REQUIRE(balance.residual.size() == reference.size());
    REQUIRE(balance.direction.size() == reference.size());
    // Simple shear F=I+a e_z (x) e_x, E=1 Pa, nu=0, reference volume 1 m^3.
    // Probe each axis by (X-3)e_i. P=F E_green, delta a=-a.
    const std::array<Q, 3> base{bend * bend / 2, 0, bend * (1 + bend * bend) / 2};
    const std::array<Q, 3> derivative{-bend * bend, 0, -bend * (1 + 3 * bend * bend) / 2};
    const Q tolerance{2, 1'000'000'000};
    for (const bool tangent : {false, true}) {
        CAPTURE(tangent);
        const auto rows = tangent ? balance.direction.values() : balance.residual.values();
        auto expected = tangent ? derivative : base;
        std::array<Q, 3> radius{}, lower{}, upper{};
        for (std::size_t i = 0; i < loads.original_count(); ++i) {
            const auto load = take(tangent ? loads.original_direction(i) : loads.original(i));
            if (load.face != aero::detail::PhysicalFaceId{17})
                continue;
            const bool leading = load.canonical == aero::detail::PointId{101} ||
                                 load.canonical == aero::detail::PointId{102};
            const Q arm = leading ? Q{3, 4} : Q{3, 2};
            for (std::size_t k = 0; k < 3; ++k) {
                const auto [value, error] = mixed_wake_envelope(load.force[k]);
                expected[k] -= arm * value;
                radius[k] += arm * error;
            }
        }
        for (std::size_t i = 0; i < rows.size(); ++i) {
            const auto arm = field(i);
            for (std::size_t k = 0; k < 3; ++k) {
                lower[k] += arm * q(arm < 0 ? rows[i][k].upper : rows[i][k].lower);
                upper[k] += arm * q(arm < 0 ? rows[i][k].lower : rows[i][k].upper);
            }
        }
        for (std::size_t k = 0; k < 3; ++k) {
            CAPTURE(k);
            CHECK(lower[k] <= upper[k]);
            const Q balance_error =
                std::max(abs(lower[k] - expected[k]), abs(upper[k] - expected[k])) + radius[k];
            CHECK(balance_error < tolerance);
        }
    }
}

enum class MixedSolveCheck : std::uint8_t {
    Skip,
    Inputs,
    Full,
    First,
    Two,
    Three,
    Window,
    Repeat,
    Slide
};
void verify_mixed_momentum(const c::PgMixedResult& answer, const c::CasePgChart& owner,
                           const MixedWakeNumerics& resources,
                           const c::CaseMaterialSurfaceModel& destination,
                           std::span<const c::CasePgFlatTrialPatch> parts,
                           const PgReferenceLimits& work, const c::PgFlatStructuralLimits& caps,
                           std::span<const PgCartesianExactPosition> prev,
                           const c::CasePgBareJ1State* initial, core::Workspace& workspace,
                           core::ResourcePlan& plan,
                           const c::PgMixedFollowing* accepted = nullptr) {
    namespace ae = aero::detail;
    const auto& graph = owner.chart();
    const auto id = take(graph.identity());
    const auto free = graph.free_columns();
    const auto reference = resources.patch.reference_coordinates();
    Fixture f;
    // Independently form the original forces with per-corner
    // pullbacks, a full mass action and a fresh elastic trial.
    // Eliminate dependent columns only after summing their interval
    // contributions in arbitrary precision.

    const auto lifted = take(graph.lift({id, answer.position.values()}, work, workspace, plan));
    const auto independent_trial = take(c::CasePgFlatTrial::prepare(
        owner, parts, {id, lifted.values()}, caps.motion.trial, workspace, plan));
    std::vector<PgCartesianExactPosition> acceleration(free.size());
    const auto initial_word = [](const PgCartesianWords& values, std::size_t index) -> Q {
        return Q{values.high[index]} + (values.low.empty() ? Q{} : Q{values.low[index]});
    };
    for (std::size_t j = 0; j < free.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            Q position = q(prev[j][k]), velocity{}, initial_rate{};
            if (initial) {
                const auto index = 3 * static_cast<std::size_t>(free[j]) + k;
                position = initial_word(initial->initial().position(), index);
                velocity = initial_word(initial->initial().velocity(), index);
                const auto& buffer = initial->derivatives().solved.values().storage();
                const auto* words = std::get_if<numerics::TwoWord<double>>(&buffer);
                REQUIRE(words);
                initial_rate = Q{words->hi.values()[index]} + Q{words->lo.values()[index]};
            }
            // Substitute q_-1 = q0 - h v0 and v_-1 = v0 - h a0 into BDF2.
            const Q current = q(answer.position.values()[j][k]);
            Q speed = (current - position) * 6 / 5 - velocity / 2;
            Q rate = (speed - velocity) * 6 / 5 - initial_rate / 2;
            if (accepted) {
                if (!initial) {
                    position = q(accepted->previous.position_metres.values[j][k]);
                    velocity = q(accepted->previous.velocity_metres_per_second.values[j][k]);
                }
                const Q q1 = q(accepted->motion.position_metres.values[j][k]);
                const Q v1 = q(accepted->motion.velocity_metres_per_second.values[j][k]);
                speed = (3 * current - 4 * q1 + position) * 2 / 5;
                rate = (3 * speed - 4 * v1 + velocity) * 2 / 5;
            }
            CHECK(q(answer.velocity.values()[j][k]) == speed);
            acceleration[j][k] = rat(f, numerator(rate), denominator(rate));
        }
    const auto expanded = take(graph.tangent({id, acceleration}, work, workspace, plan));
    const auto mass =
        take(independent_trial.original_mass_action({id, expanded.values()}, work, plan));
    std::vector<std::array<Q, 3>> lower(reference.size()), upper(reference.size());
    for (std::size_t j = 0; j < reference.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& elastic = independent_trial.residual().values[j][k];
            const auto inertia = q(mass.original_kg_metres.values()[j][k]);
            lower[j][k] = inertia + q(elastic.lower);
            upper[j][k] = inertia + q(elastic.upper);
        }
    std::size_t count = 0;
    for (std::size_t i = 0; i < answer.loads.original_count(); ++i) {
        const auto load = take(answer.loads.original(i));
        const auto pull =
            destination.pullback(answer.loads, i, resources.patch, resources.projection,
                                 resources.preparation, resources.apply, plan);
        if (load.face == ae::PhysicalFaceId{8}) {
            check_failure(pull, core::FailureCode::Unsupported);
            continue;
        }
        REQUIRE(pull);
        ++count;
        for (std::size_t j = 0; j < reference.size(); ++j) {
            const auto& coefficient = pull->force.values()[j];
            if (!coefficient)
                FAIL("Missing structural load coefficient");
            for (std::size_t k = 0; k < 3; ++k) {
                const auto [value, width] = mixed_wake_envelope((*coefficient)[k]);
                lower[j][k] -= value + width;
                upper[j][k] -= value - width;
            }
        }
    }
    REQUIRE(count == 12);
    std::vector<PgCartesianExactPosition> basis(free.size());
    Q largest{};
    for (std::size_t j = 0; j < free.size(); ++j) {
        basis[j][0] = f.r("1");
        const auto influence = take(graph.tangent({id, basis}, work, workspace, plan));
        basis[j][0] = {};
        for (std::size_t k = 0; k < 3; ++k) {
            Q lo{}, hi{};
            for (std::size_t i = 0; i < reference.size(); ++i) {
                const auto weight = q(influence.values()[i][0]);
                lo += weight * (weight < 0 ? upper[i][k] : lower[i][k]);
                hi += weight * (weight < 0 ? lower[i][k] : upper[i][k]);
            }
            const Q bound = std::max(abs(lo), abs(hi));
            const Q computed{answer.momentum_newtons.values()[3 * j + k]};
            CHECK(std::max(abs(lo - computed), abs(hi - computed)) < Q{1} / 1000000000);
            largest = std::max(largest, bound);
            CHECK(bound < Q{1} / 100000000);
        }
    }
    CHECK(largest < Q{1} / 100000000);
}

void verify_window_retirement(const c::PgMixedFollowing& following, const c::PgMixedResult& solved,
                              const c::PgMixedFollowing& result, std::size_t rows = 1) {
    namespace ae = aero::detail;
    REQUIRE(following.current.points.size() == 4 * rows);
    REQUIRE(following.boundary.history.columns.size() == 2 * rows);
    REQUIRE(result.boundary.history.columns.size() == 2 * rows);
    const auto& material = solved.transport.strength.material();
    const auto& requirements = material.window();
    if (!requirements) {
        FAIL("Retiring a row must preserve the Case window");
        return;
    }
    CHECK(q(requirements->duration_seconds) == Q{5} * rows / 4);
    CHECK(q(requirements->distance_metres) == Q{1});
    CHECK(q(requirements->error_budget) == Q{1} / 100);
    CHECK(requirements->rows == rows);
    REQUIRE(material.retired_count() == 4);
    CHECK(solved.transport.bdf2.has_value() == (rows == 2));
    const auto before = following.boundary.contact.geometry();
    if (!before) {
        FAIL("Retired positions require the previous solved geometry");
        return;
    }
    for (std::size_t i = 0; i < 4; ++i) {
        const auto saved = take(material.retired_sample(i));
        const auto& expected = following.current.points[rows * i];
        CHECK(saved.material.release == expected.release);
        CHECK(saved.material.point == expected.point);
        const auto xyz = test_geometry::take(
            before->get().point_words(expected.point, ae::Configuration::Current));
        for (std::size_t k = 0; k < 3; ++k)
            CHECK(mixed_wake_word(saved.parent_position_metres[k]) == mixed_wake_word(xyz[k]));
    }
    const auto retired = solved.transport.strength.retired_history();
    REQUIRE(retired.size() == 2);
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& prior = following.boundary.history.columns[2 * (rows - 1) + i];
        if (rows == 2)
            CHECK(mixed_wake_word(result.boundary.history.columns[i + 2].strength) ==
                  mixed_wake_word(following.boundary.history.columns[i].strength));
        CHECK(retired[i].trace.id == prior.id);
        CHECK(mixed_wake_word(retired[i].trace.strength) == mixed_wake_word(prior.strength));
        CHECK(mixed_wake_word(result.boundary.history.columns[i].strength) ==
              mixed_wake_word(following.boundary.collocations[i].circulation));
    }
}

// Keep exact words for the opt-in terminal-window comparison. The runner accepts
// the records only after the enclosing Catch2 test succeeds.
void record_window_sample(const c::CasePgChart& owner, const c::PgMixedFollowing& sample) {
    namespace ae = aero::detail;
    const auto geometry = sample.boundary.contact.geometry();
    REQUIRE(geometry);
    const auto coordinates = sample.motion.position_metres.values;
    const auto free = owner.chart().free_columns();
    REQUIRE(coordinates.size() == free.size());
    REQUIRE(free.size() == 72);
    REQUIRE(sample.boundary.collocations.size() == 2);
    const auto emit = [&](const char* group, auto id, std::size_t axis, const Q& value,
                          const Q& radius) {
        std::cout << "UVLAS_WINDOW_V1 " << q(sample.motion.seconds) << ' '
                  << sample.current.points.size() << ' ' << group << ' ' << id << ' ' << axis << ' '
                  << value << ' ' << radius << '\n';
    };
    for (std::size_t j = 0; j < free.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k)
            emit("position", free[j], k, q(coordinates[j][k]), Q{});
    for (std::uint64_t id = 101; id <= 108; ++id) {
        const auto point = test_geometry::take(
            geometry->get().point_words(ae::PointId{id}, ae::Configuration::Current));
        for (std::size_t k = 0; k < 3; ++k)
            emit("vertex", id, k, mixed_wake_word(point[k]), Q{});
    }
    for (const auto& row : sample.boundary.collocations)
        emit("circulation", row.facet.value(), 0, mixed_wake_word(row.circulation), Q{});
    for (std::size_t k = 0; k < 3; ++k) {
        const auto [f, df] = mixed_wake_envelope(sample.force_newtons[k]);
        const auto [m, dm] = mixed_wake_envelope(sample.moment_newton_metres[k]);
        const auto [r, dr] = mixed_wake_envelope(sample.origin_metres[k]);
        emit("force", 0, k, f, df);
        emit("moment", 0, k, m, dm);
        emit("origin", 0, k, r, dr);
    }
}

void verify_third_motion(
    MixedSolveCheck mode, const c::PgMixedFollowing& first, const c::PgMixedFollowing& following,
    const std::function<c::CaseMaterialSurfaceModel(const c::PgAeroTrial&)>& bind_loads,
    const c::CasePgChart& owner, const MixedWakeNumerics& resources,
    const c::PgMixedStage& air_input, c::PgMixedWorkspace& workspaces,
    std::span<const c::CasePgFlatTrialPatch> parts, const PgReferenceLimits& work,
    const c::PgFlatStructuralLimits& caps, const c::PgMixedLimits& settings,
    core::ResourcePlan& plan) {
    namespace ae = aero::detail;
    Fixture f;
    const bool window = mode == MixedSolveCheck::Repeat;
    const bool slide = mode == MixedSolveCheck::Slide;
    const auto& typed = air_input.source;
    const auto third_seconds = f.r("15", "4");
    auto address = air_input.predictor.address;
    address.step = 3;
    address.side = ae::pchip::RequestedSide::Left;
    REQUIRE(q(following.previous.seconds) == Q{5} / 4);
    for (std::size_t j = 0; j < owner.chart().free_columns().size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            CHECK(q(following.previous.position_metres.values[j][k]) ==
                  q(first.motion.position_metres.values[j][k]));
            CHECK(q(following.previous.velocity_metres_per_second.values[j][k]) ==
                  q(first.motion.velocity_metres_per_second.values[j][k]));
        }
    constexpr auto epoch = ae::ReleaseEpoch{9003};
    std::vector<c::WakeMaterialPoint> advancing;
    constexpr std::array<std::uint64_t, 4> targets{117, 118, 120, 119};
    for (std::size_t i = 0; i < 4; ++i) {
        const auto facet = i < 2 ? 300U : 302U;
        if (window) {
            const auto& previous = following.current.points[i];
            CHECK(previous.release.epoch == ae::ReleaseEpoch{9002});
            CHECK(previous.release.point == first.current.points[i].release.point);
            CHECK(previous.point != first.current.points[i].point);
            advancing.push_back(
                {{previous.release.point, epoch}, ae::PointId{targets[i]}, ae::FacetId{facet}});
            continue;
        }
        auto old = following.current.points[2 * i];
        auto recent = following.current.points[2 * i + 1];
        old.wake_facet = ae::FacetId{facet + 8};
        recent.wake_facet = ae::FacetId{facet + 4};
        if (!slide)
            advancing.push_back(old);
        advancing.push_back(recent);
        advancing.push_back(
            {{recent.release.point, epoch}, ae::PointId{targets[i]}, ae::FacetId{facet}});
    }
    auto caps3 = air_input.transport.material;
    caps3.maximum_particles = 12;
    const std::array panels3{
        c::DiscreteWakePanel{ae::FacetId{300}, c::AttachedWakeFront{}, ae::P1StrengthId{121}},
        c::DiscreteWakePanel{ae::FacetId{302}, c::AttachedWakeFront{}, ae::P1StrengthId{122}},
        c::DiscreteWakePanel{ae::FacetId{304}, ae::P1StrengthId{121}, ae::P1StrengthId{131}},
        c::DiscreteWakePanel{ae::FacetId{306}, ae::P1StrengthId{122}, ae::P1StrengthId{132}},
        c::DiscreteWakePanel{ae::FacetId{308}, ae::P1StrengthId{131}, ae::P1StrengthId{141}},
        c::DiscreteWakePanel{ae::FacetId{310}, ae::P1StrengthId{132}, ae::P1StrengthId{142}}};
    const auto third_history = following.history(std::span{panels3}.first(window  ? 2U
                                                                          : slide ? 4U
                                                                                  : 6U));
    with_material_quad(
        plan, 0., nullptr,
        [&](const ae::GeometryInput& input, const ae::GlobalTopology& topology,
            const ae::GlobalContactState&, const ae::GlobalLimits& bounds,
            ae::GeometryWorkspace& coordinates, ae::GlobalWorkspace& global) {
            const auto& a = air_input.predictor;
            const c::PgAeroChart chart{topology, input, a.chart.load_edges};
            const c::CaseMixedAeroWake release3{following.current, advancing, epoch, caps3};
            const c::CaseMixedAeroAssembly assembly{
                chart, a.surfaces, a.clock, a.current_clock, address, a.clock_limits, &release3};
            auto aero3 = air_input.aero;
            aero3.contact = bounds;
            auto transport3 = air_input.transport;
            transport3.material = caps3;
            transport3.transport = caps3;
            transport3.velocity.max_particles = 12;
            const c::PgMixedStage air3{
                typed,       air_input.map, assembly,       air_input.prescribed,
                {716, 2000}, third_history, air_input.load, air_input.circulation,
                transport3,  aero3};
            const c::PgMixedStructure model3{owner,
                                             parts.front(),
                                             following.motion,
                                             following.previous,
                                             third_seconds,
                                             following.motion.position_metres};
            c::PgMixedWorkspace work3{
                workspaces.curves, workspaces.kinematics, coordinates,       global,
                workspaces.shared, workspaces.local,      workspaces.kernel, workspaces.structure};

            auto stale = model3;
            stale.older.velocity_metres_per_second = first.previous.velocity_metres_per_second;
            check_failure(c::solve_pg_mixed_newton(stale, air3, settings, work3, plan),
                          core::FailureCode::StaleGeneration);
            const auto trial = take(c::solve_pg_mixed_newton(model3, air3, settings, work3, plan));
            REQUIRE(trial.evaluations > 1);
            const auto& last = trial.history.values()[trial.evaluations - 1];
            CHECK(last.momentum <= settings.force_newtons);
            CHECK(last.transport <= settings.velocity_metres_per_second);
            CHECK(last.normal_velocity <= settings.velocity_metres_per_second);
            CHECK(last.circulation_change <= settings.circulation_metres_squared_per_second);
            if (window || slide)
                check_failure(trial.following(air_input.history, UINT64_C(100000000000), plan),
                              core::FailureCode::StaleGeneration);
            const auto end = take(trial.following(third_history, UINT64_C(100000000000), plan));
            CHECK(q(end.motion.seconds) == Q{15} / 4);
            REQUIRE(end.current.points.size() == advancing.size());
            REQUIRE(end.boundary.history.columns.size() == third_history.panels.size());
            if (window || slide) {
                verify_window_retirement(following, trial, end, slide ? 2U : 1U);
                for (std::size_t i = 0; i < advancing.size(); ++i) {
                    CHECK(end.current.points[i].point == advancing[i].point);
                    CHECK(end.current.points[i].release == advancing[i].release);
                }
            } else
                for (std::size_t i = 0; i < 6; ++i) {
                    const auto expected = i < 2
                                              ? following.boundary.collocations[i].circulation
                                              : following.boundary.history.columns[i - 2].strength;
                    CHECK(mixed_wake_word(end.boundary.history.columns[i].strength) ==
                          mixed_wake_word(expected));
                }
            std::vector<c::WakeMaterialPoint> births, retained;
            for (const auto& point : advancing)
                (point.release.epoch == epoch ? births : retained).push_back(point);
            verify_mixed_wake_trapezoid(trial.transport, following.boundary, end.boundary, births);
            if (slide) {
                // Only the second release survives. Its first position was the trailing edge at t1.
                REQUIRE(retained.size() == 4);
                for (const auto& point : retained)
                    CHECK(point.release.epoch == ae::ReleaseEpoch{9002});
                verify_mixed_wake_bdf2(trial.transport, first.boundary, following.boundary,
                                       end.boundary, retained);
            } else if (!window)
                verify_mixed_wake_bdf2(trial.transport, first.boundary, following.boundary,
                                       end.boundary, retained, following.older.points);

            for (std::size_t i = 0; i < advancing.size(); ++i) {
                const auto row = take(trial.transport.material_row(i));
                for (const auto& component : row.residual) {
                    const auto [value, width] = mixed_wake_envelope(component);
                    CHECK(abs(value) + width < Q{1} / 1000000000);
                }
            }
            const auto destination = bind_loads(trial.stage);
            verify_mixed_momentum(trial, owner, resources, destination, parts, work, caps,
                                  first.motion.position_metres.values, nullptr,
                                  workspaces.structure, plan, &following);
            record_window_sample(owner, first);
            record_window_sample(owner, following);
            record_window_sample(owner, end);
        },
        window  ? MaterialQuadWake::ReplaceAgain
        : slide ? MaterialQuadWake::SlidePair
                : MaterialQuadWake::ThirdRow,
        MixedAdvection::Gust, 0., test_geometry::context(), {}, 2000);
}

void verify_first_motion(
    MixedSolveCheck mode,
    const std::function<c::CaseMaterialSurfaceModel(const c::PgAeroTrial&)>& bind_loads,
    const c::CasePgChart& owner, const MixedWakeNumerics& resources,
    const c::PgMixedStage& air_input, c::PgMixedWorkspace& workspaces,
    const PgReferenceLimits& exact, core::ResourcePlan& plan) {
    const auto& typed = air_input.source;

    auto& workspace = workspaces.structure;
    auto work = exact;
    work.maximum_partition_visits = 1000000000;
    work.maximum_scalar_operations = 5000000000ULL;
    const auto rules = take(c::CasePgFlatQuadrature::prepare(typed, work, plan));
    const auto prepared = take(c::CasePgFlatPreparedPatch::prepare_unloaded_transient(
        typed, owner, numerics::PatchId{1}, 1, rules, work, plan));
    const std::array parts{prepared.trial_input()};
    const auto& graph = owner.chart();
    const auto free = graph.free_columns();
    const auto id = take(graph.identity());
    const auto reference = resources.patch.reference_coordinates();
    Fixture f;
    std::vector<PgCartesianExactPosition> prev(free.size());
    const auto order = 3 * free.size();
    const auto native = 3 * reference.size();
    const c::PgFlatStructuralLimits caps{{work, work, {work, work, 128, 100}, work},
                                         {work, work, native * (native + 1) / 2},
                                         {work, work, work, order, order * order}};
    for (std::size_t j = 0; j < free.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto v = q(reference[static_cast<std::size_t>(free[j])][k]);
            prev[j][k] = rat(f, numerator(v), denominator(v));
        }
    const c::PgMixedFirstStructure structure_input{owner, parts.front(), {id, prev}};
    namespace ls = numerics::linear;
    const WakeAlgebraicOnly evaluator;
    c::PgMixedLimits settings{
        caps,
        work,
        {512, 64, 0, 5, ls::EstimateAdmission{512U << 20U}},
        {ls::Norm::Infinity, 1e-18, 0., 1e-15, core::ObservationId{85}, core::ObservationId{86}},
        evaluator,
        10,
        512,
        1e-8,
        1e-9,
        1e-9,
        1e-9};
    // Exercise bounded strain and force arithmetic in the solve. The
    // independent final trial below retains the full 65,536-bit budget.
    settings.structure.motion.trial.arithmetic.algebra.maximum_value_bits = 12'288;
    CHECK(take(owner.shell_reference(numerics::PatchId{1}, 1)).fixed_rule().empty());
    auto stale = structure_input;
    stale.predictor.identity.bytes.front() ^= std::byte{1};
    check_failure(c::solve_pg_mixed_first(stale, air_input, settings, workspaces, plan),
                  core::FailureCode::InvalidInput);
    auto late = air_input.predictor;
    late.address.step = 2;
    const c::PgMixedStage wrong_step{typed,
                                     air_input.map,
                                     late,
                                     air_input.prescribed,
                                     air_input.stamp,
                                     air_input.history,
                                     air_input.load,
                                     air_input.circulation,
                                     air_input.transport,
                                     air_input.aero};
    check_failure(c::solve_pg_mixed_first(structure_input, wrong_step, settings, workspaces, plan),
                  core::FailureCode::StaleGeneration);
    const auto answer =
        take(c::solve_pg_mixed_first(structure_input, air_input, settings, workspaces, plan));
    REQUIRE(answer.evaluations > 1);
    const auto& last = answer.history.values()[answer.evaluations - 1];
    CHECK(last.momentum <= settings.force_newtons);
    CHECK(last.transport <= settings.velocity_metres_per_second);
    CHECK(last.normal_velocity <= settings.velocity_metres_per_second);
    CHECK(last.circulation_change <= settings.circulation_metres_squared_per_second);
    const auto following = take(answer.following(air_input.history, UINT64_C(100000000000), plan));
    REQUIRE(following.current.points.size() == 4);
    verify_mixed_wake_trapezoid(answer.transport, air_input.history.parent.wake.source,
                                following.boundary, following.current.points);
    const auto& startup =
        std::get<std::reference_wrapper<const c::CasePgBareJ1State>>(air_input.history.earlier)
            .get();
    if (mode != MixedSolveCheck::First) {
        const bool window = mode == MixedSolveCheck::Window || mode == MixedSolveCheck::Repeat;
        if (window || mode == MixedSolveCheck::Slide) {
            const auto& first = answer.transport.strength.material();
            const auto& requirements = first.window();
            if (!requirements) {
                FAIL("The first step must retain the Case window");
                return;
            }
            CHECK(requirements->rows == (window ? 1U : 2U));
            CHECK(first.retired_count() == 0);
        }
        namespace ae = aero::detail;
        REQUIRE(following.older.points.size() == 4);
        REQUIRE(following.older.preceding_births);
        REQUIRE(q(following.previous.seconds) == 0);
        REQUIRE(q(following.motion.seconds) == Q{5} / 4);
        const auto field = [](const PgCartesianWords& words, std::size_t j) -> Q {
            return Q{words.high[j]} + (words.low.empty() ? Q{} : Q{words.low[j]});
        };
        for (std::size_t j = 0; j < free.size(); ++j)
            for (std::size_t k = 0; k < 3; ++k) {
                const auto index = 3 * static_cast<std::size_t>(free[j]) + k;
                CHECK(q(following.previous.position_metres.values[j][k]) ==
                      field(startup.initial().position(), index));
                CHECK(q(following.previous.velocity_metres_per_second.values[j][k]) ==
                      field(startup.initial().velocity(), index));
            }
        constexpr auto epoch = ae::ReleaseEpoch{9002};
        constexpr std::array targets{ae::PointId{113}, ae::PointId{114}, ae::PointId{116},
                                     ae::PointId{115}};
        std::vector<c::WakeMaterialPoint> advancing, births, retained;
        for (std::size_t j = 0; j < 4; ++j) {
            auto old = following.current.points[j];
            CHECK(old.release == following.older.points[j].release);
            CHECK(old.release.point == following.older.points[j].point);
            old.wake_facet = ae::FacetId{j < 2 ? 304U : 306U};
            const c::WakeMaterialPoint added{
                {old.release.point, epoch}, targets[j], ae::FacetId{j < 2 ? 300U : 302U}};
            if (!window)
                advancing.push_back(old);
            advancing.push_back(added);
            births.push_back(added);
            retained.push_back(old);
        }
        const std::array panels{
            c::DiscreteWakePanel{ae::FacetId{300}, c::AttachedWakeFront{}, ae::P1StrengthId{91}},
            c::DiscreteWakePanel{ae::FacetId{302}, c::AttachedWakeFront{}, ae::P1StrengthId{92}},
            c::DiscreteWakePanel{ae::FacetId{304}, ae::P1StrengthId{91}, ae::P1StrengthId{111}},
            c::DiscreteWakePanel{ae::FacetId{306}, ae::P1StrengthId{92}, ae::P1StrengthId{112}}};
        const auto history = following.history(std::span{panels}.first(window ? 2U : 4U));
        auto transport = air_input.transport;
        transport.material.maximum_particles = 8;
        transport.transport.maximum_particles = 8;
        transport.velocity.max_particles = 8;
        const auto t2 = f.r("5", "2");
        with_material_quad(
            plan, 0., nullptr,
            [&](const ae::GeometryInput& input, const ae::GlobalTopology& topology,
                const ae::GlobalContactState&, const ae::GlobalLimits& bounds,
                ae::GeometryWorkspace& coordinates, ae::GlobalWorkspace& global) {
                const auto& a = air_input.predictor;
                auto address = a.address;
                address.step = 2;
                const c::PgAeroChart chart{topology, input, a.chart.load_edges};
                const c::CaseMixedAeroWake wake{following.current, advancing, epoch,
                                                transport.material};
                const c::CaseMixedAeroAssembly assembly{
                    chart, a.surfaces, a.clock, a.current_clock, address, a.clock_limits, &wake};
                auto aero = air_input.aero;
                aero.contact = bounds;
                const c::PgMixedStage second_air{
                    typed,       air_input.map, assembly,       air_input.prescribed,
                    {715, 1000}, history,       air_input.load, air_input.circulation,
                    transport,   aero};
                const c::PgMixedStructure model{owner,
                                                parts.front(),
                                                following.motion,
                                                following.previous,
                                                t2,
                                                following.motion.position_metres};
                c::PgMixedWorkspace second_work{
                    workspaces.curves, workspaces.kinematics, coordinates,       global,
                    workspaces.shared, workspaces.local,      workspaces.kernel, workspace};
                auto crossed = model;
                crossed.previous.velocity_metres_per_second =
                    following.previous.velocity_metres_per_second;
                check_failure(
                    c::solve_pg_mixed_newton(crossed, second_air, settings, second_work, plan),
                    core::FailureCode::StaleGeneration);
                auto mismatched = model;
                mismatched.older.position_metres = following.motion.position_metres;
                check_failure(
                    c::solve_pg_mixed_newton(mismatched, second_air, settings, second_work, plan),
                    core::FailureCode::StaleGeneration);
                const auto solved =
                    take(c::solve_pg_mixed_newton(model, second_air, settings, second_work, plan));
                REQUIRE(solved.evaluations > 1);
                const auto& final = solved.history.values()[solved.evaluations - 1];
                CHECK(final.momentum <= settings.force_newtons);
                CHECK(final.transport <= settings.velocity_metres_per_second);
                CHECK(final.normal_velocity <= settings.velocity_metres_per_second);
                CHECK(final.circulation_change <= settings.circulation_metres_squared_per_second);
                const auto result = take(solved.following(history, steps, plan));
                CHECK(q(result.motion.seconds) == Q{5} / 2);
                REQUIRE(result.current.points.size() == advancing.size());
                REQUIRE(result.boundary.history.columns.size() == history.panels.size());
                if (window) {
                    verify_window_retirement(following, solved, result);
                } else
                    verify_mixed_wake_bdf2(solved.transport, air_input.history.parent.wake.source,
                                           following.boundary, result.boundary, retained,
                                           following.older.points);
                verify_mixed_wake_trapezoid(solved.transport, following.boundary, result.boundary,
                                            births);
                for (std::size_t j = 0; j < advancing.size(); ++j) {
                    const auto row = take(solved.transport.material_row(j));
                    for (const auto& component : row.residual) {
                        const auto [value, width] = mixed_wake_envelope(component);
                        CHECK(abs(value) + width < Q{1} / 1000000000);
                    }
                }
                if (mode == MixedSolveCheck::Three || mode == MixedSolveCheck::Repeat ||
                    mode == MixedSolveCheck::Slide) {
                    if (mode == MixedSolveCheck::Slide) {
                        CHECK(solved.transport.strength.material().retired_count() == 0);
                        CHECK(solved.transport.strength.retired_history().empty());
                    }
                    verify_third_motion(mode, following, result, bind_loads, owner, resources,
                                        second_air, second_work, parts, work, caps, settings, plan);
                    return;
                }
                const auto second_destination = bind_loads(solved.stage);
                verify_mixed_momentum(solved, owner, resources, second_destination, parts, work,
                                      caps, prev, &startup, workspace, plan, &following);
            },
            window ? MaterialQuadWake::ReplaceRow : MaterialQuadWake::SecondRow,
            MixedAdvection::Gust, 0., test_geometry::context(), {}, 1000);
        return;
    }
    const auto destination = bind_loads(answer.stage);
    verify_mixed_momentum(answer, owner, resources, destination, parts, work, caps, prev, &startup,
                          workspace, plan);
}

void verify_dynamic_motion(const c::CasePgChart& owner, const MixedWakeContinuation& next,
                           const MixedWakeNumerics& resources, const c::PgMixedStage& air_input,
                           c::PgMixedWorkspace& workspaces,
                           const c::DiscreteNonpenetrationInput& initial_source,
                           const PgReferenceLimits& exact, MixedSolveCheck mode,
                           core::ResourcePlan& plan) {
    namespace ae = uvlas::aero::detail;
    const auto& typed = air_input.source;
    const auto& history = air_input.history;
    auto& workspace = workspaces.structure;
    auto work = exact;
    work.maximum_partition_visits = 1000000000;
    work.maximum_scalar_operations = 5000000000ULL;
    const auto rules = take(c::CasePgFlatQuadrature::prepare(typed, work, plan));
    const auto prepared = take(c::CasePgFlatPreparedPatch::prepare_unloaded_transient(
        typed, owner, numerics::PatchId{1}, 1, rules, work, plan));
    const std::array parts{prepared.trial_input()};
    const auto& graph = owner.chart();
    const auto free = graph.free_columns();
    const auto id = take(graph.identity());
    const auto reference = resources.patch.reference_coordinates();
    Fixture f;
    std::vector<PgCartesianExactPosition> prev(free.size()), none(free.size());
    const auto t2 = f.r("5", "2"), t1 = f.r("5", "4"), t0 = f.r("0");
    const auto order = 3 * free.size();
    const auto native = 3 * reference.size();
    const c::PgFlatStructuralLimits caps{{work, work, {work, work, 128, 100}, work},
                                         {work, work, native * (native + 1) / 2},
                                         {work, work, work, order, order * order}};
    for (std::size_t j = 0; j < free.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto v = q(reference[static_cast<std::size_t>(free[j])][k]);
            prev[j][k] = rat(f, numerator(v), denominator(v));
        }
    const c::PgMixedStructure structure_input{
        owner, parts.front(), {t1, {id, prev}, {id, none}}, {t0, {id, prev}, {id, none}},
        t2,    {id, prev}};
    namespace ls = numerics::linear;
    const WakeAlgebraicOnly evaluator;
    c::PgMixedLimits settings{
        caps,
        work,
        {512, 64, 0, 5, ls::EstimateAdmission{512U << 20U}},
        {ls::Norm::Infinity, 1e-18, 0., 1e-15, core::ObservationId{85}, core::ObservationId{86}},
        evaluator,
        10,
        512,
        1e-8,
        1e-9,
        1e-9,
        1e-9};
    // Exercise bounded strain and force arithmetic in the solve. The
    // independent final trial below retains the full 65,536-bit budget.
    settings.structure.motion.trial.arithmetic.algebra.maximum_value_bits = 12'288;
    check_failure(c::solve_pg_mixed_first({owner, parts.front(), {id, prev}}, air_input, settings,
                                          workspaces, plan),
                  core::FailureCode::InvalidInput);
    auto shortened = settings;
    shortened.linear.maximum_order = static_cast<core::Index>(order) - 1;
    check_failure(c::solve_pg_mixed_newton(structure_input, air_input, shortened, workspaces, plan),
                  core::FailureCode::ResourceExceeded);
    auto invalid = settings;
    invalid.linear.maximum_refinements = 6;
    check_failure(c::solve_pg_mixed_newton(structure_input, air_input, invalid, workspaces, plan),
                  core::FailureCode::InvalidInput);
    core::ResourcePlan tiny{0};
    check_failure(c::solve_pg_mixed_newton(structure_input, air_input, settings, workspaces, tiny),
                  core::FailureCode::ResourceExceeded);
    auto foreign = structure_input;
    foreign.previous.position_metres.identity.bytes.front() ^= std::byte{1};
    check_failure(c::solve_pg_mixed_newton(foreign, air_input, settings, workspaces, plan),
                  core::FailureCode::StaleGeneration);
    if (mode == MixedSolveCheck::Inputs) {
        // Both time levels have the same fixed constraint chart. Only the
        // values themselves distinguish the deliberately crossed rows below.
        auto replay = air_input.history;
        auto& past = std::get<c::PgMixedEarlier>(replay.earlier);
        past.motion.emplace(std::array{structure_input.previous, structure_input.older});
        const c::PgMixedStage replay_stage{
            typed,  air_input.map,  air_input.predictor,   air_input.prescribed, air_input.stamp,
            replay, air_input.load, air_input.circulation, air_input.transport,  air_input.aero};
        const auto predict = [&](const c::PgMixedStructure& test_input) {
            return c::predict_pg_mixed_step(test_input, replay_stage, settings, workspaces, plan);
        };
        for (const auto older : {false, true}) {
            auto wrong_position = structure_input;
            auto& position_row = older ? wrong_position.older : wrong_position.previous;
            position_row.position_metres = {id, none};
            check_failure(predict(wrong_position), core::FailureCode::StaleGeneration);
            auto wrong_speed = structure_input;
            auto& speed_row = older ? wrong_speed.older : wrong_speed.previous;
            speed_row.velocity_metres_per_second = {id, prev};
            check_failure(predict(wrong_speed), core::FailureCode::StaleGeneration);
        }
        const auto prediction = take(predict(structure_input));
        REQUIRE(prediction.transport.trapezoid);
        REQUIRE(prediction.transport.bdf2);
        return;
    }
    const auto answer =
        take(c::solve_pg_mixed_newton(structure_input, air_input, settings, workspaces, plan));
    const auto following = take(answer.following(history, steps, plan));
    check_failure(answer.following(history, 1, plan), core::FailureCode::ResourceExceeded);
    REQUIRE(following.current.points.size() == 8);
    REQUIRE(following.older.points.size() == 8);
    REQUIRE(following.older.preceding_births);
    REQUIRE(following.boundary.collocations.size() == 2);
    REQUIRE(following.boundary.history.columns.size() == 4);
    CHECK(q(following.motion.seconds) == Q{5} / 2);
    const auto now_geometry = following.current.contact.geometry();
    const auto last_geometry = following.older.contact.geometry();
    REQUIRE(now_geometry);
    REQUIRE(last_geometry);
    std::array<Q, 3> total{}, torque{}, errors{}, torque_errors{}, origin{};
    for (std::size_t k = 0; k < 3; ++k)
        origin[k] = mixed_wake_envelope(following.origin_metres[k]).first;
    for (std::size_t i = 0; i < following.loads.original_count(); ++i) {
        const auto contribution = take(following.loads.original(i));
        const auto x = test_geometry::take(
            now_geometry->get().point_words(contribution.canonical, ae::Configuration::Current));
        for (std::size_t k = 0; k < 3; ++k) {
            const auto [force, error] = mixed_wake_envelope(contribution.force[k]);
            total[k] += force;
            errors[k] += error;
            const auto j = (k + 1) % 3;
            const auto l = (k + 2) % 3;
            const Q arm = mixed_wake_word(x[j]) - origin[j];
            const Q other = mixed_wake_word(x[l]) - origin[l];
            torque[l] -= arm * force;
            torque[j] += other * force;
            torque_errors[l] += abs(arm) * error;
            torque_errors[j] += abs(other) * error;
        }
    }
    for (std::size_t k = 0; k < 3; ++k) {
        const auto [force, force_error] = mixed_wake_envelope(following.force_newtons[k]);
        const auto [moment, moment_error] = mixed_wake_envelope(following.moment_newton_metres[k]);
        CHECK(abs(force - total[k]) <= force_error + errors[k]);
        CHECK(abs(moment - torque[k]) <= moment_error + torque_errors[k]);
        CHECK(force_error + errors[k] < Q{1} / 1000000000);
        CHECK(moment_error + torque_errors[k] < Q{1} / 1000000000);
    }
    const auto third_seconds = f.r("15", "4");
    const auto third_rates = take(c::PgFlatBdf2Correction::solve(
        owner, {third_seconds, following.motion.position_metres, {id, none}}, following.motion,
        structure_input.previous, {id, none}, work, plan));
    for (std::size_t j = 0; j < free.size(); ++j)
        for (std::size_t k = 0; k < 3; ++k) {
            const Q prior = q(prev[j][k]);
            const Q now = q(answer.position.values()[j][k]);
            CHECK(q(third_rates.step().delta_velocity.values[j][k]) == (prior - now) * 2 / 5);
        }
    auto address = next.clock.destination;
    ++address.step;
    address.side = ae::pchip::RequestedSide::Left;
    const c::WakeTransportClock third_clock{next.clock.clock, next.clock.current, address};
    constexpr auto epoch = ae::ReleaseEpoch{9003};
    std::vector<c::WakeMaterialPoint> advancing;
    constexpr std::array<std::uint64_t, 4> targets{117, 118, 120, 119};
    for (std::size_t i = 0; i < 4; ++i) {
        const auto facet = i < 2 ? 300U : 302U;
        auto old = following.current.points[2 * i];
        auto recent = following.current.points[2 * i + 1];
        const auto& retained = following.older.points[2 * i];
        const auto& origin_point = following.older.points[2 * i + 1];
        CHECK(retained.release == old.release);
        CHECK(retained.point == history.parent.wake.material[i].point);
        CHECK(origin_point.release == recent.release);
        CHECK(origin_point.point == recent.release.point);
        CHECK_FALSE(origin_point.wake_facet);
        CHECK(following.older.preceding_births->match_birth(
                  recent.release, third_clock, last_geometry->get(), now_geometry->get(),
                  recent.point) == c::WakeBirthMatch::Verified);
        old.wake_facet = ae::FacetId{facet + 8};
        recent.wake_facet = ae::FacetId{facet + 4};
        advancing.push_back(old);
        advancing.push_back(recent);
        advancing.push_back(
            {{recent.release.point, epoch}, ae::PointId{targets[i]}, ae::FacetId{facet}});
    }
    auto caps3 = next.release.limits;
    caps3.maximum_particles = 12;
    const std::array panels3{
        c::DiscreteWakePanel{ae::FacetId{300}, c::AttachedWakeFront{}, ae::P1StrengthId{121}},
        c::DiscreteWakePanel{ae::FacetId{302}, c::AttachedWakeFront{}, ae::P1StrengthId{122}},
        c::DiscreteWakePanel{ae::FacetId{304}, ae::P1StrengthId{121}, ae::P1StrengthId{131}},
        c::DiscreteWakePanel{ae::FacetId{306}, ae::P1StrengthId{122}, ae::P1StrengthId{132}},
        c::DiscreteWakePanel{ae::FacetId{308}, ae::P1StrengthId{131}, ae::P1StrengthId{141}},
        c::DiscreteWakePanel{ae::FacetId{310}, ae::P1StrengthId{132}, ae::P1StrengthId{142}}};
    const auto third_history = following.history(panels3);
    with_material_quad(
        plan, 0., nullptr,
        [&](const ae::GeometryInput& input, const ae::GlobalTopology& topology,
            const ae::GlobalContactState&, const ae::GlobalLimits& bounds,
            ae::GeometryWorkspace& coordinates, ae::GlobalWorkspace& global) {
            const auto& a = air_input.predictor;
            const c::PgAeroChart chart{topology, input, a.chart.load_edges};
            const c::CaseMixedAeroWake release3{following.current, advancing, epoch, caps3};
            const c::CaseMixedAeroAssembly assembly{
                chart, a.surfaces, a.clock, a.current_clock, address, a.clock_limits, &release3};
            auto aero3 = air_input.aero;
            aero3.contact = bounds;
            auto transport3 = air_input.transport;
            transport3.material = caps3;
            transport3.transport = caps3;
            transport3.velocity.max_particles = 12;
            const c::PgMixedStage air3{
                typed,       air_input.map, assembly,       air_input.prescribed,
                {714, 1000}, third_history, air_input.load, air_input.circulation,
                transport3,  aero3};
            const c::PgMixedStructure model3{owner,
                                             parts.front(),
                                             following.motion,
                                             structure_input.previous,
                                             third_seconds,
                                             following.motion.position_metres};
            c::PgMixedWorkspace work3{
                workspaces.curves, workspaces.kinematics, coordinates,       global,
                workspaces.shared, workspaces.local,      workspaces.kernel, workspaces.structure};
            const auto prediction =
                take(c::predict_pg_mixed_step(model3, air3, settings, work3, plan));
            const auto& strength = prediction.transport.strength;
            REQUIRE(strength.history().size() == 6);
            REQUIRE(strength.material().size() == 12);
            for (std::size_t i = 0; i < 6; ++i) {
                const auto expected = i < 2 ? following.boundary.collocations[i].circulation
                                            : following.boundary.history.columns[i - 2].strength;
                CHECK(mixed_wake_word(strength.history()[i].strength) == mixed_wake_word(expected));
            }
            const auto& contact = take(prediction.stage.contact()).get();
            const std::array rows{take(prediction.stage.collocation(0)),
                                  take(prediction.stage.collocation(1))};
            const c::DiscreteNonpenetrationInput third{
                contact,     rows,
                panels3,     {following.boundary.history.parent, strength.history()},
                {714, 1000}, following.boundary.flow_stamp,
                address.side};
            std::vector<c::WakeMaterialPoint> births, retained;
            for (const auto& point : advancing)
                (point.release.epoch == epoch ? births : retained).push_back(point);
            verify_mixed_wake_trapezoid(prediction.transport, following.boundary, third, births);
            verify_mixed_wake_bdf2(prediction.transport, history.parent.wake.source,
                                   following.boundary, third, retained, following.older.points);
            const auto& solved = take(third_history.parent_loads.circulation()).get();
            REQUIRE(c::FixedBdf2Circulation::prepare_free_wake(
                third_clock, std::get<c::PgMixedEarlier>(third_history.earlier).previous_transition,
                strength.material(), solved,
                std::get<c::PgMixedEarlier>(third_history.earlier).older_circulation,
                following.boundary.history.parent, caps3, plan));
            CHECK_FALSE(c::FixedBdf2Circulation::prepare_free_wake(
                third_clock, std::get<c::PgMixedEarlier>(third_history.earlier).previous_transition,
                strength.material(), solved,
                std::get<c::PgMixedEarlier>(history.earlier).older_circulation,
                following.boundary.history.parent, caps3, plan));
        },
        MaterialQuadWake::ThirdRow, MixedAdvection::Gust, 0., test_geometry::context(), {}, 1000);
    REQUIRE(answer.evaluations > 1);
    CHECK(answer.actions == 39 * (answer.evaluations - 1) + 1);
    const auto& final = answer.history.values()[answer.evaluations - 1];
    CHECK(final.momentum <= settings.force_newtons);
    CHECK(final.transport <= settings.velocity_metres_per_second);
    CHECK(final.normal_velocity <= settings.velocity_metres_per_second);
    CHECK(final.circulation_change <= settings.circulation_metres_squared_per_second);
    for (std::size_t i = 0; i + 1 < answer.evaluations; ++i) {
        const auto& record = answer.history.values()[i];
        CHECK(record.linear_force <= settings.force_newtons);
        CHECK(record.linear_transport <= settings.velocity_metres_per_second);
        CHECK(record.displacement > 0.);
    }
    CHECK(answer.history.values()[answer.evaluations - 2].displacement <= settings.position_metres);
    CHECK(answer.history.values()[answer.evaluations - 2].speed_change <=
          settings.velocity_metres_per_second);
    REQUIRE(answer.momentum_newtons.size() == order);
    REQUIRE(answer.position.size() == free.size());
    REQUIRE(answer.wake_positions.size() == 24);
    const auto& result_contact = take(answer.stage.contact()).get();
    const auto result_geometry = result_contact.geometry();
    REQUIRE(result_geometry);
    const auto generation = result_geometry->get().context().current.value();
    const std::array result_rows{take(answer.stage.collocation(0)),
                                 take(answer.stage.collocation(1))};
    const auto& parent_source = history.parent.wake.source;
    const c::DiscreteNonpenetrationInput end_data{
        result_contact,         result_rows,
        history.panels,         {parent_source.history.parent, answer.transport.strength.history()},
        {714, generation},      parent_source.flow_stamp,
        parent_source.flow_side};
    const auto release = next.release.points;
    const std::array old_points{release[0], release[2], release[4], release[6]};
    const std::array new_points{release[1], release[3], release[5], release[7]};
    verify_mixed_wake_trapezoid(answer.transport, parent_source, end_data, new_points);
    verify_mixed_wake_bdf2(answer.transport, initial_source, parent_source, end_data, old_points);
    const Q velocity_tolerance{1, 1000000000};
    for (std::size_t i = 0; i < release.size(); ++i) {
        const auto particle = test_geometry::take(
            result_geometry->get().point_words(release[i].point, ae::Configuration::Current));
        const auto row = take(answer.transport.material_row(i));
        for (std::size_t k = 0; k < 3; ++k) {
            const auto [value, width] = mixed_wake_envelope(row.residual[k]);
            CHECK(abs(value) + width < velocity_tolerance);
            CHECK(Q{answer.wake_positions.values()[3 * i + k]} == mixed_wake_word(particle[k]));
        }
    }
    const auto& solved = take(answer.loads.circulation()).get();
    for (std::size_t i = 0; i < 2; ++i) {
        const auto [value, width] = mixed_wake_envelope(take(solved.row(i)).original_residual);
        CHECK(abs(value) + width < velocity_tolerance);
    }
    const auto destination = next.bind_loads(answer.stage);
    verify_mixed_momentum(answer, owner, resources, destination, parts, work, caps, prev, nullptr,
                          workspace, plan);
}

void check_material_assembly(bool iterate, bool coupled = false, bool kinematic = false,
                             bool is_bending = false,
                             MixedSolveCheck solve_check = MixedSolveCheck::Skip,
                             bool inspect_start = false) {
    const bool continuous =
        solve_check == MixedSolveCheck::Two || solve_check == MixedSolveCheck::Three ||
        solve_check == MixedSolveCheck::Window || solve_check == MixedSolveCheck::Repeat ||
        solve_check == MixedSolveCheck::Slide;
    const bool first_dynamic = continuous || solve_check == MixedSolveCheck::First;
    const bool dynamic = solve_check != MixedSolveCheck::Skip;
    namespace ae = uvlas::aero::detail;
    bool second_kinematics = false, initial_acceleration = false;
    PressureCheck pressure_check = PressureCheck::None;
    bool member_pressure = false;
    bool displaced = false, known_flow = false, typed_stage = false, first_growth = false;
    bool second_growth = false;
    MixedAdvection advection = MixedAdvection::Gust;
    std::optional<ExternalTestAttachment> external;
    if (first_dynamic) {
        external = ExternalTestAttachment::Prescribed;
        known_flow = true;
        typed_stage = true;
        first_growth = true;
    } else if (iterate) {
        external = ExternalTestAttachment::Prescribed;
        known_flow = true;
        typed_stage = true;
        first_growth = true;
        second_growth = true;
    } else if (inspect_start) {
        external = ExternalTestAttachment::Prescribed;
        known_flow = true;
        typed_stage = true;
        SECTION(
            "Typed second motion keeps the position seed and differentiates the directed frame") {
            second_kinematics = true;
        }
        SECTION("Bare startup retains both nonpenetration rows with constant support speed") {
            first_growth = true;
            second_growth = true;
        }
        SECTION("Bare startup known forcing includes prescribed acceleration") {
            first_growth = true;
            second_growth = true;
            initial_acceleration = true;
            SECTION("Without a prescribed pressure") {}
            SECTION("Upper pressure in Analysis") {
                pressure_check = PressureCheck::Upper;
            }
            SECTION("Lower pressure in Analysis") {
                pressure_check = PressureCheck::Lower;
            }
            SECTION("A polynomial pressure multiplier comes from the shell") {
                pressure_check = PressureCheck::Twice;
                member_pressure = true;
            }
            SECTION("Pressure with twice the multiplier in Analysis") {
                pressure_check = PressureCheck::Twice;
            }
        }
    } else {
        SECTION("The two qualified sides share the same exact row") {}
        SECTION("The same original rows receive a spatially varying known flow load") {
            known_flow = true;
        }
        SECTION("The PG routes its load and the disjoint prescribed panel owns its own load") {
            external = ExternalTestAttachment::Prescribed;
            known_flow = true;
        }
        SECTION("One Case clock connects mixed motion to circulation and structural work") {
            external = ExternalTestAttachment::Prescribed;
            known_flow = true;
            typed_stage = true;
        }
        SECTION("Both mixed-stage trailing spans release their first material row") {
            external = ExternalTestAttachment::Prescribed;
            known_flow = true;
            typed_stage = true;
            first_growth = true;
        }
        SECTION("The second mixed stage transports retained and newly released material") {
            external = ExternalTestAttachment::Prescribed;
            known_flow = true;
            typed_stage = true;
            first_growth = true;
            second_growth = true;
        }
        SECTION("Axial flow convects two cohorts from the mixed trailing edges") {
            external = ExternalTestAttachment::Prescribed;
            known_flow = true;
            typed_stage = true;
            first_growth = true;
            second_growth = true;
            advection = MixedAdvection::Axial;
            SECTION("Exact convection") {}
            SECTION("One retained point displaced downstream") {
                advection = MixedAdvection::Shifted;
            }
        }
        SECTION("A disjoint fixed panel has its own distinct load route") {
            external = ExternalTestAttachment::Fixed;
            known_flow = true;
        }
        SECTION("Individually qualified nearby sides cannot share one canonical point") {
            displaced = true;
        }
    }
    auto wire = a::root("coupled_transient");
    wire.field("units").set("length", a::string("m"));
    const bool axial = advection != MixedAdvection::Gust;
    if (axial)
        wire.field("flow").set("uniform", a::parse(R"({"kind":"constant","value":[1,0,0]})"));
    else if (known_flow) {
        wire.field("units").set("angle", a::string("rad"));
        wire.field("flow").set(
            "gust",
            a::parse(
                R"({"kind":"sine","amplitude":{"kind":"constant","value":[0.25]},"direction":[0,0,1],"wavevector":[0,1,0],"angular_frequency":1,"phase":0,"origin":[0,0,0],"time_origin":0})"));
    }
    wire.field("numerics").field("patch").set("geometry_error", a::parse("0.000001"));
    wire.set("model", material_chart_fixture().field("model"));
    auto& model = wire.field("model");
    if (dynamic)
        for (auto& m : model.field("materials").elements)
            m.set("young", a::parse("100000"));
    if (first_dynamic)
        model.field("materials").elements.front().set("density", a::parse("2"));
    auto& first_geometry = model.field("geometry").elements[1];
    first_geometry.set("reference_length", a::parse("1"));
    first_geometry.set("width", a::parse(R"({"numerator":"1","denominator":"1"})"));
    auto second_geometry = first_geometry;
    second_geometry.set("id", a::string("3"));
    second_geometry.field("frame").set(
        "origin", a::parse(displaced ? "[3.5,-3,5.00000011920928955078125]"
                                     : (external ? "[3.5,-1,5]" : "[3.5,-3,5]")));
    model.field("geometry").elements.push_back(std::move(second_geometry));

    auto& first_surface = model.field("aero_surfaces").elements.front();
    auto second_surface = first_surface;
    first_surface.set("span", a::parse("[0,1]"));
    second_surface.set("span", a::parse("[0,1]"));
    second_surface.set("id", a::string("2"));
    second_surface.set("geometry", a::string("3"));
    const auto trim_half = [&](a::JsonToken& surface, bool second) {
        auto& pieces = surface.field("attachment").field("material_map").field("pieces").elements;
        auto piece = pieces[0];
        if (second)
            piece.set("layer", a::string("9"));
        piece.set("span_cells", a::parse("[0,1]"));
        auto& terms = piece.field("terms").elements;
        terms[0].field("coefficient").elements[1].set("numerator", a::string(second ? "1" : "0"));
        terms[0].field("coefficient").elements[1].set("denominator", a::string(second ? "2" : "1"));
        if (second) {
            terms[0]
                .field("coefficient")
                .elements[2]
                .set("numerator", a::string(displaced ? "1" : "0"));
            terms[0]
                .field("coefficient")
                .elements[2]
                .set("denominator", a::string(displaced ? "1048576" : "1"));
        }
        terms[2].field("coefficient").elements[1].set("denominator", a::string("2"));
        terms[2].field("coefficient").elements[2].set("denominator", a::string("2"));
        pieces = {std::move(piece)};
    };
    trim_half(first_surface, false);
    if (external == ExternalTestAttachment::Prescribed) {
        const auto intervals_json =
            (second_growth || continuous)
                ? R"([{"start":0,"end":3.75,"step":1.25,"restart":"initial"}])"
            : first_growth ? R"([{"start":0,"end":2.5,"step":1.25,"restart":"initial"}])"
                           : R"([{"start":0,"end":2,"step":0.25,"restart":"initial"}])";
        wire.field("analysis").set("intervals", a::parse(intervals_json));
        second_surface.set("attachment", a::parse(R"({
            "kind":"prescribed_motion",
            "motion":{
                "origin":{"origin":[0,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},
                "translation":{"kind":"polynomial","origin":0,"scale":1,
                    "coefficients":[[0,0,0],[0,0,0.25]],"domain":[0,2]},
                "rotation_vector":{"kind":"constant","value":[0,0,0]},
                "events":[]
            }
        })"));
        if (second_kinematics) {
            auto& prescribed_motion = second_surface.field("attachment").field("motion");
            prescribed_motion.field("origin").set("origin", a::parse("[4.125,-0.25,5.046875]"));
            prescribed_motion.set(
                "translation",
                a::parse(
                    R"({"kind":"polynomial","origin":1.25,"scale":1,"coefficients":[[0,0,0.3125],[0,0,0.25],[0,0,0.125]],"domain":[0,2]})"));
            prescribed_motion.set(
                "rotation_vector",
                a::parse(
                    R"({"kind":"polynomial","origin":1.25,"scale":1,"coefficients":[[0,0,0],[0,0.5,0]],"domain":[0,2]})"));
        }
        if (initial_acceleration) {
            auto& viscous_layers = model.field("shells").elements.front().field("layers").elements;
            REQUIRE(viscous_layers.size() == 2);
            viscous_layers[0].set("viscosity",
                                  a::parse("[[2,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],"
                                           "[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]]"));
            viscous_layers[1].set("viscosity",
                                  a::parse("[[6,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],"
                                           "[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]]"));
            model.field("materials").elements.front().set("density", a::parse("2"));
            model.field("shells").elements.front().set("loads", a::parse(R"([{
                "kind":"gravity","id":"72","acceleration":{"kind":"constant","value":[1,2,-3]}
            }])"));
            wire.field("analysis").set("loads", a::parse(R"([{
                "kind":"traction","id":"71","region":{"target":{"kind":"shell","id":"1"},
                "kind":"edge","geometry":"1","boundary":0,"side":"interior"},
                "area":"reference","frame":"world","spatial":{"kind":"constant","value":[2,-4,6]},
                "multiplier":{"kind":"polynomial","origin":-1,"scale":2,
                "coefficients":[[2],[3],[4]],"domain":[0,3.75]}
            },{
                "kind":"gravity","id":"73","acceleration":{"kind":"polynomial","origin":-1,
                "scale":2,"coefficients":[[2,2,2],[4,-6,8]],"domain":[0,3.75]}
            },{
                "kind":"gravity","id":"74","acceleration":{"kind":"pchip","times":[-1.25,0,3.75],
                "values":[[-3,-6,3],[-2,-5,2],[2,4,0]],"outside":{"kind":"reject"}}
            }])"));
            if (pressure_check != PressureCheck::None) {
                auto declared = a::fragment("Load.pressure");
                declared.set("id", a::string("75"));
                declared.field("spatial").set("value", a::parse("[2]"));
                if (pressure_check == PressureCheck::Lower)
                    declared.field("region").set("side", a::string("lower"));
                if (pressure_check == PressureCheck::Twice)
                    declared.field("multiplier").set("value", a::parse("[2]"));
                if (member_pressure) {
                    declared.set("multiplier", a::parse(R"({"kind":"polynomial","origin":-1,
                        "scale":2,"coefficients":[[1],[2]],"domain":[0,3.75]})"));
                    model.field("shells").elements.front().field("loads").elements.push_back(
                        std::move(declared));
                } else {
                    wire.field("analysis").field("loads").elements.push_back(std::move(declared));
                }
            }
            // The added degree-six term and its slope vanish at both released
            // samples, and at startup only its second derivative is nonzero.
            second_surface.field("attachment")
                .field("motion")
                .field("translation")
                .set("coefficients",
                     a::parse("[[0,0,0],[0,0,0.25],[0,0,0.03814697265625],[0,0,-0.091552734375],[0,"
                              "0,0.079345703125],[0,0,-0.029296875],[0,0,0.00390625]]"));
        }
        if (axial)
            second_surface.field("attachment")
                .field("motion")
                .field("translation")
                .set("coefficients", a::parse("[[0,0,0],[0.25,0,0]]"));
        if (first_growth)
            second_surface.field("attachment")
                .field("motion")
                .field("translation")
                .set("domain", a::parse((second_growth || continuous) ? "[0,3.75]" : "[0,2.5]"));
    } else if (external == ExternalTestAttachment::Fixed) {
        second_surface.set("attachment", a::parse(R"({"kind":"fixed_reference"})"));
    } else {
        trim_half(second_surface, true);
    }
    model.field("aero_surfaces").elements.push_back(std::move(second_surface));

    if (is_bending)
        wire.field("numerics").field("quadrature").set("structure", a::parse(R"({
            "kind":"active","surface_degree":36,"thickness_points":9,
            "independent_surface_degree":37,"independent_thickness_points":10,
            "absolute":1e-12,"relative":1e-12,"maximum_subdivisions":10})"));
    if (solve_check == MixedSolveCheck::Window || solve_check == MixedSolveCheck::Repeat)
        wire.field("analysis")
            .field("wake")
            .set(
                "retention",
                a::parse(
                    R"({"kind":"closed_window","duration":1.25,"distance":1,"error_budget":0.01})"));
    if (solve_check == MixedSolveCheck::Slide)
        wire.field("analysis")
            .field("wake")
            .set(
                "retention",
                a::parse(
                    R"({"kind":"closed_window","duration":2.5,"distance":1,"error_budget":0.01})"));
    const auto typed = checked_case(wire);
    core::ResourcePlan plan{profile};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const c::CaseMaterialChartLimits material{case_pg_reference_limits(), query_limits(), 8};
    auto exact = material.chart;
    exact.maximum_scalar_operations = 300'000'000;
    exact.maximum_partition_visits = 100'000'000;
    exact.algebra.maximum_value_bits = 65536;
    exact.algebra.maximum_work_bits = 262144;
    std::optional<c::CasePgChart> fixed;
    std::optional<PgPreparedPatch> standalone;
    if (is_bending)
        fixed.emplace(mixed_flat_chart(typed, workspace, plan, first_dynamic));
    else {
        auto reference =
            take(c::prepare_case_pg_reference(typed, 1, material.support, workspace, plan));
        const auto original = take(reference.source());
        const PgRankPreparationLimits rank_limits{profile, steps, 128, {}};
        auto rank = take(PgRankPreparation::prepare(original.dictionary, original.partition,
                                                    rank_limits, workspace, plan));
        auto basis = take(PgReferenceBasis::prepare(std::move(reference), std::move(rank),
                                                    rank_limits, workspace, plan));
        auto gram = take(
            PgFlatGram::prepare(std::move(basis), 256, {material.chart, steps}, workspace, plan));
        auto conditioned = take(std::move(gram).generate_and_certify(
            {320, 246}, {profile, steps, {}}, workspace, plan));
        standalone.emplace(take(
            PgPreparedPatch::prepare(std::move(conditioned), material.chart, workspace, plan)));
    }
    const auto& patch_ready = fixed ? *take(fixed->patch(0)) : *standalone;
    bool verified_balance = false;
    Fixture fixture;
    const auto zero = fixture.r("0"), one = fixture.r("1");
    const auto ranges = vertical_edges(fixture, patch_ready, Q{0}, Q{1});
    const auto geometry_spans = edge_spans(ranges, zero, one);
    const PgTraceLimits trace_limits{exact, 30000};
    const auto trace = take(PgFullTrace::prepare_support(
        patch_ready, geometry_spans, take(patch_ready.info()).identity,
        patch_ready.reference_coordinates(), trace_limits, workspace, plan));
    constexpr PgConstraintId trace_id{1};
    const std::array patches{PgConstraintPatchBinding{numerics::PatchId{1}, patch_ready}};
    const std::array traces{PgConstraintTraceBinding{trace_id, trace, 0, {}}};
    auto constraints = take(
        PgGlobalConstraints::prepare(patches, traces, {exact, 1, 1, 4096, 30000}, workspace, plan));
    auto chart = take(
        PgSparseChart::prepare(std::move(constraints), {exact, 140, 140, 12000}, workspace, plan));
    const c::CaseUniformFlowLimits uniform{motion_exact_limits(), motion_limits.curve, 100};
    const c::CaseClockedPrescribedLimits clock{
        {{uniform, 8, 8}, {uniform, 2048, 50'000}},
        {{motion_exact_limits(), 10'000, c::case_motion_frame_interval_scratch_bytes},
         motion_limits,
         2048,
         50'000},
        case_budget};
    const auto original_rows = chart.original().original_rows().size();
    const c::CaseStructuralSupportLimits support_limits{{clock, 2048, 2'000'000, original_rows},
                                                        {exact, exact, original_rows},
                                                        trace_limits,
                                                        1,
                                                        100'000};
    p::CurveWorkspace curves;
    const auto support = take(c::prepare_case_structural_pg_support(
        typed, std::move(chart), patches, std::array{trace_id}, stamp, workspace, curves,
        support_limits, plan));

    // At 5/4 s the prescribed translation is 5/16 m and its velocity is 1/4 m/s.
    const double translation = external == ExternalTestAttachment::Prescribed ? 5. / 16. : 0.;
    const double velocity = external == ExternalTestAttachment::Prescribed ? 1. / 4. : 0.;
    const auto contact =
        material_quad_contact(plan, external ? std::optional{translation} : std::nullopt);
    constexpr std::array left{ae::PhysicalFaceId{17}}, right{ae::PhysicalFaceId{8}};
    const std::array mapping{c::CaseAeroSurfacePanels{2, right}, c::CaseAeroSurfacePanels{1, left}};
    const c::CaseMaterialSurfaceModelLimits limits{material, exact, 2, 2, 16, 1000};
    if (typed_stage) {
        constexpr ae::ReleaseEpoch epoch{9001};
        constexpr auto format = core::Precision::Binary64;
        const PgPreparedReferenceProjection projection{format, 1e-12, 1e-12, 1e-12, 1e-12, 1e-12};
        const auto& clock_limits = clock.flow.clock_and_wake;
        const auto grid =
            take(c::prepare_case_reference_clock(typed, stamp, clock_limits, case_budget, plan));
        const auto current_grid =
            take(c::prepare_case_reference_clock(typed, stamp, clock_limits, case_budget, plan));
        constexpr std::array<std::uint32_t, 1> one_word{1}, four{4}, five{5}, billion{1000000000};
        const p::RationalView seconds{1, five, four};
        static constexpr std::array edges{ae::EdgeId{1}, ae::EdgeId{2}, ae::EdgeId{3},
                                          ae::EdgeId{4}, ae::EdgeId{6}, ae::EdgeId{7},
                                          ae::EdgeId{8}, ae::EdgeId{10}};
        static constexpr std::array wake_edges{ae::EdgeId{1}, ae::EdgeId{2}, ae::EdgeId{4},
                                               ae::EdgeId{6}, ae::EdgeId{7}, ae::EdgeId{10}};
        const auto declarations =
            take(take(typed.source_case()).get().root()).model.record().aero_surfaces;
        const auto selected = take(declarations.at(1)).record().attachment.record();
        const auto& prescribed = std::get<io::schema::AeroAttachmentPrescribed>(selected);
        const auto interval = std::span{grid.intervals.values()};
        REQUIRE(interval.size() == 1);
        const auto motion = take(c::prepare_prescribed_aero_attachment(
            typed, prescribed, {interval.front().begin, interval.front().end}, stamp, curves,
            clock.motion, plan));
        const c::CaseFlowComponentBudget component{
            {1, one_word, one_word}, {1, one_word, billion}, {0, {}, one_word}};
        std::array<c::CaseFlowComponentBudget, 36> budgets{};
        budgets.fill(component);
        const auto components = std::span{budgets};
        const c::PrescribedAeroProjection motion_projection{format, components.first<24>(),
                                                            components.first<6>()};
        const c::PrescribedAeroProjection second_projection{format, components,
                                                            components.first<9>()};
        static constexpr std::array vertices{ae::PointId{103}, ae::PointId{106}, ae::PointId{107},
                                             ae::PointId{108}};
        static const std::array nominal_rows{c::PrescribedAeroRow{
            ae::QueryId{202},
            ae::SourceFacePoint{ae::FacetId{202}, ae::SingleWord{.5}, ae::SingleWord{.25}},
            ae::SingleWord{0}, ae::SingleWord{0}}};
        const auto reference_coefficients = patch_ready.reference_coordinates();
        std::vector<double> positions(3 * reference_coefficients.size());
        const std::vector<double> zero_velocity(positions.size());
        for (std::size_t i = 0; i < reference_coefficients.size(); ++i)
            for (std::size_t k = 0; k < 3; ++k)
                positions[3 * i + k] = q(reference_coefficients[i][k]).convert_to<double>();
        std::vector<double> position_low(positions.size(), -0.0);
        const std::vector<double> velocity_low(positions.size(), -0.0);
        const auto nonzero =
            std::ranges::find_if(positions, [](double word) { return word != 0.; });
        REQUIRE(nonzero != positions.end());
        position_low[static_cast<std::size_t>(nonzero - positions.begin())] = 0x1p-90;
        const auto identity = take(patch_ready.info()).identity;
        const PgVolumePositionLimits position_limits{1'000'000, 1e-9, {}};
        auto storage = take(plan.allocate<std::byte>(4096, core::Operation::EvaluateAero));
        core::Workspace kinematics{std::move(storage)};
        const auto evaluate_stage = [&](const c::PgAeroMap& map, ae::P1ActionStamp trial_stamp,
                                        const c::CaseMixedAeroAssembly& request,
                                        const ae::GlobalLimits& global_limits,
                                        ae::GeometryWorkspace& coordinates,
                                        ae::GlobalWorkspace& global, std::uint64_t steps_limit,
                                        bool suppress_second_projection = false,
                                        std::span<const double> velocity_seed = {},
                                        std::span<const double> position_seed = {}) {
            const c::PrescribedAeroLimits prescribed_limits{clock.motion, test_geometry::limits(),
                                                            global_limits, UINT64_C(1000000000)};
            const auto& prescribed_projection =
                request.kinematics != nullptr &&
                        request.kinematics->prescribed_order == p::JetOrder::Second &&
                        !suppress_second_projection
                    ? second_projection
                    : motion_projection;
            const std::array stages{c::PgPrescribedAeroStage{2, motion, motion, vertices,
                                                             nominal_rows, prescribed_projection,
                                                             prescribed_limits.sampling()}};
            const bool paired = request.address.step == 0 && request.wake == nullptr &&
                                request.address.side == p::RequestedSide::Right;
            const auto representation = paired ? core::Precision::TwoWord : format;
            const auto low = [paired](std::span<const double> words) {
                return paired ? words : std::span<const double>{};
            };
            const c::PgAeroState state{
                identity,
                request.chart.geometry.context,
                {representation,
                 position_seed.empty() ? std::span<const double>{positions} : position_seed,
                 low(position_low)},
                {representation,
                 velocity_seed.empty() ? std::span<const double>{zero_velocity} : velocity_seed,
                 low(velocity_low)},
                trial_stamp};
            const c::PgAeroLimits trial_limits{position_limits,
                                               position_limits,
                                               position_limits,
                                               test_geometry::limits(),
                                               global_limits,
                                               steps_limit,
                                               1e-8,
                                               1e-8};
            return c::evaluate_case_mixed_pg_aero_trial(typed, map, state, request, stages, curves,
                                                        trial_limits, kinematics, coordinates,
                                                        global, plan);
        };
        const c::CaseAeroKinematicsRequest first_jet{position_limits, p::JetOrder::First};
        const c::CaseAeroKinematicsRequest second_jet{position_limits, p::JetOrder::Second};
        const auto component_contains = [&](const ae::ScaledEnclosure& value, const Q& expected) {
            const auto [center, radius] = mixed_wake_envelope(value);
            CHECK(abs(center - expected) <= radius + Q{1e-22});
            CHECK(radius < Q{1e-8});
        };
        const auto read_motion_row = [](const c::CaseAeroKinematicsView& jets,
                                        std::size_t ordinal) {
            const auto& row = jets.rows[ordinal];
            REQUIRE(row);
            return *row;
        };
        struct BareMixedWake {
            std::variant<ae::GlobalContactState, c::PgAeroTrial> owner;
            std::array<c::WakeMaterialPoint, 4> particles;
            std::optional<c::CaseStructuralSupportSample> support_sample{};
            [[nodiscard]] const c::PgAeroTrial* stage() const {
                return std::get_if<c::PgAeroTrial>(&owner);
            }
            [[nodiscard]] const ae::GlobalContactState& contact() const {
                if (const auto* trial = stage())
                    return take(trial->contact()).get();
                return std::get<ae::GlobalContactState>(owner);
            }
        };
        std::optional<BareMixedWake> bare;
        if (first_growth) {
            bare.emplace(with_material_quad(
                plan, 0., nullptr,
                [&](const ae::GeometryInput& parent_input,
                    const ae::GlobalTopology& parent_topology,
                    ae::GlobalContactState parent_contact, const ae::GlobalLimits& global_caps,
                    ae::GeometryWorkspace& coordinates, ae::GlobalWorkspace& global) {
                    const auto trailing = parent_topology.trailing_edges();
                    REQUIRE(trailing.size() == 2);
                    CHECK(trailing[0].edge == ae::EdgeId{3});
                    CHECK(trailing[0].bound_face == ae::PhysicalFaceId{17});
                    CHECK(trailing[0].wake_sign == 1);
                    CHECK(trailing[1].edge == ae::EdgeId{8});
                    CHECK(trailing[1].bound_face == ae::PhysicalFaceId{8});
                    CHECK(trailing[1].wake_sign == -1);
                    const auto particle = [&](std::uint64_t origin, std::uint64_t point,
                                              std::uint64_t facet) {
                        const auto key = parent_topology.release_key(ae::PointId{origin}, epoch);
                        REQUIRE(key);
                        return c::WakeMaterialPoint{*key, ae::PointId{point}, ae::FacetId{facet}};
                    };
                    const std::array particles{particle(104, 109, 300), particle(105, 110, 300),
                                               particle(106, 112, 302), particle(108, 111, 302)};
                    if (!inspect_start)
                        return BareMixedWake{std::move(parent_contact), particles};
                    const auto parent_model = take(c::CaseMaterialSurfaceModel::prepare(
                        typed, mapping, parent_contact, support, patches, limits, workspace, plan));
                    const auto parent_map = take(parent_model.prepare_pg_map(
                        1, patch_ready, projection, 1e-12, exact, plan));
                    const c::PgAeroChart parent_chart{parent_topology, parent_input, wake_edges};
                    c::CaseMixedAeroAssembly request{parent_chart,
                                                     mapping,
                                                     grid,
                                                     current_grid,
                                                     {stamp, 0, 0, p::RequestedSide::Right},
                                                     clock_limits};
                    const auto stage_at_start = [&] {
                        return evaluate_stage(parent_map, {712, 2}, request, global_caps,
                                              coordinates, global, UINT64_C(200000000000));
                    };
                    const auto old = take(stage_at_start());
                    check_failure(old.kinematics(), core::FailureCode::InvalidInput);
                    check_failure(old.startup_state(), core::FailureCode::InvalidInput);
                    request.kinematics = &second_jet;
                    auto parent = take(stage_at_start());
                    const auto held = take(parent.startup_state());
                    CHECK(held.patch == identity);
                    CHECK(held.context == parent_input.context);
                    CHECK(held.stamp == (ae::P1ActionStamp{712, 2}));
                    CHECK(held.position.representation == core::Precision::TwoWord);
                    CHECK(held.velocity.representation == core::Precision::TwoWord);
                    CHECK(std::ranges::equal(held.position.high, positions));
                    CHECK(std::ranges::equal(held.velocity.high, zero_velocity));
                    CHECK(held.position.high.data() != positions.data());
                    CHECK(held.velocity.high.data() != zero_velocity.data());
                    const auto same_word = [](double a, double b) {
                        return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
                    };
                    CHECK(std::ranges::equal(held.position.low, position_low, same_word));
                    CHECK(std::ranges::equal(held.velocity.low, velocity_low, same_word));
                    CHECK(held.position.low.data() != position_low.data());
                    CHECK(held.velocity.low.data() != velocity_low.data());
                    const c::CasePgSupportProjection support_projection{
                        core::Precision::TwoWord, components, components.first<9>(),
                        components.first<9>()};
                    auto sample = take(c::evaluate_case_structural_pg_support(
                        support, support, request.address, p::JetOrder::Second, support_projection,
                        curves, support_limits.evaluation, plan));
                    constexpr c::CasePgJ1ConstraintLimits j1_limits{1e-9, 1e-9, 65536, 120'000,
                                                                    2'000'000};
                    const auto constrain = [&](const c::PgAeroTrial& aero_trial) {
                        return c::prepare_case_pg_j1_trial_constraints(support, grid, sample,
                                                                       aero_trial, j1_limits, plan);
                    };
                    const auto j1 = take(constrain(parent));
                    CHECK(j1.chart() == sample.chart());
                    CHECK(j1.clock().step == 0);
                    CHECK(j1.clock().side == p::RequestedSide::Right);
                    CHECK(j1.acceleration() == positions.size());
                    REQUIRE(j1.acceleration_rhs().size() == 3 * sample.rows());
                    for (const auto& item : j1.acceleration_rhs()) {
                        if (!item)
                            FAIL("Each original support row needs an acceleration");
                        const auto [center, radius] = mixed_wake_envelope(*item);
                        CHECK(abs(center) <= radius);
                    }
                    check_failure(constrain(old), core::FailureCode::InvalidInput);
                    if (initial_acceleration && pressure_check == PressureCheck::None) {
                        const auto& support_rows = support.support().chart().original();
                        const auto terms = take(support_rows.row(0));
                        REQUIRE(!terms.empty());
                        auto inconsistent = zero_velocity;
                        inconsistent[3 * static_cast<std::size_t>(terms.front().column)] = .125;
                        const auto mismatched = take(
                            evaluate_stage(parent_map, {715, 5}, request, global_caps, coordinates,
                                           global, UINT64_C(200000000000), false, inconsistent));
                        check_failure(constrain(mismatched), core::FailureCode::LinearUnconverged);
                        const auto shell = take(c::CasePgMaterialPatch::from_support(
                            support, numerics::PatchId{1}, patch_ready, 1));
                        check_failure(c::CasePgMaterialPatch::from_support(
                                          support, numerics::PatchId{1}, patch_ready, 0),
                                      core::FailureCode::ResourceExceeded);
                        const auto volumes = take(::partition(shell.patch()).volumes());
                        std::vector<PgOwnedDiscreteVolumePoint> elastic_rule;
                        elastic_rule.reserve(volumes.size());
                        for (std::size_t i = 0; i < volumes.size(); ++i)
                            elastic_rule.push_back({static_cast<core::Index>(i),
                                                    fixture.r("1", "3"), fixture.r("1", "3"),
                                                    fixture.r("1", "2"), fixture.r("1", "2")});
                        const auto material_volume = take(
                            c::CasePgShellVolume::prepare(typed, shell, elastic_rule, exact, plan));
                        auto stretched = positions;
                        for (std::size_t i = 0; i < stretched.size(); i += 3)
                            stretched[i] *= 1. + 0x1p-10;
                        auto speed = zero_velocity;
                        for (std::size_t i = 0; i < speed.size(); i += 3)
                            speed[i] = .125 * stretched[i];
                        const auto deformed = take(evaluate_stage(
                            parent_map, {717, 7}, request, global_caps, coordinates, global,
                            UINT64_C(200000000000), false, speed, stretched));
                        const auto width = fixture.r("1", "100000000000000000000");
                        const auto midpoint = fixture.r("1", "2");
                        const std::array side_nodes{PgLineQuadratureNode{midpoint, one}};
                        const c::CasePgLateralTractionRule side_rule{side_nodes, side_nodes};
                        const c::CasePgLateralTractionAccuracy side_accuracy{
                            120, width, c::CasePgLateralTractionSumMode::ExactFlatWhenRational};
                        const c::CasePgLateralTractionLimits side_limits{exact, 1, 64, 2, 2, 128};
                        const auto apply_side = [&](const c::case_clock_detail::Grid& stage_clock,
                                                    const c::PgAeroTrial& stage) {
                            return c::CasePgLateralTraction::evaluate_startup(
                                typed, shell, stage_clock, stage, side_rule, side_accuracy,
                                side_limits, plan);
                        };
                        const auto external_force = take(apply_side(grid, deformed));
                        CHECK(external_force.patch == identity);
                        const auto rigid_translation = patch_ready.translation();
                        REQUIRE(external_force.newtons.size() == rigid_translation.size());
                        // Area = 2 m * 1/4 m. The start at zero has normalized
                        // time 1/2, giving 2 + 3/2 + 4/4 = 9/2.
                        const std::array resultant{Q{9, 2}, Q{-9}, Q{27, 2}};
                        for (std::size_t axis = 0; axis < resultant.size(); ++axis) {
                            Q lo{}, hi{};
                            for (std::size_t col = 0; col < rigid_translation.size(); ++col) {
                                const Q weight = q(rigid_translation[col]);
                                const auto& component_force =
                                    external_force.newtons.values()[col][axis];
                                const Q left_force = weight * q(component_force.lower);
                                const Q right_force = weight * q(component_force.upper);
                                lo += std::min(left_force, right_force);
                                hi += std::max(left_force, right_force);
                            }
                            CHECK(lo <= resultant[axis]);
                            CHECK(hi >= resultant[axis]);
                        }
                        CHECK(external_force.call_info.scalar_operations > 0);
                        auto short_budget = side_limits;
                        short_budget.reference.maximum_scalar_operations =
                            external_force.call_info.scalar_operations - 1;
                        check_failure(c::CasePgLateralTraction::evaluate_startup(
                                          typed, shell, grid, deformed, side_rule, side_accuracy,
                                          short_budget, plan),
                                      core::FailureCode::ResourceExceeded);
                        check_failure(apply_side(grid, old), core::FailureCode::InvalidInput);
                        auto wrong_clock = take(c::prepare_case_reference_clock(
                            typed, stamp, clock_limits, case_budget, plan));
                        wrong_clock.intervals.values().front().begin = fixture.r("1", "16");
                        check_failure(apply_side(wrong_clock, deformed),
                                      core::FailureCode::StaleGeneration);
                        const PgShellVolumeResolution resolution{100, width, width, width};
                        const auto elastic = take(material_volume.elastic_from_trial(
                            shell, deformed, resolution, exact, plan));
                        CHECK(elastic.patch == identity);
                        CHECK(q(elastic.energy_joules.lower) > Q{0});
                        std::vector<PgCartesianExactPosition> independent(stretched.size() / 3);
                        for (std::size_t col = 0; col < independent.size(); ++col)
                            for (std::size_t axis = 0; axis < 3; ++axis) {
                                const auto i = col * 3 + axis;
                                const Q word = Q{stretched[i]} + Q{position_low[i]};
                                independent[col][axis] =
                                    rat(fixture, numerator(word), denominator(word));
                            }
                        const auto expected = take(material_volume.elastic(
                            shell, {identity, independent}, std::nullopt, resolution, exact, plan));
                        CHECK(elastic.energy_joules.lower == expected.energy_joules.lower);
                        CHECK(elastic.energy_joules.upper == expected.energy_joules.upper);
                        REQUIRE(elastic.internal_force_newtons.size() == independent.size());
                        REQUIRE(expected.internal_force_newtons.size() == independent.size());
                        const auto rigid = patch_ready.translation();
                        Q rigid_lower{}, rigid_upper{};
                        for (std::size_t i = 0; i < independent.size(); ++i) {
                            const auto& actual_force = elastic.internal_force_newtons.values()[i];
                            const auto& expected_force =
                                expected.internal_force_newtons.values()[i];
                            for (std::size_t axis = 0; axis < 3; ++axis) {
                                CHECK(actual_force[axis].lower == expected_force[axis].lower);
                                CHECK(actual_force[axis].upper == expected_force[axis].upper);
                            }
                            const Q move = q(rigid[i]);
                            const Q lower = move * q(actual_force[0].lower);
                            const Q upper = move * q(actual_force[0].upper);
                            rigid_lower += std::min(lower, upper);
                            rigid_upper += std::max(lower, upper);
                        }
                        CHECK(rigid_lower <= 0);
                        CHECK(rigid_upper >= 0);
                        const PgShellViscousVolumeResolution viscous_resolution{100, width, width};
                        const auto viscous = take(material_volume.viscous_from_trial(
                            typed, shell, deformed, viscous_resolution, exact, plan));
                        REQUIRE(viscous.internal_force_newtons.size() == independent.size());
                        Q power_lower{}, power_upper{};
                        for (std::size_t col = 0; col < independent.size(); ++col) {
                            const Q vx{speed[3 * col]};
                            const auto& value = viscous.internal_force_newtons.values()[col][0];
                            const Q work_lower = vx * q(value.lower);
                            const Q work_upper = vx * q(value.upper);
                            power_lower += std::min(work_lower, work_upper);
                            power_upper += std::max(work_lower, work_upper);
                        }
                        // Fxx = 1 + 2^-10, Vxx = Fxx/8. Both layers have
                        // volume 1/2 m^3 and their Dxx are 2 and 6 Pa s.
                        const Q stretch{1025, 1024};
                        const Q green_rate = stretch * stretch / 8;
                        const Q power = 4 * green_rate * green_rate;
                        const Q input_error{1, 1'000'000'000'000LL};
                        CHECK(q(viscous.dissipation_watts.lower) <= power + input_error);
                        CHECK(q(viscous.dissipation_watts.upper) >= power - input_error);
                        CHECK(q(viscous.dissipation_watts.lower) > 0);
                        CHECK(power_lower <= q(viscous.dissipation_watts.upper));
                        CHECK(power_upper >= q(viscous.dissipation_watts.lower));
                        CHECK(power_upper - power_lower < input_error);
                        const auto& integration_partition = ::partition(shell.patch());
                        const auto faces = take(integration_partition.horizontal_faces());
                        const auto layers = take(integration_partition.layers());
                        const auto upper_pressure = fixture.r("3");
                        const auto lower_pressure = fixture.r("1");
                        std::vector<c::CasePgPressurePoint> pressure_rule;
                        for (std::size_t i = 0; i < faces.size(); ++i) {
                            const auto& face = faces[i];
                            const PgReferenceHorizontalPoint location{static_cast<core::Index>(i),
                                                                      elastic_rule.front().u,
                                                                      elastic_rule.front().v};
                            const bool is_lower =
                                face.side == PgPartitionFaceSide::Lower && face.layer == 0;
                            const bool is_upper = face.side == PgPartitionFaceSide::Upper &&
                                                  std::cmp_equal(face.layer + 1, layers.size());
                            if (is_lower || is_upper)
                                pressure_rule.push_back({location,
                                                         is_lower ? lower_pressure : upper_pressure,
                                                         midpoint});
                        }
                        const auto lateral_pressure = fixture.r("2");
                        const auto lateral = take(integration_partition.lateral_faces());
                        const auto sides = take(integration_partition.edges());
                        const auto partition_vertices = take(integration_partition.vertices());
                        std::size_t lateral_samples = 0;
                        for (std::size_t i = 0; i < lateral.size(); ++i) {
                            const auto& edge = sides[static_cast<std::size_t>(lateral[i].edge)];
                            if (partition_vertices[static_cast<std::size_t>(edge.vertices[0])]
                                        .s.sign() == 0 &&
                                partition_vertices[static_cast<std::size_t>(edge.vertices[1])]
                                        .s.sign() == 0) {
                                pressure_rule.push_back(
                                    {PgReferenceLateralPoint{static_cast<core::Index>(i), midpoint,
                                                             midpoint},
                                     lateral_pressure, one});
                                ++lateral_samples;
                            }
                        }
                        REQUIRE(lateral_samples > 0);
                        REQUIRE(!pressure_rule.empty());
                        auto direction_high = zero_velocity;
                        auto direction_low = velocity_low;
                        for (std::size_t i = 0; i < positions.size(); i += 3) {
                            direction_high[i + 2] = positions[i];
                            direction_low[i + 2] = position_low[i];
                        }
                        const c::CasePgPressureDirection pressure_direction{
                            identity, {core::Precision::TwoWord, direction_high, direction_low}};
                        const c::CasePgPressureLimits pressure_limits{exact, 1e-25, 1e-12, 65536,
                                                                      20'000'000};
                        const auto pressure = take(c::evaluate_case_pg_prescribed_pressure(
                            shell, deformed, pressure_rule, pressure_direction, pressure_limits,
                            plan));
                        CHECK(pressure.patch == identity);
                        REQUIRE(pressure.newtons.size() == positions.size());
                        REQUIRE(pressure.directional_newtons.size() == positions.size());
                        // On the 2 m by 2 m rectangle the upper and lower loads sum
                        // to -2 Pa times the stretched area. The direction is
                        // delta x_z = X, so its area-vector derivative points in -X.
                        // The leading face separately adds 2 Pa times 1/2 m² in +X.
                        const std::array<Q, 3> force_reference{1, 0, -8 * stretch};
                        const std::array<Q, 3> tangent_reference{8, 0, 0};
                        const auto test_resultant = [&](const auto& source,
                                                        const auto& expected_force) {
                            for (std::size_t axis = 0; axis < force_reference.size(); ++axis) {
                                Q center_sum{}, radius_sum{};
                                for (std::size_t col = 0; col < rigid_translation.size(); ++col) {
                                    const auto& result = source.values()[3 * col + axis];
                                    if (!result)
                                        FAIL("Each pressure row must carry an enclosure");
                                    const auto [center, radius] = mixed_wake_envelope(*result);
                                    const Q translation_coefficient = q(rigid_translation[col]);
                                    center_sum += translation_coefficient * center;
                                    radius_sum += abs(translation_coefficient) * radius;
                                }
                                CHECK(abs(center_sum - expected_force[axis]) <=
                                      radius_sum + input_error);
                                CHECK(radius_sum < input_error);
                            }
                        };
                        test_resultant(pressure.newtons, force_reference);
                        test_resultant(pressure.directional_newtons, tangent_reference);
                        Q moment_center{}, moment_radius{};
                        for (std::size_t col = 0; col < rigid_translation.size(); ++col) {
                            const auto& normal = pressure.newtons.values()[3 * col + 2];
                            if (!normal)
                                FAIL("Each normal pressure row must carry an enclosure");
                            const auto [center, radius] = mixed_wake_envelope(*normal);
                            const Q virtual_z =
                                Q{direction_high[3 * col + 2]} + Q{direction_low[3 * col + 2]};
                            moment_center += virtual_z * center;
                            moment_radius += abs(virtual_z) * radius;
                        }
                        // Mean reference X is 4 m. The first moment catches
                        // incorrect scatter even when its resultant is unchanged.
                        CHECK(abs(moment_center + 32 * stretch) <= moment_radius + input_error);
                        CHECK(moment_radius < input_error);

                        auto wrong_direction = pressure_direction;
                        wrong_direction.patch = {};
                        check_failure(c::evaluate_case_pg_prescribed_pressure(
                                          shell, deformed, pressure_rule, wrong_direction,
                                          pressure_limits, plan),
                                      core::FailureCode::StaleGeneration);
                        const std::array zero_pressure{
                            c::CasePgPressurePoint{pressure_rule.front().location, zero, midpoint}};
                        auto exact_pressure = pressure_limits;
                        exact_pressure.force_error_newtons = 0.;
                        const auto no_force = take(c::evaluate_case_pg_prescribed_pressure(
                            shell, deformed, zero_pressure, std::nullopt, exact_pressure, plan));
                        for (const auto& row : no_force.newtons.values()) {
                            if (!row)
                                FAIL("A zero pressure rule must still enclose every original row");
                            const auto [center, radius] = mixed_wake_envelope(*row);
                            CHECK(center == 0);
                            CHECK(radius == 0);
                        }
                        const std::array invalid_pressure{c::CasePgPressurePoint{
                            pressure_rule.front().location, upper_pressure, zero}};
                        check_failure(c::evaluate_case_pg_prescribed_pressure(
                                          shell, deformed, invalid_pressure, std::nullopt,
                                          pressure_limits, plan),
                                      core::FailureCode::InvalidInput);
                        const PgShellMassMatrixResolution mass_resolution{100, width, width};
                        const auto finite_mass = take(material_volume.mass_matrix(
                            shell, elastic_rule, mass_resolution, exact, plan));
                        const c::CasePgJ1StructureProjection projection_limits{
                            exact.algebra.maximum_value_bits, 5'000'000};
                        const auto mass = take(c::project_case_pg_j1_mass(shell, finite_mass,
                                                                          projection_limits, plan));
                        // The three curves give (1,2,-3), (4,-1,6) and
                        // (-2,-5,2) at the initial right-hand time.
                        constexpr std::array acceleration{3, -4, 5};
                        std::vector<PgCartesianExactPosition> uniform_acceleration(
                            independent.size());
                        for (std::size_t col = 0; col < independent.size(); ++col) {
                            for (std::size_t axis = 0; axis < acceleration.size(); ++axis) {
                                const Q coefficient =
                                    q(rigid_translation[col]) * acceleration[axis];
                                uniform_acceleration[col][axis] =
                                    rat(fixture, numerator(coefficient), denominator(coefficient));
                            }
                        }
                        const PgShellMassResolution mass_action_resolution{100, width, width};
                        const auto gravity = take(material_volume.mass(
                            shell, elastic_rule, {identity, uniform_acceleration},
                            mass_action_resolution, exact, plan));
                        ae::UniformFlowWorkspace load_curves;
                        const c::CasePgJ1ShellForceLimits combined_limits{
                            resolution, viscous_resolution, exact, side_accuracy, side_limits,
                            uniform,    projection_limits};
                        const auto combine = [&](const c::case_clock_detail::Grid& stage_clock,
                                                 const c::PgAeroTrial& stage,
                                                 const c::CasePgJ1ShellForceLimits& force_limits) {
                            return c::evaluate_case_pg_j1_shell_force(
                                typed, shell, stage_clock, stage, material_volume, mass, side_rule,
                                std::nullopt, force_limits, load_curves, plan);
                        };
                        const auto combined = take(combine(grid, deformed, combined_limits));
                        // The generic pressure kernel above accepts independent face samples.
                        // This Case has no pressure declaration, so J1 must reject the extra force.
                        check_failure(c::evaluate_case_pg_j1_shell_force(
                                          typed, shell, grid, deformed, material_volume, mass,
                                          side_rule,
                                          c::CasePgJ1PressureRule{pressure_rule, pressure_limits},
                                          combined_limits, load_curves, plan),
                                      core::FailureCode::InvalidInput);
                        CHECK(combined.patch == identity);
                        REQUIRE(combined.gravity_curve_steps > 0);
                        REQUIRE(gravity.action_kg_metres.size() == independent.size());
                        std::array<Q, 3> resultant_lower{}, resultant_upper{};
                        REQUIRE(combined.newtons.size() == 3 * independent.size());
                        for (std::size_t col = 0; col < independent.size(); ++col) {
                            for (std::size_t axis = 0; axis < 3; ++axis) {
                                const auto& traction = external_force.newtons.values()[col][axis];
                                const auto& elasticity =
                                    elastic.internal_force_newtons.values()[col][axis];
                                const auto& viscosity =
                                    viscous.internal_force_newtons.values()[col][axis];
                                const auto& weight_force =
                                    gravity.action_kg_metres.values()[col][axis];
                                const auto& word = combined.newtons.values()[3 * col + axis];
                                if (!word)
                                    FAIL("Every original force row must be enclosed");
                                const auto [center, radius] = mixed_wake_envelope(*word);
                                const Q lower = q(traction.lower) + q(weight_force.lower) -
                                                q(elasticity.upper) - q(viscosity.upper);
                                const Q upper = q(traction.upper) + q(weight_force.upper) -
                                                q(elasticity.lower) - q(viscosity.lower);
                                CHECK(center - radius <= upper);
                                CHECK(center + radius >= lower);
                                const Q translation_coefficient = q(rigid_translation[col]);
                                const Q world_lo = translation_coefficient * (center - radius);
                                const Q world_hi = translation_coefficient * (center + radius);
                                resultant_lower[axis] += std::min(world_lo, world_hi);
                                resultant_upper[axis] += std::max(world_lo, world_hi);
                                CHECK(2 * radius < input_error);
                            }
                        }
                        for (std::size_t axis = 0; axis < acceleration.size(); ++axis) {
                            const Q expected_combined = resultant[axis] + 2 * acceleration[axis];
                            CHECK(resultant_lower[axis] <= expected_combined);
                            CHECK(resultant_upper[axis] >= expected_combined);
                        }
                        REQUIRE(combined.interval_steps > 0);
                        auto short_projection = combined_limits;
                        short_projection.projection.maximum_interval_steps =
                            combined.interval_steps - 1;
                        check_failure(combine(grid, deformed, short_projection),
                                      core::FailureCode::ResourceExceeded);
                        check_failure(combine(wrong_clock, deformed, combined_limits),
                                      core::FailureCode::StaleGeneration);
                        auto limited_curves = uniform;
                        limited_curves.flow.arithmetic.steps = combined.gravity_curve_steps - 1;
                        const c::CasePgJ1ShellForceLimits short_gravity{
                            resolution,     viscous_resolution, exact, side_accuracy, side_limits,
                            limited_curves, projection_limits};
                        check_failure(combine(grid, deformed, short_gravity),
                                      core::FailureCode::ResourceExceeded);
                        check_failure(material_volume.viscous_from_trial(
                                          typed, shell, old, viscous_resolution, exact, plan),
                                      core::FailureCode::InvalidInput);
                        check_failure(
                            material_volume.elastic_from_trial(shell, old, resolution, exact, plan),
                            core::FailureCode::InvalidInput);
                    }
                    const auto jets = take(parent.kinematics());
                    const auto source_identity = take(take(typed.source_case()).get().identity());
                    CHECK(jets.source.source == source_identity.source);
                    CHECK(jets.source.contract_revision == source_identity.contract_revision);
                    CHECK(jets.source.representation_revision ==
                          source_identity.representation_revision);
                    CHECK(jets.address.step == 0);
                    CHECK(jets.time.side == p::RequestedSide::Right);
                    CHECK(jets.time.time.sign == 0);
                    CHECK(jets.geometry.stamp == (ae::P1ActionStamp{712, 2}));
                    const auto old_geometry = take(old.contact()).get().geometry();
                    REQUIRE(old_geometry);
                    CHECK(jets.geometry.geometry ==
                          test_geometry::take(old_geometry->get().identity()));
                    REQUIRE(jets.vertices.size() == 8);
                    REQUIRE(jets.rows.size() == 2);
                    for (std::size_t n = 0; n < jets.vertices.size(); ++n) {
                        const auto& vertex = jets.vertices[n];
                        REQUIRE(vertex);
                        CHECK(vertex->point == ae::PointId{101 + n});
                        const bool is_prescribed =
                            std::ranges::find(vertices, vertex->point) != vertices.end();
                        for (std::size_t k = 0; k < 3; ++k)
                            component_contains(
                                vertex->velocity[k],
                                Q{k == (axial ? 0U : 2U) && is_prescribed ? .25 : 0.});
                    }
                    const auto right_motion = read_motion_row(jets, 0);
                    const auto left_motion = read_motion_row(jets, 1);
                    CHECK(right_motion.face == ae::PhysicalFaceId{8});
                    CHECK(left_motion.face == ae::PhysicalFaceId{17});
                    CHECK(right_motion.collocation == 1);
                    CHECK(left_motion.collocation == 0);
                    CHECK(left_motion.attachment == c::CaseAeroKinematicsAttachment::StructuralPg);
                    CHECK(right_motion.attachment == c::CaseAeroKinematicsAttachment::Prescribed);
                    CHECK_FALSE(left_motion.prescribed_acceleration);
                    const auto& acceleration = right_motion.prescribed_acceleration;
                    if (!acceleration)
                        FAIL("The second prescribed motion must provide acceleration");
                    for (std::size_t axis = 0; axis < acceleration->size(); ++axis)
                        component_contains((*acceleration)[axis], axis == 2 && initial_acceleration
                                                                      ? Q{625} / 8192
                                                                      : Q{0});
                    for (const auto* retained : {&right_motion, &left_motion})
                        for (const auto& tangent : retained->tangent_rates)
                            for (const auto& axis : tangent)
                                component_contains(axis, Q{0});
                    check_failure(evaluate_stage(parent_map, {712, 2}, request, global_caps,
                                                 coordinates, global, UINT64_C(200000000000), true),
                                  core::FailureCode::InvalidInput);
                    const auto query = take(parent.known_flow_time());
                    CHECK(query.side == p::RequestedSide::Right);
                    CHECK(query.time.sign == 0);
                    CHECK(parent.trailing_edge_count() == 2);
                    const auto geometry = take(parent.contact()).get().geometry();
                    if (!geometry)
                        FAIL("The initial trial must retain its bound geometry");
                    CHECK(test_geometry::take(geometry->get().counts()).quads == 2);
                    request.address.step = 1;
                    request.address.side = p::RequestedSide::Automatic;
                    check_failure(stage_at_start(), core::FailureCode::StaleGeneration);
                    request.address.step = 0;
                    request.address.side = p::RequestedSide::Left;
                    check_failure(stage_at_start(), core::FailureCode::InvalidInput);
                    return BareMixedWake{std::move(parent), particles, std::move(sample)};
                },
                MaterialQuadWake::BareParent));
        }
        const auto verify_mixed_trial = [&](ae::GeometryInput input,
                                            const ae::GlobalTopology& topology,
                                            const ae::GlobalContactState& initial,
                                            const ae::GlobalLimits& global_limits,
                                            ae::GeometryWorkspace& coordinates,
                                            ae::GlobalWorkspace& global) {
            const auto& initial_contact = bare ? bare->contact() : initial;
            const auto map_source = take(c::CaseMaterialSurfaceModel::prepare(
                typed, mapping, initial_contact, support, patches, limits, workspace, plan));
            const auto map =
                take(map_source.prepare_pg_map(1, patch_ready, projection, 1e-12, exact, plan));
            input.exact_time = seconds;
            const c::PgAeroChart shared_chart{topology, input,
                                              first_growth ? std::span<const ae::EdgeId>{wake_edges}
                                                           : std::span<const ae::EdgeId>{edges}};
            const c::WakeTransportLimits material_limits{clock_limits, 4, 1'000'000, 4096, format};
            std::optional<c::WakeMaterialSnapshot> parent_snapshot;
            std::optional<c::CaseMixedAeroWake> wake;
            if (bare) {
                parent_snapshot.emplace(bare->contact(), std::span<const c::WakeMaterialPoint>{});
                wake.emplace(*parent_snapshot, bare->particles, epoch, material_limits);
            }
            const c::CaseMixedAeroAssembly assembly{
                shared_chart,
                mapping,
                grid,
                current_grid,
                {stamp, 0, first_growth ? 1U : 5U, p::RequestedSide::Automatic},
                clock_limits,
                wake ? &*wake : nullptr,
                inspect_start && (second_growth || first_dynamic) ? &second_jet : nullptr};

            const c::PrescribedAeroLimits attachment_limits{clock.motion, test_geometry::limits(),
                                                            global_limits, UINT64_C(1000000000)};
            const std::array stages{c::PgPrescribedAeroStage{2, motion, motion, vertices,
                                                             nominal_rows, motion_projection,
                                                             attachment_limits.sampling()}};

            auto vertical_mode = zero_velocity;
            if (kinematic || is_bending) {
                const auto& support_chart = support.support().chart();
                const auto free = support_chart.free_columns();
                std::vector<PgCartesianExactPosition> independent(free.size());
                const auto field = [&](std::size_t index) -> Q {
                    return q(reference_coefficients[index][0]) -
                           3 * q(patch_ready.translation()[index]);
                };
                for (std::size_t i = 0; i < free.size(); ++i) {
                    const auto value = field(static_cast<std::size_t>(free[i]));
                    independent[i][2] = rat(fixture, numerator(value), denominator(value));
                }
                const auto lifted = take(support_chart.tangent(
                    {take(support_chart.identity()), independent}, exact, workspace, plan));
                REQUIRE(lifted.size() == reference_coefficients.size());
                for (std::size_t i = 0; i < lifted.size(); ++i) {
                    REQUIRE(q(lifted.values()[i][2]) == field(i));
                    vertical_mode[3 * i + 2] = field(i).convert_to<double>();
                }
                const auto& velocity_constraints = support_chart.original();
                REQUIRE_FALSE(velocity_constraints.original_rows().empty());
                for (std::size_t row = 0; row < velocity_constraints.original_rows().size();
                     ++row) {
                    Q exact_residual = 0, rounded_residual = 0;
                    const auto terms =
                        take(velocity_constraints.row(static_cast<core::Index>(row)));
                    for (const auto& term : terms) {
                        const auto index = static_cast<std::size_t>(term.column);
                        exact_residual += q(term.coefficient) * q(lifted.values()[index][2]);
                        rounded_residual += q(term.coefficient) * Q{vertical_mode[3 * index + 2]};
                    }
                    CHECK(exact_residual == 0);
                    CHECK(abs(rounded_residual) < Q{1e-9});
                }
            }
            const c::PgAeroState state{take(patch_ready.info()).identity,
                                       input.context,
                                       {format, positions, {}},
                                       {format, zero_velocity, {}},
                                       {713, 3}};
            const c::PgAeroLimits trial_limits{position_limits,
                                               position_limits,
                                               position_limits,
                                               test_geometry::limits(),
                                               global_limits,
                                               first_growth ? UINT64_C(200000000000)
                                                            : UINT64_C(32000000000),
                                               1e-8,
                                               1e-8};
            const auto evaluate = [&](const c::CaseMixedAeroAssembly& request) {
                if (request.kinematics != nullptr)
                    return evaluate_stage(map, {713, 3}, request, global_limits, coordinates,
                                          global, UINT64_C(200000000000));
                return c::evaluate_case_mixed_pg_aero_trial(typed, map, state, request, stages,
                                                            curves, trial_limits, kinematics,
                                                            coordinates, global, plan);
            };
            if (!first_growth) {
                auto wrong_time = assembly;
                wrong_time.address.step = 4;
                check_failure(evaluate(wrong_time), core::FailureCode::StaleGeneration);
                auto wrong_side = assembly;
                wrong_side.address.step = 8;
                wrong_side.address.side = p::RequestedSide::Right;
                check_failure(evaluate(wrong_side), core::FailureCode::InvalidInput);
            }
            const std::array swapped{c::CaseAeroSurfacePanels{2, left},
                                     c::CaseAeroSurfacePanels{1, right}};
            auto wrong_panels = assembly;
            wrong_panels.surfaces = swapped;
            check_failure(evaluate(wrong_panels), core::FailureCode::StaleGeneration);
            if (second_kinematics) {
                auto first = assembly;
                first.kinematics = &first_jet;
                const auto first_stage = take(evaluate(first));
                const auto first_view = take(first_stage.kinematics());
                auto second = assembly;
                second.kinematics = &second_jet;
                auto velocities = positions;
                for (auto& component_word : velocities)
                    component_word *= .125;
                const auto accelerated =
                    take(evaluate_stage(map, {734, 9}, second, global_limits, coordinates, global,
                                        UINT64_C(200000000000), false, velocities));
                const auto jets = take(accelerated.kinematics());
                CHECK(jets.geometry.geometry == first_view.geometry.geometry);
                CHECK(jets.time.side == first_view.time.side);
                CHECK(jets.address.step == 5);
                REQUIRE(jets.rows.size() == 2);
                const auto directed = read_motion_row(jets, 0);
                const auto structure = read_motion_row(jets, 1);
                const auto first_directed = read_motion_row(first_view, 0);
                CHECK(first_directed.attachment == c::CaseAeroKinematicsAttachment::Prescribed);
                CHECK_FALSE(first_directed.prescribed_acceleration);
                const auto& acceleration = directed.prescribed_acceleration;
                if (!acceleration)
                    FAIL("Known prescribed acceleration is required");
                component_contains((*acceleration)[0], Q{0});
                component_contains((*acceleration)[1], Q{0});
                component_contains((*acceleration)[2], Q{.25});
                component_contains(directed.position_rate[2], Q{.25});
                const auto collocation = take(accelerated.collocation(directed.collocation));
                const auto& corners = std::get<c::RoundedFacetTangents>(collocation.tangents);
                for (std::size_t rate = 0; rate < 2; ++rate) {
                    const auto dx = mixed_wake_word(corners.points[rate + 1][0]) -
                                    mixed_wake_word(corners.points[0][0]);
                    const auto dz = mixed_wake_word(corners.points[rate + 1][2]) -
                                    mixed_wake_word(corners.points[0][2]);
                    component_contains(directed.tangent_rates[rate][0], Q{.5} * dz);
                    component_contains(directed.tangent_rates[rate][1], Q{0});
                    component_contains(directed.tangent_rates[rate][2], -Q{.5} * dx);
                }
                const auto pg_row = take(accelerated.collocation(structure.collocation));
                const auto point = test_geometry::take(pg_row.query.definition());
                const auto& free = std::get<ae::FreePoint>(point.definition);
                const auto& coordinate = std::get<ae::FreeSingle>(free.words).words;
                for (std::size_t k = 0; k < 3; ++k)
                    component_contains(structure.position_rate[k], Q{.125} * Q{coordinate[k]});
                const auto& pg_frame = std::get<c::ExplicitCollocationTangents>(pg_row.tangents);
                for (std::size_t rate = 0; rate < 2; ++rate)
                    for (std::size_t k = 0; k < 3; ++k)
                        component_contains(structure.tangent_rates[rate][k],
                                           Q{.125} * mixed_wake_word(pg_frame[rate][k]));
                CHECK_FALSE(structure.prescribed_acceleration);
                return;
            }
            const auto stage = take(evaluate(assembly));
            check_failure(stage.startup_state(), core::FailureCode::InvalidInput);
            const auto address = stage.clock_address();
            REQUIRE(address);
            CHECK(address->step == (first_growth ? 1U : 5U));
            CHECK(address->side == p::RequestedSide::Automatic);
            REQUIRE(stage.collocation_count() == 2);
            const auto structural = take(stage.collocation(0));
            const auto prescribed_row = take(stage.collocation(1));
            CHECK(std::get<ae::SingleWord>(structural.velocity[2]).value == 0.);
            CHECK(std::get<ae::SingleWord>(prescribed_row.velocity[axial ? 0 : 2]).value == .25);
            const auto& actual = take(stage.contact()).get();
            if (wake) {
                if (!axial) {
                    REQUIRE(stage.trailing_edge_count() == 2);
                    const auto left_motion = take(stage.trailing_edge(0));
                    const auto right_motion = take(stage.trailing_edge(1));
                    constexpr std::array left_points{ae::PointId{104}, ae::PointId{105}};
                    constexpr std::array right_points{ae::PointId{108}, ae::PointId{106}};
                    CHECK(left_motion.points == left_points);
                    CHECK(right_motion.points == right_points);
                    CHECK(left_motion.transfer.bound_face == ae::PhysicalFaceId{17});
                    CHECK(right_motion.transfer.bound_face == ae::PhysicalFaceId{8});
                    CHECK(left_motion.transfer.wake_sign == 1);
                    CHECK(right_motion.transfer.wake_sign == -1);
                    check_failure(stage.trailing_edge(2), core::FailureCode::InvalidInput);
                    const auto verify_motion = [&](const c::CaseTrailingEdgeMotion& edge,
                                                   double expected_vertical) {
                        const auto geometry_owner = actual.geometry();
                        if (!geometry_owner)
                            FAIL("The directed edge must retain its contact geometry");
                        const auto& owner = geometry_owner->get();
                        for (std::size_t i = 0; i < edge.points.size(); ++i) {
                            const auto coordinate = test_geometry::take(
                                owner.point_words(edge.points[i], ae::Configuration::Current));
                            for (std::size_t axis = 0; axis < coordinate.size(); ++axis) {
                                const auto [center, radius] =
                                    mixed_wake_envelope(edge.velocities[i][axis]);
                                const Q expected{axis == 2 ? expected_vertical : 0.};
                                CHECK(abs(center - expected) <= radius);
                                CHECK(radius < Q{1} / 100000000);
                                CHECK(mixed_wake_word(coordinate[axis]) ==
                                      mixed_wake_word(edge.positions[i][axis]));
                            }
                        }
                    };
                    verify_motion(left_motion, 0.);
                    verify_motion(right_motion, .25);
                }
                const auto& transition = take(stage.wake_material()).get();
                REQUIRE(transition.size() == 4);
                CHECK(transition.retired_count() == 0);
                const auto& binding = transition.binding();
                CHECK(binding.destination.step == 1);
                CHECK(binding.destination.side == p::RequestedSide::Automatic);
                const auto actual_topology = take(actual.reference_topology());
                const auto bare_topology = take(wake->parent.contact.reference_topology());
                CHECK(binding.parent_topology.same_owner(bare_topology));
                CHECK(binding.current_topology.same_owner(actual_topology));
                CHECK_FALSE(bare_topology.same_owner(actual_topology));
                const auto newest_owner = actual.geometry();
                const auto oldest_owner = wake->parent.contact.geometry();
                if (!newest_owner || !oldest_owner)
                    FAIL("Both wake endpoints retain their actual geometry");
                const auto& newest = newest_owner->get();
                const auto& oldest = oldest_owner->get();
                CHECK(binding.parent_geometry == test_geometry::take(oldest.identity()));
                CHECK(binding.current_geometry == test_geometry::take(newest.identity()));
                REQUIRE(wake->parent.points.empty());
                CHECK(test_geometry::take(oldest.counts()).quads == 2);
                CHECK(test_geometry::take(newest.counts()).quads == 4);

                constexpr std::array expected_z{5., 5.0625, 5.375, 5.3125};
                for (std::size_t i = 0; i < wake->points.size(); ++i) {
                    const auto row = take(transition.row(i));
                    CHECK(row.current.release == wake->points[i].release);
                    CHECK(row.current.point == wake->points[i].point);
                    CHECK(row.current.wake_facet == wake->points[i].wake_facet);
                    CHECK_FALSE(row.parent);
                    const auto words = test_geometry::take(
                        newest.point_words(row.current.point, ae::Configuration::Current));
                    CHECK(std::get<ae::SingleWord>(words[0]).value == (axial ? 5.75 : 5.5));
                    if (axial) {
                        const auto origin = test_geometry::take(oldest.point_words(
                            row.current.release.point, ae::Configuration::Current));
                        CHECK(mixed_wake_word(words[2]) == mixed_wake_word(origin[2]));
                    } else
                        CHECK(std::get<ae::SingleWord>(words[2]).value == expected_z[i]);
                }

                auto incomplete = *wake;
                incomplete.points = wake->points.first(3);
                auto bad = assembly;
                bad.wake = &incomplete;
                check_failure(evaluate(bad), core::FailureCode::StaleGeneration);

                if (!bare)
                    FAIL("The first growth trial uses the bare parent fixture");
                auto crossed_points = bare->particles;
                std::swap(crossed_points[0].point, crossed_points[1].point);
                auto crossed = *wake;
                crossed.points = crossed_points;
                bad.wake = &crossed;
                check_failure(evaluate(bad), core::FailureCode::StaleGeneration);

                const c::WakeTransportClock release_clock{grid, current_grid, assembly.address};
                const auto routes = take(c::CaseMaterialSurfaceModel::prepare(
                    typed, mapping, actual, support, patches, limits, workspace, plan));
                const MixedMaterialTest parent_loads{
                    ExternalTestAttachment::Prescribed, 0., .25, {}, bare->stage()};
                const auto check_strength = [&](const MixedWakeContinuation* next) {
                    MixedWakeBirthProof strength{
                        release_clock, *wake,
                        bare->stage(), stage,
                        routes,        next,
                        advection,     initial_acceleration,
                        support,       bare->support_sample ? &*bare->support_sample : nullptr};
                    strength.pressure = pressure_check;
                    if (first_dynamic) {
                        REQUIRE(fixed);
                        strength.fixed = &*fixed;
                        strength.first_solve = [&](const c::PgMixedHistory& history,
                                                   const MixedWakeNumerics& resources,
                                                   const c::FreeWakeTrialLimits& step_caps) {
                            auto first_caps = trial_limits;
                            first_caps.contact = global_limits;
                            first_caps.maximum_steps = UINT64_C(500000000000);
                            const c::PgMixedStage air_input{
                                typed,      map,       assembly,       stages,
                                {714, 120}, history,   resources.load, resources.request,
                                step_caps,  first_caps};
                            c::PgMixedWorkspace workspaces{
                                curves,           kinematics,      coordinates,      global,
                                resources.shared, resources.local, resources.kernel, workspace};
                            verify_first_motion(
                                solve_check,
                                [&](const c::PgAeroTrial& shifted) {
                                    const auto& current_contact = take(shifted.contact()).get();
                                    return take(c::CaseMaterialSurfaceModel::prepare(
                                        typed, mapping, current_contact, support, patches, limits,
                                        workspace, plan));
                                },
                                *fixed, resources, air_input, workspaces, exact, plan);
                            verified_balance = true;
                        };
                    }
                    verify_surface_original_loads(typed, map_source, bare->contact(), patch_ready,
                                                  exact, plan, true, &parent_loads, nullptr,
                                                  &strength);
                };
                if (second_growth) {
                    const c::WakeMaterialSnapshot following_parent{actual, wake->points};
                    constexpr auto next_epoch = ae::ReleaseEpoch{9002};
                    constexpr std::array targets{ae::PointId{113}, ae::PointId{114},
                                                 ae::PointId{116}, ae::PointId{115}};
                    const auto old_material = [&](std::size_t i, ae::FacetId facet) {
                        auto record = wake->points[i];
                        record.wake_facet = facet;
                        return record;
                    };
                    const auto new_material = [&](std::size_t i, ae::FacetId facet) {
                        return c::WakeMaterialPoint{
                            {wake->points[i].release.point, next_epoch}, targets[i], facet};
                    };
                    const std::array following{
                        old_material(0, ae::FacetId{304}), new_material(0, ae::FacetId{300}),
                        old_material(1, ae::FacetId{304}), new_material(1, ae::FacetId{300}),
                        old_material(2, ae::FacetId{306}), new_material(2, ae::FacetId{302}),
                        old_material(3, ae::FacetId{306}), new_material(3, ae::FacetId{302})};
                    auto next_limits = material_limits;
                    next_limits.maximum_particles = following.size();
                    const c::CaseMixedAeroWake next_wake{following_parent, following, next_epoch,
                                                         next_limits};
                    const c::CaseFlowClockQuery next_address{stamp, 0, 2,
                                                             p::RequestedSide::Automatic};
                    const c::WakeTransportClock next_clock{grid, current_grid, next_address};
                    std::optional<MixedEndpoint> endpoint;
                    const auto build_stage = [&](MixedAdvection flow_kind, double offset,
                                                 MixedCorrection shift = {},
                                                 std::uint64_t generation = 4,
                                                 double amplitude = 0., double bend = 0.) {
                        return with_material_quad(
                            plan, 0., nullptr,
                            [&](const ae::GeometryInput& next_input,
                                const ae::GlobalTopology& next_topology,
                                const ae::GlobalContactState&, const ae::GlobalLimits& next_global,
                                ae::GeometryWorkspace& next_coordinates,
                                ae::GlobalWorkspace& next_workspace) {
                                const c::PgAeroChart next_chart{next_topology, next_input,
                                                                shared_chart.load_edges};
                                const c::CaseMixedAeroAssembly next_assembly{
                                    next_chart,   mapping,      grid,      current_grid,
                                    next_address, clock_limits, &next_wake};
                                auto next_state = state;
                                auto deformed = positions;
                                if (bend != 0.) {
                                    // Round the translated coefficient once, after exact addition.
                                    for (std::size_t i = 0; i < reference_coefficients.size();
                                         ++i) {
                                        const Q mode = q(reference_coefficients[i][0]) -
                                                       3 * q(patch_ready.translation()[i]);
                                        const Q value =
                                            q(reference_coefficients[i][2]) + Q{bend} * mode;
                                        deformed[3 * i + 2] = value.convert_to<double>();
                                    }
                                }
                                next_state.position = {format, deformed, {}};
                                auto speeds = vertical_mode;
                                for (auto& component_speed : speeds)
                                    component_speed *= amplitude;
                                next_state.velocity = {format, speeds, {}};
                                next_state.context = next_input.context;
                                next_state.stamp = {714, generation};
                                if (is_bending && generation == 80) {
                                    REQUIRE(fixed);
                                    endpoint.emplace(prepare_mixed_endpoint(
                                        typed, *fixed, next_state, exact, workspace, plan));
                                    next_state =
                                        checked_mixed_state(endpoint->owner, next_state, false);
                                }
                                auto next_caps = trial_limits;
                                next_caps.contact = next_global;
                                next_caps.maximum_steps = UINT64_C(500000000000);
                                return take(c::evaluate_case_mixed_pg_aero_trial(
                                    typed, map, next_state, next_assembly, stages, curves,
                                    next_caps, kinematics, next_coordinates, next_workspace, plan));
                            },
                            MaterialQuadWake::SecondRow, flow_kind, offset,
                            test_geometry::context(), shift, generation);
                    };
                    const auto next_stage = build_stage(advection, 0.);
                    std::optional<c::PgAeroTrial> plus, minus, corrected;
                    if (!axial) {
                        plus.emplace(build_stage(advection, mixed_step));
                        minus.emplace(build_stage(advection, -mixed_step));
                    } else if (advection == MixedAdvection::Shifted) {
                        corrected.emplace(build_stage(MixedAdvection::Axial, 0.));
                    }
                    const auto& next_contact = take(next_stage.contact()).get();
                    const auto next_routes = take(c::CaseMaterialSurfaceModel::prepare(
                        typed, mapping, next_contact, support, patches, limits, workspace, plan));
                    MixedWakeContinuation next{
                        next_clock,
                        next_wake,
                        next_stage,
                        next_routes,
                        plus ? &*plus : nullptr,
                        minus ? &*minus : nullptr,
                        corrected ? &*corrected : nullptr,
                        [&](MixedCorrection shift, std::uint64_t generation, double amplitude,
                            double bend) {
                            return build_stage(advection, 0., shift, generation, amplitude, bend);
                        },
                        [&](const c::PgAeroTrial& active_stage, double bend, double amplitude) {
                            const auto selected_geometry =
                                take(active_stage.contact()).get().geometry();
                            REQUIRE(selected_geometry);
                            auto dx = vertical_mode;
                            auto dv = vertical_mode;
                            for (auto& value : dx)
                                value *= bend;
                            for (auto& value : dv)
                                value *= amplitude;
                            c::PgAeroState delta{
                                state.patch,
                                selected_geometry->get().context(),
                                {format, dx, {}},
                                {format, dv, {}},
                                {714, selected_geometry->get().context().current.value()}};
                            const auto apply = [&](const c::PgAeroLimits& caps,
                                                   const std::stop_token& stop = {}) {
                                return active_stage.structural_direction(delta, caps, kinematics,
                                                                         plan, stop);
                            };
                            if (&active_stage == &next_stage || delta.stamp.generation == 80) {
                                auto tiny = trial_limits;
                                tiny.maximum_steps = 1;
                                check_failure(apply(tiny), core::FailureCode::ResourceExceeded);
                                const auto context_before = delta.context;
                                delta.context.current = core::GeometryGeneration{110};
                                check_failure(apply(trial_limits),
                                              core::FailureCode::StaleGeneration);
                                delta.context = context_before;
                                ++delta.stamp.generation;
                                check_failure(apply(trial_limits),
                                              core::FailureCode::StaleGeneration);
                                --delta.stamp.generation;
                                // MSVC 14.51 needs a mutable stop source.
                                // NOLINTNEXTLINE(misc-const-correctness)
                                std::stop_source stopped;
                                REQUIRE(stopped.request_stop());
                                check_failure(apply(trial_limits, stopped.get_token()),
                                              core::FailureCode::Cancelled);
                            }
                            return take(apply(trial_limits));
                        },
                        [&](const c::PgAeroTrial& shifted) {
                            const auto& owner = take(shifted.contact()).get();
                            return take(c::CaseMaterialSurfaceModel::prepare(
                                typed, mapping, owner, support, patches, limits, workspace, plan));
                        },
                        [&](const c::PgAeroTrial& current_trial, double bend, double amplitude,
                            std::span<const c::PgWakeIncrement> increments) {
                            const auto selected_geometry =
                                take(current_trial.contact()).get().geometry();
                            REQUIRE(selected_geometry);
                            auto dx = vertical_mode;
                            auto dv = vertical_mode;
                            for (auto& value : dx)
                                value *= bend;
                            for (auto& value : dv)
                                value *= amplitude;
                            const auto trial_context = selected_geometry->get().context();
                            c::PgAeroState delta{state.patch,
                                                 trial_context,
                                                 {format, dx, {}},
                                                 {format, dv, {}},
                                                 {714, trial_context.current.value()}};
                            if (is_bending && delta.stamp.generation == 80) {
                                REQUIRE(endpoint);
                                delta = checked_mixed_state(endpoint->owner, delta, true);
                            }
                            const auto action = [&](std::span<const c::PgWakeIncrement> change,
                                                    const std::stop_token& stop = {}) {
                                return current_trial.coupled_direction(delta, change, trial_limits,
                                                                       kinematics, plan, stop);
                            };
                            if (bend != 0.) {
                                check_failure(action(increments.first(1)),
                                              core::FailureCode::InvalidInput);
                                std::vector<c::PgWakeIncrement> permuted(increments.begin(),
                                                                         increments.end());
                                std::swap(permuted[0].release, permuted[1].release);
                                check_failure(action(permuted), core::FailureCode::StaleGeneration);
                                std::swap(permuted[0].release, permuted[1].release);
                                std::swap(permuted[0].point, permuted[1].point);
                                check_failure(action(permuted), core::FailureCode::StaleGeneration);
                                std::swap(permuted[0].point, permuted[1].point);
                                permuted[0].displacement[0] =
                                    ae::DoubleWord{1., std::numeric_limits<double>::infinity()};
                                check_failure(action(permuted), core::FailureCode::Nonfinite);
                                permuted[0].displacement[0] =
                                    ae::SingleWord{std::numeric_limits<double>::quiet_NaN()};
                                check_failure(action(permuted), core::FailureCode::Nonfinite);
                                core::ResourcePlan tiny_plan{0};
                                check_failure(
                                    current_trial.coupled_direction(delta, increments, trial_limits,
                                                                    kinematics, tiny_plan),
                                    core::FailureCode::ResourceExceeded);
                                // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop.
                                std::stop_source cancelled;
                                REQUIRE(cancelled.request_stop());
                                check_failure(action(increments, cancelled.get_token()),
                                              core::FailureCode::Cancelled);
                            }
                            return take(action(increments));
                        },
                        [&](const c::DiscreteKnownLoads& loads,
                            const c::CaseMaterialSurfaceModel& active_routes,
                            const MixedWakeNumerics& resources) {
                            REQUIRE(fixed);
                            REQUIRE(endpoint);
                            verify_aero_momentum(std::move(*endpoint), *fixed, loads, active_routes,
                                                 resources, workspace, plan);
                            verified_balance = true;
                        },
                        iterate,
                        coupled,
                        kinematic,
                        is_bending,
                        {}};
                    if (dynamic) {
                        next.dynamic = [&](const c::PgMixedHistory& history,
                                           const MixedWakeNumerics& resources,
                                           const c::FreeWakeTrialLimits& step_caps,
                                           const c::DiscreteNonpenetrationInput& initial_source) {
                            REQUIRE(fixed);
                            with_material_quad(
                                plan, 0., nullptr,
                                [&](const ae::GeometryInput& next_input,
                                    const ae::GlobalTopology& next_topology,
                                    const ae::GlobalContactState&,
                                    const ae::GlobalLimits& next_global,
                                    ae::GeometryWorkspace& next_coordinates,
                                    ae::GlobalWorkspace& next_workspace) {
                                    const c::PgAeroChart next_chart{next_topology, next_input,
                                                                    shared_chart.load_edges};
                                    const c::CaseMixedAeroAssembly next_assembly{
                                        next_chart,   mapping,      grid,      current_grid,
                                        next_address, clock_limits, &next_wake};
                                    auto next_caps = trial_limits;
                                    next_caps.contact = next_global;
                                    next_caps.maximum_steps = UINT64_C(500000000000);
                                    const c::PgMixedStage air_input{
                                        typed,      map,      next_assembly,  stages,
                                        {714, 120}, history,  resources.load, resources.request,
                                        step_caps,  next_caps};
                                    c::PgMixedWorkspace workspaces{
                                        curves,           kinematics,       next_coordinates,
                                        next_workspace,   resources.shared, resources.local,
                                        resources.kernel, workspace};
                                    verify_dynamic_motion(*fixed, next, resources, air_input,
                                                          workspaces, initial_source, exact,
                                                          solve_check, plan);
                                    verified_balance = true;
                                },
                                MaterialQuadWake::SecondRow, MixedAdvection::Gust, 0.,
                                test_geometry::context(), {}, 120);
                        };
                    }
                    check_strength(&next);
                } else {
                    check_strength(nullptr);
                }

                // A returned trial owns its correspondence and is not
                // invalidated by changing the caller's input array.
                bare->particles.front().point = crossed_points.front().point;
                CHECK(take(transition.row(0)).current.point == ae::PointId{109});
                return;
            }
            check_failure(stage.wake_material(), core::FailureCode::InvalidInput);
            const auto actual_model = take(c::CaseMaterialSurfaceModel::prepare(
                typed, mapping, actual, support, patches, limits, workspace, plan));
            const auto other_case = checked_case_wire(wire.wire(), io::SourceId{20});
            const std::array foreign{&map_source};
            const MixedMaterialTest proof{
                ExternalTestAttachment::Prescribed, 5. / 16., .25, foreign, &stage, &other_case};
            verify_surface_original_loads(typed, actual_model, actual, patch_ready, exact, plan,
                                          true, &proof);
        };
        with_material_quad(plan, 0., nullptr, verify_mixed_trial,
                           first_growth ? MaterialQuadWake::FirstRow : MaterialQuadWake::None,
                           advection);
        if (is_bending)
            REQUIRE(verified_balance);
        return;
    }
    auto candidate = c::CaseMaterialSurfaceModel::prepare(typed, mapping, contact, support, patches,
                                                          limits, workspace, plan);
    if (displaced) {
        for (const auto& by_surface : mapping) {
            const auto selected = take(c::CaseMaterialChart::prepare(typed, by_surface.surface,
                                                                     material, workspace, plan));
            const auto geometry = take(selected.identity()).geometry_id;
            const auto thin =
                take(c::CaseReferenceSurface::prepare(typed, geometry, material.chart, plan));
            REQUIRE(c::CaseMaterialOriginalLayout::prepare(
                selected, thin, contact, by_surface.physical_panels, material.chart, plan));
        }
        check_failure(candidate, core::FailureCode::GeometryInvalid);
        return;
    }
    const auto prepared = take(std::move(candidate));
    CHECK(prepared.surface_count() == 2);
    if (external) {
        const auto source_geometry = contact.geometry();
        REQUIRE(source_geometry);
        const auto identity = source_geometry->get().context();
        const auto topology = take(contact.reference_topology());
        const auto foreign_contact = material_quad_contact(plan, translation);
        REQUIRE_FALSE(topology.same_owner(take(foreign_contact.reference_topology())));
        const auto foreign_geometry = foreign_contact.geometry();
        REQUIRE(foreign_geometry);
        const auto digest = test_geometry::take(source_geometry->get().identity());
        CHECK(digest == test_geometry::take(foreign_geometry->get().identity()));
        const auto foreign = take(c::CaseMaterialSurfaceModel::prepare(
            typed, mapping, foreign_contact, support, patches, limits, workspace, plan));
        const auto retained = contact.retain_reference_topology();
        REQUIRE(retained);
        const auto other_stage = material_quad_contact(plan, translation + .125, &*retained);
        CHECK(topology.same_owner(take(other_stage.reference_topology())));
        const auto stage_geometry = other_stage.geometry();
        REQUIRE(stage_geometry);
        CHECK(stage_geometry->get().context() == identity);
        CHECK(digest != test_geometry::take(stage_geometry->get().identity()));
        const auto stale = take(c::CaseMaterialSurfaceModel::prepare(
            typed, mapping, other_stage, support, patches, limits, workspace, plan));
        const std::array foreign_models{&stale, &foreign};
        const MixedMaterialTest mixed{*external, translation, velocity, foreign_models};
        verify_surface_original_loads(typed, prepared, contact, patch_ready, exact, plan, true,
                                      &mixed);
        if (*external == ExternalTestAttachment::Prescribed) {
            const std::array previous_models{&prepared};
            const MixedMaterialTest moved{*external, translation + .125, velocity, previous_models};
            verify_surface_original_loads(typed, stale, other_stage, patch_ready, exact, plan, true,
                                          &moved);
        }
        const auto shared = material_quad_contact(plan);
        check_failure(c::CaseMaterialSurfaceModel::prepare(typed, mapping, shared, support, patches,
                                                           limits, workspace, plan),
                      core::FailureCode::Unsupported);
        return;
    }
    const auto original_left = take(prepared.corner(ae::FacetId{200}, 2));
    const auto original_right = take(prepared.corner(ae::FacetId{202}, 0));
    CHECK(original_left.surface.surface_id == 1);
    CHECK(original_right.surface.surface_id == 2);
    CHECK(original_left.original.canonical == ae::PointId{102});
    CHECK(original_right.original.canonical == original_left.original.canonical);
    CHECK(original_left.original.site.span_knot == 1);
    CHECK(original_right.original.site.span_knot == 0);
    if (known_flow) {
        auto alternate = test_geometry::context();
        alternate.current = core::GeometryGeneration{103};
        const auto foreign_contact = material_quad_contact(plan, {}, nullptr, alternate);
        const auto stale = take(c::CaseMaterialSurfaceModel::prepare(
            typed, mapping, foreign_contact, support, patches, limits, workspace, plan));
        verify_surface_original_loads(typed, prepared, contact, patch_ready, exact, plan, true,
                                      nullptr, &stale);
    } else {
        verify_surface_original_loads(typed, prepared, contact, patch_ready, exact, plan, false);
    }
    check_failure(c::CaseMaterialSurfaceModel::prepare(typed, std::span{mapping}.first(1), contact,
                                                       support, patches, limits, workspace, plan),
                  core::FailureCode::InvalidInput);
    const std::array duplicate{c::CaseAeroSurfacePanels{2, right},
                               c::CaseAeroSurfacePanels{1, right}};
    check_failure(c::CaseMaterialSurfaceModel::prepare(typed, duplicate, contact, support, patches,
                                                       limits, workspace, plan),
                  core::FailureCode::InvalidInput);
    const std::array missing{c::CaseAeroSurfacePanels{2, {}}, c::CaseAeroSurfacePanels{1, left}};
    check_failure(c::CaseMaterialSurfaceModel::prepare(typed, missing, contact, support, patches,
                                                       limits, workspace, plan),
                  core::FailureCode::GeometryInvalid);
    auto without_alias_checks = limits;
    without_alias_checks.maximum_alias_checks = 0;
    check_failure(c::CaseMaterialSurfaceModel::prepare(typed, mapping, contact, support, patches,
                                                       without_alias_checks, workspace, plan),
                  core::FailureCode::ResourceExceeded);
    CHECK(take(prepared.corner(ae::FacetId{202}, 0)).original.canonical == ae::PointId{102});
}
} // namespace

TEST_CASE("Case material assembly qualifies every surface and its shared original vertices",
          "[verification][negative][AE-02][SH-D05][SH-D06][UW-D03][UW-D04][UW-D06][J1-D01][J1-D02]["
          "V-MULTI]") {
    check_material_assembly(false);
}

TEST_CASE("A bare mixed Case retains directed motion and assembles its initial aerodynamic rows",
          "[mixed-startup][ST-09][V-J1][V-LOAD][verification][negative][UW-D01][UW-D03][UW-D04][J1-"
          "D03][V-AERO]") {
    check_material_assembly(false, false, false, false, MixedSolveCheck::Skip, true);
}

TEST_CASE("A mixed Case converges its wake and circulation in a gust",
          "[verification][negative][UW-D03][UW-D04][J1-D02][V-MULTI][N4-05][mixed-gust-newton]") {
    check_material_assembly(true);
}

TEST_CASE("Joint circulation and position actions correct a mixed wake in a gust",
          "[verification][negative][UW-D03][UW-D04][J1-D02][V-MULTI][N4-05][mixed-jvp-newton]") {
    check_material_assembly(true, true);
}

TEST_CASE("A constrained PG velocity correction drives circulation and both free-wake cohorts",
          "[verification][negative][J1-D01][J1-D02][UW-D03][UW-D04][N4-05][mixed-kinematic]") {
    check_material_assembly(true, true, true);
}

TEST_CASE("A mixed wake correction includes a constrained PG displacement at fixed endpoint speed",
          "[verification][negative][J1-D01][J1-D02][UW-D03][UW-D04][N4-05][mixed-displacement]") {
    check_material_assembly(true, true, false, true);
}

TEST_CASE("Transient mixed Case rejects foreign histories and invalid solve limits",
          "[mixed-step-inputs][negative][verification][J1-D01][N4-05]") {
    check_material_assembly(true, true, false, true, MixedSolveCheck::Inputs);
}

TEST_CASE("Transient mixed Case solves every free coordinate with wake transport",
          "[.mixed-dynamic][verification][J1-D01][J1-D02][UW-D03][UW-D04][N4-05]") {
    check_material_assembly(true, true, false, true, MixedSolveCheck::Full);
}

TEST_CASE("A free wake starts with a simultaneously solved mixed shell",
          "[.mixed-first][verification][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::First, true);
}

TEST_CASE(
    "A mixed shell reaches the terminal third release from startup",
    "[.mixed-three-steps][verification][negative][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::Three, true);
}

TEST_CASE(
    "A two-row wake retires, advances and releases distinct material in one mixed step",
    "[.mixed-sliding-retirement][verification][negative][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04]["
    "UW-D08][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::Slide, true);
}

TEST_CASE(
    "A mixed shell replaces a closed wake twice at consecutive releases",
    "[.mixed-repeated-retirement][verification][negative][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04]["
    "UW-D08][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::Repeat, true);
}

TEST_CASE("A closed one-row trial keeps its original retired samples in a mixed Case",
          "[.mixed-one-retirement][verification][negative][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04]["
          "UW-D08][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::Window, true);
}

TEST_CASE(
    "A mixed shell consumes the converged first release at the second step",
    "[.mixed-two-steps][verification][negative][J1-D01][J1-D02][J1-D03][UW-D03][UW-D04][N4-05]") {
    check_material_assembly(false, false, false, true, MixedSolveCheck::Two, true);
}
