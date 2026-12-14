#include "coupling/case_beam_reference.hpp"
#include "io/case_schema_test_adapter.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <compare>
#include <cstdint>
#include <fstream>
#include <iterator>

namespace {
using namespace uvlas;
namespace c = coupling::detail;
namespace a = test::schema_adapter;
using R = structure::ExactRational;
using structure::detail::BeamSectionSymmetry;
constexpr auto budget = std::uint64_t{1} << 42U;
const structure::ExactLimits exact_limits{10000,
                                          10000,
                                          10000,
                                          64,
                                          64,
                                          16384,
                                          32768,
                                          structure::ExactEstimateAdmission{budget},
                                          structure::ExactTimingMode::Disabled};
const structure::PgReferenceLimits limits{exact_limits, 1'000'000, 100, {}};

template <class T>
T take(core::Result<T> value) {
    REQUIRE(value.has_value());
    return std::move(*value);
}

R q(std::string_view numerator, std::string_view denominator = "1") {
    core::ResourcePlan memory{budget};
    return take(R::from_integer_pair(numerator, denominator, exact_limits, memory));
}

a::JsonToken beam_case_input(a::JsonToken beam, std::string_view length_unit, bool transient,
                             a::JsonToken analysis_loads, bool second_beam,
                             a::JsonToken supports = a::array(),
                             const a::JsonToken* block_scales = nullptr) {
    auto root = a::root("structural_static");
    root.field("units").set("length", a::string(length_unit));
    auto& model = root.field("model");
    model.field("beams").elements.push_back(std::move(beam));
    bool has_orientation_constraint = false;
    for (auto& support : supports.elements) {
        for (const auto& component : support.field("components").elements)
            has_orientation_constraint |= std::stoul(component.wire()) >= 3;
        model.field("supports").elements.push_back(std::move(support));
    }
    if (second_beam) {
        auto another = a::fragment("Beam");
        another.set("id", a::string("2"));
        model.field("beams").elements.push_back(std::move(another));
    }
    root.field("analysis").set("loads", std::move(analysis_loads));
    auto& scales = root.field("numerics").field("scales");
    if (has_orientation_constraint) {
        for (auto& scale : scales.elements)
            if (scale.field("kind").text() == "physical_layout_policy")
                scale.field("constraint")
                    .set("orientation", a::parse(R"({"kind":"values","values":[1,1,1]})"));
    }
    for (auto key : {"beam_translation", "beam_rotation", "moment_balance"})
        scales.elements.push_back(a::scale(key));
    if (transient) {
        root.set("initial",
                 a::parse(R"({"kind":"equilibrium","branch":"1","perturbation":{"kind":"none"}})"));
        auto& analysis = root.field("analysis");
        analysis.set("kind", a::string("transient"));
        analysis.erase("speed");
        analysis.set("physics", a::string("structural"));
        analysis.set(
            "intervals",
            a::parse(R"([{"start":0.0625,"end":0.1875,"step":0.0625,"restart":"initial"}])"));
        scales.elements.push_back(a::scale("structural_velocity"));
        scales.elements.push_back(a::scale("structural_angular_velocity"));
    }
    if (block_scales != nullptr) {
        root.field("units").set("angle", a::string("deg"));
        auto other = a::array();
        for (auto& scale : scales.elements) {
            const auto kind = scale.field("kind").text();
            if (kind == "physical_layout_policy") {
                auto& policy = scale.field("constraint");
                for (auto group : {"position", "orientation"})
                    policy.field(group).set("values", block_scales->field(group));
                for (auto key : {"reaction_force", "reaction_moment", "multiplier_work_scale"})
                    policy.set(key, block_scales->field(key));
            } else if (kind == "uniform_components") {
                const auto field = scale.field("field").text();
                if (block_scales->contains(field))
                    scale.set("values", block_scales->field(field));
                if (second_beam && field == "beam_rotation") {
                    scale.set("targets", a::parse(R"([{"kind":"beam","id":"1"}])"));
                    auto alternative = scale;
                    alternative.set("targets", a::parse(R"([{"kind":"beam","id":"2"}])"));
                    alternative.set("values", a::parse("[211,223,227]"));
                    other.elements.push_back(std::move(alternative));
                }
            }
        }
        for (auto& scale : other.elements)
            scales.elements.push_back(std::move(scale));
    }
    return root;
}

core::Result<io::SchemaCase> beam_schema(const a::JsonToken& root, core::ResourcePlan& plan,
                                         io::SchemaDiagnostic& schema_diagnostic) {
    const auto wire = root.wire();
    const io::InputLimits syntax{
        1000000, 256,     100000,  100000,
        1000000, 1000000, 1000000, {io::ParserAllocationMode::EstimateAdmission, budget}};
    std::optional<io::InputDiagnostic> diagnostic;
    const auto document =
        take(io::read_input_document(std::as_bytes(std::span{wire.data(), wire.size()}),
                                     io::SourceId{73}, syntax, plan, diagnostic));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SchemaQuota::Count)> quotas{};
    quotas.fill(budget);
    return io::validate_case_schema(document, io::SchemaLimits{quotas}, plan, &schema_diagnostic);
}

io::SiCase checked_case_root(const a::JsonToken& root) {
    core::ResourcePlan plan{budget};
    io::SchemaDiagnostic schema_diagnostic;
    auto checked = beam_schema(root, plan, schema_diagnostic);
    if (!checked)
        FAIL("Beam fixture at " << schema_diagnostic.path().value_or(""));
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> si_quotas{};
    si_quotas.fill(budget);
    const io::SiLimits si_limits{si_quotas, exact_limits};
    const auto catalog = take(io::make_si_catalog(*checked, si_limits, plan, nullptr));
    std::vector<io::SiRequirementRow> requirements;
    for (std::uint64_t i = 0; i < take(catalog.size()); ++i) {
        const auto quantity = take(catalog.entry(i));
        requirements.push_back({quantity.key,
                                {io::SiDecimalInput{"1"}, quantity.recipe.dimensions},
                                io::SiDecimalInput{"1e-22"},
                                io::SiDecimalInput{"1e-22"}});
    }
    const auto projection =
        take(io::make_si_request(catalog, requirements, si_limits, plan, nullptr));
    return take(io::convert_case_to_si(*checked, catalog, projection, si_limits, plan, nullptr));
}

io::SiCase checked_case(a::JsonToken beam, std::string_view length_unit = "m",
                        bool transient = false, a::JsonToken analysis_loads = a::array(),
                        bool second_beam = false, a::JsonToken supports = a::array(),
                        const a::JsonToken* block_scales = nullptr) {
    return checked_case_root(beam_case_input(std::move(beam), length_unit, transient,
                                             std::move(analysis_loads), second_beam,
                                             std::move(supports), block_scales));
}

a::JsonToken fixture() {
    std::ifstream input(UVLAS_BEAM_SECTION_FIXTURE);
    REQUIRE(input.good());
    return a::parse(std::string{std::istreambuf_iterator<char>{input}, {}});
}

a::JsonToken coupled_matrix() {
    const auto r = fixture();
    REQUIRE(r.field("reference_sha256").text() ==
            "bc74e3e92fd299d38ade1c4d20f0d9eb6ba3f67f9983b7e70d5f0c642736f796");
    const auto& frozen = r.field("data").field("section_request");
    auto beam = a::fragment("Beam");
    auto& section = beam.field("section");
    section.set("stiffness", frozen.field("K"));
    section.set("line_density", frozen.field("mass_per_length"));
    section.set("center", frozen.field("centroid"));
    section.set("inertia", frozen.field("centroid_inertia_per_length"));
    section.set("source", frozen.field("source_id"));
    beam.set("initial_strain", frozen.field("initial_generalized_strain"));
    return beam;
}

c::CaseBeamReference prepared(a::JsonToken input, std::string_view length_unit = "m") {
    auto model = checked_case(std::move(input), length_unit);
    core::ResourcePlan plan{budget};
    return take(c::prepare_case_beam_reference_input(
        model, 1, BeamSectionSymmetry::ArcScaledFrobenius, limits, plan));
}

void fails(a::JsonToken input, core::FailureCode failure) {
    auto model = checked_case(std::move(input));
    core::ResourcePlan plan{budget};
    const auto result = c::prepare_case_beam_reference_input(
        model, 1, BeamSectionSymmetry::ArcScaledFrobenius, limits, plan);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == failure);
}
} // namespace

TEST_CASE("Case beam reference owns the frozen coupled section and eccentric mass",
          "[BM-D02][BM-D03][BM-D09][FD-04][V-BEAM][verification]") {
    auto beam = coupled_matrix();
    beam.field("nodes").elements[0].set("rotation",
                                        a::parse("[[1,0,0],[0,0.28,-0.96],[0,0.96,0.28]]"));
    const auto owner = prepared(std::move(beam));
    const auto& out = take(owner.view()).get();
    REQUIRE(out.section_kind == c::CaseBeamSectionKind::Matrix);
    CHECK(out.beam == 1);
    CHECK(out.section_symmetry_policy == BeamSectionSymmetry::ArcScaledFrobenius);
    CHECK(out.material_length_metres == q("1"));
    CHECK(out.endpoints[0].rotation[5] == q("-24", "25"));
    CHECK(out.endpoints[1].origin_metres[0] == q("1"));
    CHECK(out.initial_strain[3] == q("3", "1000"));
    CHECK(out.section.stiffness[4].rational == q("-4200000000000001", "10000000000000"));
    CHECK(out.section.stiffness[4].rational == out.section.stiffness[24].rational);
    CHECK(out.section.stiffness[29].rational == q("29400000000000011", "2000000000000000"));
    CHECK(out.section.stiffness_correction_squared.sign() > 0);
    CHECK(out.section.line_density.rational == q("46000000000000006", "1000000000000000000"));
    CHECK(out.section.spatial_inertia[4].rational ==
          q("-966000000000000126", "1000000000000000000000"));
    CHECK(out.section.spatial_inertia[24].rational == out.section.spatial_inertia[4].rational);
    const auto text = out.declared_section_source.values();
    CHECK(std::string_view(text.data(), text.size()) == "synthetic-rectangle-free-SV");
}

TEST_CASE("Case beam circle and rectangle keep the section measure and shear data",
          "[BM-D02][BM-D07][FD-04][V-BEAM][verification]") {
    auto beam = a::fragment("Beam");
    SECTION("Exact circular pi coefficients") {
        beam.set("section", a::parse(R"({"kind":"circle","radius":2,"young":12,"poisson":0.25,
            "density":7,"effective_shear":[3,4],"warping":"free"})"));
        const auto owner = prepared(beam);
        const auto& out = take(owner.view()).get();
        CHECK(out.section_kind == c::CaseBeamSectionKind::Circle);
        CHECK(out.section.stiffness[0].rational == q("48"));
        CHECK(out.section.stiffness[0].times_pi);
        CHECK(out.section.stiffness[7].rational == q("72", "5"));
        CHECK_FALSE(out.section.stiffness[7].times_pi);
        CHECK(out.section.stiffness[21].rational == q("192", "5"));
        CHECK(out.section.stiffness[21].times_pi);
        CHECK(out.section.line_density.rational == q("28"));
        CHECK(out.section.line_density.times_pi);
        CHECK(out.section.centroid_inertia[0].rational == q("56"));
        CHECK(out.section.centroid_inertia[0].times_pi);
        CHECK(out.section.spatial_inertia[21].rational == q("56"));
    }
    SECTION("Millimetre input arrives in the same SI circle coefficients") {
        beam.set("section", a::parse(R"({"kind":"circle","radius":2000,"young":0.012,"poisson":0.25,
            "density":0.000000007,"effective_shear":[3000000,4000000],"warping":"free"})"));
        beam.set("coordinate", a::parse(R"({"kind":"arclength","length":2000})"));
        beam.field("nodes").elements[1].set("origin", a::parse("[2000,0,0]"));
        const auto owner = prepared(beam, "mm");
        const auto& out = take(owner.view()).get();
        CHECK(out.material_length_metres == q("2"));
        CHECK(out.endpoints[1].origin_metres[0] == q("2"));
        CHECK(out.section.stiffness[0].rational == q("48"));
        CHECK(out.section.stiffness[7].rational == q("72", "5"));
        CHECK(out.section.line_density.rational == q("28"));
        CHECK(out.section.centroid_inertia[0].rational == q("56"));
    }
    SECTION("Rectangular scaled material coordinate") {
        beam.set("section", a::parse(R"({"kind":"rectangle","sides":[2,3],"young":12,"poisson":0.25,
            "density":7,"effective_shear":[3,4],"torsion":5,"warping":"free"})"));
        beam.set("coordinate", a::parse(R"({"kind":"scaled","length":2,"arc_scale":1.5})"));
        beam.set("initial_strain", a::parse("[1,2,3,4,5,6]"));
        beam.set("residual_energy", a::parse("3"));
        beam.field("viscosity").elements[0].elements[0] = a::parse("9");
        const auto owner = prepared(beam);
        const auto& out = take(owner.view()).get();
        CHECK(out.section_kind == c::CaseBeamSectionKind::Rectangle);
        CHECK(out.material_length_metres == q("2"));
        CHECK(out.arc_scale == q("3", "2"));
        CHECK(out.section.stiffness[0].rational == q("48"));
        CHECK(out.section.stiffness[7].rational == q("48", "5"));
        CHECK(out.section.stiffness[21].rational == q("16"));
        CHECK(out.section.stiffness[28].rational == q("36"));
        CHECK(out.section.stiffness[35].rational == q("16"));
        CHECK(out.section.line_density.rational == q("63"));
        CHECK(out.section.centroid_inertia[0].rational == q("273", "4"));
        CHECK(out.section.envelope[1] == q("3", "2"));
        CHECK(out.initial_strain[5] == q("9"));
        CHECK(out.residual_energy_per_metre == q("9", "2"));
        CHECK(out.viscosity[0] == q("6"));
    }
}

TEST_CASE("Case beam physical preparation refuses invalid frames, sections and work",
          "[BM-D02][BM-D09][FD-04][V-BEAM][negative]") {
    auto beam = a::fragment("Beam");
    SECTION("Reflected frame") {
        beam.field("nodes").elements[1].set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,-1]]"));
        fails(beam, core::FailureCode::GeometryInvalid);
    }
    SECTION("Rotation matrix is not silently orthogonalized") {
        beam.field("nodes").elements[1].set("rotation",
                                            a::parse("[[1,0,0],[0,1,0],[0,0,1.000000001]]"));
        fails(beam, core::FailureCode::GeometryInvalid);
    }
    SECTION("Centroid principal inertia triangle") {
        beam.field("section").set("inertia", a::parse("[[3,0,0],[0,1,0],[0,0,1]]"));
        fails(beam, core::FailureCode::InvalidInput);
    }
    SECTION("Large stiffness asymmetry") {
        beam.field("section").field("stiffness").elements[0].elements[1] = a::parse("0.01");
        fails(beam, core::FailureCode::InvalidInput);
    }
    SECTION("Positive but unresolved stiffness") {
        auto& K = beam.field("section").field("stiffness");
        K.elements[0].elements[1] = a::parse("0.9999999999995");
        K.elements[1].elements[0] = a::parse("0.9999999999995");
        fails(beam, core::FailureCode::PrecisionUnresolved);
    }
    SECTION("Indefinite viscosity with a zero pivot") {
        auto& visc = beam.field("viscosity");
        visc.elements[0].elements[1] = a::parse("1");
        visc.elements[1].elements[0] = a::parse("1");
        fails(beam, core::FailureCode::InvalidInput);
    }
    SECTION("Insufficient work and cancellation preserve input") {
        const auto original = checked_case(beam);
        core::ResourcePlan plan{budget};
        const auto out = take(c::prepare_case_beam_reference_input(
            original, 1, BeamSectionSymmetry::ArcScaledFrobenius, limits, plan));
        auto short_limit = limits;
        short_limit.maximum_scalar_operations = take(out.view()).get().work.scalar_operations - 1;
        const auto shortened = c::prepare_case_beam_reference_input(
            original, 1, BeamSectionSymmetry::ArcScaledFrobenius, short_limit, plan);
        REQUIRE_FALSE(shortened);
        CHECK(shortened.error().code == core::FailureCode::ResourceExceeded);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stop;
        stop.request_stop();
        short_limit = limits;
        short_limit.cancellation = stop.get_token();
        const auto cancelled = c::prepare_case_beam_reference_input(
            original, 1, BeamSectionSymmetry::ArcScaledFrobenius, short_limit, plan);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == core::FailureCode::Cancelled);
        const auto replay = take(c::prepare_case_beam_reference_input(
            original, 1, BeamSectionSymmetry::ArcScaledFrobenius, limits, plan));
        CHECK(take(replay.view()).get().initial_strain[2].sign() == 0);
    }
}

namespace {
using structure::detail::BeamLogInterval;
using structure::detail::BeamLogPrecision;

a::JsonToken log_fixture() {
    std::ifstream input(UVLAS_BEAM_LOG_FIXTURE);
    REQUIRE(input.good());
    return a::parse(std::string{std::istreambuf_iterator<char>{input}, {}});
}

enum class LogCase : std::uint8_t { Inside, Outside, Pi, Conjugate, WorldChange };

a::JsonToken near_cut_beam(LogCase control) {
    auto beam = a::fragment("Beam");
    beam.set("coordinate", a::parse(R"({"kind":"scaled","length":2,"arc_scale":1.5})"));
    beam.field("section").set("envelope", a::parse("[0.0001,0.0001]"));
    auto& nodes = beam.field("nodes").elements;
    auto rotation = a::parse("[[1,0,0],[0,1,0],[0,0,1]]");
    auto& matrix = rotation.elements;
    if (control == LogCase::Pi) {
        rotation = a::parse("[[1,0,0],[0,-1,0],[0,0,-1]]");
    } else {
        const auto fixture = log_fixture();
        const auto& exact_rotation =
            fixture.field(control == LogCase::Outside ? "outside" : "inside").field("rotation");
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) {
                const auto row = control == LogCase::Conjugate ? j : i;
                const auto column = control == LogCase::Conjugate ? i : j;
                matrix[i].elements[j] =
                    a::parse(exact_rotation.elements[row].elements[column].text());
            }
    }
    if (control == LogCase::WorldChange) {
        nodes[0].set("rotation", a::parse("[[1,0,0],[0,0,-1],[0,1,0]]"));
        nodes[0].set("origin", a::parse("[10,-13,24]"));
        const auto fixture = log_fixture();
        const auto& exact_rotation = fixture.field("inside").field("rotation");
        for (std::size_t j = 0; j < 3; ++j) {
            const auto last = exact_rotation.elements[2].elements[j].text();
            const auto negated =
                last.front() == '-' ? std::string(last.substr(1)) : "-" + std::string(last);
            matrix[2].elements[j] = matrix[1].elements[j];
            matrix[1].elements[j] = a::parse(negated);
        }
        nodes[1].set("origin", a::parse("[11.75,-12.875,24.4]"));
    } else {
        nodes[1].set("origin", a::parse("[1.75,0.4,-0.125]"));
    }
    nodes[1].set("rotation", std::move(rotation));
    return beam;
}

R exact_decimal(std::string_view digits) {
    core::ResourcePlan plan{budget};
    return take(R::from_decimal(digits, exact_limits, plan));
}

void contains(const BeamLogInterval& interval, std::string_view low, std::string_view high) {
    core::ResourcePlan plan{budget};
    CHECK(std::is_lteq(take(interval.lower.compare(exact_decimal(low), exact_limits, plan))));
    CHECK(std::is_gteq(take(interval.upper.compare(exact_decimal(high), exact_limits, plan))));
}

void exact_interval(const BeamLogInterval& interval, const R& target) {
    CHECK(interval.lower == target);
    CHECK(interval.upper == target);
}
} // namespace

TEST_CASE("Case beam matrix symmetry correction requires explicit candidate policy",
          "[BM-D02][V-BEAM][verification]") {
    core::ResourcePlan plan{budget};
    const auto skewed = checked_case(coupled_matrix());
    const auto denied =
        c::prepare_case_beam_reference_input(skewed, 1, BeamSectionSymmetry::Exact, limits, plan);
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == core::FailureCode::PrecisionUnresolved);
    const auto exact = checked_case(a::fragment("Beam"));
    const auto owner = take(
        c::prepare_case_beam_reference_input(exact, 1, BeamSectionSymmetry::Exact, limits, plan));
    const auto& result = take(owner.view()).get();
    CHECK(result.section_symmetry_policy == BeamSectionSymmetry::Exact);
    CHECK(result.section.stiffness_correction_squared.sign() == 0);
}

TEST_CASE("Owned Case beam reference encloses the near-cut screw and physical tube",
          "[BM-D01][BM-D09][V-BEAM][verification]") {
    const auto width = exact_decimal("1e-39");
    const BeamLogPrecision precision{width, width};
    core::ResourcePlan plan{budget};
    const auto owner = prepared(near_cut_beam(LogCase::Inside));
    const auto result = take(c::qualify_case_beam_reference_log(owner, precision, limits, plan));
    // Independently enclose the twist via axial/perpendicular translation and Machin sums.
    const auto fixture = log_fixture();
    const auto& inside = fixture.field("inside");
    auto oracle_check = [](const BeamLogInterval& actual, const a::JsonToken& reference) {
        contains(actual, reference.elements[0].text(), reference.elements[1].text());
    };
    for (std::size_t i = 0; i < 3; ++i) {
        oracle_check(result.rotation_radians[i], inside.field("spin").elements[i]);
        oracle_check(result.translation_metres[i], inside.field("translation").elements[i]);
    }
    oracle_check(result.tube_margin, inside.field("margin"));
    CHECK(result.tube_margin.lower.sign() > 0);
    CAPTURE(result.work.scalar_operations, result.work.allocated_owned_payload_bytes);

    const auto moved_owner = prepared(near_cut_beam(LogCase::WorldChange));
    const auto moved =
        take(c::qualify_case_beam_reference_log(moved_owner, precision, limits, plan));
    for (std::size_t i = 0; i < 3; ++i) {
        CHECK(moved.rotation_radians[i].lower == result.rotation_radians[i].lower);
        CHECK(moved.rotation_radians[i].upper == result.rotation_radians[i].upper);
        CHECK(moved.translation_metres[i].lower == result.translation_metres[i].lower);
        CHECK(moved.translation_metres[i].upper == result.translation_metres[i].upper);
    }
    CHECK(moved.tube_margin.lower == result.tube_margin.lower);
    CHECK(moved.tube_margin.upper == result.tube_margin.upper);

    auto short_limit = limits;
    short_limit.maximum_scalar_operations = result.work.scalar_operations - 1;
    const auto short_work = c::qualify_case_beam_reference_log(owner, precision, short_limit, plan);
    REQUIRE_FALSE(short_work);
    CHECK(short_work.error().code == core::FailureCode::ResourceExceeded);

    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    stop.request_stop();
    short_limit = limits;
    short_limit.cancellation = stop.get_token();
    const auto cancelled = c::qualify_case_beam_reference_log(owner, precision, short_limit, plan);
    REQUIRE_FALSE(cancelled);
    CHECK(cancelled.error().code == core::FailureCode::Cancelled);

    const auto extra_width = exact_decimal("1e-45");
    const BeamLogPrecision impossible{extra_width, extra_width};
    const auto too_narrow = c::qualify_case_beam_reference_log(owner, impossible, limits, plan);
    REQUIRE_FALSE(too_narrow);
    CHECK(too_narrow.error().code == core::FailureCode::PrecisionUnresolved);
    const auto replay = take(c::qualify_case_beam_reference_log(owner, precision, limits, plan));
    CHECK(replay.tube_margin.lower == result.tube_margin.lower);
}

TEST_CASE("Case beam Log separates zero rotation, cut rejection and tube failures",
          "[BM-D01][BM-D09][V-BEAM][negative]") {
    const auto width = exact_decimal("1e-39");
    const BeamLogPrecision precision{width, width};
    core::ResourcePlan plan{budget};
    auto fails_log = [&](a::JsonToken frame, core::FailureCode expected) {
        const auto owner = prepared(std::move(frame));
        const auto observed = c::qualify_case_beam_reference_log(owner, precision, limits, plan);
        REQUIRE_FALSE(observed);
        CHECK(observed.error().code == expected);
    };
    SECTION("Zero angle and unit regularity") {
        const auto owner = prepared(a::fragment("Beam"));
        const auto zero = take(c::qualify_case_beam_reference_log(owner, precision, limits, plan));
        for (const auto& component : zero.rotation_radians)
            exact_interval(component, q("0"));
        exact_interval(zero.translation_metres[0], q("1"));
        exact_interval(zero.tube_margin, q("1"));
    }
    SECTION("Precut negative axial component uses the canonical positive real quaternion") {
        const auto owner = prepared(near_cut_beam(LogCase::Conjugate));
        const auto result =
            take(c::qualify_case_beam_reference_log(owner, precision, limits, plan));
        const auto fixture = log_fixture();
        const auto& spin = fixture.field("inside").field("spin");
        for (std::size_t i = 0; i < 3; ++i)
            contains(result.rotation_radians[i],
                     "-" + std::string(spin.elements[i].elements[1].text()),
                     "-" + std::string(spin.elements[i].elements[0].text()));
    }
    SECTION("Cut exceeded by less than 1e-13 rad") {
        fails_log(near_cut_beam(LogCase::Outside), core::FailureCode::ChartSingular);
    }
    SECTION("Exact pi") {
        fails_log(near_cut_beam(LogCase::Pi), core::FailureCode::ChartSingular);
    }
    SECTION("Reversed centreline") {
        auto reversed = a::fragment("Beam");
        reversed.field("nodes").elements[1].set("origin", a::parse("[-1,0,0]"));
        fails_log(std::move(reversed), core::FailureCode::GeometryInvalid);
    }
    SECTION("Matrix section envelope proves no actual inversion") {
        auto wide = near_cut_beam(LogCase::Inside);
        wide.field("section").set("envelope", a::parse("[2,2]"));
        fails_log(std::move(wide), core::FailureCode::PrecisionUnresolved);
    }
    SECTION("A known rectangle has an inverted material corner") {
        auto wide = near_cut_beam(LogCase::Inside);
        wide.set("section", a::parse(R"({"kind":"rectangle","sides":[4,4],"young":12,"poisson":0.25,
            "density":7,"effective_shear":[3,4],"torsion":5,"warping":"free"})"));
        fails_log(std::move(wide), core::FailureCode::GeometryInvalid);
    }
}
