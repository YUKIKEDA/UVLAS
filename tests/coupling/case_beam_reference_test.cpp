#include "aero/certified_trigonometry_private.hpp"
#include "aero/p1_shared_kernel.hpp"
#include "app/validate_case.hpp"
#include "beam_curved_reference.hpp"
#include "beam_fixed_free_test_support.hpp"
#include "beam_frame_reference.hpp"
#include "beam_preload_reference.hpp"
#include "beam_section_poisson.hpp"
#include "beam_spin_reference.hpp"
#include "beam_tip_linear.hpp"
#include "beam_weld_spectrum_reference.hpp"
#include "coupling/case_beam_bdf2.hpp"
#include "coupling/case_beam_first_newton.hpp"
#include "coupling/case_beam_inertia_newton.hpp"
#include "coupling/case_beam_j1_rows.hpp"
#include "coupling/case_beam_mass_action.hpp"
#include "coupling/case_beam_modal.hpp"
#include "coupling/case_beam_uniform_translation.hpp"
#include "coupling/case_beam_weld.hpp"
#include "coupling/case_beam_weld_interval.hpp"
#include "coupling/case_nastran_reference_inputs.hpp"
#include "coupling/case_pg_interval_private.hpp"
#include "coupling/enclosed_linear_private.hpp"
#include "coupling/pg_beam_rest_shell.hpp"
#include "io/case_schema_test_adapter.hpp"
#include "pg_beam_modal_data.hpp"

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <compare>
#include <cstdint>
#include <fstream>
#include <iterator>
#include <memory>
#include <sstream>
#include <stdexcept>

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

void configure_beam_wall_budget(a::JsonToken& input) {
    if constexpr (UVLAS_BEAM_WALL_SECONDS > 0)
        input.field("resources")
            .set("maximum_wall_seconds", a::parse(std::to_string(UVLAS_BEAM_WALL_SECONDS)));
}

class BeamAlgebraicConsumer final : public numerics::linear::ConsumerEvaluator<double> {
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

io::SiCase convert_beam_case(const io::SchemaCase& checked, core::ResourcePlan& plan) {
    std::array<std::uint64_t, static_cast<std::size_t>(io::SiQuota::Count)> si_quotas{};
    si_quotas.fill(budget);
    const io::SiLimits si_limits{si_quotas, exact_limits};
    const auto catalog = take(io::make_si_catalog(checked, si_limits, plan, nullptr));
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
    return take(io::convert_case_to_si(checked, catalog, projection, si_limits, plan, nullptr));
}

io::SiCase checked_case_root(const a::JsonToken& root) {
    core::ResourcePlan plan{budget};
    io::SchemaDiagnostic schema_diagnostic;
    auto checked = beam_schema(root, plan, schema_diagnostic);
    if (!checked)
        FAIL("Beam fixture at " << schema_diagnostic.path().value_or(""));
    return convert_beam_case(*checked, plan);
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

namespace {
namespace pchip = aero::detail::pchip;

core::QualificationPacket approve_fixture_trial(const core::TrialState& trial) {
    const auto target = trial.target();
    auto assess = [&](std::size_t i) {
        const auto& r = trial.model().requirements()[i];
        return take(core::ErrorCertificate::assess(
            {r.observation, r.scope, target.numerical_generation, r.representation}, r.budget, 0));
    };
    return take(core::qualify(
        trial, take(core::EvaluationReport::create(trial.model(), target,
                                                   {assess(0), assess(1), assess(2), assess(3)}))));
}

c::CaseBeamPhysicalInterval interval_pair(const a::JsonToken& token) {
    const auto& lo = token.elements[0].elements;
    const auto& hi = token.elements[1].elements;
    return {q(lo[0].text(), lo[1].text()), q(hi[0].text(), hi[1].text())};
}

c::CaseBeamProjectedWorldVelocity
unpack_fixture_velocity(std::span<const std::byte> payload,
                        const c::CaseBeamReferenceData& reference,
                        const c::CaseBeamBdf2Generations& generations, c::CaseFlowClockQuery at,
                        const core::EvaluationTarget& state) {
    const std::string_view json(reinterpret_cast<const char*>(payload.data()), payload.size());
    const auto data = a::parse(json);
    c::CaseBeamProjectedWorldVelocity out{reference.case_source,
                                          reference.beam,
                                          reference.section_symmetry_policy,
                                          generations,
                                          state.model,
                                          state.model_generation,
                                          state.numerical_generation,
                                          state.payload,
                                          at,
                                          {}};
    for (std::size_t node = 0; node < out.ends.size(); ++node)
        for (std::size_t i = 0; i < 3; ++i) {
            const auto& values = data.elements[node].elements;
            out.ends[node].translation_metres_per_second[i] = interval_pair(values[i]);
            out.ends[node].spatial_rotation_radians_per_second[i] = interval_pair(values[i + 3]);
        }
    return out;
}
} // namespace

TEST_CASE("Beam and Analysis declarations share one Case LoadId namespace",
          "[FD-07][SI-D04][negative]") {
    auto beam = a::fragment("Beam");
    const auto load = a::parse(R"({"kind":"gravity","id":"12",
                                   "acceleration":{"kind":"constant","value":[0,0,-1]}})");
    beam.field("loads").elements.push_back(load);
    auto analysis = a::array();
    analysis.elements.push_back(load);
    core::ResourcePlan plan{budget};
    io::SchemaDiagnostic diagnostic;
    const auto result = beam_schema(
        beam_case_input(std::move(beam), "m", true, std::move(analysis), false), plan, diagnostic);
    REQUIRE_FALSE(result);
    CHECK(result.error().code == core::FailureCode::InvalidInput);
    const auto reason =
        diagnostic.detail().transform([](const auto& detail) { return detail.reason; });
    CHECK(reason == io::SchemaReason::DuplicateIdentifier);
}

TEST_CASE("Beam initial support qualifies the retained state on the right clock side",
          "[BM-D06][CN-D03][J1-D03][FD-09][N4-05][V-BEAM][verification][negative]") {
    namespace m = uvlas::aero::detail::p1;
    auto beam = a::fragment("Beam");
    beam.field("coordinate").set("length", a::parse("2"));
    beam.field("nodes").elements[1].set("origin", a::parse("[2,0,0]"));
    beam.field("section").set("envelope", a::parse("[0.02,0.03]"));
    const auto supports = a::parse(R"([
      {"kind":"constraint","id":"2",
       "target":{"target":{"kind":"beam","id":"1"},"coordinates":[0,0,0],"side":"interior"},
       "components":[3,0,4,2,1,5],
       "motion":{"origin":{"origin":[3,-2,3],"rotation":[[0,-1,0],[1,0,0],[0,0,1]]},
                 "translation":{"kind":"constant","value":[1,1,0]},
                 "rotation_vector":{"kind":"constant","value":[0,0,0]},"events":[]}},
      {"kind":"constraint","id":"3",
       "target":{"target":{"kind":"beam","id":"1"},"coordinates":[2,0,0],"side":"interior"},
       "components":[0],
       "motion":{"origin":{"origin":[2,0,9],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},
                 "translation":{"kind":"constant","value":[0,0,0]},
                 "rotation_vector":{"kind":"constant","value":[0,0,0]},"events":[]}}
    ])");
    const auto scale_declarations = a::parse(R"({
      "position":[59,61,67],"orientation":[71,73,79],
      "structural_velocity":[3,5,7],"structural_angular_velocity":[1,2,4],
      "reaction_force":[83,89,97],"reaction_moment":[101,103,107],"multiplier_work_scale":109
    })");
    const auto si =
        checked_case(std::move(beam), "m", true, a::array(), false, supports, &scale_declarations);
    core::ResourcePlan plan{budget};
    const auto owner =
        take(c::prepare_case_beam_reference_input(si, 1, BeamSectionSymmetry::Exact, limits, plan));
    const auto& reference = take(owner.view()).get();
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits,
         {{256, 100000, budget, 10000}, numerics::linear::EstimateAdmission{budget}},
         100},
        1,
        2};
    const auto clock = take(c::prepare_case_reference_clock(si, stamp, clock_limits, 100000, plan));
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    const c::CaseBeamBdf2Generations projection_generations{generations.reference,
                                                            generations.precision};
    const core::AcceptancePlan conditions = {
        {{core::ObservationId{1}, core::ScopeId{1}, 1, core::Precision::Binary64},
         {core::ObservationId{2}, core::ScopeId{2}, 1, core::Precision::Binary64},
         {core::ObservationId{3}, core::ScopeId{3}, 1, core::Precision::Binary64},
         {core::ObservationId{4}, core::ScopeId{4}, 1, core::Precision::Binary64}}};
    const auto model = take(core::Model::create(reference.case_source.source.digest.bytes,
                                                core::ModelGeneration{1}, conditions, plan));
    const c::CaseBeamMassLimits work{768, 30'000'000, {}};
    const c::CaseBeamCaseTranslationRateScales case_rates{
        {m::integer(8), m::integer(11), m::integer(13)}};
    const c::CaseBeamInitialStateAccuracy accuracy{m::scale(m::integer(1), -9),
                                                   m::scale(m::integer(1), -6), case_rates};

    const auto held = a::parse(R"([
      [[["0","1"],["0","1"]],[["0","1"],["0","1"]],[["0","1"],["0","1"]],[["0","1"],["0","1"]],[["0","1"],["0","1"]],[["0","1"],["0","1"]]],
      [[["0","1"],["0","1"]],[["1","2"],["1","2"]],[["-1","4"],["-1","4"]],[["1","8"],["1","8"]],[["1","4"],["1","4"]],[["1","2"],["1","2"]]],
      [{"origin":[2,-1,3],"rotation":[[0,-1,0],[1,0,0],[0,0,1]]},
       {"origin":[2,1,3],"rotation":[[0,-1,0],[1,0,0],[0,0,1]]}]
    ])");
    struct Candidate {
        core::TrialState trial;
        c::CaseBeamCurrentPlacement placement;
        c::CaseBeamProjectedWorldVelocity velocity;
    };
    const auto candidate = [&](const a::JsonToken& input, const c::CaseFlowClockQuery& at) {
        const auto payload = input.wire();
        auto trial = take(core::TrialState::initial(
            model, core::TrialId{8}, core::NumericalGeneration{1},
            std::as_bytes(std::span{payload.data(), payload.size()}), plan));
        const auto target = trial.target();
        const auto raw = a::parse(std::string_view(
            reinterpret_cast<const char*>(trial.payload().data()), trial.payload().size()));
        c::CaseBeamCurrentPlacement placement{target,
                                              reference.case_source,
                                              reference.beam,
                                              reference.section_symmetry_policy,
                                              generations,
                                              {},
                                              {}};
        const auto& endpoints = raw.elements[2].elements;
        for (std::size_t n = 0; n < endpoints.size(); ++n)
            for (std::size_t i = 0; i < 3; ++i) {
                placement.ends[n].origin_metres[i] =
                    exact_decimal(endpoints[n].field("origin").elements[i].wire());
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto& scalar = endpoints[n].field("rotation").elements[i].elements[j];
                    placement.ends[n].rotation[3 * i + j] =
                        scalar.kind == a::JsonToken::Kind::Array
                            ? q(scalar.elements.at(0).text(), scalar.elements.at(1).text())
                            : exact_decimal(scalar.wire());
                    placement.chart_anchors[n][3 * i + j] = q(i == j ? "1" : "0");
                }
            }
        auto velocity =
            unpack_fixture_velocity(trial.payload(), reference, projection_generations, at, target);
        return Candidate{std::move(trial), std::move(placement), std::move(velocity)};
    };
    const c::CaseFlowClockQuery right{stamp, 0, 0, pchip::RequestedSide::Right};
    const auto qualify = [&](const Candidate& node,
                             const c::CaseBeamInitialStateAccuracy& allowed) {
        return c::qualify_case_beam_initial_state(si, owner, node.placement, generations, clock,
                                                  node.trial, node.velocity, allowed, clock_limits,
                                                  limits, work, plan);
    };
    const auto rejects = [](const auto& result, core::FailureCode code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
    };
    const auto encloses = [](const c::BeamMassInterval& actual, const c::BeamMassInterval& known) {
        CHECK(m::compare(actual.lower, known.lower) <= 0);
        CHECK(m::compare(actual.upper, known.upper) >= 0);
    };

    const auto valid = candidate(held, right);
    const auto accepted = take(qualify(valid, accuracy));
    CHECK(accepted.constraints.target == valid.trial.target());
    CHECK(accepted.constraints.time.address.side == pchip::RequestedSide::Right);
    CHECK(accepted.constraints.time.seconds == q("1", "16"));
    REQUIRE(accepted.constraints.rows.size() == 7);
    const auto tiny = m::scale(m::integer(1), -80);
    CHECK(m::compare(accepted.residual.maximum_position_fraction.upper, tiny.upper) < 0);
    CHECK(m::compare(accepted.residual.maximum_velocity_fraction.upper, tiny.upper) < 0);
    CHECK(valid.placement.ends[0].origin_metres[0] == q("2"));
    CHECK(valid.velocity.ends[1].translation_metres_per_second[1].lower == q("1", "2"));
    const auto wire = held.wire();
    CHECK(std::ranges::equal(valid.trial.payload(),
                             std::as_bytes(std::span{wire.data(), wire.size()})));

    // A coincident physical frame has exactly zero rotation residual but
    // the gradient in the original identity chart is J_r(pi/2 e_z).
    m::Work angular_work{0, 10000, {}};
    const auto two_over_pi = m::divide(m::integer(2), m::pi_constant(angular_work), angular_work);
    const auto zero = m::integer(0);
    const std::array gradient{two_over_pi,  two_over_pi, zero, m::negate(two_over_pi, angular_work),
                              two_over_pi,  zero,        zero, zero,
                              m::integer(1)};
    for (const auto& row : accepted.constraints.rows.values()) {
        if (row.component < 3)
            continue;
        CHECK(m::exact_zero(row.position));
        for (std::size_t col = 0; col < row.chart_gradient.size(); ++col) {
            const auto expected =
                col >= 3 && col < 6
                    ? gradient[3 * (static_cast<std::size_t>(row.component) - 3) + col - 3]
                    : zero;
            const auto error =
                m::absolute(m::subtract(row.chart_gradient[col], expected, angular_work));
            CHECK(m::compare(error.upper, tiny.lower) < 0);
        }
    }
    // Rz(pi/2 + 2 atan(10^-50)). The 144-bit grid cannot resolve the
    // angle away from zero. Rational input matrices still differ exactly.
    auto tilted = held;
    auto& matrix = tilted.elements[2].elements[0].field("rotation").elements;
    const auto fraction = [](const std::string& numerator) {
        auto number = a::array();
        number.elements = {a::string(numerator), a::string("1" + std::string(99, '0') + "1")};
        return number;
    };
    matrix[0].elements[0] = fraction("-2" + std::string(50, '0'));
    matrix[1].elements[1] = matrix[0].elements[0];
    matrix[1].elements[0] = fraction(std::string(100, '9'));
    matrix[0].elements[1] = fraction("-" + std::string(100, '9'));
    const auto unresolved = take(qualify(candidate(tilted, right), accuracy));
    const auto& spin = unresolved.constraints.rows.values()[5];
    REQUIRE(spin.component == 5);
    encloses(spin.position, zero);
    CHECK_FALSE(m::exact_zero(spin.position));

    // The first supported endpoint has R*=Rz(+pi/2) and anchor I. Its
    // y-world angular velocity is the x-reference angle rate at R=R*.
    auto near = held;
    near.elements[2].elements[0].field("origin").elements[0] =
        a::parse("2.000000000116415321826934814453125");
    near.elements[0].elements[0] = a::parse(R"([["1","68719476736"],["1","68719476736"]])");
    near.elements[0].elements[4] = a::parse(R"([["1","68719476736"],["1","68719476736"]])");
    const auto near_candidate = candidate(near, right);
    const auto close = take(qualify(near_candidate, accuracy));
    m::Work reference_work{0, 100, {}};
    encloses(close.residual.maximum_position_fraction,
             m::divide(m::scale(m::integer(1), -33), m::integer(59), reference_work));
    // The translational residual is the fixed support's world X velocity.
    // The Case scale is 3 m/s, although the support's target axes are rotated.
    const auto expected_velocity_fraction =
        m::divide(m::scale(m::integer(1), -36), m::integer(3), reference_work);
    encloses(close.residual.maximum_velocity_fraction, expected_velocity_fraction);
    encloses(close.constraints.rows.values()[0].velocity, m::scale(m::integer(1), -36));
    const c::CaseBeamInitialStateAccuracy all_explicit{
        accuracy.position_fraction, accuracy.velocity_fraction,
        c::CaseBeamExplicitSupportRateScales{{m::integer(2), m::integer(3), m::integer(5),
                                              m::integer(8), m::integer(11), m::integer(13)}}};
    const auto checked_explicit = take(qualify(near_candidate, all_explicit));
    encloses(checked_explicit.residual.maximum_velocity_fraction, m::scale(m::integer(1), -37));
    auto tighter = accuracy;
    tighter.velocity_fraction = m::scale(m::integer(1), -40);
    rejects(qualify(near_candidate, tighter), core::FailureCode::LinearUnconverged);

    const auto original_support = [&](const Candidate& node) {
        return take(c::evaluate_case_beam_fixed_supports(si, owner, node.placement, generations,
                                                         clock, node.trial, node.velocity,
                                                         clock_limits, limits, work, plan));
    };
    auto displaced = held;
    displaced.elements[2].elements[0].field("origin").elements[0] =
        a::parse("2.000000000931322574615478515625");
    const auto wrong_position = candidate(displaced, right);
    const auto dislocated = original_support(wrong_position);
    encloses(dislocated.rows.values()[1].position, m::scale(m::integer(1), -30));
    encloses(dislocated.rows.values()[1].velocity, m::integer(0));
    rejects(qualify(wrong_position, accuracy), core::FailureCode::LinearUnconverged);
    auto rotated = held;
    rotated.elements[2].elements[0].set("rotation", a::parse("[[0,0,1],[1,0,0],[0,1,0]]"));
    rejects(qualify(candidate(rotated, right), accuracy), core::FailureCode::LinearUnconverged);
    auto spinning = held;
    spinning.elements[0].elements[4] = a::parse(R"([["1","8589934592"],["1","8589934592"]])");
    const auto wrong_velocity = candidate(spinning, right);
    const auto spinning_rows = original_support(wrong_velocity);
    encloses(spinning_rows.rows.values()[0].position, m::integer(0));
    encloses(spinning_rows.rows.values()[0].velocity, m::scale(m::integer(1), -33));
    rejects(qualify(wrong_velocity, accuracy), core::FailureCode::LinearUnconverged);
    spinning.elements[0].elements[4] = a::parse(R"([["0","1"],["1","8589934592"]])");
    rejects(qualify(candidate(spinning, right), accuracy), core::FailureCode::PrecisionUnresolved);
    rejects(qualify(candidate(held, {stamp, 0, 0, pchip::RequestedSide::Left}), accuracy),
            core::FailureCode::InvalidInput);
    rejects(qualify(candidate(held, {stamp, 0, 1, pchip::RequestedSide::Right}), accuracy),
            core::FailureCode::InvalidInput);
    auto stale_clock = right;
    stale_clock.stamp.generation = pchip::PchipInputGeneration{10};
    rejects(qualify(candidate(held, stale_clock), accuracy), core::FailureCode::StaleGeneration);
    auto stale = candidate(held, right);
    stale.velocity.state_payload = wrong_velocity.trial.target().payload;
    rejects(qualify(stale, accuracy), core::FailureCode::StaleGeneration);
    const c::CaseBeamInitialStateAccuracy missing_rotation_rates{
        accuracy.position_fraction, accuracy.velocity_fraction,
        c::CaseBeamCaseTranslationRateScales{}};
    rejects(qualify(valid, missing_rotation_rates), core::FailureCode::InvalidInput);
    auto sliding = held;
    sliding.elements[0].elements[0] = a::parse(R"([["1","17179869184"],["1","17179869184"]])");
    const auto wrong_translation_rate = candidate(sliding, right);
    const auto sliding_rows = original_support(wrong_translation_rate);
    encloses(sliding_rows.rows.values()[1].velocity, m::scale(m::integer(1), -34));
    rejects(qualify(wrong_translation_rate, accuracy), core::FailureCode::LinearUnconverged);

    const auto width = exact_decimal("1e-39");
    const structure::detail::BeamLogPrecision precision{width, width};
    const auto constitutive = take(c::CaseBeamConstitutiveReference::prepare(
        owner, projection_generations, precision, limits, work, plan));
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    auto dense_work = work;
    dense_work.maximum_scalar_work = 100'000'000;
    const std::array rhs_scales{m::integer(43), m::integer(47), m::integer(53), m::integer(59),
                                m::integer(61), m::integer(67), m::integer(71)};
    const c::CaseBeamInitialDenseScales dense{{m::integer(3), m::integer(5), m::integer(7),
                                               m::integer(11), m::integer(13), m::integer(17),
                                               m::integer(19), m::integer(23), m::integer(29),
                                               m::integer(31), m::integer(37), m::integer(41)},
                                              rhs_scales};
    const auto initialize = [&](const Candidate& node) {
        return c::CaseBeamInertiaNewton::evaluate_initial(
            si, owner, constitutive, node.placement, generations, clock, node.trial, node.velocity,
            {}, clock_limits, precision, limits, dense_work, workspace, plan, &dense, &accuracy);
    };
    rejects(initialize(wrong_translation_rate), core::FailureCode::LinearUnconverged);
    auto initial = take(initialize(near_candidate));
    const auto block =
        take(c::qualify_case_beam_initial_block(si, std::move(initial), limits, work, plan));
    CHECK(block.original.constraints.target == near_candidate.trial.target());
    if (const auto& state = block.original.qualified_state; state.has_value()) {
        encloses(state->maximum_position_fraction,
                 m::divide(m::scale(m::integer(1), -33), m::integer(59), reference_work));
        encloses(state->maximum_velocity_fraction, expected_velocity_fraction);
    } else {
        FAIL("Expected a qualification of the state used for the initial block");
    }
    REQUIRE(block.normalized.size() == 7);
    CHECK(block.independent.values()[1] == 1);
    encloses(block.scales.physical_velocity[0], m::integer(3));
    encloses(block.normalized.values()[1].velocity,
             m::divide(m::scale(m::integer(1), -36), m::integer(59), reference_work));

    const auto projected = take(c::project_case_beam_j1_rows(block, work, plan));
    c::J1InitialRows pending{};
    pending.layout = {12, 1, 0};
    const auto bind = [&](const core::EvaluationTarget& target, const c::CaseFlowClockQuery& time) {
        return projected.bind(pending, reference.case_source, target, time);
    };
    auto other_target = near_candidate.trial.target();
    other_target.numerical_generation = core::NumericalGeneration{725};
    rejects(bind(other_target, right), core::FailureCode::StaleGeneration);
    auto left = right;
    left.side = pchip::RequestedSide::Left;
    rejects(bind(near_candidate.trial.target(), left), core::FailureCode::StaleGeneration);
    const auto ready = take(bind(near_candidate.trial.target(), right));
    CHECK(ready.layout.acceleration == 12);
    CHECK(ready.layout.circulation == 1);
    CHECK(ready.layout.constraint == 7);
    CHECK(ready.mass.size() == 144);
    CHECK(ready.constraint.size() == 84);
    CHECK(ready.force.size() == 12);
    CHECK(ready.acceleration_rhs.size() == 7);
    rejects(projected.bind(ready, reference.case_source, near_candidate.trial.target(), right),
            core::FailureCode::InvalidInput);
    const auto scales = projected.scales();
    encloses(scales.acceleration[11], m::integer(41));
    encloses(scales.constraint_acceleration[6], m::integer(71));
    encloses(scales.original_constraint[6], m::integer(59));
    encloses(scales.multiplier_work, m::integer(109));
}

TEST_CASE(
    "Physical beam BDF2 uses the committed Case history and its exact clock",
    "[BM-D05][BM-D06][CN-D03][CN-D04][SI-D04][J1-D01][J1-D03][J1-D08][FD-09][V-BEAM][verification]["
    "negative]") {
    std::ifstream input(UVLAS_BEAM_BDF2_WORLD_FIXTURE);
    REQUIRE(input.good());
    const auto fixture = a::parse(std::string{std::istreambuf_iterator<char>{input}, {}});
    REQUIRE(fixture.field("schema").text() == "uvlas.beam-world-bdf2/1");
    const auto& velocity = fixture.field("velocity").elements;
    const auto& acceleration = fixture.field("acceleration").elements;
    std::ifstream constitutive_input(UVLAS_BEAM_CURRENT_STRUCTURE_FIXTURE);
    REQUIRE(constitutive_input.good());
    const auto structural_oracle =
        a::parse(std::string{std::istreambuf_iterator<char>{constitutive_input}, {}});
    REQUIRE(structural_oracle.field("schema").text() == "uvlas.beam-current-structure/1");
    const auto& calibration = structural_oracle.field("calibration");
    auto beam = a::fragment("Beam");
    beam.set("coordinate", a::parse(R"({"kind":"scaled","length":2,"arc_scale":1.5})"));
    beam.field("section").set("envelope", a::parse("[0.0001,0.0001]"));
    beam.field("section").set("stiffness", calibration.field("stiffness"));
    beam.set("viscosity", calibration.field("viscosity"));
    beam.set("initial_strain", calibration.field("initial_strain"));
    beam.set("residual_energy", calibration.field("residual_energy"));
    std::ifstream load_input(UVLAS_BEAM_CURRENT_LOADS_FIXTURE);
    REQUIRE(load_input.good());
    const auto loads_oracle = a::parse(std::string{std::istreambuf_iterator<char>{load_input}, {}});
    REQUIRE(loads_oracle.field("schema").text() == "uvlas.beam-current-loads/1");
    enum class Loads : std::uint8_t { None, Beam, Analysis, Mixed };
    bool eccentric = false;
    auto load_scope = Loads::None;
    SECTION("Centred section") {
        SECTION("Unloaded") {}
        SECTION("With prescribed loads") {
            load_scope = Loads::Beam;
        }
    }
    SECTION("Thin section with eccentric anisotropic inertia") {
        eccentric = true;
        beam.field("section").set("line_density", a::parse("1.25"));
        beam.field("section").set("center", a::parse("[0,0.000030517578125,-0.0000152587890625]"));
        beam.field("section").set("inertia", a::parse("[[0.0000000004656612873077392578125,0,0],"
                                                      "[0,0.00000000069849193096160888671875,0],"
                                                      "[0,0,0.000000000931322574615478515625]]"));
        SECTION("Unloaded") {}
        SECTION("With prescribed loads") {
            load_scope = Loads::Beam;
        }
        SECTION("With Analysis loads only and a force owned by another beam") {
            load_scope = Loads::Analysis;
        }
        SECTION("With independent declarations in both scopes") {
            load_scope = Loads::Mixed;
        }
    }
    const auto& prescribed_loads = loads_oracle.field("loads");
    auto analysis = a::array();
    const bool loaded = load_scope != Loads::None;
    const bool has_analysis_loads = load_scope == Loads::Analysis || load_scope == Loads::Mixed;
    if (load_scope == Loads::Beam) {
        beam.set("loads", prescribed_loads);
    } else if (has_analysis_loads) {
        analysis = prescribed_loads;
        if (load_scope == Loads::Mixed) {
            // The oracle gravity [1,-2,-4] is split across two different IDs.
            // Move one point force and one couple to the member as declared.
            beam.field("loads").elements.push_back(analysis.elements[0]);
            beam.field("loads").elements.push_back(analysis.elements[3]);
            analysis.elements.erase(analysis.elements.begin() + 3);
            analysis.elements.erase(analysis.elements.begin());
            auto member_gravity = analysis.elements.back();
            member_gravity.set("id", a::string("6"));
            member_gravity.field("acceleration").set("value", a::parse("[3,1,-1]"));
            beam.field("loads").elements.push_back(std::move(member_gravity));
            analysis.elements.back().field("acceleration").set("value", a::parse("[-2,-3,-3]"));
        }
        auto foreign = prescribed_loads.elements[1];
        foreign.set("id", a::string("7"));
        foreign.field("target").field("target").set("id", a::string("2"));
        analysis.elements.push_back(std::move(foreign));
    }
    auto supports = a::array();
    auto fixed_support = a::parse("{}");
    auto block_oracle = a::parse("{}");
    if (load_scope == Loads::Mixed) {
        std::ifstream support_input(UVLAS_BEAM_FIXED_SUPPORT_FIXTURE);
        REQUIRE(support_input.good());
        fixed_support = a::parse(std::string{std::istreambuf_iterator<char>{support_input}, {}});
        REQUIRE(fixed_support.field("schema").text() == "uvlas.beam-fixed-support/1");
        supports.elements.push_back(fixed_support.field("declaration"));
        std::ifstream block_input(UVLAS_BEAM_INITIAL_BLOCK_FIXTURE);
        REQUIRE(block_input.good());
        block_oracle = a::parse(std::string{std::istreambuf_iterator<char>{block_input}, {}});
        REQUIRE(block_oracle.field("schema").text() == "uvlas.beam-initial-block/1");
    }
    const auto si = checked_case(
        std::move(beam), "m", true, std::move(analysis), has_analysis_loads, std::move(supports),
        load_scope == Loads::Mixed ? &block_oracle.field("declarations") : nullptr);
    core::ResourcePlan plan{budget};
    const auto owner =
        take(c::prepare_case_beam_reference_input(si, 1, BeamSectionSymmetry::Exact, limits, plan));
    const auto& reference = take(owner.view()).get();

    const pchip::PchipInputStamp clock_stamp{pchip::PchipIssuerId{83},
                                             pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits,
         {{256, 100000, budget, 10000}, numerics::linear::EstimateAdmission{budget}},
         100},
        1,
        2};
    const auto clock =
        take(c::prepare_case_reference_clock(si, clock_stamp, clock_limits, 100000, plan));
    const c::CaseBeamBdf2Generations generations{core::GeometryGeneration{81},
                                                 core::PrecisionGeneration{2}};

    const core::AcceptancePlan conditions = {
        {{core::ObservationId{1}, core::ScopeId{1}, 1, core::Precision::Binary64},
         {core::ObservationId{2}, core::ScopeId{2}, 1, core::Precision::Binary64},
         {core::ObservationId{3}, core::ScopeId{3}, 1, core::Precision::Binary64},
         {core::ObservationId{4}, core::ScopeId{4}, 1, core::Precision::Binary64}}};
    const auto model = take(core::Model::create(reference.case_source.source.digest.bytes,
                                                core::ModelGeneration{1}, conditions, plan));
    const auto oldest_data = velocity[0].wire();
    const auto middle_data = velocity[1].wire();
    auto payload = velocity[2];
    const auto placement_data = near_cut_beam(LogCase::Inside);
    payload.elements.push_back(placement_data.field("nodes"));
    const auto current_data = payload.wire();
    const auto bytes = [](const std::string& text) {
        return std::as_bytes(std::span{text.data(), text.size()});
    };
    const auto initial_state = [&](const std::string& text) {
        auto trial = take(core::TrialState::initial(
            model, core::TrialId{8}, core::NumericalGeneration{1}, bytes(text), plan));
        const auto target = trial.target();
        auto qualified = approve_fixture_trial(trial);
        auto state = take(core::commit_initial(trial, qualified, core::AcceptedStateId{11}));
        return std::pair{std::move(state), target};
    };
    const auto [oldest, oldest_target] = initial_state(oldest_data);
    auto middle_trial = take(core::TrialState::begin(
        oldest, core::TrialId{9}, core::NumericalGeneration{2}, bytes(middle_data), plan));
    const auto middle_target = middle_trial.target();
    auto proof = approve_fixture_trial(middle_trial);
    const auto middle = take(core::commit(oldest, middle_trial, proof));
    auto trial = take(core::TrialState::begin(
        middle, core::TrialId{10}, core::NumericalGeneration{3}, bytes(current_data), plan));
    const core::ParentIdentity first_key{oldest.id(), oldest.numerical_generation(),
                                         oldest_target.payload};
    const core::ParentIdentity second_key{middle.id(), middle.numerical_generation(),
                                          middle_target.payload};
    const auto trial_key = trial.target();
    CHECK_FALSE(oldest_target.parent);
    REQUIRE(middle_target.parent == first_key);
    const auto before =
        unpack_fixture_velocity(oldest.payload(), reference, generations,
                                {clock_stamp, 0, 0, pchip::RequestedSide::Right}, oldest_target);
    const auto previous = unpack_fixture_velocity(
        middle.payload(), reference, generations,
        {clock_stamp, 0, 1, pchip::RequestedSide::Automatic}, middle_target);
    auto current =
        unpack_fixture_velocity(trial.payload(), reference, generations,
                                {clock_stamp, 0, 2, pchip::RequestedSide::Left}, trial_key);
    const std::array history{
        c::CaseBeamAcceptedWorldVelocity{second_key, middle_target.parent, previous},
        c::CaseBeamAcceptedWorldVelocity{first_key, oldest_target.parent, before}};
    const auto evaluate = [&](std::span<const c::CaseBeamAcceptedWorldVelocity> past,
                              const structure::PgReferenceLimits& work) {
        return c::evaluate_case_beam_bdf2(owner, clock, trial, current, past, generations,
                                          clock_limits, work, plan);
    };
    const auto good = take(evaluate(history, limits));
    CHECK(good.target == trial_key);
    CAPTURE(good.work.scalar_operations, good.work.allocated_owned_payload_bytes);
    const auto span_cap = exact_decimal("1e-48");
    auto check = [&](const auto& obtained, const a::JsonToken& known) {
        const auto ref = interval_pair(known);
        CHECK(std::is_lteq(take(obtained.lower.compare(ref.lower, exact_limits, plan))));
        CHECK(std::is_gteq(take(obtained.upper.compare(ref.upper, exact_limits, plan))));
        const auto width = take(obtained.upper.subtract(obtained.lower, exact_limits, plan));
        CHECK(std::is_lt(take(width.compare(span_cap, exact_limits, plan))));
    };
    for (std::size_t node = 0; node < good.ends.size(); ++node)
        for (std::size_t i = 0; i < 3; ++i) {
            check(good.ends[node].translation_metres_per_second_squared[i],
                  acceleration[node].elements[i]);
            check(good.ends[node].spatial_rotation_radians_per_second_squared[i],
                  acceleration[node].elements[i + 3]);
        }

    {
        namespace m = uvlas::aero::detail::p1;
        const c::CaseBeamMassGenerations mass_generations{
            generations.reference, core::ChartGeneration{3}, generations.precision};
        c::CaseBeamCurrentPlacement placement{trial_key,
                                              reference.case_source,
                                              reference.beam,
                                              reference.section_symmetry_policy,
                                              mass_generations,
                                              {},
                                              {}};
        const std::string_view stored(reinterpret_cast<const char*>(trial.payload().data()),
                                      trial.payload().size());
        const auto decoded = a::parse(stored);
        const auto& nodes = decoded.elements[2].elements;
        const std::array<std::array<std::size_t, 3>, 2> axes{{{0, 2, 1}, {2, 1, 0}}};
        for (std::size_t node = 0; node < placement.ends.size(); ++node) {
            const auto& rotation = nodes[node].field("rotation");
            for (std::size_t i = 0; i < 3; ++i) {
                placement.ends[node].origin_metres[i] =
                    exact_decimal(nodes[node].field("origin").elements[i].wire());
                for (std::size_t j = 0; j < 3; ++j) {
                    placement.ends[node].rotation[3 * i + j] =
                        exact_decimal(rotation.elements[i].elements[j].wire());
                    auto anchor =
                        exact_decimal(rotation.elements[i].elements[axes[node][j]].wire());
                    // Anchor = current rotated by -pi/2 about x or y.
                    placement.chart_anchors[node][3 * i + j] =
                        j == node + 1 ? take(R{}.subtract(anchor, exact_limits, plan))
                                      : std::move(anchor);
                }
            }
        }
        const auto width = exact_decimal("1e-39");
        const BeamLogPrecision precision{width, width};
        const c::CaseBeamMassLimits mass_work{768, 15'000'000, {}};
        const auto mass = [&](const auto& state, const auto& past, const auto& work) {
            return c::CaseBeamMassAction::evaluate_physical_bdf2(
                owner, state, mass_generations, clock, trial, current, past, clock_limits,
                precision, limits, work, plan);
        };
        const auto actual = take(mass(placement, history, mass_work));
        CHECK(actual.target == trial_key);
        const auto full = [&](const auto& state, const auto& past, const auto& work) {
            return c::CaseBeamMassAction::evaluate_physical_bdf2_inertia(
                owner, state, mass_generations, clock, trial, current, past, clock_limits,
                precision, limits, work, plan);
        };
        const auto inertia = take(full(placement, history, mass_work));
        CHECK(inertia.target == trial_key);
        std::ifstream full_input(UVLAS_BEAM_CURRENT_INERTIA_FIXTURE);
        REQUIRE(full_input.good());
        const auto full_oracle =
            a::parse(std::string{std::istreambuf_iterator<char>{full_input}, {}});
        REQUIRE(full_oracle.field("schema").text() == "uvlas.beam-current-inertia/1");

        const auto at = [](const auto& ends, std::size_t row) -> const c::BeamMassInterval& {
            const auto& end = ends[row / 6];
            const auto right = row % 6;
            return right < 3 ? end.world_newtons[right] : end.right_chart_newton_metres[right - 3];
        };
        const auto compare_rows = [&](const auto& observed, const auto& expected, bool bias) {
            const auto& rows = expected.elements;
            REQUIRE(rows.size() == 12);
            m::Work compare{0, 1000, {}};
            for (std::size_t row = 0; row < rows.size(); ++row) {
                CAPTURE(row);
                const auto& known = rows[row].elements;
                REQUIRE(known.size() == 2);
                const m::Bound lower{m::Integer{std::string(known[0].text())}, -256};
                const m::Bound upper{m::Integer{std::string(known[1].text())}, -256};
                const auto& value = at(observed, row);
                CHECK(m::compare(value.lower, lower) <= 0);
                CHECK(m::compare(value.upper, upper) >= 0);
                CHECK(m::compare(m::subtract(value, {value.lower, value.lower}, compare).upper,
                                 m::scale(m::integer(1), -80).upper) < 0);
                if (bias) {
                    const auto& mass_only = at(actual.ends, row);
                    CHECK((m::compare(mass_only.upper, lower) < 0 ||
                           m::compare(mass_only.lower, upper) > 0));
                }
            }
        };
        if (eccentric) {
            compare_rows(actual.ends, full_oracle.field("eccentric_mass"), false);
        } else {
            std::ifstream input_mass(UVLAS_BEAM_CURRENT_MASS_FIXTURE);
            REQUIRE(input_mass.good());
            const auto oracle =
                a::parse(std::string{std::istreambuf_iterator<char>{input_mass}, {}});
            REQUIRE(oracle.field("schema").text() == "uvlas.beam-current-mass/1");
            compare_rows(actual.ends, oracle.field("rows"), false);
        }
        compare_rows(inertia.ends, full_oracle.field(eccentric ? "eccentric_full" : "centred_full"),
                     true);
        const auto rejects = [](const auto& result, core::FailureCode code) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == code);
        };
        const auto& newton_work = mass_work;
        const auto prepare_newton = [&](std::span<const c::CaseBeamAcceptedWorldVelocity> past) {
            return c::CaseBeamInertiaNewton::prepare(owner, placement, mass_generations, clock,
                                                     trial, current, past, clock_limits, precision,
                                                     limits, newton_work, plan);
        };
        const auto newton = take(prepare_newton(history));
        auto foreign = history;
        foreign[1].accepted.payload = current.state_payload;
        rejects(prepare_newton(foreign), core::FailureCode::StaleGeneration);

        core::ResourcePlan workspace_plan{budget};
        auto workspace = take(c::CaseBeamInertiaWorkspace::create(workspace_plan));
        core::ResourcePlan short_storage{workspace_plan.allocated_bytes() - 1};
        rejects(c::CaseBeamInertiaWorkspace::create(short_storage),
                core::FailureCode::ResourceExceeded);
        CHECK(short_storage.allocated_bytes() == 0);

        c::CaseBeamInertiaDirection direction;
        m::Work seeds{0, 100, {}};
        for (std::size_t i = 0; i < direction.placement.size(); ++i) {
            const auto numerator = static_cast<std::int64_t>(i + 1);
            direction.placement[i] = m::divide(m::integer((i / 3) % 2 ? -numerator : numerator),
                                               m::integer(36 + numerator), seeds);
            direction.chart_velocity[i] =
                m::divide(m::integer((i / 2) % 2 ? -numerator : numerator),
                          m::integer(30 + numerator), seeds);
        }
        auto same_revision = [&](const auto& work) {
            return newton.apply(trial, mass_generations, direction, work, workspace);
        };
        const auto tangent = take(same_revision(newton_work));
        REQUIRE(tangent.target == trial_key);
        CAPTURE(tangent.used_work, workspace_plan.allocated_bytes());
        std::ifstream tangent_input(UVLAS_BEAM_CURRENT_NEWTON_FIXTURE);
        REQUIRE(tangent_input.good());
        const auto tangent_fixture =
            a::parse(std::string{std::istreambuf_iterator<char>{tangent_input}, {}});
        REQUIRE(tangent_fixture.field("schema").text() == "uvlas.beam-current-newton/1");
        const auto& sources = tangent_fixture.field("source_sha256").elements;
        REQUIRE(sources.size() == 3);
        CHECK(sources[0].text() ==
              "fe5efb321c2ed91cee2b695a5d87af40a5aba9a1b1e66dcfc56c0682b580a54d");
        CHECK(sources[1].text() ==
              "a65cd8061414a4248b2c6dc53c290c7e058f6733e07132b5ad937e9a2f5058eb");
        CHECK(sources[2].text() ==
              "a0a3ace4ca66b44b11fa5e0ebca93c2e4d7828ba6244845e082d69c14b776195");
        const auto& tangent_rows =
            tangent_fixture.field("rows").field(eccentric ? "eccentric" : "centred");
        compare_rows(tangent.ends, tangent_rows, false);

        auto short_newton = newton_work;
        short_newton.maximum_scalar_work = tangent.used_work - 1;
        rejects(same_revision(short_newton), core::FailureCode::ResourceExceeded);
        auto exact_newton = newton_work;
        exact_newton.maximum_scalar_work = tangent.used_work;
        const auto repeated = take(same_revision(exact_newton));
        CHECK(repeated.used_work == tangent.used_work);
        for (std::size_t row = 0; row < 12; ++row) {
            const auto& before_retry = at(tangent.ends, row);
            const auto& after_retry = at(repeated.ends, row);
            CHECK(m::compare(before_retry.lower, after_retry.lower) == 0);
            CHECK(m::compare(before_retry.upper, after_retry.upper) == 0);
        }
        const auto updated_data = current_data + "\n";
        const auto updated = take(core::TrialState::begin(
            middle, core::TrialId{10}, core::NumericalGeneration{3}, bytes(updated_data), plan));
        rejects(newton.apply(updated, mass_generations, direction, newton_work, workspace),
                core::FailureCode::StaleGeneration);
        rejects(newton.centerline_motion(updated, mass_generations, q("1", "2"), newton_work,
                                         workspace),
                core::FailureCode::StaleGeneration);
        rejects(
            newton.centerline_motion(trial, mass_generations, q("5", "4"), newton_work, workspace),
            core::FailureCode::InvalidInput);
        const c::CaseBeamPhysicalSample stale{updated.target(), {}};
        rejects(newton.centerline_motion(trial, mass_generations, q("1", "2"), newton_work,
                                         workspace, &stale),
                core::FailureCode::StaleGeneration);
        CHECK_FALSE(take(newton.centerline_motion(trial, mass_generations, q("1", "2"), newton_work,
                                                  workspace))
                        .physical_metres_per_second_squared.has_value());
        // A converged momentum solve can make physical and algorithmic
        // accelerations indistinguishable. Isolate the mapping with a common
        // translation acceleration at fixed position, velocity and spin.
        c::CaseBeamPhysicalSample acceleration_probe{trial.target(), {}};
        const auto evaluate_midpoint = [&] {
            return take(newton.centerline_motion(trial, mass_generations, q("1", "2"), newton_work,
                                                 workspace, &acceleration_probe));
        };
        const auto original_motion = evaluate_midpoint();
        constexpr std::array shift{2, -1, 3};
        for (auto& end : acceleration_probe.world)
            for (std::size_t axis = 0; axis < 3; ++axis)
                end.translation_metres_per_second_squared[axis] = m::integer(shift[axis]);
        const auto shifted_motion = evaluate_midpoint();
        if (!original_motion.physical_metres_per_second_squared ||
            !shifted_motion.physical_metres_per_second_squared) {
            FAIL("missing physical acceleration");
            return;
        }
        m::Work mapping_work{0, 1000, {}};
        const auto tolerance_mapping =
            m::divide(m::integer(1), m::integer(1'000'000'000'000), mapping_work);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto delta = m::subtract(
                (*shifted_motion.physical_metres_per_second_squared)[axis],
                (*original_motion.physical_metres_per_second_squared)[axis], mapping_work);
            CHECK(m::compare(
                      m::absolute(m::subtract(delta, m::integer(shift[axis]), mapping_work)).upper,
                      tolerance_mapping.lower) < 0);
        }
        auto short_curve = newton_work;
        short_curve.maximum_scalar_work = 1;
        rejects(
            newton.centerline_motion(trial, mass_generations, q("1", "2"), short_curve, workspace),
            core::FailureCode::ResourceExceeded);
        const auto law = take(c::CaseBeamConstitutiveReference::prepare(
            owner, generations, precision, limits, newton_work, plan));
        const c::CaseBeamMassLimits subtotal_work{768, 30'000'000, {}};
        const auto apply_loaded = [&](const c::CaseBeamInertiaNewton& stage) {
            return stage.apply_structure(trial, mass_generations, law, direction, subtotal_work,
                                         workspace);
        };
        const auto apply_with_case_loads = [&](const io::SiCase& source,
                                               const c::CaseBeamProjectedWorldVelocity& speed) {
            return c::CaseBeamInertiaNewton::prepare(owner, placement, mass_generations, clock,
                                                     trial, speed, history, clock_limits, precision,
                                                     limits, newton_work, plan, &source);
        };
        auto observed = apply_loaded(newton);
        if (loaded) {
            rejects(observed, core::FailureCode::Unsupported);
            const auto foreign_case = checked_case(a::fragment("Beam"), "m", true);
            rejects(apply_with_case_loads(foreign_case, current),
                    core::FailureCode::StaleGeneration);
            const auto wrong_side = unpack_fixture_velocity(
                trial.payload(), reference, generations,
                {clock_stamp, 0, 2, pchip::RequestedSide::Right}, trial_key);
            rejects(apply_with_case_loads(si, wrong_side), core::FailureCode::InvalidInput);
            auto prepared_loads = apply_with_case_loads(si, current);
            if (!prepared_loads)
                UNSCOPED_INFO("Load preparation failure "
                              << static_cast<int>(prepared_loads.error().code) << " in operation "
                              << static_cast<int>(prepared_loads.error().operation));
            const auto prescribed = take(std::move(prepared_loads));
            observed = apply_loaded(prescribed);
        }
        const auto subtotal = take(std::move(observed));
        REQUIRE(subtotal.target == trial_key);
        CHECK(subtotal.clock.stamp == clock_stamp);
        CHECK(subtotal.clock.interval == 0);
        CHECK(subtotal.clock.step == 2);
        CHECK(subtotal.clock.side == pchip::RequestedSide::Left);
        CAPTURE(subtotal.used_work);
        const auto& structure_expected =
            (loaded ? loads_oracle : structural_oracle).field(eccentric ? "eccentric" : "centred");
        compare_rows(subtotal.ends, structure_expected.field("force"), true);
        compare_rows(subtotal.direction, structure_expected.field("direction"), true);
        auto compare_scalar = [&](const auto& value, const auto& words) {
            REQUIRE(words.elements.size() == 2);
            const m::Bound lower{m::Integer{std::string(words.elements[0].text())}, -256};
            const m::Bound upper{m::Integer{std::string(words.elements[1].text())}, -256};
            CHECK(m::compare(value.lower, lower) <= 0);
            CHECK(m::compare(value.upper, upper) >= 0);
        };
        compare_scalar(subtotal.stored_energy_joules, structural_oracle.field("stored_energy"));
        compare_scalar(subtotal.dissipated_power_watts,
                       structural_oracle.field("dissipated_power"));
        CHECK(m::compare(subtotal.dissipated_power_watts.lower, {}) > 0);
        if (eccentric && load_scope == Loads::Beam) {
            // A fresh anchor can put both rotation increments at zero. The original
            // world forces and energy are independent of the chart used for rotation.
            c::CaseBeamCurrentPlacement anchored{trial_key,
                                                 reference.case_source,
                                                 reference.beam,
                                                 reference.section_symmetry_policy,
                                                 mass_generations,
                                                 {},
                                                 {}};
            for (std::size_t node = 0; node < anchored.ends.size(); ++node) {
                for (std::size_t i = 0; i < 3; ++i)
                    anchored.ends[node].origin_metres[i] =
                        take(placement.ends[node].origin_metres[i].clone(exact_limits, plan));
                for (std::size_t i = 0; i < 9; ++i) {
                    const auto& entry = placement.ends[node].rotation[i];
                    anchored.ends[node].rotation[i] = take(entry.clone(exact_limits, plan));
                    anchored.chart_anchors[node][i] = take(entry.clone(exact_limits, plan));
                }
            }
            const auto stage = take(c::CaseBeamInertiaNewton::prepare(
                owner, anchored, mass_generations, clock, trial, current, history, clock_limits,
                precision, limits, newton_work, plan, &si));
            const auto physical = take(apply_loaded(stage));
            REQUIRE(physical.target == trial_key);
            for (std::size_t node = 0; node < physical.ends.size(); ++node)
                for (std::size_t axis = 0; axis < 3; ++axis)
                    compare_scalar(physical.ends[node].world_newtons[axis],
                                   structure_expected.field("force").elements[6 * node + axis]);
            compare_scalar(physical.stored_energy_joules, structural_oracle.field("stored_energy"));
            compare_scalar(physical.dissipated_power_watts,
                           structural_oracle.field("dissipated_power"));
        }
        auto stale_reference = generations;
        stale_reference.reference = core::GeometryGeneration{99};
        const auto stale_law = take(c::CaseBeamConstitutiveReference::prepare(
            owner, stale_reference, precision, limits, newton_work, plan));
        rejects(newton.apply_structure(trial, mass_generations, stale_law, direction, subtotal_work,
                                       workspace),
                core::FailureCode::StaleGeneration);

        if (load_scope == Loads::Mixed) {
            const auto initial_velocity = unpack_fixture_velocity(
                trial.payload(), reference, generations,
                {clock_stamp, 0, 0, pchip::RequestedSide::Right}, trial_key);
            const auto constraints = [&](const c::CaseBeamProjectedWorldVelocity& sample,
                                         const c::CaseBeamCurrentPlacement& poses,
                                         const c::CaseBeamMassLimits& work) {
                return c::evaluate_case_beam_fixed_supports(si, owner, poses, mass_generations,
                                                            clock, trial, sample, clock_limits,
                                                            limits, work, plan);
            };
            std::ifstream initial_input(UVLAS_BEAM_INITIAL_STRUCTURE_FIXTURE);
            REQUIRE(initial_input.good());
            const auto initial_oracle =
                a::parse(std::string{std::istreambuf_iterator<char>{initial_input}, {}});
            REQUIRE(initial_oracle.field("schema").text() == "uvlas.beam-initial-structure/1");
            std::array<c::CaseBeamAccelerationDirection, 2> initial_delta{};
            const auto& delta = initial_oracle.field("chart_direction_sixteenths").elements;
            REQUIRE(delta.size() == 12);
            for (std::size_t i = 0; i < initial_delta.size(); ++i)
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto enclosure = [&](std::size_t local) {
                        const auto coefficient =
                            static_cast<std::int64_t>(std::stoll(delta[6 * i + local].wire()));
                        return m::scale(m::integer(coefficient), -4);
                    };
                    initial_delta[i].world_metres_per_second_squared[j] = enclosure(j);
                    initial_delta[i].right_chart_radians_per_second_squared[j] = enclosure(j + 3);
                }
            std::ifstream dense_input(UVLAS_BEAM_DENSE_INITIAL_FIXTURE);
            REQUIRE(dense_input.good());
            const auto dense_oracle =
                a::parse(std::string{std::istreambuf_iterator<char>{dense_input}, {}});
            REQUIRE(dense_oracle.field("schema").text() == "uvlas.beam-dense-initial/1");
            std::array<c::BeamMassInterval, 6> constraint_acceleration_scales{};
            c::CaseBeamInitialDenseScales dense_scales{{}, constraint_acceleration_scales};
            for (std::size_t j = 0; j < dense_scales.acceleration.size(); ++j) {
                const auto coefficient =
                    std::stoll(dense_oracle.field("acceleration_scales").elements[j].wire());
                dense_scales.acceleration[j] = m::integer(coefficient);
            }
            for (std::size_t j = 0; j < constraint_acceleration_scales.size(); ++j) {
                const auto coefficient = std::stoll(
                    dense_oracle.field("constraint_acceleration_scales").elements[j].wire());
                constraint_acceleration_scales[j] = m::integer(coefficient);
            }
            auto dense_work = subtotal_work;
            dense_work.maximum_scalar_work = 100'000'000;
            const auto initial_evaluation = [&](const c::CaseBeamConstitutiveReference& section,
                                                const c::CaseBeamMassLimits& work,
                                                const c::CaseBeamInitialDenseScales* dense =
                                                    nullptr) {
                return c::CaseBeamInertiaNewton::evaluate_initial(
                    si, owner, section, placement, mass_generations, clock, trial, initial_velocity,
                    initial_delta, clock_limits, precision, limits, work, workspace, plan, dense);
            };
            auto initial = take(initial_evaluation(law, dense_work, &dense_scales));
            CAPTURE(initial.used_work);
            CHECK(initial.generations == mass_generations);
            CHECK(initial.beam == 1);
            compare_rows(initial.mass_action, initial_oracle.field("mass_action"), false);
            compare_rows(initial.residual_at_zero_acceleration,
                         initial_oracle.field("residual_at_zero_acceleration"), false);
            for (std::size_t i = 0; i < initial.angular_acceleration.size(); ++i)
                for (std::size_t j = 0; j < 3; ++j) {
                    CAPTURE(i, j);
                    compare_scalar(initial.angular_acceleration[i].world_bias[j],
                                   initial_oracle.field("angular_world_bias").elements[3 * i + j]);
                    compare_scalar(
                        initial.angular_acceleration[i].world_direction[j],
                        initial_oracle.field("angular_world_direction").elements[3 * i + j]);
                }
            rejects(initial_evaluation(stale_law, subtotal_work),
                    core::FailureCode::StaleGeneration);
            auto missing_scale = dense_scales;
            missing_scale.acceleration[3] = {};
            rejects(initial_evaluation(law, dense_work, &missing_scale),
                    core::FailureCode::InvalidInput);
            missing_scale = dense_scales;
            missing_scale.constraint_acceleration = {};
            rejects(initial_evaluation(law, dense_work, &missing_scale),
                    core::FailureCode::InvalidInput);
            auto short_initial_work = dense_work;
            short_initial_work.maximum_scalar_work = initial.used_work - 1;
            rejects(initial_evaluation(law, short_initial_work, &dense_scales),
                    core::FailureCode::ResourceExceeded);
            const auto& support_rows = initial.constraints;
            CHECK(support_rows.target == trial_key);
            CHECK(support_rows.time.address.step == 0);
            CHECK(support_rows.time.address.side == pchip::RequestedSide::Right);
            const auto& rows = fixed_support.field("rows").elements;
            REQUIRE(support_rows.rows.size() == rows.size());
            for (std::size_t i = 0; i < rows.size(); ++i) {
                CAPTURE(i);
                const auto& actual_row = support_rows.rows.values()[i];
                const auto& row = rows[i];
                CHECK(actual_row.support == 2);
                CHECK(actual_row.component == std::stoul(row.field("component").wire()));
                compare_scalar(actual_row.position, row.field("position"));
                compare_scalar(actual_row.velocity, row.field("velocity"));
                compare_scalar(actual_row.acceleration_rhs, row.field("acceleration_rhs"));
                for (std::size_t j = 0; j < actual_row.chart_gradient.size(); ++j) {
                    CAPTURE(j);
                    compare_scalar(actual_row.chart_gradient[j], row.field("gradient").elements[j]);
                }
            }
            auto short_work = newton_work;
            short_work.maximum_scalar_work = support_rows.used_work - 1;
            rejects(constraints(initial_velocity, placement, short_work),
                    core::FailureCode::ResourceExceeded);
            auto wrong_side =
                unpack_fixture_velocity(trial.payload(), reference, generations,
                                        {clock_stamp, 0, 0, pchip::RequestedSide::Left}, trial_key);
            rejects(constraints(wrong_side, placement, newton_work),
                    core::FailureCode::InvalidInput);
            wrong_side.time.side = pchip::RequestedSide::Right;
            auto& inverted = wrong_side.ends[0].translation_metres_per_second[0];
            inverted = {q("1"), q("0")};
            rejects(constraints(wrong_side, placement, newton_work),
                    core::FailureCode::InvalidInput);
            wrong_side.state_payload = first_key.payload;
            rejects(constraints(wrong_side, placement, newton_work),
                    core::FailureCode::StaleGeneration);

            auto original_rotation = std::move(placement.ends[0].rotation);
            placement.ends[0].rotation = {q("1"), q("0"), q("0"), q("0"), q("-1"),
                                          q("0"), q("0"), q("0"), q("-1")};
            rejects(constraints(initial_velocity, placement, newton_work),
                    core::FailureCode::PrecisionUnresolved);
            placement.ends[0].rotation = std::move(original_rotation);

            const auto certify = [&]() {
                return c::qualify_case_beam_initial_block(si, std::move(initial), limits,
                                                          newton_work, plan);
            };
            auto& duplicate_row = initial.constraints.rows.values()[1];
            const auto original_row = duplicate_row;
            duplicate_row = support_rows.rows.values()[0];
            duplicate_row.support = 3;
            rejects(certify(), core::FailureCode::RankUnresolved);
            duplicate_row = original_row;

            const auto block = take(certify());
            const auto& declarations = block_oracle.field("declarations");
            const auto compare_scale = [](const auto& scale, const a::JsonToken& literal) {
                const auto known = m::integer(std::stoll(literal.wire()));
                CHECK(m::compare(scale.lower, known.lower) == 0);
                CHECK(m::compare(scale.upper, known.upper) == 0);
            };
            const auto compare_axis_scales = [&](const auto& scales, std::string_view translation,
                                                 std::string_view rotation) {
                for (std::size_t j = 0; j < 3; ++j) {
                    compare_scale(scales[j], declarations.field(translation).elements[j]);
                    compare_scale(scales[j + 3], declarations.field(rotation).elements[j]);
                }
            };
            const auto projected = take(c::project_case_beam_j1_rows(block, newton_work, plan));
            const auto j1 = projected.structure();
            constexpr std::size_t beam_columns = 12;
            REQUIRE(j1.mass.size() == beam_columns * beam_columns);
            REQUIRE(j1.force.size() == beam_columns);
            REQUIRE(j1.constraint.size() == block.independent.size() * beam_columns);
            REQUIRE(j1.acceleration_rhs.size() == block.independent.size());
            const auto original_clock = block.original.constraints.time.address;
            c::J1InitialRows pending{};
            pending.layout = {beam_columns, 1, 0};
            rejects(projected.bind(pending, block.original.source, trial_key, original_clock),
                    core::FailureCode::InvalidInput);
            auto small_projection = newton_work;
            small_projection.maximum_scalar_work = 3;
            rejects(c::project_case_beam_j1_rows(block, small_projection, plan),
                    core::FailureCode::ResourceExceeded);

            m::Work words_work{0, 100'000, {}};
            const auto decode = [&](const c::J1Enclosures& storage, std::size_t i) {
                const auto* entry = storage.value(i);
                REQUIRE(entry != nullptr);
                const auto midpoint = entry->center();
                const auto* pair = std::get_if<aero::detail::DoubleWord>(&midpoint);
                if (!pair)
                    FAIL("Expected a two-word midpoint for the beam J1 coefficient");
                const auto high = aero::detail::decode_p1_word(pair->high);
                const auto low = aero::detail::decode_p1_word(pair->low);
                const auto radius = aero::detail::decode_p1_word(entry->radius());
                const auto center = m::add(high, low, words_work);
                return m::Interval{
                    m::scale(m::subtract(center, radius, words_work), entry->exponent()).lower,
                    m::scale(m::add(center, radius, words_work), entry->exponent()).upper};
            };
            for (std::size_t i = 0; i < j1.mass.size(); ++i)
                compare_scalar(decode(j1.mass, i), dense_oracle.field("original_mass").elements[i]);
            for (std::size_t i = 0; i < j1.force.size(); ++i)
                compare_scalar(m::negate(decode(j1.force, i), words_work),
                               initial_oracle.field("residual_at_zero_acceleration").elements[i]);
            const auto retained_scales = projected.scales();
            compare_scale(retained_scales.multiplier_work,
                          declarations.field("multiplier_work_scale"));
            for (std::size_t i = 0; i < beam_columns; ++i)
                compare_scale(retained_scales.acceleration[i],
                              dense_oracle.field("acceleration_scales").elements[i]);
            const auto& angular_scales = block_oracle.field("si_angular_scales");
            for (std::size_t j = 0; j < 3; ++j) {
                compare_scale(block.scales.position[j],
                              declarations.field("beam_translation").elements[j]);
                compare_scale(block.scales.physical_velocity[j],
                              declarations.field("structural_velocity").elements[j]);
                compare_scalar(block.scales.position[j + 3],
                               angular_scales.field("beam_rotation").elements[j]);
                compare_scalar(block.scales.physical_velocity[j + 3],
                               angular_scales.field("structural_angular_velocity").elements[j]);
            }
            compare_axis_scales(block.scales.force, "force_balance", "moment_balance");
            compare_axis_scales(block.scales.reaction, "reaction_force", "reaction_moment");
            compare_scale(block.scales.multiplier_work,
                          declarations.field("multiplier_work_scale"));
            const auto& block_expected = block_oracle.field("support").elements;
            REQUIRE(block.normalized.size() == block_expected.size());
            REQUIRE(block.independent.size() == block_expected.size());
            std::array<c::BeamMassInterval, 6> multipliers{};
            REQUIRE(block.independent.size() == multipliers.size());
            const auto& multiplier_values =
                block_oracle.field("dimensionless_multiplier_eighths").elements;
            for (std::size_t i = 0; i < block_expected.size(); ++i) {
                CAPTURE(i);
                CHECK(block.independent.values()[i] == i);
                const auto& normalized = block.normalized.values()[i];
                const auto& expected = block_expected[i];
                compare_scalar(normalized.original_scale, expected.field("original_scale"));
                compare_scalar(retained_scales.original_constraint[i],
                               expected.field("original_scale"));
                compare_scalar(normalized.position, expected.field("position"));
                compare_scalar(normalized.velocity, expected.field("velocity"));
                compare_scalar(normalized.acceleration_rhs, expected.field("acceleration_rhs"));
                compare_scalar(normalized.acceleration_action,
                               expected.field("acceleration_action"));
                compare_scalar(decode(j1.acceleration_rhs, i), expected.field("acceleration_rhs"));
                compare_scale(retained_scales.constraint_acceleration[i],
                              dense_oracle.field("constraint_acceleration_scales").elements[i]);
                for (std::size_t j = 0; j < normalized.gradient.size(); ++j) {
                    compare_scalar(normalized.gradient[j], expected.field("gradient").elements[j]);
                    compare_scalar(decode(j1.constraint, i * beam_columns + j),
                                   expected.field("gradient").elements[j]);
                }
                multipliers[i] = m::scale(m::integer(std::stoll(multiplier_values[i].wire())), -3);
            }
            const auto dual =
                take(c::apply_case_beam_initial_multipliers(block, multipliers, newton_work));
            compare_rows(dual, block_oracle.field("multiplier_action"), false);
            for (std::size_t i = 0; i < block.scaled_mass_action.size(); ++i) {
                compare_scalar(block.scaled_mass_action[i],
                               block_oracle.field("mass_action").elements[i]);
                compare_scalar(block.scaled_residual_at_zero_acceleration[i],
                               block_oracle.field("residual_at_zero_acceleration").elements[i]);
            }
            REQUIRE(block.original.dense_mass.has_value());
            REQUIRE(block.scaled_dense.has_value());
            if (block.original.dense_mass && block.scaled_dense) {
                const auto& raw_dense = *block.original.dense_mass;
                const auto& scaled_dense = *block.scaled_dense;
                constexpr std::size_t n = 12;
                REQUIRE(raw_dense.row_major.size() == n * n);
                REQUIRE(scaled_dense.mass.size() == n * n);
                REQUIRE(scaled_dense.constraints.size() == n * block.independent.size());
                REQUIRE(scaled_dense.multiplier_force.size() == n * block.independent.size());
                REQUIRE(scaled_dense.right_hand_side.size() == n + block.independent.size());
                for (std::size_t i = 0; i < n; ++i)
                    for (std::size_t j = 0; j < n; ++j) {
                        CAPTURE(i, j);
                        const auto entry = i * n + j;
                        const auto& row = raw_dense.row_major.values()[entry];
                        const auto& column = raw_dense.row_major.values()[j * n + i];
                        CHECK(m::compare(row.lower, column.lower) == 0);
                        CHECK(m::compare(row.upper, column.upper) == 0);
                        compare_scalar(row, dense_oracle.field("original_mass").elements[entry]);
                        compare_scalar(scaled_dense.mass.values()[entry],
                                       dense_oracle.field("scaled_mass").elements[entry]);
                    }
                for (std::size_t i = 0; i < scaled_dense.constraints.size(); ++i)
                    compare_scalar(scaled_dense.constraints.values()[i],
                                   dense_oracle.field("scaled_constraint").elements[i]);
                for (std::size_t i = 0; i < scaled_dense.multiplier_force.size(); ++i)
                    compare_scalar(scaled_dense.multiplier_force.values()[i],
                                   dense_oracle.field("scaled_multiplier_force").elements[i]);
                for (std::size_t i = 0; i < scaled_dense.right_hand_side.size(); ++i)
                    compare_scalar(scaled_dense.right_hand_side.values()[i],
                                   dense_oracle.field("scaled_rhs").elements[i]);
            }
        }

        auto wrong_chart = mass_generations;
        wrong_chart.chart = core::ChartGeneration{99};
        rejects(newton.apply(trial, wrong_chart, direction, newton_work, workspace),
                core::FailureCode::StaleGeneration);

        rejects(mass(placement, std::span{history}.first(1), mass_work),
                core::FailureCode::StaleGeneration);
        placement.generations.chart = core::ChartGeneration{2};
        rejects(mass(placement, history, mass_work), core::FailureCode::StaleGeneration);
        placement.generations = mass_generations;
        auto& rotation_word = placement.ends[0].rotation[0];
        auto proper_word = std::move(rotation_word);
        rotation_word = q("2");
        rejects(mass(placement, history, mass_work), core::FailureCode::GeometryInvalid);
        rotation_word = std::move(proper_word);
        auto& origin_word = placement.ends[0].origin_metres[0];
        auto valid_origin = std::move(origin_word);
        origin_word = q("10");
        rejects(mass(placement, history, mass_work), core::FailureCode::GeometryInvalid);
        origin_word = std::move(valid_origin);
        auto short_mass = mass_work;
        short_mass.maximum_scalar_work = actual.scalar_work - 1;
        rejects(mass(placement, history, short_mass), core::FailureCode::ResourceExceeded);
        short_mass.maximum_scalar_work = inertia.scalar_work - 1;
        rejects(full(placement, history, short_mass), core::FailureCode::ResourceExceeded);
    }

    const auto fails = [&](const auto& bad, core::FailureCode code) {
        REQUIRE_FALSE(bad);
        CHECK(bad.error().code == code);
        CHECK(bad.error().operation == core::Operation::EvaluateStep);
    };
    fails(evaluate({}, limits), core::FailureCode::StaleGeneration);
    fails(evaluate(std::span{history}.first(1), limits), core::FailureCode::StaleGeneration);
    const std::array reversed{history[1], history[0]};
    fails(evaluate(reversed, limits), core::FailureCode::StaleGeneration);
    const auto [other_oldest, other_target] = initial_state(oldest_data + "\n");
    const core::ParentIdentity wrong_payload{other_oldest.id(), other_oldest.numerical_generation(),
                                             other_target.payload};
    CHECK(other_oldest.id() == oldest.id());
    CHECK(other_oldest.numerical_generation() == oldest.numerical_generation());
    REQUIRE(wrong_payload != first_key);
    const std::array foreign{
        history[0], c::CaseBeamAcceptedWorldVelocity{wrong_payload, other_target.parent, before}};
    fails(evaluate(foreign, limits), core::FailureCode::StaleGeneration);

    current.time.interval = 1;
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    current.time.interval = 0;
    current.time.side = pchip::RequestedSide::Right;
    fails(evaluate(history, limits), core::FailureCode::InvalidInput);
    current.time.side = pchip::RequestedSide::Left;
    current.generations.precision = core::PrecisionGeneration{3};
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    current.generations = generations;
    current.model_generation = core::ModelGeneration{9};
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    current.model_generation = trial_key.model_generation;
    ++current.source.source.byte_count;
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    current.source = reference.case_source;
    current.time.stamp.generation = pchip::PchipInputGeneration{10};
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    current.time.stamp = clock_stamp;
    auto& rate = current.ends[1].spatial_rotation_radians_per_second[2];
    std::swap(rate.lower, rate.upper);
    fails(evaluate(history, limits), core::FailureCode::InvalidInput);
    std::swap(rate.lower, rate.upper);
    auto short_limits = limits;
    short_limits.maximum_scalar_operations = good.work.scalar_operations - 1;
    fails(evaluate(history, short_limits), core::FailureCode::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    stop.request_stop();
    short_limits = limits;
    short_limits.cancellation = stop.get_token();
    fails(evaluate(history, short_limits), core::FailureCode::Cancelled);
    CHECK(trial.target() == trial_key);
    REQUIRE(trial.replace_payload(bytes(current_data), plan));
    fails(evaluate(history, limits), core::FailureCode::StaleGeneration);
    CHECK(std::ranges::equal(middle.payload(), bytes(middle_data)));
    CHECK(std::ranges::equal(oldest.payload(), bytes(oldest_data)));
}

TEST_CASE("Owned beam mass action integrates weighted velocity columns in their fixed chart",
          "[BM-D05][V-BEAM][verification][negative]") {
    namespace m = uvlas::aero::detail::p1;
    auto beam = a::fragment("Beam");
    std::array<int, 6> models{};
    bool times_pi = false;
    SECTION("A calibrated matrix section") {
        beam.field("section").set("line_density", a::parse("3"));
        beam.field("section").set("inertia", a::parse("[[3,0,0],[0,4,0],[0,0,5]]"));
        models = {3, 3, 3, 3, 4, 5};
    }
    SECTION("A rectangular section") {
        beam.set("section", a::parse(R"({"kind":"rectangle","sides":[2,3],"young":12,
            "poisson":0.25,"density":2,"effective_shear":[3,4],"torsion":5,"warping":"free"})"));
        models = {12, 12, 12, 13, 9, 4};
    }
    SECTION("A circular section retains the symbolic pi factor") {
        beam.set("section", a::parse(R"({"kind":"circle","radius":2,"young":12,
            "poisson":0.25,"density":7,"effective_shear":[3,4],"warping":"free"})"));
        models = {28, 28, 28, 56, 28, 28};
        times_pi = true;
    }
    beam.set("coordinate", a::parse(R"({"kind":"arclength","length":2})"));
    const auto owner = prepared(std::move(beam));
    const auto& qualified = take(owner.view()).get();
    core::ResourcePlan plan{budget};
    const core::AcceptancePlan conditions = {
        {{core::ObservationId{1}, core::ScopeId{1}, 1, core::Precision::Binary64},
         {core::ObservationId{2}, core::ScopeId{2}, 1, core::Precision::Binary64},
         {core::ObservationId{3}, core::ScopeId{3}, 1, core::Precision::Binary64},
         {core::ObservationId{4}, core::ScopeId{4}, 1, core::Precision::Binary64}}};
    const auto model = take(core::Model::create(qualified.case_source.source.digest.bytes,
                                                core::ModelGeneration{1}, conditions, plan));
    const std::array payload{std::byte{32}};
    auto trial = take(core::TrialState::initial(model, core::TrialId{3},
                                                core::NumericalGeneration{5}, payload, plan));
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{9}, core::PrecisionGeneration{2}};
    const c::CaseBeamMassLimits work{4096, 1'000'000, {}};
    c::CaseBeamMassKinematics input{trial.target(), qualified.case_source,
                                    qualified.beam, qualified.section_symmetry_policy,
                                    generations,    {}};
    std::array leading{m::integer(1), m::integer(-1)};
    std::array trailing{m::integer(0), m::integer(1)};
    const auto radius = m::scale(m::integer(1), -5).upper;
    for (std::size_t j = 0; j < 6; ++j) {
        input.columns[j][j] = {leading, {}};
        input.columns[6 + j][j] = {trailing, {}};
    }
    const auto exact =
        take(c::CaseBeamMassAction::prepare(owner, trial, generations, input, work, plan));
    input.columns[10][4].uniform_tail = radius;
    const auto uncertain =
        take(c::CaseBeamMassAction::prepare(owner, trial, generations, input, work, plan));
    std::array<c::CaseBeamAccelerationDirection, 2> direction;
    const std::array<long long, 6> a0{2, -3, 5, -7, 11, -13}, a1{17, -19, 23, -29, 31, -37};
    for (std::size_t axis = 0; axis < 3; ++axis) {
        direction[0].world_metres_per_second_squared[axis] = m::integer(a0[axis]);
        direction[1].world_metres_per_second_squared[axis] = m::integer(a1[axis]);
        direction[0].right_chart_radians_per_second_squared[axis] = m::integer(a0[axis + 3]);
        direction[1].right_chart_radians_per_second_squared[axis] = m::integer(a1[axis + 3]);
    }
    const m::Bound carry{m::Integer{1} << 256, -255};
    direction[0].world_metres_per_second_squared[0] = {carry, carry};
    // The consumer owns its polynomial words, even if the producer reuses its storage.
    std::ranges::fill(leading, m::integer(99));
    std::ranges::fill(trailing, m::integer(-99));
    const auto observed = take(exact.apply(trial, generations, direction, work, plan));
    const auto widened = take(uncertain.apply(trial, generations, direction, work, plan));
    CHECK(observed.target == trial.target());
    const auto wrong_owner = exact.apply_reference(direction, work, plan);
    REQUIRE_FALSE(wrong_owner);
    CHECK(wrong_owner.error().code == core::FailureCode::StaleGeneration);
    m::Work compare{0, 1000, {}};
    // The consecutive decimal endpoints independently enclose pi.
    const m::Integer pi_digits{
        "314159265358979323846264338327950288419716939937510582097494459230781640628620899"};
    m::Integer decimal_scale{1};
    for (unsigned i = 0; i < 80; ++i)
        decimal_scale *= 10;
    const m::Interval independent_pi = m::divide({{pi_digits, 0}, {m::Integer{pi_digits + 1}, 0}},
                                                 {{decimal_scale, 0}, {decimal_scale, 0}}, compare);
    const auto value = [](const c::CaseBeamMassActionResult& rows, std::size_t node,
                          std::size_t index) -> const c::BeamMassInterval& {
        return index < 3 ? rows.ends[node].world_newtons[index]
                         : rows.ends[node].right_chart_newton_metres[index - 3];
    };
    for (std::size_t j = 0; j < 6; ++j) {
        for (std::size_t end = 0; end < 2; ++end) {
            // Integrate the closed-form linear shape products exactly.
            const auto n =
                end == 0 ? (2 * a0[j] + a1[j]) * models[j] : (a0[j] + 2 * a1[j]) * models[j];
            auto rational = m::divide(m::integer(n), m::integer(3), compare);
            if (times_pi)
                rational = m::multiply(rational, independent_pi, compare);
            const auto& computed = value(observed, end, j);
            CHECK(m::compare(computed.lower, rational.lower) <= 0);
            CHECK(m::compare(computed.upper, rational.upper) >= 0);
            CHECK(m::compare(m::subtract(computed, {computed.lower, computed.lower}, compare).upper,
                             m::scale(m::integer(1), -200).upper) < 0);
            const auto& bound = value(widened, end, j);
            CHECK(m::compare(bound.lower, computed.lower) <= 0);
            CHECK(m::compare(bound.upper, computed.upper) >= 0);
        }
    }
    CHECK(m::compare(value(widened, 1, 4).lower, value(observed, 1, 4).lower) < 0);
    CHECK(m::compare(value(widened, 1, 4).upper, value(observed, 1, 4).upper) > 0);

    // A particular omitted term epsilon*t^2 has the supplied uniform bound.
    // Its independent cross and self integrals are epsilon/12 and
    // epsilon/2 + epsilon^2/5, respectively.
    const auto epsilon = m::scale(m::integer(1), -5);
    const auto cross = m::divide(epsilon, m::integer(12), compare);
    const auto self =
        m::add(m::scale(epsilon, -1),
               m::divide(m::multiply(epsilon, epsilon, compare), m::integer(5), compare), compare);
    auto physical_mass = m::integer(2LL * models[4]);
    if (times_pi)
        physical_mass = m::multiply(physical_mass, independent_pi, compare);
    const auto first_change =
        m::multiply(physical_mass, m::multiply(cross, m::integer(a1[4]), compare), compare);
    const auto second_change =
        m::multiply(physical_mass,
                    m::add(m::multiply(cross, m::integer(a0[4]), compare),
                           m::multiply(self, m::integer(a1[4]), compare), compare),
                    compare);
    for (std::size_t end = 0; end < 2; ++end) {
        const auto changed =
            m::add(value(observed, end, 4), end == 0 ? first_change : second_change, compare);
        CHECK(m::compare(value(widened, end, 4).lower, changed.lower) <= 0);
        CHECK(m::compare(value(widened, end, 4).upper, changed.upper) >= 0);
    }

    auto short_work = work;
    short_work.maximum_scalar_work = observed.scalar_work - 1;
    const auto shortened = exact.apply(trial, generations, direction, short_work, plan);
    REQUIRE_FALSE(shortened);
    CHECK(shortened.error().code == core::FailureCode::ResourceExceeded);
    core::ResourcePlan zero{0};
    const auto short_arena = exact.apply(trial, generations, direction, work, zero);
    REQUIRE_FALSE(short_arena);
    CHECK(short_arena.error().code == core::FailureCode::ResourceExceeded);
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source cancel;
    cancel.request_stop();
    short_work = work;
    short_work.cancellation = cancel.get_token();
    const auto stopped = exact.apply(trial, generations, direction, short_work, plan);
    REQUIRE_FALSE(stopped);
    CHECK(stopped.error().code == core::FailureCode::Cancelled);
    auto other_generations = generations;
    other_generations.chart = core::ChartGeneration{10};
    const auto wrong_chart = exact.apply(trial, other_generations, direction, work, plan);
    REQUIRE_FALSE(wrong_chart);
    CHECK(wrong_chart.error().code == core::FailureCode::StaleGeneration);
    std::array<m::Interval, c::CaseBeamMassAction::maximum_coefficients + 1> oversized;
    input.columns[0][0].coefficients = oversized;
    const auto over = c::CaseBeamMassAction::prepare(owner, trial, generations, input, work, plan);
    REQUIRE_FALSE(over);
    CHECK(over.error().code == core::FailureCode::ResourceExceeded);
    const auto replay = take(exact.apply(trial, generations, direction, work, plan));
    CHECK(m::compare(value(replay, 1, 4).lower, value(observed, 1, 4).lower) == 0);
    REQUIRE(trial.replace_payload(payload, plan));
    const auto stale = exact.apply(trial, generations, direction, work, plan);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
}

TEST_CASE("Case beam reference generates the twelve original mass rows",
          "[BM-D05][V-BEAM][verification][negative]") {
    namespace m = uvlas::aero::detail::p1;
    const auto width = exact_decimal("1e-39");
    const BeamLogPrecision precision{width, width};
    const c::CaseBeamMassLimits work{768, 15'000'000, {}};
    core::ResourcePlan plan{budget};
    auto input = a::fragment("Beam");
    bool finite = false;
    SECTION("straight") {}
    SECTION("thin and near the Log cut") {
        finite = true;
        input = near_cut_beam(LogCase::Inside);
    }
    const auto source = [&] {
        const auto owner = prepared(input);
        return take(owner.view()).get().case_source;
    }();
    const auto action = [&] {
        const auto owner = prepared(std::move(input));
        return take(c::CaseBeamMassAction::prepare_reference(owner, precision, limits, work, plan));
    }();
    const std::array<std::array<long long, 6>, 2> seed{
        {{2, -3, 5, 17, -19, 23}, {-7, 11, -13, -29, 31, -37}}};
    std::array<c::CaseBeamAccelerationDirection, 2> direction;
    for (std::size_t end = 0; end < 2; ++end) {
        for (std::size_t i = 0; i < 3; ++i) {
            direction[end].world_metres_per_second_squared[i] = m::integer(seed[end][i]);
            direction[end].right_chart_radians_per_second_squared[i] = m::integer(seed[end][3 + i]);
        }
    }
    const auto result = take(action.apply_reference(direction, work, plan));
    CAPTURE(result.scalar_work);
    REQUIRE(result.beam == 1);
    CHECK(result.source.source.digest.bytes == source.source.digest.bytes);
    // At the straight reference, the spatial spin interpolates linearly.
    // The translational velocity adds t(1-t)(w_A-w_B)×e_x/2 to the linear
    // interpolation. Multiply these degree-two column polynomials and
    // integrate each monomial exactly on the unit interval.
    const std::array<std::array<long long, 2>, 12> expected{{{-1, 2},
                                                             {10, 3},
                                                             {19, 12},
                                                             {5, 6},
                                                             {-5, 4},
                                                             {7, 3},
                                                             {-2, 1},
                                                             {17, 3},
                                                             {-17, 12},
                                                             {-41, 6},
                                                             {29, 4},
                                                             {-28, 3}}};
    m::Work compare{0, 1000, {}};
    a::JsonToken finite_rows;
    if (finite) {
        std::ifstream fixture(UVLAS_BEAM_REFERENCE_MASS_FIXTURE);
        REQUIRE(fixture.good());
        const auto read = a::parse(std::string{std::istreambuf_iterator<char>{fixture}, {}});
        REQUIRE(read.field("schema").text() == "uvlas.beam-reference-mass/1");
        REQUIRE(read.field("source_sha256").text() ==
                "fe5efb321c2ed91cee2b695a5d87af40a5aba9a1b1e66dcfc56c0682b580a54d");
        REQUIRE(read.field("binary_exponent").wire() == "-256");
        finite_rows = read.field("rows");
        REQUIRE(finite_rows.elements.size() == expected.size());
    }
    for (std::size_t row = 0; row < expected.size(); ++row) {
        CAPTURE(row);
        const auto index = row % 6;
        const auto& end = result.ends[row / 6];
        const auto& observed =
            index < 3 ? end.world_newtons[index] : end.right_chart_newton_metres[index - 3];
        auto oracle =
            m::divide(m::integer(expected[row][0]), m::integer(expected[row][1]), compare);
        if (finite) {
            const auto& words = finite_rows.elements[row].elements;
            REQUIRE(words.size() == 2);
            oracle = {{m::Integer{std::string(words[0].text())}, -256},
                      {m::Integer{std::string(words[1].text())}, -256}};
        }
        CHECK(m::compare(observed.lower, oracle.lower) <= 0);
        CHECK(m::compare(observed.upper, oracle.upper) >= 0);
        CHECK(m::compare(m::subtract(observed, {observed.lower, observed.lower}, compare).upper,
                         m::scale(m::integer(1), -80).upper) < 0);
    }
    auto short_work = work;
    short_work.maximum_scalar_work = result.scalar_work - 1;
    const auto shortened = action.apply_reference(direction, short_work, plan);
    REQUIRE_FALSE(shortened);
    CHECK(shortened.error().code == core::FailureCode::ResourceExceeded);
}

TEST_CASE("Case beam reference mass rejects invalid geometry and interrupted preparation",
          "[BM-D05][V-BEAM][negative]") {
    const auto width = exact_decimal("1e-39");
    const BeamLogPrecision precision{width, width};
    const c::CaseBeamMassLimits work{768, 15'000'000, {}};
    core::ResourcePlan plan{budget};
    const auto outside = prepared(near_cut_beam(LogCase::Outside));
    const auto denied =
        c::CaseBeamMassAction::prepare_reference(outside, precision, limits, work, plan);
    REQUIRE_FALSE(denied);
    CHECK(denied.error().code == core::FailureCode::ChartSingular);

    auto stretched = a::fragment("Beam");
    stretched.field("nodes").elements[1].set("origin", a::parse("[10,0,0]"));
    const auto long_screw = prepared(std::move(stretched));
    REQUIRE(c::qualify_case_beam_reference_log(long_screw, precision, limits, plan));
    const auto unbounded =
        c::CaseBeamMassAction::prepare_reference(long_screw, precision, limits, work, plan);
    REQUIRE_FALSE(unbounded);
    CHECK(unbounded.error().code == core::FailureCode::PrecisionUnresolved);

    const auto owner = prepared(a::fragment("Beam"));
    const auto log = take(c::qualify_case_beam_reference_log(owner, precision, limits, plan));
    auto geometry = limits;
    geometry.maximum_scalar_operations = log.work.scalar_operations;
    const auto exhausted_geometry =
        c::CaseBeamMassAction::prepare_reference(owner, precision, geometry, work, plan);
    REQUIRE_FALSE(exhausted_geometry);
    CHECK(exhausted_geometry.error().code == core::FailureCode::ResourceExceeded);

    auto stopped = work;
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source cancel;
    cancel.request_stop();
    stopped.cancellation = cancel.get_token();
    const auto interrupted =
        c::CaseBeamMassAction::prepare_reference(owner, precision, limits, stopped, plan);
    REQUIRE_FALSE(interrupted);
    CHECK(interrupted.error().code == core::FailureCode::Cancelled);
}

TEST_CASE("A free beam Case retains its real two-state BDF2 ancestry and terminal observation",
          "[V-BEAM][J1-D01][J1-D03][J1-D06][J1-D08][N4-05][verification][negative]") {
    namespace linear = numerics::linear;
    namespace pchip = aero::detail::pchip;
    const BeamAlgebraicConsumer consumer;
    std::ifstream fixture_file(UVLAS_BEAM_UNIFORM_TRANSIENT_FIXTURE);
    REQUIRE(fixture_file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{fixture_file}, {}});
    // Apply the build budget before the sections so the expiry control can override it.
    configure_beam_wall_budget(input);
    auto expected_failure = std::optional<core::FailureCode>{};
    SECTION("A common translation leaves a stress-free beam at zero strain") {}
    SECTION("A different initial velocity at one end needs another startup") {
        input.field("initial")
            .field("state")
            .field("beams")
            .elements.front()
            .field("nodes")
            .elements.back()
            .set("linear_velocity", a::parse("[0.25,-0.25,0.0625]"));
        expected_failure = core::FailureCode::Unsupported;
    }
    SECTION("The declared Case step budget cannot be exceeded") {
        input.field("resources").set("maximum_steps", a::parse("1"));
        expected_failure = core::FailureCode::ResourceExceeded;
    }
    SECTION("An expired Case wall budget cannot confirm a candidate") {
        input.field("resources").set("maximum_wall_seconds", a::parse("1e-13"));
        expected_failure = core::FailureCode::ResourceExceeded;
    }
    const auto source = checked_case_root(input);
    const auto& source_case = take(source.source_case()).get();
    const auto capacity =
        take(source_case.root()).resources.record().maximum_memory_bytes.unsigned_value();
    core::ResourcePlan plan{capacity};
    const auto beam = take(
        c::prepare_case_beam_reference_input(source, 1, BeamSectionSymmetry::Exact, limits, plan));
    const core::AcceptancePlan assessments{
        {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::Binary64},
         {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::Binary64},
         {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::Binary64},
         {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::Binary64}}};
    const auto model =
        take(c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits, {{256, 100000, budget, 10000}, linear::EstimateAdmission{budget}}, 100},
        1,
        2};
    const auto clock =
        take(c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan));
    const auto width = take(R::from_decimal("1e-35", exact_limits, plan));
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    const c::CaseBeamMassLimits mass{768, 70'000'000, {}};
    const auto law = take(c::CaseBeamConstitutiveReference::prepare(
        beam, {generations.reference, generations.precision}, log, limits, mass, plan));
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    std::array<double, 12> scale{};
    scale.fill(1.);
    std::array<linear::UnitDimensions, 12> acceleration_units{}, force_units{};
    for (std::size_t i = 0; i < 12; ++i) {
        acceleration_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, -2, 0, 0, 0, 0};
        force_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 2), 1, -2, 0, 0, 0, 0};
    }
    const linear::Context context{
        {model.fingerprint(), model.generation(), generations.reference, generations.chart,
         core::SparsityGeneration{4}, core::NumericalGeneration{3}, core::ScaleGeneration{6},
         generations.precision, core::Precision::Binary64, core::WakePolicyGeneration{8},
         core::TimeIntervalGeneration{9}, core::BackendGeneration{10}},
        core::TrialId{3},
        core::ScopeId{12},
        core::ScopeId{13},
        0.1875};
    const c::CaseBeamEndpointBalanceRequest recovery{
        {scale, scale, acceleration_units, force_units, context},
        {linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, consumer},
        {linear::Norm::Infinity, 1e-25, 0., 1e-23, core::ObservationId{20},
         core::ObservationId{21}},
        {12, 1, 5, 5, linear::EstimateAdmission{1U << 20U}},
        {1e-12, 1e-12, 1e-25, 0.},
        core::RhsGeneration{32},
        100'000,
        c::J1EndpointRefinement{core::RhsGeneration{33}, core::NumericalGeneration{34}}};
    auto run = c::run_case_beam_uniform_translation(source, beam, law, clock, generations, model,
                                                    clock_limits, log, limits, mass, recovery,
                                                    workspace, plan);
    if (expected_failure) {
        REQUIRE_FALSE(run);
        CHECK(run.error().code == *expected_failure);
        return;
    }
    if (!run)
        FAIL("Uniform translation failed with " << static_cast<int>(run.error().code));
    const auto solution = std::move(*run);
    const auto first = solution.first.history(), second = solution.second.history();
    CHECK(solution.initial.accepted().id().value() == 1);
    CHECK(first.velocity.accepted.id.value() == 2);
    CHECK(second.velocity.accepted.id.value() == 3);
    CHECK(first.velocity.predecessor == solution.initial.history().velocity.accepted);
    CHECK(second.velocity.predecessor == first.velocity.accepted);
    CHECK(solution.endpoint.algorithmic.target == solution.second.placement().target);
    REQUIRE(solution.endpoint.physical.original_residual.size() == 12);
    for (const auto& row : solution.endpoint.physical.original_residual.values())
        CHECK(row.has_value());
    REQUIRE(solution.observations.size() == 1);
    const auto& point = solution.observations.values()[0];
    if (!point) {
        FAIL("missing beam observation");
        return;
    }
    const auto& observation = *point;
    // The endpoint starts at (7/4,0,0), travels 1/8 s at (1/8,-1/4,1/16) m/s.
    constexpr std::array expected{1.765625, -0.03125, 0.0078125};
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const auto* value = std::get_if<io::ScaledBinary64>(&observation.world_position[i]);
        REQUIRE(value != nullptr);
        CHECK(value->radius == 0.);
        CHECK(std::scalbn(value->center, static_cast<int>(value->exponent2)) == expected[i]);
    }
}

namespace {

template <std::size_t N>
void extend_beam_observations(a::JsonToken& input, const char* const (&times)[N]) {
    auto& observations = input.field("observations").elements;
    for (const auto* time : times) {
        auto point = observations.front();
        const auto id = a::string(std::to_string(observations.size() + 1));
        point.set("id", id);
        auto window = a::array();
        window.elements = {a::parse(time), a::parse(time)};
        point.field("comparison").set("window", std::move(window));
        observations.push_back(std::move(point));
        input.field("output").field("observations").field("observations").elements.push_back(id);
    }
    input.field("analysis").field("intervals").elements.front().set("end", a::parse(times[N - 1]));
}

void verify_free_beam_history(const c::CaseBeamStepState& oldest, const c::CaseBeamStepState& last,
                              const c::CaseBeamLoadedBdf2& current,
                              const c::CaseBeamFirstPoint& observation) {
    namespace m = aero::detail::p1;
    namespace enclosed_linear = coupling::detail::enclosed_linear;
    m::Work work{0, 100'000, {}};
    const auto threshold = m::divide(m::integer(1), m::integer(1'000'000'000'000), work);
    const auto near = [&](const c::BeamMassInterval& actual, const c::BeamMassInterval& expected) {
        CHECK(m::compare(m::absolute(m::subtract(actual, expected, work)).upper, threshold.lower) <
              0);
    };
    const auto interval = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto hull = [&](const auto& value) -> c::BeamMassInterval {
        return {interval(value.lower).lower, interval(value.upper).upper};
    };
    // h = 1/512 s. Differentiate the retained world data, independently of the
    // solver's exact rational stencil and the trial's angular chart.
    const auto derivative = [&](const auto& x, const auto& y, const auto& z) {
        const auto recent = m::subtract(x, y, work);
        const auto prior = m::subtract(y, z, work);
        return m::scale(m::subtract(m::multiply(m::integer(3), recent, work), prior, work), 8);
    };
    REQUIRE(current.endpoint.supports.rows.size() == 0);
    REQUIRE(current.endpoint.physical.original_residual.size() == 12);
    for (const auto& row : current.endpoint.physical.original_residual.values()) {
        if (!row) {
            FAIL("missing original beam residual");
            continue;
        }
        near(enclosed_linear::physical_enclosure(*row, work), m::integer(0));
    }
    for (const auto& row : current.endpoint.algorithmic_original_momentum)
        near(row, m::integer(0));
    for (std::size_t node = 0; node < 2; ++node) {
        const auto& x = current.state.velocity().ends[node];
        const auto& y = last.velocity().ends[node];
        const auto& z = oldest.velocity().ends[node];
        const auto& acceleration = current.endpoint.algorithmic.ends[node];
        // Independently invert the skew part of R_parent^T R instead of
        // using the solver's quaternion logarithm. These small motions stay
        // inside the principal branch. For sin²(a)<1e-4 the omitted tail of
        // asin(s)/s is below 1.1e-20, before multiplication by |s|<0.01.
        using Vector = std::array<m::Interval, 3>;
        const auto add = [&](const auto& x0, const auto& x1) { return m::add(x0, x1, work); };
        const auto mul = [&](const auto& x0, const auto& x1) { return m::multiply(x0, x1, work); };
        const auto ratio = [&](int num, int den) {
            return m::divide(m::integer(num), m::integer(den), work);
        };
        const auto square = [&](const Vector& v) {
            return add(add(mul(v[0], v[0]), mul(v[1], v[1])), mul(v[2], v[2]));
        };
        const auto& anchor = last.placement().ends[node].rotation;
        const auto local = [&](const c::CaseBeamStepState& physical) {
            const auto& matrix = physical.placement().ends[node].rotation;
            const auto element = [&](std::size_t row, std::size_t col) {
                m::Interval result{};
                for (std::size_t k = 0; k < 3; ++k)
                    result = add(result,
                                 mul(interval(anchor[3 * k + row]), interval(matrix[3 * k + col])));
                return result;
            };
            Vector skew{};
            for (std::size_t i = 0; i < 3; ++i) {
                const auto j = (i + 1) % 3, k = (i + 2) % 3;
                CHECK(m::compare(element(i, i).lower, ratio(99, 100).upper) > 0);
                skew[i] = m::scale(m::subtract(element(k, j), element(j, k), work), -1);
            }
            const auto s = square(skew);
            CHECK(m::compare(s.upper, ratio(1, 10000).lower) < 0);
            const auto factor =
                add(m::integer(1),
                    mul(s, add(ratio(1, 6),
                               mul(s, add(ratio(3, 40),
                                          mul(s, add(ratio(5, 112), mul(s, ratio(35, 1152)))))))));
            for (auto& component : skew)
                component = mul(component, factor);
            return skew;
        };
        const auto theta = local(current.state), old_theta = local(oldest);
        Vector rate{};
        for (std::size_t i = 0; i < 3; ++i)
            rate[i] = derivative(theta[i], m::integer(0), old_theta[i]);
        const auto cross = [&](const Vector& v) {
            Vector output{};
            for (std::size_t i = 0; i < 3; ++i) {
                const auto j = (i + 1) % 3, k = (i + 2) % 3;
                output[i] = m::subtract(mul(theta[j], v[k]), mul(theta[k], v[j]), work);
            }
            return output;
        };
        const auto first_cross = cross(rate), second_cross = cross(first_cross);
        // J_l through |theta|^6. For |theta|² < 2e-4 each discarded
        // coefficient tail is below 5e-22.
        const auto angle = square(theta);
        CHECK(m::compare(angle.upper, ratio(1, 5000).lower) < 0);
        const auto c1 =
            add(ratio(1, 2),
                mul(angle, add(ratio(-1, 24),
                               mul(angle, add(ratio(1, 720), mul(angle, ratio(-1, 40320)))))));
        const auto c2 =
            add(ratio(1, 6),
                mul(angle, add(ratio(-1, 120),
                               mul(angle, add(ratio(1, 5040), mul(angle, ratio(-1, 362880)))))));
        for (std::size_t i = 0; i < 3; ++i) {
            m::Interval omega{};
            for (std::size_t j = 0; j < 3; ++j)
                omega =
                    add(omega,
                        mul(interval(anchor[3 * i + j]),
                            add(rate[j], add(mul(c1, first_cross[j]), mul(c2, second_cross[j])))));
            near(hull(x.spatial_rotation_radians_per_second[i]), omega);
        }
        for (std::size_t axis = 0; axis < 3; ++axis) {
            CAPTURE(node, axis, current.state.velocity().time.step);
            const auto position =
                interval(current.state.placement().ends[node].origin_metres[axis]);
            const auto velocity = hull(x.translation_metres_per_second[axis]);
            near(velocity,
                 derivative(position, interval(last.placement().ends[node].origin_metres[axis]),
                            interval(oldest.placement().ends[node].origin_metres[axis])));
            near(hull(acceleration.translation_metres_per_second_squared[axis]),
                 derivative(velocity, hull(y.translation_metres_per_second[axis]),
                            hull(z.translation_metres_per_second[axis])));
            near(hull(acceleration.spatial_rotation_radians_per_second_squared[axis]),
                 derivative(hull(x.spatial_rotation_radians_per_second[axis]),
                            hull(y.spatial_rotation_radians_per_second[axis]),
                            hull(z.spatial_rotation_radians_per_second[axis])));
            if (node == 1) {
                const auto& observed =
                    std::get<io::ScaledTwoWord>(observation.world_components[axis]);
                near(m::scale(enclosed_linear::word_enclosure(
                                  aero::detail::DoubleWord{observed.high, observed.low}, work),
                              m::exponent(observed.exponent2)),
                     position);
            }
        }
    }
}

using WorldPoint = std::array<c::BeamMassInterval, 3>;

void verify_material_samples(const c::CaseBeamLoadedFirst& first, std::span<WorldPoint> output) {
    namespace m = aero::detail::p1;
    namespace en = coupling::detail::enclosed_linear;
    m::Work work{0, 100'000, {}};
    const auto one = m::integer(1);
    const auto tolerance = m::divide(one, m::integer(1'000'000'000'000), work);
    const auto interval = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto& nodes = first.state.placement().ends;
    // World relative rotation R1 R0^T. Recover tan(angle/4) times the
    // rotation axis from its trace and skew part, independently of Log/Exp.
    const auto rotation = [&](std::size_t i, std::size_t j) {
        m::Interval value{};
        for (std::size_t k = 0; k < 3; ++k)
            value = m::add(value,
                           m::multiply(interval(nodes[1].rotation[3 * i + k]),
                                       interval(nodes[0].rotation[3 * j + k]), work),
                           work);
        return value;
    };
    auto trace = one;
    for (std::size_t i = 0; i < 3; ++i)
        trace = m::add(trace, rotation(i, i), work);
    const auto cosine = m::scale(m::square_root(trace, work), -1);
    const auto denominator = m::scale(m::multiply(cosine, m::add(one, cosine, work), work), 2);
    WorldPoint tangent{}, left{}, right{};
    auto squared = one;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        tangent[i] =
            m::divide(m::subtract(rotation(k, j), rotation(j, k), work), denominator, work);
        squared = m::add(squared, m::multiply(tangent[i], tangent[i], work), work);
        left[i] = interval(nodes[0].origin_metres[i]);
        right[i] = interval(nodes[1].origin_metres[i]);
    }
    const auto hull = [&](const auto& word) {
        return m::Interval{interval(word.lower).lower, interval(word.upper).upper};
    };
    const auto add = [&](const auto& a0, const auto& a1) { return m::add(a0, a1, work); };
    const auto sub = [&](const auto& a0, const auto& a1) { return m::subtract(a0, a1, work); };
    const auto mul = [&](const auto& a0, const auto& a1) { return m::multiply(a0, a1, work); };
    const auto dot = [&](const WorldPoint& a0, const WorldPoint& a1) {
        return add(add(mul(a0[0], a1[0]), mul(a0[1], a1[1])), mul(a0[2], a1[2]));
    };
    const auto cross = [&](const WorldPoint& x, const WorldPoint& y, std::size_t i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        return sub(mul(x[j], y[k]), mul(x[k], y[j]));
    };
    WorldPoint left_rate{}, right_rate{}, spin_sum{}, spin_difference{}, tangent_rate{};
    const auto& velocity = first.state.velocity().ends;
    for (std::size_t i = 0; i < 3; ++i) {
        left_rate[i] = hull(velocity[0].translation_metres_per_second[i]);
        right_rate[i] = hull(velocity[1].translation_metres_per_second[i]);
        const auto w0 = hull(velocity[0].spatial_rotation_radians_per_second[i]);
        const auto w1 = hull(velocity[1].spatial_rotation_radians_per_second[i]);
        spin_sum[i] = add(w1, w0);
        spin_difference[i] = sub(w1, w0);
    }
    // For the relative unit quaternion q=(c,u), q'=(w1 q - q w0)/2
    // in world axes. Differentiate t=u/(1+c), without differencing time samples.
    const auto factor = m::divide(cosine, add(one, cosine), work);
    for (std::size_t i = 0; i < 3; ++i)
        tangent_rate[i] =
            m::scale(add(add(mul(factor, spin_difference[i]), cross(spin_sum, tangent, i)),
                         mul(tangent[i], dot(tangent, spin_difference))),
                     -1);
    // Solve (I + R_half) (x_mid - x0) = x1 - x0 by the Cayley
    // transform, then differentiate the resulting midpoint formula.
    const auto midpoint = [&](const WorldPoint& a0, const WorldPoint& a1, const WorldPoint& v0,
                              const WorldPoint& v1) {
        WorldPoint chord{}, rate{}, point{}, speed{};
        for (std::size_t i = 0; i < 3; ++i) {
            chord[i] = sub(a1[i], a0[i]);
            rate[i] = sub(v1[i], v0[i]);
        }
        for (std::size_t i = 0; i < 3; ++i) {
            point[i] = m::scale(sub(add(a0[i], a1[i]), cross(tangent, chord, i)), -1);
            speed[i] = m::scale(
                sub(sub(add(v0[i], v1[i]), cross(tangent, rate, i)), cross(tangent_rate, chord, i)),
                -1);
        }
        return std::pair{point, speed};
    };
    const auto [middle, middle_rate] = midpoint(left, right, left_rate, right_rate);
    // Differentiate t' once more, using the physical acceleration solved
    // at this endpoint, not the algorithmic derivative of the BDF velocity.
    const auto& physical = first.endpoint.physical.physical_world;
    const auto& a0 = physical[0].translation_metres_per_second_squared;
    const auto& a1 = physical[1].translation_metres_per_second_squared;
    const auto& alpha0 = physical[0].spatial_rotation_radians_per_second_squared;
    const auto& alpha1 = physical[1].spatial_rotation_radians_per_second_squared;
    WorldPoint chord{}, rate{}, acceleration_difference{}, spin_sum_rate{}, spin_difference_rate{};
    for (std::size_t i = 0; i < 3; ++i) {
        chord[i] = sub(right[i], left[i]);
        rate[i] = sub(right_rate[i], left_rate[i]);
        acceleration_difference[i] = sub(a1[i], a0[i]);
        spin_difference_rate[i] = sub(alpha1[i], alpha0[i]);
        spin_sum_rate[i] = add(alpha1[i], alpha0[i]);
    }
    const auto projection = dot(tangent, spin_difference);
    const auto projection_rate =
        add(dot(tangent_rate, spin_difference), dot(tangent, spin_difference_rate));
    const auto factor_rate = m::scale(mul(sub(factor, one), projection), -1);
    WorldPoint tangent_second{}, middle_acceleration{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto linear =
            add(mul(factor_rate, spin_difference[i]), mul(factor, spin_difference_rate[i]));
        const auto angular =
            add(cross(spin_sum_rate, tangent, i), cross(spin_sum, tangent_rate, i));
        const auto radial = add(mul(tangent_rate[i], projection), mul(tangent[i], projection_rate));
        tangent_second[i] = m::scale(add(add(linear, angular), radial), -1);
    }
    for (std::size_t i = 0; i < 3; ++i) {
        const auto curve =
            add(add(cross(tangent_second, chord, i), m::scale(cross(tangent_rate, rate, i), 1)),
                cross(tangent, acceleration_difference, i));
        middle_acceleration[i] = m::scale(sub(add(a0[i], a1[i]), curve), -1);
    }
    const auto root = m::square_root(squared, work);
    const auto half = add(one, root);
    const auto half_rate = m::divide(dot(tangent, tangent_rate), root, work);
    for (std::size_t i = 0; i < 3; ++i) {
        tangent[i] = m::divide(tangent[i], half, work);
        tangent_rate[i] = m::divide(sub(tangent_rate[i], mul(tangent[i], half_rate)), half, work);
    }
    const auto [quarter, quarter_rate] = midpoint(left, middle, left_rate, middle_rate);
    const auto [third, third_rate] = midpoint(middle, right, middle_rate, right_rate);
    const std::array expected{quarter,     middle,     third,      left_rate, quarter_rate,
                              middle_rate, third_rate, right_rate, a0,        middle_acceleration,
                              a1};
    REQUIRE(output.size() == expected.size());
    for (std::size_t i = 0; i < expected.size(); ++i) {
        const auto& sample = first.observations.values()[i];
        if (!sample) {
            FAIL("missing centerline observation");
            return;
        }
        CHECK(sample->observation.value() == i + 1);
        CHECK(sample->quantity == (i < 3   ? c::CaseBeamPointQuantity::Position
                                   : i < 8 ? c::CaseBeamPointQuantity::Velocity
                                           : c::CaseBeamPointQuantity::Acceleration));
        for (std::size_t axis = 0; axis < 3; ++axis) {
            CAPTURE(i, axis);
            const auto& x = std::get<io::ScaledTwoWord>(sample->world_components[axis]);
            const auto words = en::word_enclosure(aero::detail::DoubleWord{x.high, x.low}, work);
            const auto error = en::finite_word(x.radius);
            const m::Interval enclosed{m::subtract(words, error, work).lower,
                                       m::add(words, error, work).upper};
            output[i][axis] = m::scale(enclosed, m::exponent(x.exponent2));
            const auto difference = m::subtract(output[i][axis], expected[i][axis], work);
            CHECK(m::compare(m::absolute(difference).upper, tolerance.lower) < 0);
        }
    }
}

// One- and four-element members of large_bending_two_axes_three_slenderness.
// The trial is prescribed, not an accepted dynamic step.
struct BendSection {
    const char* height;
    const char* shear;
    const char* torsion;
};
constexpr std::array bend_sections{
    BendSection{"0.1", "0.01666666666666666666666666666666667", "4.573633542401426e-5"},
    BendSection{"0.01", "0.001666666666666666666666666666666667", "6.45658370790638e-8"},
    BendSection{"0.0001", "0.00001666666666666666666666666666666667", "6.664565837079065e-14"}};

void prescribe_bend_reference(a::JsonToken& input, const BendSection& section, bool chain) {
    const auto tip = a::parse(chain ? "[0.25,0,0]" : "[1,0,0]");
    auto& member = input.field("model").field("beams").elements.front();
    member.field("nodes").elements[1].set("origin", tip);
    member.field("coordinate").set("length", a::parse(chain ? "0.25" : "1"));
    auto rectangle = a::parse(
        R"({"kind":"rectangle","sides":[1,0.2],"young":1000000,"poisson":0.3,"density":2.3,"effective_shear":[1,1],"torsion":1,"warping":"free"})");
    rectangle.field("sides").elements.front() = a::parse(section.height);
    for (auto& value : rectangle.field("effective_shear").elements)
        value = a::parse(section.shear);
    rectangle.set("torsion", a::parse(section.torsion));
    member.set("section", std::move(rectangle));
    input.field("analysis").set("loads", a::array());
    auto& nodes = input.field("initial")
                      .field("state")
                      .field("beams")
                      .elements.front()
                      .field("nodes")
                      .elements;
    for (auto& node : nodes) {
        node.set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,1]]"));
        node.set("linear_velocity", a::parse("[0,0,0]"));
        node.set("angular_velocity", a::parse("[0,0,0]"));
    }
    nodes[1].set("position", tip);
    input.field("observations")
        .elements.front()
        .field("point")
        .set("coordinates", a::parse(chain ? "[0.13,0,0]" : "[0.63,0,0]"));
}

// Parametrise each prescribed node by tan(kappa*s/2) rounded to 30
// decimal places. This yields exact orthogonal rotations, even past pi.
void place_bend_node(c::CaseBeamReferenceEndpoint& tip, const R& angle, std::size_t axis,
                     std::string_view half_angle_tangent, core::ResourcePlan& plan) {
    const auto tangent = exact_decimal(half_angle_tangent);
    const auto square = take(tangent.multiply(tangent, exact_limits, plan));
    const auto denominator = take(q("1").add(square, exact_limits, plan));
    const auto ratio = [&](const R& x) { return take(x.divide(denominator, exact_limits, plan)); };
    const auto sine = ratio(take(tangent.add(tangent, exact_limits, plan)));
    const auto cosine = ratio(take(q("1").subtract(square, exact_limits, plan)));

    const auto transverse = 3 - axis;
    const auto oriented = axis == 1 ? take(R{}.subtract(sine, exact_limits, plan))
                                    : take(sine.clone(exact_limits, plan));

    tip.rotation[0] = take(cosine.clone(exact_limits, plan));
    tip.rotation[4 * transverse] = take(cosine.clone(exact_limits, plan));
    tip.rotation[3 * transverse] = take(oriented.clone(exact_limits, plan));
    tip.rotation[transverse] = take(R{}.subtract(oriented, exact_limits, plan));
    tip.origin_metres[0] = take(sine.divide(angle, exact_limits, plan));
    tip.origin_metres[transverse] = take(
        take(oriented.multiply(tangent, exact_limits, plan)).divide(angle, exact_limits, plan));
}

constexpr std::array half_tangents{
    "0", "0.630437673835884766852611429300", "2.092571276372179004423733981235",
    "-8.529773993911653209272999783778", "-1.238627616224096475286573358483"};

void verify_pure_bend(
    const io::SiCase& source, const c::CaseBeamReference& beam,
    const c::CaseBeamConstitutiveReference& law, const c::case_clock_detail::Grid& clock,
    c::CaseBeamMassGenerations generations, const c::CaseBeamLoadedInitial& initial,
    const c::CaseFlowClockLimits& clock_limits, const structure::detail::BeamLogPrecision& log,
    const c::CaseBeamMassLimits& mass, c::CaseBeamInertiaWorkspace& workspace,
    core::ResourcePlan& plan, const BendSection& section, std::size_t axis, bool chain) {
    namespace m = aero::detail::p1;
    namespace sd = structure::detail;
    CAPTURE(section.height, axis);
    const auto angle = chain ? q("9", "2") : q("9", "5");
    const auto count = chain ? std::size_t{4} : std::size_t{1};
    const auto& ref = take(beam.view()).get();
    m::Work work{0, 100000, {}};
    const auto from = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto hull = [&](const sd::BeamLogInterval& x) {
        return m::Interval{from(x.lower).lower, from(x.upper).upper};
    };
    const auto mul = [&](const m::Interval& x, const m::Interval& y) {
        return m::multiply(x, y, work);
    };
    const auto div = [&](const m::Interval& x, const m::Interval& y) {
        return m::divide(x, y, work);
    };
    const auto sub = [&](const m::Interval& x, const m::Interval& y) {
        return m::subtract(x, y, work);
    };
    const auto sq = [&](const m::Interval& x) { return mul(x, x); };
    const auto zero = m::integer(0), one = m::integer(1);
    const auto kappa = from(angle);
    const auto small = from(exact_decimal("1e-8"));
    const auto h = from(exact_decimal(section.height)), b = from(exact_decimal("0.2"));
    const auto axial = mul(m::integer(1000000), mul(b, h));
    const auto shear = div(mul(m::integer(25), axial), m::integer(78));
    const auto torsion =
        mul(div(m::integer(5000000), m::integer(13)), from(exact_decimal(section.torsion)));
    const std::array stiffness{axial,
                               shear,
                               shear,
                               torsion,
                               div(mul(axial, sq(b)), m::integer(12)),
                               div(mul(axial, sq(h)), m::integer(12))};
    const auto moment = mul(kappa, stiffness[axis + 3]);
    const auto twice_energy = mul(moment, kappa);
    const auto length = from(ref.material_length_metres);
    const auto station = chain ? q("13", "25") : q("63", "100");
    std::optional<c::CaseBeamStepTrial> previous;
    c::CaseBeamMassRow right{};
    auto energy = zero;
    // Only the test identifies node i+1 with the next element's node i+1.
    // The Case still owns one straight, unloaded member of length 1/count.
    for (std::size_t element = 0; element < count; ++element) {
        CAPTURE(element);
        auto nodes = take(c::prepare_case_beam_cold_start_nodes(source, beam, limits, plan));
        for (std::size_t n = 0; n < 2; ++n) {
            const auto tangent = chain ? half_tangents.at(element + n)
                                       : (n == 0 ? "0" : "1.260158217550339137134575485396");
            place_bend_node(nodes[n].pose, angle, axis, tangent, plan);
        }
        auto trial = take(c::CaseBeamStepTrial::begin(
            initial.state(), core::TrialId{2 + element}, core::NumericalGeneration{2 + element},
            beam, generations, {clock.stamp, 0, 1, aero::detail::pchip::RequestedSide::Left},
            std::move(nodes), core::Precision::TwoWord, limits, plan, &clock));
        const auto stage = take(c::CaseBeamInertiaNewton::prepare_first(
            beam, trial.placement(), generations, clock, trial.trial(), trial.velocity(),
            initial.state(), initial.physical(), clock_limits, log, limits, mass, plan, source));
        const auto response =
            take(stage.apply_structure(trial.trial(), generations, law, {}, mass, workspace));
        const auto sample =
            take(stage.centerline_motion(trial.trial(), generations, station, mass, workspace));
        const auto& ends = trial.placement().ends;
        const auto twist = take(sd::qualify_beam_reference_log(
            {ends[0].rotation, ends[0].origin_metres}, {ends[1].rotation, ends[1].origin_metres},
            ref.material_length_metres, ref.section.envelope, sd::BeamTubeShape::Rectangle, log,
            limits, plan));
        for (std::size_t i = 0; i < 3; ++i) {
            CHECK(m::compare(m::absolute(sub(div(hull(twist.translation_metres[i]), length),
                                             i == 0 ? one : zero))
                                 .upper,
                             small.lower) <= 0);
            CHECK(m::compare(m::absolute(sub(div(hull(twist.rotation_radians[i]), length),
                                             i == axis ? kappa : zero))
                                 .upper,
                             small.lower) <= 0);
        }
        // In element three this is s=0.5+0.13=0.63 m. Compare world position,
        // not an offset from the local start. The omitted terms at |x|<=4.5
        // are bounded by 4.5^58/58! < 4e-41 for both trigonometric series.
        const auto x = mul(kappa, mul(length, m::add(m::integer(static_cast<std::int64_t>(element)),
                                                     from(station), work)));
        auto sn = x, cs = one, sn_term = x, cs_term = one;
        for (std::int64_t j = 2; j <= 56; j += 2) {
            sn_term = div(mul(sn_term, sq(x)), m::integer(-j * (j + 1)));
            cs_term = div(mul(cs_term, sq(x)), m::integer(-j * (j - 1)));
            sn = m::add(sn, sn_term, work);
            cs = m::add(cs, cs_term, work);
        }
        const std::array expected{div(sn, kappa), axis == 2 ? div(sub(one, cs), kappa) : zero,
                                  axis == 1 ? div(sub(cs, one), kappa) : zero};
        auto distance = zero;
        for (std::size_t i = 0; i < 3; ++i)
            distance =
                m::add(distance,
                       sq(sub(m::add(from(ends[0].origin_metres[i]), sample.offset_metres[i], work),
                              expected[i])),
                       work);
        CHECK(m::compare(
                  m::add(m::square_root(distance, work), from(exact_decimal("1e-29")), work).upper,
                  from(exact_decimal("1e-10")).lower) < 0);
        energy = m::add(energy, response.stored_energy_joules, work);
        const auto check_balance = [&](std::size_t n, const c::CaseBeamMassRow& row,
                                       const m::Interval& expected_couple) {
            auto dual = zero;
            for (std::size_t i = 0; i < 3; ++i) {
                auto force = zero;
                for (std::size_t j = 0; j < 3; ++j)
                    force = m::add(
                        force, mul(from(ends[n].rotation[3 * j + i]), row.world_newtons[j]), work);
                const auto torque = i == axis ? expected_couple : zero;
                dual = m::add(dual, div(sq(force), stiffness[i]), work);
                dual = m::add(
                    dual, div(sq(sub(row.right_chart_newton_metres[i], torque)), stiffness[i + 3]),
                    work);
            }
            CHECK(m::compare(div(dual, twice_energy).upper, sq(small).lower) <= 0);
        };
        check_balance(0, response.ends[0], sub(zero, moment));
        check_balance(1, response.ends[1], moment);
        if (previous) {
            const auto& parent = previous->placement();
            REQUIRE(parent.ends[1].origin_metres == ends[0].origin_metres);
            REQUIRE(parent.ends[1].rotation == ends[0].rotation);
            REQUIRE(parent.chart_anchors[1] == trial.placement().chart_anchors[0]);
            // These Cartesian forces and fixed-chart moments are now conjugate
            // to the same virtual displacement and rotation at the shared node.
            c::CaseBeamMassRow assembled{};
            for (std::size_t i = 0; i < 3; ++i) {
                assembled.world_newtons[i] =
                    m::add(right.world_newtons[i], response.ends[0].world_newtons[i], work);
                assembled.right_chart_newton_metres[i] =
                    m::add(right.right_chart_newton_metres[i],
                           response.ends[0].right_chart_newton_metres[i], work);
            }
            check_balance(0, assembled, zero);
        }
        right = response.ends[1];
        previous.emplace(std::move(trial));
    }
    CHECK(m::compare(m::absolute(sub(div(m::scale(energy, 1), twice_energy), one)).upper,
                     small.lower) <= 0);
}

void verify_patch(const io::SiCase& source, const c::CaseBeamReference& beam,
                  const c::CaseBeamConstitutiveReference& law,
                  const c::case_clock_detail::Grid& clock, c::CaseBeamMassGenerations generations,
                  const c::CaseBeamLoadedInitial& initial,
                  const c::CaseFlowClockLimits& clock_limits,
                  const structure::detail::BeamLogPrecision& log, const c::CaseBeamMassLimits& mass,
                  c::CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan) {
    namespace m = aero::detail::p1;
    namespace sd = structure::detail;
    m::Work work{0, 100000, {}};
    const auto& ref = take(beam.view()).get();
    const auto from = [&](const R& x) {
        return c::case_pg_intervals::rational(x, limits.algebra.maximum_value_bits, work);
    };
    const auto near = [&](const m::Interval& value, const m::Interval& expected) {
        const auto delta = m::absolute(m::subtract(value, expected, work));
        CAPTURE(c::enclosed_linear::outward_word(delta.upper));
        CHECK(m::compare(delta.upper, from(exact_decimal("1e-10")).lower) < 0);
    };
    for (const bool twist : {false, true}) {
        CAPTURE(twist);
        auto nodes = take(c::prepare_case_beam_cold_start_nodes(source, beam, limits, plan));
        auto& tip = nodes[1].pose;
        if (twist) {
            // tan(0.02 / 2), rounded to 30 places. Rational Cayley rotation about x.
            const auto t = exact_decimal("0.010000333346667206371076724102");
            const auto t2 = take(t.multiply(t, exact_limits, plan));
            const auto den = take(q("1").add(t2, exact_limits, plan));
            tip.rotation[4] =
                take(take(q("1").subtract(t2, exact_limits, plan)).divide(den, exact_limits, plan));
            tip.rotation[8] = take(tip.rotation[4].clone(exact_limits, plan));
            tip.rotation[7] =
                take(take(t.add(t, exact_limits, plan)).divide(den, exact_limits, plan));
            tip.rotation[5] = take(R{}.subtract(tip.rotation[7], exact_limits, plan));
        } else {
            tip.origin_metres[0] = q("51", "50");
        }
        const std::uint64_t id = twist ? 3 : 2;
        const auto trial = take(c::CaseBeamStepTrial::begin(
            initial.state(), core::TrialId{id}, core::NumericalGeneration{id}, beam, generations,
            {clock.stamp, 0, 1, aero::detail::pchip::RequestedSide::Left}, std::move(nodes),
            core::Precision::TwoWord, limits, plan, &clock));
        const auto stage = take(c::CaseBeamInertiaNewton::prepare_first(
            beam, trial.placement(), generations, clock, trial.trial(), trial.velocity(),
            initial.state(), initial.physical(), clock_limits, log, limits, mass, plan, source));
        const auto response =
            take(stage.apply_structure(trial.trial(), generations, law, {}, mass, workspace));
        const auto& ends = trial.placement().ends;
        const auto increment = take(sd::qualify_beam_reference_log(
            {ends[0].rotation, ends[0].origin_metres}, {ends[1].rotation, ends[1].origin_metres},
            ref.material_length_metres, ref.section.envelope, sd::BeamTubeShape::Rectangle, log,
            limits, plan));
        const auto strain = from(q("1", "50"));
        const auto zero = m::integer(0);
        const auto torque =
            m::multiply(from(q("100000", "13")), from(exact_decimal("4.573633542401426e-5")), work);
        const auto load = twist ? torque : m::integer(400);
        near(response.stored_energy_joules, m::divide(load, m::integer(100), work));
        for (std::size_t k = 0; k < 3; ++k) {
            CAPTURE(k);
            const auto hull = [&](const sd::BeamLogInterval& v) {
                return m::Interval{from(v.lower).lower, from(v.upper).upper};
            };
            near(m::subtract(hull(increment.translation_metres[k]), m::integer(k == 0 ? 1 : 0),
                             work),
                 !twist && k == 0 ? strain : zero);
            near(hull(increment.rotation_radians[k]), twist && k == 0 ? strain : zero);
            for (std::size_t end = 0; end < 2; ++end) {
                CAPTURE(end);
                const auto signed_load = end == 0 ? m::subtract(zero, load, work) : load;
                near(response.ends[end].world_newtons[k], !twist && k == 0 ? signed_load : zero);
                near(response.ends[end].right_chart_newton_metres[k],
                     twist && k == 0 ? signed_load : zero);
            }
        }
        if (twist) {
            const auto recovered = m::divide(response.ends[1].right_chart_newton_metres[0],
                                             from(q("100000", "13")), work);
            test::beam_section::verify_torsion(c::enclosed_linear::outward_word(recovered.upper));
        }
    }
}

struct OriginResponse {
    using I = c::BeamMassInterval;
    I energy{};
    std::array<I, 12> force{};
    std::array<I, 144> tangent{}, mass{};
    std::array<I, 36> section_mass{};
};

void set_origin_case(a::JsonToken& input, bool shifted) {
    input.field("analysis").set("loads", a::array());
    auto& member = input.field("model").field("beams").elements.front();
    auto& section = member.field("section");
    auto& nodes = input.field("initial")
                      .field("state")
                      .field("beams")
                      .elements.front()
                      .field("nodes")
                      .elements;
    for (auto& node : nodes) {
        node.set("linear_velocity", a::parse("[0,0,0]"));
        node.set("angular_velocity", a::parse("[0,0,0]"));
    }
    nodes[1].set("rotation", a::parse("[[1,0,0],[0,0.8,-0.6],[0,0.6,0.8]]"));
    nodes[1].set("position", a::parse(shifted ? "[1.8,0.15,-0.05]" : "[1.8,0.1,-0.05]"));
    member.set("initial_strain",
               a::parse(shifted ? "[0,0.0006,0.0008,0.02,0,0]" : "[0,0,0,0.02,0,0]"));
    if (!shifted)
        return;
    // Fixed section offset a = (0,.04,-.03). Current tip R*a = (0,.05,0).
    member.field("nodes").elements[0].set("origin", a::parse("[0,0.04,-0.03]"));
    member.field("nodes").elements[1].set("origin", a::parse("[1.75,0.04,-0.03]"));
    nodes[0].set("position", a::parse("[0,0.04,-0.03]"));
    section.set("center", a::parse("[0,0.01,0.06]"));
    section.set("envelope", a::parse("[0.1025,0.0925]"));
    section.set("source", a::string("same-eccentric-beam-shifted-section-origin"));
    section.set("stiffness", a::parse(R"([[50,0,0,0,1.5,2],[0,40,0,-1.2,0,0],[0,0,30,-1.2,0,0],
        [0,-1.2,-1.2,20.084,0,0],[1.5,0,0,0,15.045,0.06],[2,0,0,0,0.06,10.08]])"));
}

void probe_origin(OriginResponse& out, const io::SiCase& source, const c::CaseBeamReference& beam,
                  const c::CaseBeamConstitutiveReference& law,
                  const c::case_clock_detail::Grid& clock, c::CaseBeamMassGenerations generations,
                  const c::CaseBeamLoadedInitial& initial,
                  const c::CaseFlowClockLimits& clock_limits,
                  const structure::detail::BeamLogPrecision& log, const c::CaseBeamMassLimits& mass,
                  c::CaseBeamInertiaWorkspace& workspace, core::ResourcePlan& plan,
                  const core::Model& model) {
    namespace m = aero::detail::p1;
    using Side = aero::detail::pchip::RequestedSide;
    const auto& section = take(beam.view()).get().section;
    m::Work work{0, 10000, {}};
    for (std::size_t i = 0; i < 36; ++i) {
        REQUIRE_FALSE(section.spatial_inertia[i].times_pi);
        out.section_mass[i] = c::case_pg_intervals::rational(
            section.spatial_inertia[i].rational, limits.algebra.maximum_value_bits, work);
    }
    const auto nodes = [&] {
        return take(c::prepare_case_beam_cold_start_nodes(source, beam, limits, plan));
    };
    const auto trial = take(c::CaseBeamStepTrial::initial(
        model, core::TrialId{2}, core::NumericalGeneration{2}, beam, generations,
        {clock.stamp, 0, 0, Side::Right}, nodes(), core::Precision::TwoWord, limits, plan));
    const auto evaluate = [&](const c::CaseBeamInitialDenseScales* dense,
                              const std::array<c::BeamMassInterval, 12>* seed) {
        return take(c::CaseBeamInertiaNewton::evaluate_initial(
            source, beam, law, trial.placement(), generations, clock, trial.trial(),
            trial.velocity(), {}, clock_limits, log, limits, mass, workspace, plan, dense, nullptr,
            seed));
    };
    c::CaseBeamInitialDenseScales scales{};
    scales.acceleration.fill(m::integer(1));
    const auto physical = evaluate(&scales, nullptr);
    if (!physical.dense_mass) {
        FAIL("missing dense mass in the shifted-origin check");
        return;
    }
    REQUIRE(physical.dense_mass->row_major.size() == 144);
    std::ranges::copy(physical.dense_mass->row_major.values(), out.mass.begin());
    const auto component = [](const auto& rows, std::size_t i) {
        const auto& end = rows[i / 6];
        return i % 6 < 3 ? end.world_newtons[i % 3] : end.right_chart_newton_metres[i % 3];
    };
    for (std::size_t j = 0; j < 12; ++j) {
        CAPTURE(j);
        std::array<c::BeamMassInterval, 12> unit{};
        unit[j] = m::integer(1);
        const auto response = evaluate(nullptr, &unit);
        if (!response.stationary_tangent) {
            FAIL("missing stationary tangent column in the shifted-origin check");
            return;
        }
        out.force[j] = component(physical.residual_at_zero_acceleration, j);
        for (std::size_t i = 0; i < 12; ++i)
            out.tangent[12 * i + j] = component(*response.stationary_tangent, i);
    }
    // Sample stored energy at this same pose. No transient force is used.
    const auto step = take(c::CaseBeamStepTrial::begin(
        initial.state(), core::TrialId{3}, core::NumericalGeneration{3}, beam, generations,
        {clock.stamp, 0, 1, Side::Left}, nodes(), core::Precision::TwoWord, limits, plan, &clock));
    const auto stage = take(c::CaseBeamInertiaNewton::prepare_first(
        beam, step.placement(), generations, clock, step.trial(), step.velocity(), initial.state(),
        initial.physical(), clock_limits, log, limits, mass, plan, source));
    out.energy = take(stage.apply_structure(step.trial(), generations, law, {}, mass, workspace))
                     .stored_energy_joules;
}

enum class FreeSeries : std::uint8_t {
    First,
    Continuous,
    Chart,
    UnequalChart,
    Material,
    Shifted,
    Bending,
    BendChain,
    Patch,
    Origin,
    OriginShift
};

void check_loaded_beam_endpoints(FreeSeries series, std::span<WorldPoint> positions = {},
                                 std::size_t section_index = 0,
                                 OriginResponse* origin_response = nullptr) {
    const bool interior = series == FreeSeries::Material || series == FreeSeries::Shifted;
    const bool chain = series == FreeSeries::BendChain;
    const bool bending = series == FreeSeries::Bending || chain;
    const bool prescribed = bending || series == FreeSeries::Patch;
    const bool continue_series =
        !origin_response && series != FreeSeries::First && !interior && !prescribed;
    const bool chart = series == FreeSeries::Chart || series == FreeSeries::UnequalChart;
    namespace linear = numerics::linear;
    namespace pchip = aero::detail::pchip;
    const BeamAlgebraicConsumer consumer;
    std::ifstream fixture_file(UVLAS_BEAM_LOADED_FIRST_FIXTURE);
    REQUIRE(fixture_file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{fixture_file}, {}});
    if (origin_response)
        set_origin_case(input, series == FreeSeries::OriginShift);
    if (prescribed)
        prescribe_bend_reference(input, bend_sections.at(section_index), chain);
    if (interior) {
        extend_beam_observations(input, {"0.001953125", "0.001953125", "0.001953125", "0.001953125",
                                         "0.001953125", "0.001953125", "0.001953125"});
        extend_beam_observations(input, {"0.001953125", "0.001953125", "0.001953125"});
        auto& samples = input.field("observations").elements;
        samples[0].field("point").set("coordinates", a::parse("[0.4375,0,0]"));
        samples[1].field("point").set("coordinates", a::parse("[0.875,0,0]"));
        samples[2].field("point").set("coordinates", a::parse("[1.3125,0,0]"));
        constexpr std::array stations{"[0,0,0]", "[0.4375,0,0]", "[0.875,0,0]", "[1.3125,0,0]",
                                      "[1.75,0,0]"};
        for (std::size_t i = 0; i < stations.size(); ++i) {
            samples[i + 3].field("point").set("coordinates", a::parse(stations[i]));
            samples[i + 3].set("quantity", a::string("velocity"));
        }
        for (std::size_t i = 0; i < 3; ++i) {
            samples[i + 8].field("point").set("coordinates", a::parse(stations[2 * i]));
            samples[i + 8].set("quantity", a::string("acceleration"));
        }
        if (series == FreeSeries::Shifted) {
            auto& reference =
                input.field("model").field("beams").elements.front().field("nodes").elements;
            auto& current = input.field("initial")
                                .field("state")
                                .field("beams")
                                .elements.front()
                                .field("nodes")
                                .elements;
            reference[0].set("origin", a::parse("[2,-1,3]"));
            reference[1].set("origin", a::parse("[3.75,-1,3]"));
            current[0].set("position", a::parse("[2,-1,3]"));
            current[1].set("position", a::parse("[3.765625,-0.96875,3.015625]"));
        }
    }
    if (continue_series) {
        // The former two-step Case allowed 420 s. The complete three-step
        // Release interval uses the same 210 s per step in its aggregate budget.
        input.field("resources").set("maximum_wall_seconds", a::parse("630"));
        extend_beam_observations(input, {"0.00390625", "0.005859375"});
        if (chart) {
            auto spans = a::parse(R"([
              {"start":0,"end":0.001953125,"step":0.001953125,"restart":"initial"},
              {"start":0.001953125,"end":0.00390625,"step":0.001953125,"restart":"chart_change"},
              {"start":0.00390625,"end":0.005859375,"step":0.001953125,"restart":"chart_change"}])");
            if (series == FreeSeries::UnequalChart)
                spans.elements.back().set("step", a::parse("0.0009765625"));
            input.field("analysis").set("intervals", std::move(spans));
        }
    }
    configure_beam_wall_budget(input);
    const auto source = checked_case_root(input);
    const auto& source_case = take(source.source_case()).get();
    const auto capacity =
        take(source_case.root()).resources.record().maximum_memory_bytes.unsigned_value();
    core::ResourcePlan plan{capacity};
    const auto beam = take(
        c::prepare_case_beam_reference_input(source, 1, BeamSectionSymmetry::Exact, limits, plan));
    const core::AcceptancePlan assessments{
        {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
         {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
         {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
         {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
    const auto model =
        take(c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits, {{256, 100000, budget, 10000}, linear::EstimateAdmission{budget}}, 100},
        chart ? 3U : 1U,
        3};
    const auto clock =
        take(c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan));
    const auto width = take(R::from_decimal("1e-35", exact_limits, plan));
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    const c::CaseBeamMassLimits mass{768, 70'000'000, {}};
    const auto law = take(c::CaseBeamConstitutiveReference::prepare(
        beam, {generations.reference, generations.precision}, log, limits, mass, plan));
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    std::array<double, 12> scale{};
    scale.fill(1.);
    std::array<linear::UnitDimensions, 12> acceleration_units{}, force_units{};
    for (std::size_t i = 0; i < 12; ++i) {
        acceleration_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, -2, 0, 0, 0, 0};
        force_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 2), 1, -2, 0, 0, 0, 0};
    }
    const linear::Context context{
        {model.fingerprint(), model.generation(), generations.reference, generations.chart,
         core::SparsityGeneration{4}, core::NumericalGeneration{1}, core::ScaleGeneration{6},
         generations.precision, core::Precision::Binary64, core::WakePolicyGeneration{8},
         core::TimeIntervalGeneration{9}, core::BackendGeneration{10}},
        core::TrialId{1},
        core::ScopeId{12},
        core::ScopeId{13},
        0.};
    const c::CaseBeamEndpointBalanceRequest recovery{
        {scale, scale, acceleration_units, force_units, context},
        {linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, consumer},
        {linear::Norm::Infinity, 1e-12, 0., 1e-12, core::ObservationId{20},
         core::ObservationId{21}},
        {12, 1, 5, 5, linear::EstimateAdmission{1U << 20U}},
        {1e-12, 1e-12, 5e-13, 0.},
        core::RhsGeneration{32},
        100'000,
        c::J1EndpointRefinement{core::RhsGeneration{33}, core::NumericalGeneration{34}}};
    const auto initial = take(c::CaseBeamLoadedInitial::initialize(
        source, beam, law, clock, generations, model,
        {core::TrialId{1}, core::NumericalGeneration{1}, core::AcceptedStateId{1}}, clock_limits,
        log, limits, mass, recovery, workspace, plan));
    REQUIRE(initial.physical().physical.original_residual.size() == 12);
    CHECK(initial.physical().supports.target == initial.state().placement().target);
    if (origin_response) {
        probe_origin(*origin_response, source, beam, law, clock, generations, initial, clock_limits,
                     log, mass, workspace, plan, model);
        return;
    }
    if (series == FreeSeries::Patch) {
        verify_patch(source, beam, law, clock, generations, initial, clock_limits, log, mass,
                     workspace, plan);
        return;
    }
    if (bending) {
        for (std::size_t axis = 1; axis <= 2; ++axis)
            verify_pure_bend(source, beam, law, clock, generations, initial, clock_limits, log,
                             mass, workspace, plan, bend_sections.at(section_index), axis, chain);
        return;
    }
    auto correction = recovery;
    std::array<linear::UnitDimensions, 12> chart_units{};
    for (std::size_t i = 0; i < chart_units.size(); ++i)
        chart_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, 0, 0, 0, 0, 0};
    correction.scales.unknown_units = chart_units;
    const auto run = [&](const c::CaseFlowClockLimits& allowed) {
        return c::run_case_beam_loaded_interval(source, beam, law, clock, generations, initial,
                                                allowed, log, limits, mass, correction, recovery,
                                                workspace, plan);
    };
    const auto original = initial.state().accepted().payload();
    const std::vector<std::byte> unchanged{original.begin(), original.end()};
    if (series == FreeSeries::UnequalChart) {
        const auto invalid = run(clock_limits);
        REQUIRE_FALSE(invalid);
        CHECK(invalid.error().code == core::FailureCode::InvalidInput);
        CHECK(std::ranges::equal(initial.state().accepted().payload(), unchanged));
        return;
    }
    auto insufficient = clock_limits;
    insufficient.maximum_steps_per_interval = series == FreeSeries::Continuous ? 2 : 0;
    const auto rejected = run(insufficient);
    REQUIRE_FALSE(rejected);
    CHECK(rejected.error().code == core::FailureCode::ResourceExceeded);
    CHECK(std::ranges::equal(initial.state().accepted().payload(), unchanged));
    // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
    std::stop_source stop;
    stop.request_stop();
    auto stopped_geometry = limits;
    auto stopped_mass = mass;
    stopped_geometry.cancellation = stop.get_token();
    stopped_mass.cancellation = stop.get_token();
    const auto interrupted = c::run_case_beam_loaded_interval(
        source, beam, law, clock, generations, initial, clock_limits, log, stopped_geometry,
        stopped_mass, correction, recovery, workspace, plan);
    REQUIRE_FALSE(interrupted);
    CHECK(interrupted.error().code == core::FailureCode::Cancelled);
    CHECK(std::ranges::equal(initial.state().accepted().payload(), unchanged));
    auto advanced = run(clock_limits);
    if (!advanced)
        FAIL("Loaded beam interval failed with " << static_cast<int>(advanced.error().code));
    const auto interval = take(std::move(advanced));
    CHECK(std::ranges::equal(initial.state().accepted().payload(), unchanged));
    const auto history = interval.history.values();
    const auto samples = interval.observations.values();
    REQUIRE(history.size() == (continue_series ? 3 : 1));
    REQUIRE(samples.size() == (interior ? 11 : history.size()));
    for (std::size_t i = 0; i < samples.size(); ++i) {
        const auto index = interior ? std::size_t{0} : i;
        const auto& slot = history[index];
        const auto& sample = samples[i];
        if (!slot || !sample) {
            FAIL("missing interval state or observation");
            return;
        }
        const auto& local = std::visit(
            [&](const auto& step) -> const auto& {
                CHECK(step.state.velocity().time.step == (chart ? 1 : index + 1));
                CHECK(step.state.velocity().time.interval == (chart ? i : 0));
                return step.observations.values()[i];
            },
            *slot);
        if (!local) {
            FAIL("missing accepted observation");
            return;
        }
        CHECK(sample->observation.value() == i + 1);
        CHECK(sample->quantity == local->quantity);
        for (std::size_t axis = 0; axis < 3; ++axis) {
            const auto& x = std::get<io::ScaledTwoWord>(sample->world_components[axis]);
            const auto& y = std::get<io::ScaledTwoWord>(local->world_components[axis]);
            CHECK(x.high == y.high);
            CHECK(x.low == y.low);
            CHECK(x.radius == y.radius);
            CHECK(x.exponent2 == y.exponent2);
        }
    }
    const auto retained = [&](std::size_t index) -> const c::CaseBeamLoadedStep& {
        const auto& step = history[index];
        if (!step)
            throw std::runtime_error("missing accepted step");
        return *step;
    };
    const auto& result = std::get<c::CaseBeamLoadedFirst>(retained(0));
    CHECK(result.state.accepted().id().value() == 2);
    CHECK(result.state.history().velocity.predecessor ==
          initial.state().history().velocity.accepted);
    CHECK(result.endpoint.physical.supports.target == result.state.placement().target);
    REQUIRE(result.endpoint.physical.physical.original_residual.size() == 12);
    for (const auto& row : result.endpoint.physical.physical.original_residual.values())
        CHECK(row.has_value());
    for (const auto upper : result.qualification_upper)
        CHECK(upper <= 1.);
    REQUIRE(result.observations.size() == samples.size());
    if (interior) {
        verify_material_samples(result, positions);
        return;
    }
    const auto& first_point = result.observations.values().front();
    if (!first_point) {
        FAIL("missing beam observation");
        return;
    }
    for (const auto& scalar : first_point->world_components)
        CHECK(std::holds_alternative<io::ScaledTwoWord>(scalar));
    if (!continue_series)
        return;

    const auto& second = std::get<c::CaseBeamLoadedBdf2>(retained(1));
    CHECK(second.state.accepted().id().value() == 3);
    CHECK(second.state.history().velocity.predecessor == result.state.history().velocity.accepted);
    CHECK(second.endpoint.algorithmic.target == second.state.placement().target);
    CHECK(second.endpoint.supports.target == second.state.placement().target);
    REQUIRE(second.endpoint.physical.original_residual.size() == 12);
    for (const auto& row : second.endpoint.physical.original_residual.values())
        CHECK(row.has_value());
    for (const auto upper : second.qualification_upper)
        CHECK(upper <= 1.);
    REQUIRE(second.observations.size() == 3);
    CHECK_FALSE(second.observations.values().back());
    CHECK_FALSE(second.observations.values().front());
    const auto& second_point = second.observations.values()[1];
    if (!second_point) {
        FAIL("missing beam observation");
        return;
    }
    for (const auto& scalar : second_point->world_components)
        CHECK(std::holds_alternative<io::ScaledTwoWord>(scalar));

    const auto& third = std::get<c::CaseBeamLoadedBdf2>(retained(2));
    CHECK(third.state.accepted().id().value() == 4);
    CHECK(third.state.history().velocity.predecessor == second.state.history().velocity.accepted);
    CHECK(third.state.velocity().time.side == pchip::RequestedSide::Left);
    CHECK(third.total_iterations == second.total_iterations + third.iterations);
    REQUIRE(third.observations.size() == 3);
    CHECK_FALSE(third.observations.values()[0]);
    CHECK_FALSE(third.observations.values()[1]);
    const auto& third_point = third.observations.values()[2];
    if (!third_point) {
        FAIL("missing third beam observation");
        return;
    }
    for (const auto upper : third.qualification_upper)
        CHECK(upper <= 1.);
    if (chart) {
        REQUIRE(interval.boundaries.size() == 2);
        const std::array states{&initial.state(), &result.state, &second.state, &third.state};
        for (std::size_t i = 0; i < 2; ++i) {
            const auto& change = interval.boundaries.values()[i];
            if (!change) {
                FAIL("missing chart boundary");
                return;
            }
            const auto& record = std::get<c::CaseBeamChartChange>(*change);
            CHECK(record.older == states[i]->history().velocity.accepted);
            CHECK(record.parent == states[i + 1]->history().velocity.accepted);
            CHECK(record.chart.value() == generations.chart.value() + i + 1);
            const auto& next = states[i + 2]->placement();
            CHECK(next.generations.chart == record.chart);
            for (std::size_t node = 0; node < 2; ++node) {
                const auto& anchor = states[i + 1]->placement().ends[node].rotation;
                CHECK(anchor != states[i]->placement().ends[node].rotation);
                CHECK(next.chart_anchors[node] == anchor);
            }
        }
    }
    verify_free_beam_history(initial.state(), result.state, second, *second_point);
    verify_free_beam_history(result.state, second.state, third, *third_point);
}
} // namespace

TEST_CASE("A loaded free beam qualifies its actual first Newton endpoint",
          "[.beam-loaded-startup][V-BEAM][J1-D01][J1-D03][J1-D06][J1-D08][N4-05][verification]") {
    check_loaded_beam_endpoints(FreeSeries::First);
}

a::JsonToken weld_input(const BendSection& section, bool chain, std::size_t count = 4) {
    std::ifstream file(UVLAS_BEAM_LOADED_FIRST_FIXTURE);
    REQUIRE(file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{file}, {}});
    auto force = input.field("analysis").field("loads").elements.front();
    prescribe_bend_reference(input, section, true);
    for (auto& scale : input.field("numerics").field("scales").elements)
        if (scale.field("kind").text() == "physical_layout_policy")
            scale.set(
                "constraint",
                a::parse(
                    R"({"kind":"physical","position":{"kind":"values","values":[1,1,1]},"orientation":{"kind":"values","values":[1,1,1]},"multiplier_work_scale":1,"reaction_force":[1,1,1],"reaction_moment":[1,1,1]})"));
    auto& model = input.field("model");
    auto& beams = model.field("beams").elements;
    auto& states = input.field("initial").field("state").field("beams").elements;
    const auto beam = beams.front(), state = states.front();
    beams.clear();
    states.clear();
    constexpr auto identity = "[[1,0,0],[0,1,0],[0,0,1]]";
    constexpr auto quarter = "[[0,-1,0],[1,0,0],[0,0,1]]";
    constexpr auto reverse = "[[0,1,0],[-1,0,0],[0,0,1]]";
    const auto append = [&](const char* id, const char* start, const char* end,
                            const char* rotation) {
        beams.push_back(beam);
        states.push_back(state);
        beams.back().set("id", a::string(id));
        states.back().set("beam", a::string(id));
        for (std::size_t n = 0; n < 2; ++n) {
            auto& node = beams.back().field("nodes").elements[n];
            auto& pose = states.back().field("nodes").elements[n];
            node.set("rotation", a::parse(rotation));
            pose.set("rotation", a::parse(rotation));
            node.set("origin", a::parse(n == 0 ? start : end));
            pose.set("position", a::parse(n == 0 ? start : end));
        }
    };
    auto& joints = model.field("joints").elements;
    const auto weld = [&](const char* first, const char* first_end, const char* second,
                          const char* second_end, const char* origin, const char* rotation) {
        auto edge = a::parse(
            R"({"kind":"weld","id":"1","first":{"kind":"beam","id":"1"},"second":{"kind":"beam","id":"2"},"relative":{}})");
        edge.set("id", a::string(std::to_string(joints.size() + 1)));
        edge.field("first").set("id", a::string(first));
        edge.field("second").set("id", a::string(second));
        edge.set("first_end", a::string(first_end));
        edge.set("second_end", a::string(second_end));
        edge.field("relative").set("origin", a::parse(origin));
        edge.field("relative").set("rotation", a::parse(rotation));
        joints.push_back(std::move(edge));
    };
    if (chain) {
        const auto coordinate = [&](std::size_t i) {
            return std::to_string(static_cast<double>(i) / static_cast<double>(count));
        };
        for (std::size_t i = 0; i < count; ++i) {
            const auto first = std::to_string(i + 1);
            const auto start = "[" + coordinate(i) + ",0,0]";
            const auto end = "[" + coordinate(i + 1) + ",0,0]";
            append(first.c_str(), start.c_str(), end.c_str(), identity);
            beams.back().field("coordinate").set("length", a::parse(coordinate(1)));
            if (i > 0)
                weld(std::to_string(i).c_str(), "end", first.c_str(), "start", "[0,0,0]", identity);
        }
        input.field("observations")
            .elements.front()
            .field("point")
            .set("coordinates", a::parse("[0.01,0,0]"));
    } else {
        append("1", "[0.75,0,0]", "[1,0,0]", identity);
        append("2", "[1,1,0]", "[1,1.25,0]", quarter);
        append("3", "[1,1,0]", "[1,1.25,0]", quarter);
        append("4", "[0.75,0,0]", "[1,0,0]", identity);
        weld("1", "end", "2", "start", "[0,1,0]", quarter);
        weld("2", "start", "3", "start", "[0,0,0]", identity);
        weld("3", "start", "1", "end", "[-1,0,0]", reverse);
        weld("4", "end", "1", "end", "[0,0,0]", identity);
        force.field("target").field("target").set("id", a::string("2"));
        force.field("series").set("value", a::parse("[1,0,0]"));
        input.field("analysis").field("loads").elements.push_back(std::move(force));
    }
    return input;
}

enum class WeldCheck : std::uint8_t {
    Normal,
    Invalid,
    Shift,
    Resources,
    BodyCouple,
    Stretch,
    Stretched,
    Solve,
    MemberLoads,
    MixedLoads,
    ForwardPair,
    ReversePair,
    ReverseMiddle,
    ReverseJunction,
    BadWeldFrame,
    WrongLoadOwner,
    WrongOrder,
    Bend,
    BendBranch,
    BendJunction,
    Transverse,
    IterationLimit,
    InitialAcceleration,
    WeldTime,
    ParticleTime,
    PlanarTime,
    ParticleBend,
    RigidBend,
    RigidRestart,
    SpinningTip,
    MismatchedSpin,
    Preload,
    SidePreload,
    Compression,
    Follower,
    Curved,
    CompressionModes,
    Damping,
    Spectrum,
    ParticleSpectrum,
    RigidSpectrum,
    RotatedRigidSpectrum,
    ParticleInvalid,
    ParticleUnsupported,
    RestChain,
    BrokenChain,
    ChangedLast,
    WrongClamp,
    SpinStep,
    SpinEvent,
    SpinChart,
    ColdMismatch,
    Unsupported
};
// Independent Cartesian diagonal of the *uncondensed* planar Hessian.
// Differentiate the SE(3) strain energy with positions held fixed when
// rotating either end. Neither the condensed tangent nor a finite difference
// is an admissible weight for the original force residual.
void check_tip_balance(const c::CaseBeamChainEquilibrium& result, std::size_t axis) {
    namespace m = aero::detail::p1;
    using I = m::Interval;
    m::Work work{0, 1'000'000, {}};
    const auto from = [&](const R& r) {
        return c::case_pg_intervals::rational(r, limits.algebra.maximum_value_bits, work);
    };
    const auto add = [&](const I& x, const I& y) { return m::add(x, y, work); };
    const auto sub = [&](const I& x, const I& y) { return m::subtract(x, y, work); };
    const auto mul = [&](const I& x, const I& y) { return m::multiply(x, y, work); };
    const auto div = [&](const I& x, const I& y) { return m::divide(x, y, work); };
    const auto sq = [&](const I& x) { return mul(m::absolute(x), m::absolute(x)); };
    const auto one = m::integer(1);
    const auto pi = m::pi_constant(work);
    const auto count = result.trials.size();
    const auto length = div(one, m::integer(static_cast<std::int64_t>(count)));
    const auto lateral = 3 - axis;
    const auto axial = m::integer(20000), bending = div(m::integer(50), m::integer(3));
    const auto shear =
        div(mul(from(exact_decimal("0.01666666666666666666666666666666667")), m::integer(1000000)),
            from(exact_decimal("2.6")));
    std::vector<std::array<I, 3>> diagonal(count + 1);
    I left = m::integer(0);
    for (std::size_t i = 0; i < count; ++i) {
        const auto& trial = result.trials.values()[i];
        if (!trial)
            FAIL("missing transverse beam");
        const auto& ends = trial->placement().ends;
        const auto& r = ends[1].rotation;
        const auto right = m::atan_two(from(r[axis == 1 ? 2 : 3]), from(r[0]), pi, work);
        const auto d = m::scale(sub(right, left), -1);
        const auto mid =
            m::sine_cosine(m::scale(add(left, right), -1), m::PhaseUnits::Radians, pi, work);
        const auto half = m::sine_cosine(d, m::PhaseUnits::Radians, pi, work);
        left = right;
        const auto& cs = mid.cosine;
        const auto& sn = mid.sine;
        // Inverse chord factor f = d/sin(d), g = f'/f. Each member
        // has strictly positive turning angle in this reference family.
        REQUIRE(d.lower.mantissa > 0);
        const auto f = div(d, half.sine);
        const auto cot = div(half.cosine, half.sine);
        const auto g = sub(div(one, d), cot);
        const auto w = m::scale(m::negate(mul(cot, g), work), -1);
        const auto dx = sub(from(ends[1].origin_metres[0]), from(ends[0].origin_metres[0]));
        const auto dy = sub(from(ends[axis == 1 ? 0 : 1].origin_metres[lateral]),
                            from(ends[axis == 1 ? 1 : 0].origin_metres[lateral]));
        const auto u = mul(div(f, length), add(mul(cs, dx), mul(sn, dy)));
        const auto v = mul(div(f, length), sub(mul(cs, dy), mul(sn, dx)));
        for (std::size_t j = 0; j < 2; ++j) {
            auto& k = diagonal.at(i + j);
            k[0] = add(k[0], mul(div(sq(f), length), add(mul(axial, sq(cs)), mul(shear, sq(sn)))));
            k[1] = add(k[1], mul(div(sq(f), length), add(mul(axial, sq(sn)), mul(shear, sq(cs)))));
            const auto h = m::scale(j == 0 ? m::negate(g, work) : g, -1);
            const auto du = add(mul(h, u), m::scale(v, -1)), dv = sub(mul(h, v), m::scale(u, -1));
            const auto ddu = add(mul(w, u), mul(h, v)), ddv = sub(mul(w, v), mul(h, u));
            const auto extension = mul(axial, add(sq(du), mul(sub(u, one), ddu)));
            const auto distortion = mul(shear, add(sq(dv), mul(v, ddv)));
            k[2] = add(k[2], add(div(bending, length), mul(length, add(extension, distortion))));
        }
    }
    auto norm = m::integer(0);
    const auto floor = from(exact_decimal("1e-300"));
    for (std::size_t i = 1; i <= count; ++i) {
        const auto& node = result.equilibrium.nodes.values()[2 * i - 1];
        REQUIRE(node.representative == 2 * i - 1);
        const std::array residual{node.force_newtons[0], node.force_newtons[lateral],
                                  node.moment_newton_metres[axis]};
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& weight = diagonal.at(i)[k];
            REQUIRE(m::compare(weight.lower, floor.upper) > 0);
            norm = add(norm, div(sq(residual[k]), weight));
        }
    }
    // Only the transverse force at the tip is nonzero in the external vector.
    const auto ratio_squared = div(norm, div(m::integer(36), diagonal.back()[1]));
    const auto relative = m::square_root(ratio_squared, work);
    const auto upper = c::enclosed_linear::outward_word(relative.upper);
    // Keep nonzero upper bounds visible in Catch's success report.
    std::ostringstream residual_report;
    residual_report << std::scientific << upper;
    CAPTURE(count, residual_report.str());
    CHECK(upper <= 1e-8);
}

// This independent reference stays strictly inside (-pi/2,pi/2).
// The certified atan_two primitive expects a positive sine.
c::BeamMassInterval motion_angle(const c::BeamMassInterval& sine, const c::BeamMassInterval& cosine,
                                 aero::detail::p1::Work& work) {
    namespace m = aero::detail::p1;
    REQUIRE(m::compare(cosine.lower, {}) > 0);
    if (m::exact_zero(sine))
        return m::integer(0);
    const auto angle = m::atan_two(m::absolute(sine), cosine, m::pi_constant(work), work);
    return m::compare(sine.upper, {}) < 0 ? m::negate(angle, work) : angle;
}

void verify_spin(const c::CaseBeamWeldInterval& result, WeldCheck check,
                 core::ChartGeneration first) {
    namespace m = aero::detail::p1;
    using I = m::Interval;
    m::Work work{0, 2000000, {}};
    const auto from = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto threshold = from(exact_decimal("1e-12"));
    const auto near = [&](const I& actual, const I& expected) {
        const auto difference = m::absolute(m::subtract(actual, expected, work));
        CAPTURE(c::enclosed_linear::outward_word(difference.upper));
        CHECK(m::compare(difference.upper, threshold.lower) < 0);
    };
    // beam-weld-spin-oracle.py independently solves the four torsional rows.
    constexpr std::array reference{
        std::array{"0", "0", "0", "0", "-447.20496894409937888198757763975155",
                   "1788.8198757763975155279503105590062",
                   "-0.0071428571428571428571428571428571429"},
        std::array{"0.00037346137987166996597649582674423637",
                   "0.0015663720314883272502643205189260950",
                   "0.28681833974144253386994879493957353", "1.2029737201830353282029981585352410",
                   "443.87896939347755545311446333346825", "29.473879212372374295927430475561962",
                   "-0.0060493087208655580007300078869219490"},
        std::array{"0.00094900855814922640879665737463296306",
                   "0.0025587083953303853728520166922170982",
                   "0.74063129596360542923679374008729744", "0.92274179476988361219320224290736041",
                   "475.11721606050342955691660408016980", "-445.17317704078722293901024164220552",
                   "-0.025799148194072809099956399521006075"},
        std::array{"0.0020812758344343978706050764330949782",
                   "0.0053719228901154416248727831642541630",
                   "1.1681923312334537638197755082075830", "2.3211761993341061755978002323443357",
                   "454.95574076912584687490968412309715", "844.04256438183622365124427744760378",
                   "-0.065956368632995787291199033643838842"},
        std::array{"0.0014903934870282270288567756629233086",
                   "0.0032666843164471885366694245351859793",
                   "0.76219774504908831300207198253900297", "0.90484859478739369189145383164251081",
                   "291.66588830246266970276371657183099", "-536.92136867070982070723357163863846",
                   "-0.047776167953152173062373419136217623"}};
    const bool chart = check == WeldCheck::SpinChart;
    const auto frames = result.frames.values();
    REQUIRE(frames.size() == (chart ? 3 : 4));
    using Side = aero::detail::pchip::RequestedSide;
    for (std::size_t t = 0; t < frames.size(); ++t) {
        const auto& frame = frames[t];
        const bool final = t + 1 == frames.size();
        const bool right = !chart && t == 2;
        CAPTURE(t, frame.iterations);
        const auto& ref = reference[final ? (chart                          ? 4
                                             : check == WeldCheck::SpinStep ? 2
                                                                            : 3)
                                    : t   ? 1
                                          : 0];
        REQUIRE(frame.states.size() == 2);
        REQUIRE(frame.physical.size() == 4);
        for (std::size_t i = 0; i < 2; ++i) {
            const auto& state = frame.states.values()[i];
            if (!state) {
                FAIL("missing member");
                continue;
            }
            REQUIRE(state->accepted().active());
            const auto& at = state->velocity().time;
            CHECK(at.step == ((!t || right) ? 0 : 1));
            CHECK(at.interval == (t > 1 ? 1 : 0));
            CHECK(at.side == ((!t || right) ? Side::Right : Side::Left));
            CHECK(state->placement().generations.chart.value() ==
                  first.value() + (chart && final ? 1U : 0U));
            if (t) {
                const auto& parent = frames[t - 1].states.values()[i];
                if (!parent) {
                    FAIL("missing ancestor");
                    continue;
                }
                CHECK(state->history().velocity.predecessor == parent->history().velocity.accepted);
                if (right || chart) {
                    for (std::size_t n = 0; n < 2; ++n) {
                        CHECK(state->placement().chart_anchors[n] ==
                              parent->placement().ends[n].rotation);
                        if (right) {
                            CHECK(state->placement().ends[n].rotation ==
                                  parent->placement().ends[n].rotation);
                            CHECK(state->placement().ends[n].origin_metres ==
                                  parent->placement().ends[n].origin_metres);
                            for (std::size_t j = 0; j < 3; ++j) {
                                const auto& x = state->velocity()
                                                    .ends[n]
                                                    .spatial_rotation_radians_per_second[j];
                                const auto& y = parent->velocity()
                                                    .ends[n]
                                                    .spatial_rotation_radians_per_second[j];
                                CHECK(x.lower == y.lower);
                                CHECK(x.upper == y.upper);
                            }
                        }
                    }
                }
            }
            for (std::size_t n = 0; n < 2; ++n) {
                const auto& r = state->placement().ends[n].rotation;
                const auto& rate = state->velocity().ends[n].spatial_rotation_radians_per_second;
                const auto& accel =
                    frame.physical.values()[2 * i + n].spatial_rotation_radians_per_second_squared;
                const auto expected = [&](std::size_t base) {
                    return i + n ? from(exact_decimal(ref[base + i + n - 1])) : m::integer(0);
                };
                near(motion_angle(from(r[7]), from(r[4]), work), expected(0));
                near(from(r[0]), m::integer(1));
                for (std::size_t j = 0; j < 3; ++j) {
                    near({from(rate[j].lower).lower, from(rate[j].upper).upper},
                         j ? m::integer(0) : expected(2));
                    near(accel[j], j ? m::integer(0) : expected(4));
                }
            }
        }
        for (std::size_t j = 0; j < 6; ++j)
            near(frame.reaction[j], j == 3 ? from(exact_decimal(ref[6])) : m::integer(0));
        if (!t)
            continue;
        const auto points = frame.observations.values();
        REQUIRE(points.size() == (chart ? 2 : 4));
        CHECK(points[0].has_value() == (t == 1));
        CHECK(points[1].has_value() == final);
        if (!chart) {
            CHECK(points[2].has_value() == right);
            CHECK(points[3].has_value() == !final);
        }
        // Pure torsion leaves the centreline at its reference position.
        for (std::size_t j = 0; j < points.size(); ++j) {
            const auto& point = points[j];
            if (!point)
                continue;
            CHECK(point->observation.value() == j + 1);
            CHECK(point->quantity == (j == 2 ? c::CaseBeamPointQuantity::Acceleration
                                             : c::CaseBeamPointQuantity::Position));
            for (std::size_t k = 0; k < 3; ++k) {
                const auto& x = std::get<io::ScaledTwoWord>(point->world_components[k]);
                const auto words = c::enclosed_linear::word_enclosure(
                    aero::detail::DoubleWord{x.high, x.low}, work);
                const auto radius = c::enclosed_linear::finite_word(x.radius);
                const I bound{m::subtract(words, radius, work).lower,
                              m::add(words, radius, work).upper};
                near(m::scale(bound, m::exponent(x.exponent2)),
                     j != 2 && k == 0 ? from(q("1", "100")) : m::integer(0));
            }
        }
    }
}

void check_spin_restart(const c::CaseBeamWeldFrame& left, const c::CaseBeamWeldFrame& right) {
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& l = left.states.values()[i];
        const auto& r = right.states.values()[i];
        if (!l || !r) {
            FAIL("missing step change state");
            continue;
        }
        for (std::size_t j = 0; j < 2; ++j) {
            CHECK(l->placement().ends[j].origin_metres == r->placement().ends[j].origin_metres);
            CHECK(l->placement().ends[j].rotation == r->placement().ends[j].rotation);
            const auto& a = l->velocity().ends[j];
            const auto& b = r->velocity().ends[j];
            const auto same = [](const auto& x, const auto& y) {
                CHECK(x.lower == y.lower);
                CHECK(x.upper == y.upper);
            };
            for (std::size_t k = 0; k < 3; ++k) {
                same(a.translation_metres_per_second[k], b.translation_metres_per_second[k]);
                same(a.spatial_rotation_radians_per_second[k],
                     b.spatial_rotation_radians_per_second[k]);
            }
        }
    }
}

void verify_spinning_tip(const c::CaseBeamWeldFrame& frame, bool initial) {
    namespace m = aero::detail::p1;
    namespace ref = test::spin;
    m::Work work{0, 1000000, {}};
    const auto read = [](const m::Interval& value) {
        const auto word = [](const m::Bound& bound) {
            return std::ldexp(bound.mantissa.convert_to<double>(), bound.power);
        };
        const double low = word(value.lower), high = word(value.upper);
        REQUIRE(std::isfinite(low));
        REQUIRE(std::isfinite(high));
        REQUIRE(high - low <= 1e-14 * std::max(1., std::abs(high)));
        return .5 * (low + high);
    };
    const auto from = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto hull = [&](const auto& value) {
        return read({from(value.lower).lower, from(value.upper).upper});
    };
    REQUIRE(frame.states.size() == 2);
    REQUIRE(frame.physical.size() == 4);
    std::array<ref::Matrix, 4> ends{};
    for (std::size_t k = 0; k < 4; ++k) {
        CAPTURE(k);
        const auto& member = frame.states.values()[k / 2];
        if (!member) {
            FAIL("missing member");
            continue;
        }
        const auto& pose = member->placement().ends[k % 2];
        const auto& speed = member->velocity().ends[k % 2];
        const auto& acc = frame.physical.values()[k];
        ref::Vector x{}, v{}, omega{}, a{}, alpha{};
        std::array<double, 9> rotation{};
        for (std::size_t i = 0; i < 9; ++i)
            rotation[i] = read(from(pose.rotation[i]));
        for (std::size_t i = 0; i < 3; ++i) {
            x[i] = read(from(pose.origin_metres[i]));
            v[i] = hull(speed.translation_metres_per_second[i]);
            omega[i] = hull(speed.spatial_rotation_radians_per_second[i]);
            a[i] = read(acc.translation_metres_per_second_squared[i]);
            alpha[i] = read(acc.spatial_rotation_radians_per_second_squared[i]);
            if (initial) {
                constexpr ref::Vector prescribed{2., -3., 5.};
                CHECK(std::abs(omega[i] - (k == 3 ? prescribed[i] : 0.)) < 1e-14);
                CHECK(std::abs(v[i]) < 1e-14);
            }
        }
        ends[k] = ref::pose(x, rotation, v, omega, a, alpha);
    }
    const auto coarse = ref::distributed(ends, 1);
    const auto fine = ref::distributed(ends, 2);
    const auto body = ref::body(ends.back(), .01, {.00012, .00015, .0002}, .1);
    ref::Wrench recovered{};
    for (std::size_t i = 0; i < 6; ++i) {
        recovered[i] = read(frame.reaction[i]) - fine[i];
        CAPTURE(i, coarse[i], fine[i], recovered[i], body.reaction[i]);
        CHECK(std::abs(coarse[i] - fine[i]) < 1e-13);
        CHECK(std::abs(recovered[i] - body.reaction[i]) < 1e-12);
    }
    const auto actual = ref::inferred_work(ends.back(), recovered);
    CAPTURE(actual, body.inertia_work);
    CHECK(std::abs(actual - body.inertia_work) < 1e-12);
}

void verify_planar_step(const c::CaseBeamWeldFrame& frame, WeldCheck check, bool initial = false,
                        std::size_t index = 0) {
    namespace m = aero::detail::p1;
    using I = m::Interval;
    m::Work work{0, 1000000, {}};
    const auto from = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto hull = [&](const auto& value) -> I {
        return {from(value.lower).lower, from(value.upper).upper};
    };
    const auto threshold = from(exact_decimal("1e-12"));
    const auto near = [&](const I& actual, const I& expected) {
        const auto difference = m::absolute(m::subtract(actual, expected, work));
        CAPTURE(c::enclosed_linear::outward_word(difference.upper));
        CHECK(m::compare(difference.upper, threshold.lower) < 0);
    };
    // Independently integrated in beam-weld-motion-oracle.py. The six
    // planar DOFs are repeated for displacement, speed and acceleration.
    constexpr std::array body_initial{"0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "0",
                                      "2.4123106844472794356931251992735",
                                      "-10.223642421785253557883008486939",
                                      "0",
                                      "2.2189218150810475831195362586970",
                                      "-1.0546835770386773928637035536709",
                                      "0",
                                      "-0.0088539803825133281666907451694596",
                                      "-0.00030354378872806031961394296245997"};
    constexpr std::array body_step{
        "-8.7208631280895068975735608844737e-12",   "0.0000039314610718924081171817317721396",
        "0.000010633529600086023189234565262263",   "-1.0829960769758318691316381050537e-11",
        "0.0000055046650102680255827661336544749",  "-0.0000031603299244216626601246957278647",
        "-6.6976228823727412973364947592758e-9",    "0.0030193621032133694339955700010032",
        "0.0081665507328660658093321461214179",     "-8.3174098711743887549309806468123e-9",
        "0.0042275827278858436475643906466368",     "-0.0024271333819558369229757663190001",
        "-0.0000051437743736622653163544279751238", "1.1127147530442280074620351611337",
        "11.383732173733765320508592464719",        "-0.0000063877707810619305637869931367519",
        "2.1373226274758041297696838872685",        "-1.3366966488227440604135367561566",
        "-1.7728939390428593683104487687503e-7",    "-0.040510819882439240446591088534118",
        "-0.0063274279927955335611494159787861"};
    const auto reference = (check == WeldCheck::RigidBend || check == WeldCheck::RigidRestart)
                               ? (initial ? body_initial : body_step)
                           : check == WeldCheck::ParticleBend
                               ? std::array{"-9.6086554223626307991576819174713e-7",
                                            "-0.00017761925557745244920911579470773",
                                            "-0.00054708356151458673668775651489444",
                                            "-0.000013178787619789111554883146984114",
                                            "0.0028081769493007183069652138503082",
                                            "0.012352163272879029440668067403296",
                                            "-0.00073794473643745004537530997126180",
                                            "-0.13641158828348348099260093033553",
                                            "-0.42016017524320261377619700343893",
                                            "-0.010121308891998037674150256883799",
                                            "2.1566798970629516597492842370367",
                                            "9.4864613935710946104330757657313",
                                            "-0.56674155758396163484823805792906",
                                            "-139.38464970392470740104300919127",
                                            "181.86462926945524662728890058559",
                                            "-7.7731652290544929337473972867579",
                                            "811.01935319891968091399286371757",
                                            "759.66153452458583525715124963049",
                                            "0.034262589101609526937238057716981",
                                            "-0.46104570018002774270762381868246",
                                            "0.051054610140429461002621921631716"}
                               : std::array{"-4.6162214854888016216228292542572e-7",
                                            "-0.00019678294425348729546360778040341",
                                            "-0.00060584692148542633584757701661820",
                                            "-0.000012719058948148889478135221535322",
                                            "0.0028048310546710214638264475908577",
                                            "0.012469969955518397282429622239015",
                                            "-0.00035452581008553996454063328672696",
                                            "-0.15112930118667824291605077534982",
                                            "-0.46529043570080742593093914876277",
                                            "-0.0097682372721783471192078501391276",
                                            "2.1541102499873444842187117497787",
                                            "9.5769369258381291129059498795638",
                                            "-0.27227582214569469276720636420630",
                                            "-109.00370641290459220664847461949",
                                            "740.03717782176910527866607996104",
                                            "-7.5020062250329705875516289068500",
                                            "755.76623797850089484592450723162",
                                            "392.39918770030335373151324189134",
                                            "0.015996684729673261680845709018612",
                                            "-0.19141113697797180452392055511894",
                                            "0.080128425394448320016376644587721"};
    // --tip-restart uses the same physical state on both sides of the boundary.
    constexpr std::array continuation{
        std::array{
            "-8.9282452543793685923343275009454e-11",   "0.000011521379569531522892460282124697",
            "0.000038874543760497513832903098185348",   "-1.4768234887045075932840274365719e-10",
            "0.000018716146166218059458082821014156",   "-0.0000087590124223504308449472703202420",
            "-5.9638759710469895726012308861560e-8",    "0.0048226033717823836694154033370967",
            "0.018966915297574002877893384577790",      "-1.0233016410427366482430533293297e-7",
            "0.0087372232851410114670550856766893",     "-0.0034907436977573483249518151806124",
            "-0.000038944201626091192829104882572179",  "0.61193259583838035769956608186303",
            "6.2040429980819828214660017274108",        "-0.000070072538323999600500017171510185",
            "2.3811427696331929115923697775413",        "-0.19550657675486650443580934805422",
            "-0.0000024697177211120710551336451950725", "-0.046739126853579549255696330378783",
            "-0.0089747501362998032316325142908701"},
        std::array{
            "-1.9093840712398783704569799504196e-10",   "0.000016717767681586986362541523294986",
            "0.000059413453751455405813514904327289",   "-3.4059389272399273456409621996727e-10",
            "0.000028699808983258265201857298408345",   "-0.000010793316117950907231667167547142",
            "-1.2632416637994326826093069553915e-7",    "0.0055703504542260000553370847690155",
            "0.022064308097324320643273041945127",      "-2.4514704930690364154987251314580e-7",
            "0.010966294444403250288910054439131",      "-0.0013793186275636575675258545502127",
            "-0.000082956683831265503799082200650696",  "0.84257322071420458992591963849576",
            "1.6555738413754966768901528525243",        "-0.00018433046650923984400046260305182",
            "2.2332819158102023745730471303392",        "3.3409021961949422556241802023210",
            "-0.0000058501671730515144004186731945936", "-0.044466050478504309644330318179202",
            "-0.0095430777047699719097182466553589"}};
    const auto& selected = index ? continuation.at(index - 1) : reference;
    const auto entry = [&](std::size_t i) { return from(exact_decimal(selected.at(i))); };
    REQUIRE(frame.states.size() == 2);
    REQUIRE(frame.physical.size() == 4);
    for (std::size_t k = 0; k < 4; ++k) {
        CAPTURE(k);
        const auto& slot = frame.states.values()[k / 2];
        if (!slot) {
            FAIL("missing member");
            continue;
        }
        REQUIRE(slot->accepted().active());
        const auto& pose = slot->placement().ends[k % 2];
        const auto& rate = slot->velocity().ends[k % 2];
        const auto& acceleration = frame.physical.values()[k];
        const auto node = (k + 1) / 2;
        const auto expected = [&](std::size_t j) {
            return node ? entry(j + 3 * (node - 1)) : m::integer(0);
        };
        near(m::subtract(from(pose.origin_metres[0]),
                         m::scale(m::integer(static_cast<int>(node)), -1), work),
             expected(0));
        near(from(pose.origin_metres[1]), expected(1));
        near(from(pose.origin_metres[2]), m::integer(0));
        near(motion_angle(from(pose.rotation[3]), from(pose.rotation[0]), work), expected(2));
        near(from(pose.rotation[8]), m::integer(1));
        for (std::size_t i = 0; i < 3; ++i) {
            near(hull(rate.translation_metres_per_second[i]),
                 i == 2 ? m::integer(0) : expected(6 + i));
            near(hull(rate.spatial_rotation_radians_per_second[i]),
                 i == 2 ? expected(8) : m::integer(0));
            near(acceleration.translation_metres_per_second_squared[i],
                 i == 2 ? m::integer(0) : expected(12 + i));
            near(acceleration.spatial_rotation_radians_per_second_squared[i],
                 i == 2 ? expected(14) : m::integer(0));
        }
    }
    for (std::size_t k = 0; k < 6; ++k)
        near(frame.reaction[k], k < 2 ? entry(18 + k) : k == 5 ? entry(20) : m::integer(0));
    if (initial)
        return;
    REQUIRE(frame.observations.size() == (check == WeldCheck::RigidRestart ? 3 : 1));
    for (std::size_t j = 0; j < frame.observations.size(); ++j)
        CHECK(frame.observations.values()[j].has_value() == (index == j));
    const auto& point = frame.observations.values()[index];
    if (!point) {
        FAIL("missing tip position");
        return;
    }
    CHECK(point->quantity == c::CaseBeamPointQuantity::Position);
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& x = std::get<io::ScaledTwoWord>(point->world_components[i]);
        const auto center =
            c::enclosed_linear::word_enclosure(aero::detail::DoubleWord{x.high, x.low}, work);
        const auto error = c::enclosed_linear::finite_word(x.radius);
        const I enclosure{m::subtract(center, error, work).lower,
                          m::add(center, error, work).upper};
        near(m::scale(enclosure, m::exponent(x.exponent2)),
             i == 0   ? m::add(m::integer(1), entry(3), work)
             : i == 1 ? entry(4)
                      : m::integer(0));
    }
}

void verify_rest_damping(const c::CaseBeamWeldRest& result) {
    namespace m = aero::detail::p1;
    // In the straight reference frame B gives du/dx, dv/dx-rz,
    // dw/dx+ry and the three rotation gradients. Work in twice B
    // for integer coefficients at L=1/4; the nodal multiplier is 1/16.
    using Row = std::array<std::int64_t, 30>;
    std::array<Row, 30> expected{};
    constexpr std::array<std::int64_t, 6> a{1, 2, -3, 4, -5, 6};
    for (std::size_t e = 0; e < 4; ++e) {
        if (e == 2)
            continue;
        std::array<Row, 6> b{};
        for (std::size_t d = 0; d < 6; ++d) {
            b[d][6 * e + d] = -8;
            b[d][6 * e + d + 6] = 8;
        }
        for (const auto n : {e, e + 1}) {
            b[1][6 * n + 5] = -1;
            b[2][6 * n + 4] = 1;
        }
        for (std::size_t row = 0; row < 30; ++row)
            for (std::size_t col = 0; col < 30; ++col) {
                std::int64_t x{}, y{};
                for (std::size_t d = 0; d < 6; ++d) {
                    x += a[d] * b[d][row];
                    y += a[d] * b[d][col];
                    if (e == 3)
                        expected[row][col] +=
                            static_cast<std::int64_t>(d + 1) * b[d][row] * b[d][col];
                }
                expected[row][col] += x * y;
            }
    }
    m::Work work{0, 100000, {}};
    const auto threshold = m::divide(m::integer(1), m::integer(1000000000000LL), work);
    const auto near = [&](const auto& value, const auto& reference) {
        CHECK(m::compare(m::absolute(m::subtract(value, reference, work)).upper, threshold.lower) <
              0);
    };
    const auto blocks = result.damping.values();
    REQUIRE(blocks.size() == 13);
    for (std::size_t i = 0; i < blocks.size(); ++i) {
        const auto start = 6 * (i / 3);
        for (std::size_t j = 0; j < 36; ++j) {
            const auto row = start + (i % 3 == 2 ? 6U : 0U) + j / 6;
            const auto col = start + (i % 3 == 1 ? 6U : 0U) + j % 6;
            CAPTURE(row, col);
            near(blocks[i][j], m::scale(m::integer(expected[row][col]), -4));
        }
    }
    const auto apply = [&](const Row& velocity) {
        std::array<m::Interval, 30> force{};
        for (std::size_t i = 0; i < 30; ++i)
            for (std::size_t j = 0; j < 30; ++j) {
                const auto row = i / 6, col = j / 6;
                if (row > col + 1 || col > row + 1 || !velocity[j])
                    continue;
                const auto index = 3 * std::min(row, col) + (row == col ? 0U : row < col ? 1U : 2U);
                const auto term =
                    m::multiply(blocks[index][6 * (i % 6) + j % 6], m::integer(velocity[j]), work);
                force[i] = m::add(force[i], term, work);
            }
        return force;
    };
    // Use the original rows, including the clamped end, for rigid motions.
    for (std::size_t d = 0; d < 6; ++d) {
        Row rigid{};
        for (std::size_t n = 0; n < 5; ++n) {
            rigid[6 * n + d] = 4;
            if (d == 4)
                rigid[6 * n + 2] = -static_cast<std::int64_t>(n);
            if (d == 5)
                rigid[6 * n + 1] = static_cast<std::int64_t>(n);
        }
        for (const auto& value : apply(rigid))
            near(value, m::integer(0));
    }
    constexpr Row mixed{0, 0, 0,  0, 0,  0, 1, 3, -1, -2, 1, 1, 3, 1, 2,
                        0, 2, -1, 2, -1, 4, 3, 0, 2,  4,  1, 1, 0, 2, 3};
    const auto forces = apply(mixed);
    auto power = m::integer(0);
    for (std::size_t i = 0; i < mixed.size(); ++i)
        power = m::add(power, m::multiply(m::integer(mixed[i]), forces[i], work), work);
    near(power, m::scale(m::integer(4427), -1));
}

struct TipError {
    double position{}, angle{}, force{1.}, moment{1.};
};

void check_weld_cuts(const c::CaseBeamChainEquilibrium& equilibrium,
                     std::span<const c::CaseBeamWeldMember> members,
                     const c::CaseBeamMassGenerations& generations,
                     const structure::detail::BeamLogPrecision& log,
                     const c::CaseBeamMassLimits& mass, c::CaseBeamInertiaWorkspace& workspace,
                     core::ResourcePlan& plan, const TipError& previous, TipError& current) {
    namespace m = aero::detail::p1;
    namespace en = coupling::detail::enclosed_linear;
    using Triple = std::array<m::Interval, 3>;
    const auto count = members.size();
    REQUIRE(count == equilibrium.trials.size());
    const auto& last = equilibrium.trials.values().back();
    if (!last)
        FAIL("missing free end");
    m::Work work{0, 100000, {}};
    const auto from = [&](const R& value) {
        return c::case_pg_intervals::rational(value, limits.algebra.maximum_value_bits, work);
    };
    const auto& tip = last->placement().ends[1].origin_metres;
    const auto load = m::integer(6);
    const Triple force{m::integer(0), load, m::integer(0)};
    const Triple moment{m::negate(m::multiply(from(tip[2]), load, work), work), m::integer(0),
                        m::multiply(from(tip[0]), load, work)};
    const auto norm_squared = [&](const Triple& terms) {
        auto squared = m::integer(0);
        for (const auto& term : terms) {
            const auto abs = m::absolute(term);
            squared = m::add(squared, m::multiply(abs, abs, work), work);
        }
        return squared;
    };
    const auto collect = [&](m::Bound& maximum, const Triple& actual, const Triple& expected) {
        Triple delta{};
        for (std::size_t i = 0; i < 3; ++i)
            delta[i] = m::subtract(actual[i], expected[i], work);
        const auto upper = norm_squared(delta).upper;
        if (m::compare(maximum, upper) < 0)
            maximum = upper;
    };
    m::Bound max_force{}, max_moment{};
    for (std::size_t member = 0; member < count; ++member) {
        const auto& solved = equilibrium.trials.values()[member];
        if (!solved)
            FAIL("missing equilibrium member");
        const auto& owner = members[member];
        for (const int station : {23, 51, 79}) {
            CAPTURE(member, station);
            const c::CaseBeamSectionCut cut{q(std::to_string(station), "100"),
                                            c::CaseBeamCutNormal::Increasing,
                                            {m::integer(0), m::integer(0), m::integer(0)}};
            const auto result = take(c::CaseBeamInertiaNewton::recover_section(
                owner.reference, owner.law, *solved, generations, cut, log, limits, mass, workspace,
                plan));
            REQUIRE(result.target == solved->trial().target());
            collect(max_force, result.total.world_newtons, force);
            collect(max_moment, result.total.world_newton_metres, moment);
        }
    }
    // The denominator is common to all cuts of one solved chain.
    const auto relative = [&](const m::Bound& maximum, const Triple& expected) {
        const auto ratio = m::divide({maximum, maximum}, norm_squared(expected), work);
        return en::outward_word(m::square_root(ratio, work).upper);
    };
    current.force = relative(max_force, force);
    current.moment = relative(max_moment, moment);
    CAPTURE(count, current.force, current.moment, work.used);
    CHECK(current.force < previous.force);
    CHECK(current.moment < previous.moment);
    if (count == 32) {
        CHECK(current.force < .01);
        CHECK(current.moment < .01);
    }

    // The external balance is independent. The archived discrete errors
    // additionally reject replacing recovered resultants by that balance.
    std::ifstream stream(UVLAS_BEAM_CUT_RECORD);
    REQUIRE(stream.good());
    const auto frozen = nlohmann::json::parse(stream);
    REQUIRE(frozen.at("passed").get<bool>());
    std::size_t matches = 0;
    for (const auto& row : frozen.at("records")) {
        if (row.at("case") != "nonlinear_beam_cut_wrench_vs_boundary_balance")
            continue;
        REQUIRE(row.at("no_equilibrium_correction").get<bool>());
        REQUIRE(row.at("cases").size() == 3);
        for (const auto& entry : row.at("cases")) {
            if (entry.at("n").get<std::size_t>() != count)
                continue;
            ++matches;
            CHECK(std::abs(current.force - entry.at("force_error").get<double>()) < 1.e-10);
            CHECK(std::abs(current.moment - entry.at("moment_error").get<double>()) < 1.e-10);
        }
    }
    REQUIRE(matches == 1);
}
struct LinearTip {
    std::int64_t inverse_height{};
    double relative{};
};
struct ImportedBeamCase {
    io::SiCase source;
    c::CaseNastranReferenceInputs native;
};
// Independent Cartesian positions for kappa = 4.5/m at quarter stations.
// See docs/verification/IM-02/beam-reversal/reference.py for the series.
void check_chain_order(const c::CaseBeamChainEquilibrium& solved, WeldCheck check,
                       std::size_t axis) {
    const bool bend = axis != 0;
    const int couple = axis == 1 ? 300 : axis == 2 ? -75 : 0;
    namespace m = aero::detail::p1;
    const bool reverse = check != WeldCheck::ForwardPair;
    const bool junction = check == WeldCheck::ReverseJunction;
    const std::size_t count = check == WeldCheck::ReverseMiddle ? 4 : 2;
    REQUIRE(solved.trials.size() == count);
    m::Work work{0, 100000, {}};
    const auto from = [&](const R& x) {
        return c::case_pg_intervals::rational(x, limits.algebra.maximum_value_bits, work);
    };
    constexpr std::array<std::array<std::string_view, 3>, 5> reference{{
        {"0", "0", "0"},
        {"0.20050390979979892509298136192329535572421978193690", "0",
         "-0.12640521848918529409956243490629114959095603328316"},
        {"0.17290515486398249809132592790839051573432460953560", "0",
         "-0.3618163606050531308696420127547562903975145069316"},
        {"-0.051398624978227072386306245635230256970821234884656", "0",
         "-0.43841865466209919470286354253006734218673369835182"},
        {"-0.21722891503668823453091889211080661730319589736091", "0",
         "-0.26906573320683993466232929439862897622461933352002"},
    }};
    using I = m::Interval;
    using Vec = std::array<I, 3>;
    const auto add = [&](const I& x, const I& y) { return m::add(x, y, work); };
    const auto sub = [&](const I& x, const I& y) { return m::subtract(x, y, work); };
    const auto mul = [&](const I& x, const I& y) { return m::multiply(x, y, work); };
    const auto dot = [&](const Vec& x, const Vec& y) {
        return add(add(mul(x[0], y[0]), mul(x[1], y[1])), mul(x[2], y[2]));
    };
    const auto cross = [&](const Vec& x, const Vec& y) {
        Vec z{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            z[i] = sub(mul(x[j], y[k]), mul(x[k], y[j]));
        }
        return z;
    };
    const auto close = [&](const I& x, int expected) {
        CHECK(m::compare(m::absolute(sub(x, m::integer(expected))).upper,
                         from(exact_decimal("1e-12")).lower) < 0);
    };
    const auto& rows = solved.equilibrium;
    REQUIRE(rows.nodes.size() == 2 * count);
    REQUIRE(rows.edges.size() == count - 1);
    for (std::size_t j = 0; j < 3; ++j) {
        close(from(solved.reaction_newtons[j]), !bend && j == 0 ? -20 : 0);
        close(from(solved.reaction_newton_metres[j]), j == axis ? -couple : 0);
    }
    // Physical order, independent of the material-order map used to solve.
    constexpr std::array<std::size_t, 8> flipped{0, 1, 3, 2, 5, 4, 6, 7};
    const Vec origin{m::integer(0), m::integer(-1), m::integer(-2)};
    const Vec delta{m::integer(1), m::integer(2), m::integer(-1)};
    const Vec angular{m::integer(1), m::integer(2), m::integer(1)};
    for (std::size_t physical = 0; physical < 2 * count; ++physical) {
        const auto local = reverse ? flipped[physical] : physical;
        const auto station = (physical + 1) / 2 * (4 / count);
        CAPTURE(local, physical, station);
        const auto& trial = solved.trials.values()[local / 2];
        if (!trial)
            FAIL("missing solved member");
        const auto& pose = trial->placement().ends[local % 2];
        const auto sine = bend ? mul(from(q("9", "2")), from(exact_decimal(reference[station][0])))
                               : m::integer(0);
        const auto cosine =
            bend ? add(m::integer(1),
                       mul(from(q("9", "2")), from(exact_decimal(reference[station][2]))))
                 : m::integer(1);
        const auto zero = m::integer(0);
        const auto rotation_target =
            axis == 2 ? std::array{cosine, sine, zero, sub(zero, sine), cosine,
                                   zero,   zero, zero, m::integer(1)}
                      : std::array{cosine,          zero, sine,  zero, m::integer(1), zero,
                                   sub(zero, sine), zero, cosine};
        const auto& node = rows.nodes.values()[local];
        const bool joined = physical > 0 && physical % 2 == 0;
        const auto parent = joined ? (reverse ? flipped[physical - 1] : physical - 1) : local;
        REQUIRE(node.representative == parent);
        const auto& f = node.original.world_newtons;
        const auto& tau = node.original.right_chart_newton_metres;
        Vec arm{}, world{}, body{};
        // The half-turn reverses the first two axes, leaving the third fixed.
        for (std::size_t i = 0; i < 3; ++i) {
            const auto x = from(pose.origin_metres[i]);
            const auto expected =
                bend ? from(exact_decimal(reference[station][axis == 2 && i != 0 ? 3 - i : i]))
                     : from(q(std::to_string(
                                  i == 0 ? (junction && station == 4 ? 4002 : 1001 * station) : 0),
                              "4000"));
            CHECK(m::compare(m::absolute(sub(x, expected)).upper,
                             from(exact_decimal("1e-20")).lower) < 0);
            arm[i] = sub(x, origin[i]);
            for (std::size_t j = 0; j < 3; ++j) {
                const auto rotation = from(pose.rotation[3 * i + j]);
                const auto& axis_value = rotation_target[3 * i + j];
                const auto oriented =
                    local != physical && j != 2 ? sub(zero, axis_value) : axis_value;
                CHECK(m::compare(m::absolute(sub(rotation, oriented)).upper,
                                 from(exact_decimal("1e-20")).lower) < 0);
                world[i] = add(world[i], mul(rotation, tau[j]));
                body[j] = add(body[j], mul(rotation, angular[i]));
            }
        }
        const int sign = physical + 1 == 2 * count ? 0 : physical % 2 == 0 ? -1 : 1;
        const int expected_force = bend ? 0 : 20 * sign;
        const int expected_moment = couple * sign;
        const auto offset = cross(arm, f);
        const auto spin = cross(angular, arm);
        Vec moment{}, motion{};
        for (std::size_t i = 0; i < 3; ++i) {
            moment[i] = add(world[i], offset[i]);
            motion[i] = add(delta[i], spin[i]);
            close(f[i], i == 0 ? expected_force : 0);
            const int torque = i == axis ? expected_moment : 0;
            close(world[i], torque);
            close(moment[i], i == 1   ? torque + 2 * expected_force
                             : i == 2 ? torque - expected_force
                                      : 0);
            if (node.representative == local) {
                close(node.force_newtons[i], physical == 0 && i == 0 ? expected_force : 0);
                close(node.moment_newton_metres[i], physical == 0 ? torque : 0);
            }
        }
        close(add(dot(delta, f), dot(angular, moment)),
              4 * expected_force + (axis == 2 ? 1 : 2) * expected_moment);
        close(add(dot(motion, f), dot(body, tau)),
              4 * expected_force + (axis == 2 ? 1 : 2) * expected_moment);
    }
}

void verify_weld(const a::JsonToken& input, const BendSection& section, std::size_t axis,
                 WeldCheck check = WeldCheck::Normal, TipError* previous = nullptr,
                 LinearTip* linear_tip = nullptr, pg_mixed::Chain* modal_chain = nullptr,
                 pg_mixed::Shell* shell = nullptr, const ImportedBeamCase* imported = nullptr) {
    namespace m = aero::detail::p1;
    namespace pchip = aero::detail::pchip;
    namespace linear = numerics::linear;
    CAPTURE(section.height, axis);
    const bool axial = check == WeldCheck::Stretch || check == WeldCheck::Stretched;
    const bool follower = check == WeldCheck::Follower;
    const bool mixed = follower || check == WeldCheck::MixedLoads;
    const bool member_loads = check == WeldCheck::MemberLoads;
    const bool junction = check == WeldCheck::BendJunction;
    const bool curved_case = check == WeldCheck::Curved;
    const bool bend =
        curved_case || junction || check == WeldCheck::Bend || check == WeldCheck::BendBranch;
    const bool transverse = check == WeldCheck::Transverse || check == WeldCheck::IterationLimit;
    const bool particles = check == WeldCheck::ParticleSpectrum;
    const bool rotated_tip = check == WeldCheck::RotatedRigidSpectrum;
    const bool rigid_tip = rotated_tip || check == WeldCheck::RigidSpectrum;
    const bool bad_particle =
        check == WeldCheck::ParticleInvalid || check == WeldCheck::ParticleUnsupported;
    const bool rest_chain = particles || rigid_tip || bad_particle || linear_tip ||
                            check == WeldCheck::Damping || check == WeldCheck::Spectrum ||
                            check == WeldCheck::ChangedLast || check == WeldCheck::WrongClamp ||
                            check == WeldCheck::RestChain || check == WeldCheck::BrokenChain;
    const bool torsion = check == WeldCheck::SpinStep || check == WeldCheck::SpinEvent ||
                         check == WeldCheck::SpinChart;
    const bool rigid_restart = check == WeldCheck::RigidRestart ||
                               check == WeldCheck::SpinningTip ||
                               check == WeldCheck::MismatchedSpin;
    const bool timed = torsion ||
                       (check == WeldCheck::WeldTime || check == WeldCheck::ParticleTime) ||
                       check == WeldCheck::PlanarTime || check == WeldCheck::ParticleBend ||
                       check == WeldCheck::RigidBend || rigid_restart;
    const bool dynamic = timed || rest_chain || check == WeldCheck::InitialAcceleration ||
                         check == WeldCheck::ColdMismatch;
    const bool stronger = check == WeldCheck::CompressionModes;
    const bool compression = stronger || check == WeldCheck::Compression;
    const bool preload = curved_case || follower || compression || check == WeldCheck::Preload ||
                         check == WeldCheck::SidePreload;
    const bool inspect_order = check == WeldCheck::ForwardPair || check == WeldCheck::ReversePair ||
                               check == WeldCheck::ReverseMiddle ||
                               check == WeldCheck::ReverseJunction;
    const bool solve = inspect_order || check == WeldCheck::BadWeldFrame || preload || dynamic ||
                       transverse || bend || check == WeldCheck::Solve ||
                       check == WeldCheck::Unsupported || mixed || member_loads ||
                       check == WeldCheck::WrongLoadOwner || check == WeldCheck::WrongOrder;
    std::optional<io::SiCase> direct;
    if (!imported)
        direct.emplace(checked_case_root(input));
    const auto& source = imported ? imported->source : *direct;
    const auto capacity = take(take(source.source_case()).get().root())
                              .resources.record()
                              .maximum_memory_bytes.unsigned_value();
    core::ResourcePlan plan{solve ? capacity : budget};
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits, {{256, 100000, budget, 10000}, linear::EstimateAdmission{budget}}, 100},
        (torsion || rigid_restart) ? 2U : 1U,
        3};
    const auto clock =
        take(c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan));
    const auto width = exact_decimal("1e-35");
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    const auto count = take(take(source.source_case()).get().root()).model.record().beams.size();

    // Keep the original four-member scalar allowance per block of four.
    const auto blocks = transverse ? count / 4 : 1;
    const c::CaseBeamMassLimits mass{768, 280'000'000 * blocks, {}};
    auto chain_limits = limits;
    if (transverse || dynamic)
        chain_limits.maximum_partition_visits = 100 * count;
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    std::vector<c::CaseBeamWeldMember> members;
    std::vector<core::EvaluationTarget> original;
    CAPTURE(count);
    for (std::size_t i = 0; i < count; ++i) {
        auto beam = take(
            c::prepare_case_beam_reference_input(source, i + 1, BeamSectionSymmetry::Exact, limits,
                                                 plan, imported ? &imported->native : nullptr));
        const auto& ref = take(beam.view()).get();
        auto law = take(c::CaseBeamConstitutiveReference::prepare(
            beam, {generations.reference, generations.precision}, log, limits, mass, plan));
        const core::AcceptancePlan assessments{
            {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
             {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
             {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
             {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
        const auto model = take(
            c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
        std::array<c::CaseBeamPhysicalNode, 2> nodes{};
        for (std::size_t n = 0; n < 2; ++n) {
            auto& node = nodes[n];
            for (std::size_t j = 0; j < 9; ++j)
                node.pose.rotation[j] =
                    take(ref.endpoints[n].rotation[j].clone(exact_limits, plan));
            for (std::size_t j = 0; j < 3; ++j)
                node.pose.origin_metres[j] =
                    take(ref.endpoints[n].origin_metres[j].clone(exact_limits, plan));
            if (axis != 0 && !bend && !transverse && !inspect_order)
                place_bend_node(node.pose, q("9", "2"), axis, half_tangents.at(i + n), plan);
            if (check == WeldCheck::Stretched)
                node.pose.origin_metres[0] = take(
                    node.pose.origin_metres[0].multiply(q("1001", "1000"), exact_limits, plan));
            if (check == WeldCheck::Shift && i == 1)
                node.pose.origin_metres[2] = q("1", "100");
            for (std::size_t j = 0; j < 9; ++j)
                node.anchor[j] = take(node.pose.rotation[j].clone(exact_limits, plan));
        }
        if (dynamic && check != WeldCheck::ColdMismatch)
            nodes = take(c::prepare_case_weld_member_nodes(source, beam, limits, plan));
        auto trial = take(c::CaseBeamStepTrial::initial(
            model, core::TrialId{1 + i}, core::NumericalGeneration{1}, beam, generations,
            {stamp, 0, 0, pchip::RequestedSide::Right}, std::move(nodes), core::Precision::TwoWord,
            limits, plan));
        original.push_back(trial.trial().target());
        members.push_back({std::move(beam), std::move(law), std::move(trial)});
    }
    std::vector<c::CaseBeamWeldStep> seed;
    m::Work work{0, 100000, {}};
    const auto from = [&](const R& x) {
        return c::case_pg_intervals::rational(x, limits.algebra.maximum_value_bits, work);
    };
    for (std::size_t n = 0; n < (solve ? 0 : 2 * count); ++n) {
        auto& step = seed.emplace_back(c::CaseBeamWeldStep{original[n / 2]});
        const bool dependent =
            axis != 0 || axial ? n > 0 && n % 2 == 0 : n == 2 || n == 4 || n == 7;
        if (dependent)
            continue;
        const auto& origin = members[n / 2].trial.placement().ends[n % 2].origin_metres;
        if (axial) {
            // P/(EA) = 20 / (10^6 * 0.1 * 0.2) = 0.001.
            step.translation_metres[0] = from(q(std::to_string((n + 1) / 2), "4000"));
        } else {
            // Rigid rotation of the complete structure about world x.
            step.rotation_radians[0] = m::integer(1);
            step.translation_metres[1] = m::subtract(m::integer(0), from(origin[2]), work);
            step.translation_metres[2] = from(origin[1]);
        }
    }
    const auto evaluate = [&](const auto& geometry, const auto& local) {
        return c::evaluate_case_beam_welds(source, members, generations, clock, clock_limits, log,
                                           geometry, local, workspace, plan, seed);
    };
    const auto unchanged = [&]() {
        for (std::size_t i = 0; i < members.size(); ++i)
            CHECK(members[i].trial.trial().target() == original[i]);
    };
    std::vector<double> components;
    std::vector<linear::UnitDimensions> modal_units;
    const auto modes_request = [&](const core::EvaluationTarget& first) {
        namespace eig = numerics::eigen;
        const linear::Context context{
            {first.model, first.model_generation, generations.reference, generations.chart,
             core::SparsityGeneration{4}, first.numerical_generation, core::ScaleGeneration{6},
             generations.precision, core::Precision::TwoWord, core::WakePolicyGeneration{8},
             core::TimeIntervalGeneration{9}, core::BackendGeneration{10}},
            first.trial,
            core::ScopeId{12},
            core::ScopeId{13},
            0.};
        const auto size = 6 * count + (shell ? shell->interior : 0);
        const auto order = static_cast<core::Index>(size);
        components.resize(size);
        modal_units.resize(size);
        for (std::size_t i = 0; i < components.size(); ++i) {
            modal_units[i] = {
                static_cast<std::int8_t>(i >= 6 * count || i % 6 < 3 ? 1 : 0), 0, 0, 0, 0, 0, 0};
            components[i] = i >= 6 * count || i % 6 < 3 ? 1. : 2.;
        }
        return eig::GeneralizedRequest{
            {{components, 4.},
             1.,
             modal_units,
             {0, 0, -2, 0, 0, 0, 0},
             {2, 1, 0, 0, 0, 0, 0},
             context},
            {{1e-10, core::ObservationId{20}, core::ScopeId{21}},
             {1e-8, core::ObservationId{22}, core::ScopeId{23}},
             {1e-8, core::ObservationId{24}, core::ScopeId{25}},
             eig::NotRequested{}},
            {core::Precision::TwoWord,
             linear::RetainedPrecision{core::NumericalGeneration{52}},
             {},
             nullptr},
            {order, order, {size, 0, 0, 1}, linear::EstimateAdmission{1U << 28U}},
            {},
            false};
    };
    if (shell) {
        const auto request = modes_request(original.front());
        const auto intervals = [](const auto& entries) {
            std::vector<m::Interval> result;
            result.reserve(entries.size());
            for (const double x : entries)
                result.push_back(c::enclosed_linear::finite_word(x));
            return result;
        };
        auto stiffness = intervals(shell->stiffness);
        const auto inertia = intervals(shell->mass);
        // The independently placed plate is centred at (1,0,0) on its
        // attachment face; orientation is the identity in world axes.
        structure::detail::BeamMatrix3 axes{};
        for (auto i : {0U, 4U, 8U})
            axes[i] = q("1");
        const structure::detail::BeamVector point{q("1"), {}, {}};

        const c::PgBeamRestAttachment attached{
            request.scales.context, original.back(), {axes, point},
            shell->interior,        stiffness,       inertia};
        const auto extract = [&](const auto& policy, const auto& plate) {
            return c::solve_pg_beam_rest_modes(source, members, original, generations, plate,
                                               policy, log, chain_limits, mass, 5000000, workspace,
                                               plan);
        };
        const auto reject = [&](const auto& policy, const auto& plate, core::FailureCode expected) {
            const auto rejected = extract(policy, plate);
            REQUIRE_FALSE(rejected);
            CHECK(rejected.error().code == expected);
            unchanged();
        };
        auto stale = attached;
        ++stale.endpoint.revision;
        reject(request, stale, core::FailureCode::StaleGeneration);
        const auto& other = members.back().trial.placement().ends[0];
        reject(request,
               c::PgBeamRestAttachment{request.scales.context,
                                       original.back(),
                                       {other.rotation, other.origin_metres},
                                       shell->interior,
                                       stiffness,
                                       inertia},
               core::FailureCode::StaleGeneration);
        auto other_context = attached;
        other_context.context.cache.chart = core::ChartGeneration{9};
        reject(request, other_context, core::FailureCode::StaleGeneration);
        axes[0] = q("-1");
        axes[4] = q("-1");
        reject(request, attached, core::FailureCode::StaleGeneration);
        axes[0] = q("1");
        axes[4] = q("1");
        const auto saved = stiffness.back();
        stiffness.back() = {m::integer(1).lower, {}};
        reject(request, attached, core::FailureCode::InvalidInput);
        stiffness.back() = saved;
        auto short_input = attached;
        short_input.mass = short_input.mass.subspan(1);
        reject(request, short_input, core::FailureCode::InvalidInput);
        auto limited = request;
        --limited.limits.maximum_order;
        reject(limited, attached, core::FailureCode::ResourceExceeded);
        auto loose = request;
        loose.accuracy.residual.budget = std::nextafter(1e-10, 1.);
        reject(loose, attached, core::FailureCode::InvalidInput);
        auto result = [&] {
            if (!shell->prepared)
                return extract(request, attached);
            const auto& parent = *shell->prepared;
            auto changed = parent.chart;
            changed.bytes[0] ^= std::byte{1};
            const auto stale_chart =
                parent.owner.bind(changed, request.scales.context, original.back());
            REQUIRE_FALSE(stale_chart);
            CHECK(stale_chart.error().code == core::FailureCode::StaleGeneration);
            auto old = request.scales.context;
            old.cache.matrix = core::NumericalGeneration{2};
            const auto stale_matrix = parent.owner.bind(parent.chart, old, original.back());
            REQUIRE_FALSE(stale_matrix);
            CHECK(stale_matrix.error().code == core::FailureCode::StaleGeneration);
            const auto actual =
                take(parent.owner.bind(parent.chart, request.scales.context, original.back()));
            REQUIRE(actual.interior_order == shell->interior);
            auto mixed_inertia = actual;
            mixed_inertia.mass = inertia;
            reject(request, mixed_inertia, core::FailureCode::InvalidInput);
            auto mixed_plate = actual;
            mixed_plate.stiffness = stiffness;
            reject(request, mixed_plate, core::FailureCode::InvalidInput);
            return extract(request, actual);
        }();
        unchanged();
        if (!result) {
            FAIL("Joined beam modes failure " << static_cast<int>(result.error().code) << " at "
                                              << plan.allocated_bytes());
            return;
        }
        CAPTURE(plan.allocated_bytes(), result->residual_upper, result->normalization_upper,
                result->orthogonality_upper);
        INFO("Upper bounds " << std::scientific << result->residual_upper << " "
                             << result->normalization_upper << " " << result->orthogonality_upper);
        CHECK(result->endpoint == original.back());
        CHECK(result->basis.generation() == core::NumericalGeneration{52});
        CHECK(result->eigenvalues.generation() == core::NumericalGeneration{52});
        CHECK(result->mass.generation() == attached.context.cache.matrix);
        CHECK(result->stiffness.generation() == attached.context.cache.matrix);
        CHECK(result->context == request.scales.context);
        CHECK(result->residual_upper <= 1e-10);
        CHECK(result->normalization_upper <= 1e-8);
        CHECK(result->orthogonality_upper <= 1e-8);
        const auto n = 6 * count + shell->interior;
        REQUIRE(result->mass_error.size() == n);
        REQUIRE(result->stiffness_error.size() == n);
        REQUIRE(result->free_coordinates.size() == n);
        for (std::size_t i = 0; i < n; ++i)
            CHECK(result->free_coordinates.values()[i] == i + 6);
        const auto unpack = [](const auto& data) {
            const auto& pair = std::get<numerics::TwoWord<double>>(data.storage());
            std::vector<double> words(pair.hi.values().size());
            for (std::size_t i = 0; i < words.size(); ++i)
                words[i] = pair.hi.values()[i] + pair.lo.values()[i];
            return words;
        };
        CHECK(result->shell_identity.has_value() == (shell->prepared != nullptr));
        if (shell->prepared) {
            shell->prepared->recover(*result, count);
            unchanged();
        }
        shell->eigenvalues = unpack(result->eigenvalues);
        shell->basis = unpack(result->basis);
        shell->physical_k = unpack(result->stiffness);
        shell->physical_m = unpack(result->mass);
        REQUIRE(result->damping_error.size() == n);
        CHECK(result->damping.generation() == attached.context.cache.matrix);
        shell->physical_c = unpack(result->damping);
        REQUIRE(result->clamp_reactions.size() == n);
        for (const auto& row : result->clamp_reactions.values()) {
            for (const auto& part : {row.force_newtons, row.moment_newton_metres})
                for (const auto& value : part)
                    shell->reactions.push_back(
                        std::ldexp(value.lower.mantissa.convert_to<double>(), value.lower.power));
        }
        return;
    }
    if (check == WeldCheck::Spectrum || particles || rigid_tip) {
        const auto request = modes_request(original.front());
        const auto extract = [&](const auto& policy, const auto& ids) {
            return c::solve_case_weld_rest_modes(source, members, ids, generations, policy, log,
                                                 chain_limits, mass, 5000000, workspace, plan);
        };
        auto above_ceiling = request;
        above_ceiling.accuracy.residual.budget = std::nextafter(1e-10, 1.);
        const auto invalid = extract(above_ceiling, original);
        REQUIRE_FALSE(invalid);
        CHECK(invalid.error().code == core::FailureCode::InvalidInput);
        auto stale = original;
        ++stale.back().revision;
        const auto wrong = extract(request, stale);
        REQUIRE_FALSE(wrong);
        CHECK(wrong.error().code == core::FailureCode::StaleGeneration);
        auto limited = request;
        --limited.limits.maximum_results;
        const auto clipped = extract(limited, original);
        REQUIRE_FALSE(clipped);
        CHECK(clipped.error().code == core::FailureCode::ResourceExceeded);
        unchanged();
        const auto modes = extract(request, original);
        unchanged();
        if (!modes) {
            FAIL("Weld rest modes failure " << static_cast<int>(modes.error().code) << " at "
                                            << plan.allocated_bytes());
            return;
        }
        CAPTURE(plan.allocated_bytes(), modes->residual_upper, modes->normalization_upper,
                modes->orthogonality_upper);
        REQUIRE(modes->free_coordinates.size() == 6 * count);
        for (std::size_t i = 0; i < 6 * count; ++i)
            CHECK(modes->free_coordinates.values()[i] == i + 6);
        CHECK(modes->residual_upper <= request.accuracy.residual.budget);
        CHECK(modes->normalization_upper <= 1e-8);
        CHECK(modes->orthogonality_upper <= 1e-8);
        const auto& values = std::get<numerics::TwoWord<double>>(modes->eigenvalues.storage());
        REQUIRE(values.hi.values().size() == 6 * count);
        const auto& basis = std::get<numerics::TwoWord<double>>(modes->basis.storage());
        REQUIRE(basis.hi.values().size() == 36 * count * count);
        const test::weld_spectrum::Reference<50> reference(count, particles, rigid_tip);
        const test::weld_spectrum::Reference<75> refined(count, particles, rigid_tip);
        if (particles || rigid_tip) {
            namespace en = coupling::detail::enclosed_linear;
            const auto& assembly = modes->original;
            REQUIRE(assembly.added_particles.size() == (particles ? 2 * count : 0));
            REQUIRE(assembly.tip_body.has_value() == rigid_tip);
            if (assembly.tip_body) {
                const auto& body = *assembly.tip_body;
                CHECK(body.mass_id == 19);
                CHECK(body.beam == 4);
                CHECK(body.mass_kg == q("1", "50000"));
                CHECK(body.centre_metres[0] == q("1", "10"));
                CHECK(std::ranges::equal(body.source.values(), std::string_view{"tip"}));
            }
            CHECK(assembly.evaluations == 1);
            for (std::size_t k = 0; k < assembly.added_particles.size(); ++k) {
                const auto& row = assembly.added_particles.values()[k];
                CHECK(row.mass_id == k + 1);
                CHECK(row.beam == k / 2 + 1);
                CHECK(row.member == k / 2);
                CHECK(row.station_metres == q("1", k % 2 ? "4" : "16"));
                CHECK(row.mass_kg == q("1", k % 2 ? "50000" : "25000"));
                CHECK(std::ranges::equal(row.source.values(),
                                         std::string_view{k % 2 ? "end" : "quarter"}));
            }
            REQUIRE(assembly.mass.size() == 3 * count + 1);
            for (std::size_t k = 0; k < assembly.mass.size(); ++k) {
                const auto node = k / 3;
                for (std::size_t r = 0; r < 6; ++r)
                    for (std::size_t col = 0; col < 6; ++col) {
                        // A quarter turn around world z only transforms translations.
                        // Right rotation components remain in the end frame.
                        const auto row = rotated_tip && r < 2 ? 1 - r : r;
                        const auto column = rotated_tip && col < 2 ? 1 - col : col;
                        auto expected = reference.particle_element_mass(
                            row + (k % 3 == 2 ? 6 : 0), column + (k % 3 == 1 ? 6 : 0));
                        if (k % 3 == 0) {
                            if (node == count)
                                expected = 0;
                            if (node > 0)
                                expected += reference.particle_element_mass(row + 6, column + 6);
                        }
                        if (node == count && rigid_tip)
                            expected += reference.body_entry(row, column);
                        if (rotated_tip && ((r == 0) != (col == 0)))
                            expected = -expected;
                        const auto& actual = assembly.mass.values()[k][6 * r + col];
                        const auto delta = m::subtract(
                            actual, en::finite_word(expected.convert_to<double>()), work);
                        CAPTURE(k, r, col);
                        CHECK(en::outward_word(m::absolute(delta).upper) < 1.e-18);
                    }
            }
        } else
            CHECK(modes->original.added_particles.size() == 0);
        using ModeReal = test::weld_spectrum::Reference<75>::Real;
        ModeReal prior_upper{};
        for (std::size_t i = 0; i < 6 * count; ++i) {
            const auto lambda = values.hi.values()[i] + values.lo.values()[i];
            CAPTURE(i, lambda);
            REQUIRE(lambda > 0.);
            const ModeReal retained =
                ModeReal{values.hi.values()[i]} + ModeReal{values.lo.values()[i]};
            const auto delta = retained * ModeReal{"1e-8"};
            CHECK(prior_upper < retained - delta);
            prior_upper = retained + delta;
            reference.verify(i, values.hi.values()[i], values.lo.values()[i]);
            refined.verify(i, values.hi.values()[i], values.lo.values()[i]);
        }
        return;
    }
    if (rest_chain) {
        const auto result = c::CaseBeamWeldRest::assemble(source, members, generations, log,
                                                          chain_limits, mass, workspace, plan);
        unchanged();
        if (bad_particle) {
            REQUIRE_FALSE(result);
            const auto expected = check == WeldCheck::ParticleInvalid
                                      ? core::FailureCode::InvalidInput
                                      : core::FailureCode::Unsupported;
            CHECK(result.error().code == expected);
            return;
        }
        if (check == WeldCheck::WrongClamp || check == WeldCheck::BrokenChain) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == core::FailureCode::Unsupported);
            return;
        }
        if (!result) {
            FAIL("Rest assembly failure " << static_cast<int>(result.error().code) << " at "
                                          << plan.allocated_bytes());
            return;
        }
        CAPTURE(plan.allocated_bytes(), result->scalar_work, result->evaluations);
        const bool changed = check == WeldCheck::ChangedLast;
        const bool damping = check == WeldCheck::Damping;
        CHECK(result->evaluations == (damping ? 3U : changed ? 2U : 1U));
        REQUIRE(result->nodes.size() == 2 * count);
        REQUIRE(result->edges.size() == count - 1);
        REQUIRE(result->stiffness.size() == 3 * count + 1);
        REQUIRE(result->mass.size() == 3 * count + 1);
        for (std::size_t i = 0; i < 2 * count; ++i) {
            const auto& node = result->nodes.values()[i];
            CHECK(node.target == original[i / 2]);
            CHECK(node.representative == ((i && i % 2 == 0) ? i - 1 : i));
        }
        if (modal_chain) {
            const auto extract_blocks = [](auto matrix) {
                pg_mixed::Chain::Blocks values(matrix.size());
                const auto word = [](const m::Bound& bound) {
                    return std::ldexp(bound.mantissa.convert_to<double>(), bound.power);
                };
                for (std::size_t i = 0; i < matrix.size(); ++i)
                    for (std::size_t j = 0; j < 36; ++j) {
                        const auto& entry = matrix[i][j];
                        const auto lo = word(entry.lower), hi = word(entry.upper);
                        REQUIRE(std::isfinite(lo));
                        REQUIRE(std::isfinite(hi));
                        // The exact straight, centred section has structural
                        // zeros. Accept only a tiny enclosure containing zero
                        // or a unique binary64 projection of both endpoints.
                        if (lo <= 0 && hi >= 0) {
                            REQUIRE(hi - lo < 1e-30);
                            values[i][j] = 0.;
                        } else {
                            REQUIRE(hi == lo);
                            values[i][j] = lo;
                        }
                    }
                return values;
            };
            modal_chain->stiffness = extract_blocks(result->stiffness.values());
            modal_chain->mass = extract_blocks(result->mass.values());
            return;
        }
        if (linear_tip) {
            linear_tip->relative =
                test::beam_tip::verify(*result, count, linear_tip->inverse_height);
            return;
        }
        // Axial rows including the clamped coordinate. EA/L and rho*A*L/6
        // use independent exact SI values for each element. The last
        // member of a nonuniform chain has twice E and three times rho.
        const auto stiffness = m::integer(static_cast<std::int64_t>(200 * count));
        const auto mass_unit = from(q("23", std::to_string(300000 * count)));
        const auto bound = from(exact_decimal("1e-12"));
        for (std::size_t i = 0; i < 3 * count + 1; ++i) {
            const auto node = i / 3;
            const auto factor = [&](std::int64_t last) {
                const auto weight = [&](std::size_t e) {
                    return changed && e + 1 == count ? last : 1;
                };
                if (i % 3)
                    return weight(node);
                return (node ? weight(node - 1) : 0) + (node < count ? weight(node) : 0);
            };
            const auto near = [&](const auto& value, const auto& expected) {
                CHECK(m::compare(m::absolute(m::subtract(value, expected, work)).upper,
                                 bound.lower) < 0);
            };
            CAPTURE(i);
            near(result->stiffness.values()[i][0],
                 m::multiply(stiffness, m::integer((i % 3 ? -1 : 1) * factor(2)), work));
            near(result->mass.values()[i][0],
                 m::multiply(mass_unit, m::integer((i % 3 ? 1 : 2) * factor(3)), work));
        }
        if (damping)
            verify_rest_damping(*result);
        else if (!changed)
            test::fixed_free::verify(*result, count);
        return;
    }
    if (dynamic) {
        const auto threshold = from(exact_decimal("1e-12"));
        const c::CaseBeamInitialStateAccuracy accuracy{
            threshold, threshold,
            c::CaseBeamCaseTranslationRateScales{{m::integer(1), m::integer(1), m::integer(1)}}};
        if (timed) {
            const auto& model = members.front().trial.trial().model();
            const BeamAlgebraicConsumer consumer;
            std::array<double, 12> scale{};
            scale.fill(1.);
            std::array<linear::UnitDimensions, 12> chart_units{}, force_units{};
            for (std::size_t i = 0; i < 12; ++i) {
                chart_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, 0, 0, 0, 0, 0};
                force_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 2), 1, -2, 0, 0, 0, 0};
            }
            const linear::Context context{
                {model.fingerprint(), model.generation(), generations.reference, generations.chart,
                 core::SparsityGeneration{4}, core::NumericalGeneration{1},
                 core::ScaleGeneration{6}, generations.precision, core::Precision::Binary64,
                 core::WakePolicyGeneration{8}, core::TimeIntervalGeneration{9},
                 core::BackendGeneration{10}},
                core::TrialId{1},
                core::ScopeId{12},
                core::ScopeId{13},
                0.};
            const c::CaseBeamEndpointBalanceRequest correction{
                {scale, scale, chart_units, force_units, context},
                {linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, consumer},
                {linear::Norm::Infinity, 1e-12, 0., 1e-12, core::ObservationId{20},
                 core::ObservationId{21}},
                {12, 1, 5, 5, linear::EstimateAdmission{1U << 20U}},
                {1e-12, 1e-12, 5e-13, 0.},
                core::RhsGeneration{32},
                20'000'000,
                c::J1EndpointRefinement{core::RhsGeneration{33}, core::NumericalGeneration{34}}};
            auto too_short = clock_limits;
            too_short.maximum_steps_per_interval =
                (check == WeldCheck::WeldTime || check == WeldCheck::ParticleTime || rigid_restart)
                    ? 1
                    : 0;
            const auto rejected = c::run_case_beam_weld_interval(
                source, members, generations, clock, too_short, log, chain_limits, mass, accuracy,
                correction, workspace, plan);
            REQUIRE_FALSE(rejected);
            CHECK(rejected.error().code == core::FailureCode::ResourceExceeded);
            unchanged();
            const auto run = c::run_case_beam_weld_interval(source, members, generations, clock,
                                                            clock_limits, log, chain_limits, mass,
                                                            accuracy, correction, workspace, plan);
            unchanged();
            if (check == WeldCheck::MismatchedSpin) {
                REQUIRE_FALSE(run);
                CHECK(run.error().code == core::FailureCode::InvalidInput);
                return;
            }
            if (!run)
                FAIL("weld step failure " << static_cast<int>(run.error().code) << " at "
                                          << plan.allocated_bytes() << " bytes");
            CAPTURE(run->iterations, plan.allocated_bytes());
            if (rigid_restart) {
                const auto frames = run->frames.values();
                REQUIRE(frames.size() == 5);
                using Side = aero::detail::pchip::RequestedSide;
                constexpr std::array steps{0U, 1U, 2U, 0U, 1U};
                constexpr std::array sides{Side::Right, Side::Automatic, Side::Left, Side::Right,
                                           Side::Left};
                for (std::size_t t = 0; t < frames.size(); ++t) {
                    CAPTURE(t, frames[t].iterations);
                    if (check == WeldCheck::SpinningTip) {
                        verify_spinning_tip(frames[t], t == 0);
                        if (t == 3)
                            check_spin_restart(frames[2], frames[3]);
                    } else
                        verify_planar_step(frames[t], check, t == 0, t < 2 ? 0U : t == 4 ? 2U : 1U);
                    for (std::size_t i = 0; i < 2; ++i) {
                        const auto& member = frames[t].states.values()[i];
                        REQUIRE(member.has_value());
                        const auto& at = member->velocity().time;
                        CHECK(at.step == steps[t]);
                        CHECK(at.interval == (t < 3 ? 0U : 1U));
                        CHECK(at.side == sides[t]);
                        if (t) {
                            const auto& ancestor = frames[t - 1].states.values()[i];
                            REQUIRE(ancestor.has_value());
                            CHECK(member->history().velocity.predecessor ==
                                  ancestor->history().velocity.accepted);
                        }
                    }
                }
                return;
            }
            if (torsion) {
                verify_spin(*run, check, generations.chart);
                return;
            }
            if (check == WeldCheck::PlanarTime || check == WeldCheck::ParticleBend ||
                check == WeldCheck::RigidBend) {
                REQUIRE(run->frames.size() == 2);
                if (check == WeldCheck::RigidBend)
                    verify_planar_step(run->frames.values()[0], check, true);
                verify_planar_step(run->frames.values()[1], check);
                return;
            }
            // The axial oracles use independent velocity unknowns.
            const auto reference =
                check == WeldCheck::ParticleTime
                    ? std::array{std::array{q("0"), q("0"), q("0"), q("0"), q("-6352848", "84313"),
                                            q("24995088", "84313"), q("-9867017", "21078250")},
                                 std::array{q("226332081", "5509259661824"),
                                            q("558032139", "5509259661824"),
                                            q("678996243", "21520545554"),
                                            q("1674096417", "21520545554"),
                                            q("56162501426056104", "907230878647201"),
                                            q("-80276115459255624", "907230878647201"),
                                            q("-301179825661389959", "226807719661800250")},
                                 std::array{
                                     q("2549152035992077395", "29640568380274506682624"),
                                     q("4535072669304737505", "29640568380274506682624"),
                                     q("2776666248484114311", "115783470235447291729"),
                                     q("1596061939968652509", "115783470235447291729"),
                                     q("-1608286933254146736384", "115783470235447291729"),
                                     q("-7997256290286264957696", "115783470235447291729"),
                                     q("-102971353850842044418661", "28945867558861822932250")}}
                    : std::array{
                          std::array{q("0"), q("0"), q("0"), q("0"), q("-12000", "161"),
                                     q("48000", "161"), q("-2", "7")},
                          std::array{q("27640875", "620161473088"), q("32608875", "310080736544"),
                                     q("331690500", "9690023017"), q("782613000", "9690023017"),
                                     q("99153005046000", "1560093705737"),
                                     q("-135792020184000", "1560093705737"),
                                     q("-104403327284", "67830161119")},
                          std::array{q("247885657498470625", "3004689474239673033248"),
                                     q("224406873079230625", "1502344737119836516624"),
                                     q("1663804340602977000", "93896546069989782289"),
                                     q("660145929931842000", "93896546069989782289"),
                                     q("-2013424971845637888000", "93896546069989782289"),
                                     q("-7258550820817448448000", "93896546069989782289"),
                                     q("-317575200931829893154", "93896546069989782289")}};
            REQUIRE(run->frames.size() == reference.size());
            const auto near = [&](const m::Interval& actual, const m::Interval& expected) {
                const auto error = m::absolute(m::subtract(actual, expected, work));
                CAPTURE(c::enclosed_linear::outward_word(error.upper));
                CHECK(m::compare(error.upper, threshold.lower) < 0);
            };
            const auto frames = run->frames.values();
            for (std::size_t t = 0; t < frames.size(); ++t) {
                const auto& frame = frames[t];
                const auto& exact = reference[t];
                CAPTURE(t, frame.iterations);
                REQUIRE(frame.states.size() == 2);
                REQUIRE(frame.physical.size() == 4);
                for (const auto bound : frame.qualification)
                    CHECK(bound <= 1.);
                for (std::size_t i = 0; i < 2; ++i) {
                    const auto& slot = frame.states.values()[i];
                    if (!slot) {
                        FAIL("missing accepted member");
                        continue;
                    }
                    const auto& state = *slot;
                    REQUIRE(state.accepted().active());
                    CHECK(state.velocity().time.step == t);
                    if (t) {
                        const auto& older = frames[t - 1].states.values()[i];
                        if (!older) {
                            FAIL("missing previous member");
                            continue;
                        }
                        CHECK(state.history().velocity.predecessor ==
                              older->history().velocity.accepted);
                    }
                    for (std::size_t j = 0; j < 2; ++j) {
                        const auto index = i + j;
                        const auto& pose = state.placement().ends[j];
                        const auto& speed = state.velocity().ends[j];
                        const auto& accel = frame.physical.values()[2 * i + j];
                        for (std::size_t k = 0; k < 3; ++k) {
                            const auto value = [&](std::size_t base) {
                                return index && k == 0 ? from(exact[base + index - 1])
                                                       : m::integer(0);
                            };
                            const auto position = m::add(
                                value(0),
                                m::scale(m::integer(k == 0 ? static_cast<int>(index) : 0), -1),
                                work);
                            near(from(pose.origin_metres[k]), position);
                            const auto& rate = speed.translation_metres_per_second[k];
                            near({from(rate.lower).lower, from(rate.upper).upper}, value(2));
                            near(accel.translation_metres_per_second_squared[k], value(4));
                            near(accel.spatial_rotation_radians_per_second_squared[k],
                                 m::integer(0));
                        }
                    }
                }
                for (std::size_t j = 0; j < 6; ++j)
                    near(frame.reaction[j], j ? m::integer(0) : from(exact[6]));
                if (t == 0)
                    continue;
                REQUIRE(frame.observations.size() == 3);
                for (std::size_t j = 0; j < 3; ++j) {
                    const auto& point = frame.observations.values()[j];
                    if ((t == 1) != (j == 0)) {
                        CHECK_FALSE(point);
                        continue;
                    }
                    if (!point) {
                        FAIL("missing observation");
                        continue;
                    }
                    CHECK(point->observation.value() == j + 1);
                    CHECK(point->quantity == (j == 0   ? c::CaseBeamPointQuantity::Position
                                              : j == 1 ? c::CaseBeamPointQuantity::Velocity
                                                       : c::CaseBeamPointQuantity::Acceleration));
                    for (std::size_t k = 0; k < 3; ++k) {
                        const auto& x = std::get<io::ScaledTwoWord>(point->world_components[k]);
                        const auto words = c::enclosed_linear::word_enclosure(
                            aero::detail::DoubleWord{x.high, x.low}, work);
                        const auto radius = c::enclosed_linear::finite_word(x.radius);
                        const m::Interval bound{m::subtract(words, radius, work).lower,
                                                m::add(words, radius, work).upper};
                        const auto station =
                            m::add(from(q("1", "100")),
                                   m::divide(from(exact[0]), m::integer(50), work), work);
                        const auto expected = j == 0 ? station : from(exact[j == 1 ? 3 : 5]);
                        near(m::scale(bound, m::exponent(x.exponent2)),
                             k == 0 ? expected : m::integer(0));
                    }
                }
            }
            return;
        }
        const auto recovered =
            c::recover_case_weld_acceleration(source, members, generations, clock, clock_limits,
                                              log, chain_limits, mass, accuracy, workspace, plan);
        unchanged();
        if (check == WeldCheck::ColdMismatch) {
            REQUIRE_FALSE(recovered);
            CHECK(recovered.error().code == core::FailureCode::StaleGeneration);
            return;
        }
        if (!recovered)
            FAIL("initial chain failure " << static_cast<int>(recovered.error().code) << " at "
                                          << plan.allocated_bytes() << " bytes");
        const auto& result = *recovered;
        REQUIRE(result.world.size() == 8);
        REQUIRE(result.balance.nodes.size() == 8);
        CAPTURE(result.scalar_work);
        // Generated independently by docs/verification/IM-02/beam-weld-initial-oracle.py.
        // The first five rows are physical accelerations, the last is the clamp wrench.
        const std::array expected{
            std::array{q("0"), q("0"), q("0"), q("0"), q("0"), q("0")},
            std::array{q("-24000", "2231"), q("5573755296000", "265758894167"),
                       q("-181741780368000", "11699222970647"), q("-144000", "2231"),
                       q("440365550400000", "11699222970647"), q("16928438400000", "20442991859")},
            std::array{q("96000", "2231"), q("-49994213184000", "265758894167"),
                       q("167803277472000", "11699222970647"), q("576000", "2231"),
                       q("8946621504000000", "11699222970647"),
                       q("-443187072000000", "265758894167")},
            std::array{q("-360000", "2231"), q("-58989353760000", "265758894167"),
                       q("2466800876880000", "11699222970647"), q("-2160000", "2231"),
                       q("-46859989752000000", "11699222970647"),
                       q("-3834209520000000", "265758894167")},
            std::array{q("1344000", "2231"), q("816917514624000", "265758894167"),
                       q("-618762371904000", "508661868289"), q("8064000", "2231"),
                       q("76091065804800000", "11699222970647"),
                       q("8052267110400000", "265758894167")},
            std::array{q("-2", "97"), q("-681716742", "11554734529"),
                       q("-12851577789", "508661868289"), q("-1", "1940"),
                       q("954217008", "508661868289"), q("-12997224", "11554734529")}};
        const auto near = [&](const auto& actual, const auto& target) {
            const auto err = m::absolute(m::subtract(actual, from(target), work));
            CAPTURE(c::enclosed_linear::outward_word(err.upper));
            CHECK(m::compare(err.upper, threshold.lower) < 0);
        };
        for (std::size_t i = 0; i < 8; ++i) {
            CAPTURE(i);
            const auto& state = result.world.values()[i];
            const auto& node = result.balance.nodes.values()[i];
            CHECK(node.target == original[i / 2]);
            for (std::size_t j = 0; j < 3; ++j) {
                CAPTURE(j);
                near(state.translation_metres_per_second_squared[j], expected[(i + 1) / 2][j]);
                near(state.spatial_rotation_radians_per_second_squared[j],
                     expected[(i + 1) / 2][3 + j]);
                near(node.force_newtons[j], expected[i == 0 ? 5 : 0][j]);
                near(node.moment_newton_metres[j], expected[i == 0 ? 5 : 0][3 + j]);
            }
        }
        auto exhausted = mass;
        exhausted.maximum_scalar_work = result.scalar_work - 1;
        const auto failed = c::recover_case_weld_acceleration(source, members, generations, clock,
                                                              clock_limits, log, chain_limits,
                                                              exhausted, accuracy, workspace, plan);
        REQUIRE_FALSE(failed);
        CHECK(failed.error().code == core::FailureCode::ResourceExceeded);
        unchanged();
        return;
    }
    if (solve) {
        const auto evaluate_chain = [&]() -> core::Result<c::CaseBeamChainEquilibrium> {
            if (!preload)
                return c::solve_case_beam_chain(source, members, generations, clock, clock_limits,
                                                log, chain_limits, mass, workspace, plan);
            auto loaded =
                c::CaseBeamWeldPreload::solve(source, members, generations, clock, clock_limits,
                                              log, chain_limits, mass, workspace, plan);
            if (!loaded)
                return std::unexpected(loaded.error());
            const auto& data = loaded->view();
            CAPTURE(data.scalar_work, plan.allocated_bytes());
            CHECK(data.scalar_work > data.state.scalar_work);
            CHECK(data.scalar_work <= mass.maximum_scalar_work);
            const auto expected = std::make_unique<test::preload::Reference>();
            for (std::size_t i = 0; i < 4; ++i) {
                if (curved_case)
                    test::curved::assemble(*expected, i, axis);
                else
                    test::preload::assemble(*expected, i, stronger ? -3 : compression ? -1 : 1);
            }
            if (follower)
                test::preload::follow(*expected);
            const auto threshold = from(exact_decimal("1e-12"));
            const auto verify = [&](const auto& buffer, const auto& matrix, std::string_view name) {
                REQUIRE(buffer.size() == 13);
                for (std::size_t block = 0; block < 13; ++block)
                    for (std::size_t i = 0; i < 36; ++i) {
                        const auto row = 6 * ((block + 1) / 3) + i / 6;
                        const auto column = 6 * (block / 3 + (block % 3 == 1 ? 1U : 0U)) + i % 6;
                        const auto& entry = matrix[row][column];
                        const auto exact =
                            from(q(numerator(entry).str(), denominator(entry).str()));
                        const auto diff =
                            m::absolute(m::subtract(buffer.values()[block][i], exact, work));
                        CAPTURE(name, row, column, c::enclosed_linear::outward_word(diff.upper));
                        CHECK(m::compare(diff.upper, threshold.lower) < 0);
                    }
            };
            verify(data.stiffness, expected->stiffness, "K");
            verify(data.mass, expected->mass, "M");
            verify(data.damping, expected->damping, "C");
            std::vector<core::EvaluationTarget> solved;
            for (const auto& trial : data.state.trials.values()) {
                if (!trial)
                    FAIL("missing loaded trial");
                solved.push_back(trial->placement().target);
            }
            REQUIRE(solved.size() == 4);
            const auto request = modes_request(solved.front());
            const auto extract = [&](const auto& policy, const auto& targets) {
                return c::solve_case_weld_preload_modes(source, *loaded, targets, generations,
                                                        policy, chain_limits, mass, 5000000, plan);
            };
            if (follower || curved_case) {
                const auto nonsymmetric = extract(request, solved);
                REQUIRE_FALSE(nonsymmetric);
                CHECK(nonsymmetric.error().code == core::FailureCode::Unsupported);
            } else {
                auto stale = solved;
                stale.back() = original.back();
                const auto wrong = extract(request, stale);
                REQUIRE_FALSE(wrong);
                CHECK(wrong.error().code == core::FailureCode::StaleGeneration);
                auto wrong_context = request;
                wrong_context.scales.context.trial = original.front().trial;
                const auto previous_modes = extract(wrong_context, solved);
                REQUIRE_FALSE(previous_modes);
                CHECK(previous_modes.error().code == core::FailureCode::StaleGeneration);
                auto wrong_matrix = request;
                wrong_matrix.scales.context.cache.matrix = original.front().numerical_generation;
                const auto old_matrix = extract(wrong_matrix, solved);
                REQUIRE_FALSE(old_matrix);
                CHECK(old_matrix.error().code == core::FailureCode::StaleGeneration);
                auto above_ceiling = request;
                above_ceiling.accuracy.residual.budget = std::nextafter(1e-10, 1.);
                const auto invalid = extract(above_ceiling, solved);
                REQUIRE_FALSE(invalid);
                CHECK(invalid.error().code == core::FailureCode::InvalidInput);
                auto insufficient = request;
                --insufficient.limits.maximum_results;
                const auto reduced = extract(insufficient, solved);
                REQUIRE_FALSE(reduced);
                CHECK(reduced.error().code == core::FailureCode::ResourceExceeded);
                const auto start_bytes = plan.allocated_bytes();
                const auto modes = extract(request, solved);
                if (!modes)
                    FAIL("loaded modes failure " << static_cast<int>(modes.error().code));
                CAPTURE(plan.allocated_bytes(), modes->residual_upper, modes->normalization_upper,
                        modes->orthogonality_upper);
                CHECK(modes->residual_upper <= request.accuracy.residual.budget);
                CHECK(modes->normalization_upper <= 1.e-8);
                CHECK(modes->orthogonality_upper <= 1.e-8);
                REQUIRE(modes->original.targets.size() == 4);
                for (std::size_t i = 0; i < 4; ++i)
                    CHECK(modes->original.targets.values()[i] == solved[i]);
                REQUIRE(modes->free_coordinates.size() == 24);
                const auto& values =
                    std::get<numerics::TwoWord<double>>(modes->eigenvalues.storage());
                REQUIRE(values.hi.values().size() == 24);
                using Rat = test::preload::Q;
                const auto& basis = std::get<numerics::TwoWord<double>>(modes->basis.storage());
                REQUIRE(basis.hi.values().size() == 24 * 24);
                REQUIRE(basis.lo.values().size() == 24 * 24);
                REQUIRE(modes->clamp_reactions.size() == 24);
                const auto charged = plan.allocated_bytes() - start_bytes;
                REQUIRE(charged >= 24 * sizeof(c::CaseBeamWeldTangent));
                core::ResourcePlan short_plan{charged - 1};
                const auto short_result =
                    c::solve_case_weld_preload_modes(source, *loaded, solved, generations, request,
                                                     chain_limits, mass, 5000000, short_plan);
                REQUIRE_FALSE(short_result);
                CHECK(short_result.error().code == core::FailureCode::ResourceExceeded);
                CHECK(short_plan.remaining_bytes() == 24 * sizeof(c::CaseBeamWeldTangent) - 1);
                std::vector<test::preload::Column> expanded(24);
                for (std::size_t row = 0; row < 24; ++row) {
                    const auto dof = modes->free_coordinates.values()[row];
                    REQUIRE(dof == row + 6);
                    for (std::size_t col = 0; col < 24; ++col) {
                        const auto slot = col * 24 + row;
                        expanded[col][dof] =
                            Rat{basis.hi.values()[slot]} + Rat{basis.lo.values()[slot]};
                    }
                }
                const Rat tolerance = Rat{1} / 100000000;
                const auto negative = test::preload::below(*expected, Rat{0});
                CHECK(negative == (stronger ? 1U : 0U));
                for (std::size_t i = 0; i < 24; ++i) {
                    const Rat lambda = Rat{values.hi.values()[i]} + Rat{values.lo.values()[i]};
                    const Rat delta = abs(lambda) / 100000000;
                    CAPTURE(i, values.hi.values()[i], values.lo.values()[i]);
                    CHECK((lambda < 0) == (i < negative));
                    CHECK(test::preload::below(*expected, lambda - delta) == i);
                    CHECK(test::preload::below(*expected, lambda + delta) == i + 1);
                    const auto audit = test::preload::inspect(*expected, expanded, i, lambda);
                    CAPTURE(charged, audit.residual.convert_to<double>(),
                            audit.normalization.convert_to<double>(),
                            audit.gram_row.convert_to<double>());
                    CHECK(audit.residual <= Rat{1} / 10000000000LL);
                    CHECK(audit.normalization <= tolerance);
                    CHECK(audit.gram_row <= tolerance);
                    const auto& clamp = modes->clamp_reactions.values()[i];
                    for (std::size_t j = 0; j < 6; ++j) {
                        const auto& entry = audit.reaction[j];
                        const auto exact =
                            from(q(numerator(entry).str(), denominator(entry).str()));
                        const auto& value =
                            j < 3 ? clamp.force_newtons[j] : clamp.moment_newton_metres[j - 3];
                        const auto diff = m::absolute(m::subtract(value, exact, work));
                        CAPTURE(j, c::enclosed_linear::outward_word(diff.upper));
                        CHECK(m::compare(diff.upper, threshold.lower) < 0);
                    }
                }
            }
            for (std::size_t i = 0; i < solved.size(); ++i) {
                const auto& trial = data.state.trials.values()[i];
                if (!trial)
                    FAIL("lost loaded trial");
                CHECK(trial->trial().target() == solved[i]);
            }
            return std::move(*loaded).release_state();
        };
        const auto result = evaluate_chain();
        unchanged();
        if (check == WeldCheck::BadWeldFrame) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == core::FailureCode::InvalidInput);
            return;
        }
        if (check == WeldCheck::IterationLimit) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == core::FailureCode::NonlinearUnconverged);
            return;
        }
        if (check == WeldCheck::BendBranch) {
            REQUIRE_FALSE(result);
            CHECK(result.error().code == core::FailureCode::ChartSingular);
            return;
        }
        if (check == WeldCheck::SidePreload || check == WeldCheck::Unsupported ||
            check == WeldCheck::WrongLoadOwner || check == WeldCheck::WrongOrder) {
            REQUIRE_FALSE(result);
            const auto expected =
                check == WeldCheck::WrongLoadOwner ? core::FailureCode::InvalidInput
                : check == WeldCheck::WrongOrder   ? core::FailureCode::StaleGeneration
                                                   : core::FailureCode::Unsupported;
            CHECK(result.error().code == expected);
            return;
        }
        if (!result)
            FAIL("chain failure " << static_cast<int>(result.error().code) << " at "
                                  << plan.allocated_bytes() << " bytes");
        if (inspect_order) {
            check_chain_order(*result, check, axis);
            return;
        }
        if (transverse) {
            namespace en = coupling::detail::enclosed_linear;
            REQUIRE(previous != nullptr);
            check_tip_balance(*result, axis);
            REQUIRE(result->trials.size() == count);
            std::ifstream file(UVLAS_BEAM_MODAL_RECORD);
            REQUIRE(file.good());
            const auto frozen = nlohmann::json::parse(file);
            REQUIRE(frozen.at("passed").get<bool>());
            nlohmann::json bvp;
            for (const auto& row : frozen.at("records")) {
                if (row.at("case").get_ref<const nlohmann::json::string_t&>() ==
                    "nonlinear_tip_force_vs_continuum_BVP") {
                    REQUIRE(bvp.is_null());
                    bvp = row;
                }
            }
            CHECK(bvp.at("continuum_residual").get<double>() < 1e-10);
            const auto& tip = bvp.at("continuum_tip");
            const auto xx = tip.at(0).get<double>(), yy = tip.at(1).get<double>(),
                       rotation = tip.at(2).get<double>();
            const auto& trial = result->trials.values().back();
            if (!trial)
                FAIL("missing last element");
            const auto& end = trial->placement().ends[1];
            const auto lateral = 3 - axis;
            const auto x = from(end.origin_metres[0]);
            const auto y = axis == 1 ? m::negate(from(end.origin_metres[lateral]), work)
                                     : from(end.origin_metres[lateral]);
            const auto angle = m::atan_two(from(end.rotation[axis == 1 ? 2 : 3]),
                                           from(end.rotation[0]), m::pi_constant(work), work);
            const auto error = [&](const m::Interval& value, double reference) {
                return en::outward_word(
                    m::absolute(m::subtract(value, en::finite_word(reference), work)).upper);
            };
            TipError current{std::hypot(error(x, xx), error(y, yy)) / std::hypot(xx - 1, yy),
                             error(angle, rotation) / rotation};
            CAPTURE(current.position, current.angle);
            CHECK(current.position < previous->position);
            CHECK(current.angle < previous->angle);
            if (count == 32) {
                CHECK(current.position < 0.01);
                CHECK(current.angle < 0.01);
            }
            if (count >= 8)
                check_weld_cuts(*result, members, generations, log, mass, workspace, plan,
                                *previous, current);
            *previous = current;
            const auto torque = m::multiply(x, m::integer(-6), work);
            const auto reaction = axis == 1 ? 6 : -6;
            const auto zero = m::integer(0);
            for (std::size_t k = 0; k < 3; ++k) {
                CHECK(result->reaction_newtons[k] ==
                      q(k == lateral ? std::to_string(reaction) : "0"));
                const auto expected = k == axis ? torque : zero;
                CHECK(en::outward_word(
                          m::absolute(
                              m::subtract(from(result->reaction_newton_metres[k]), expected, work))
                              .upper) < 1e-12);
            }
            const auto nodes = result->equilibrium.nodes.values();
            for (std::size_t n = 0; n < nodes.size(); ++n) {
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto target = n == 0 && k == axis ? torque : zero;
                    CHECK(error(nodes[n].force_newtons[k],
                                n == 0 && k == lateral ? static_cast<double>(reaction) : 0.0) <
                          1e-12);
                    CHECK(en::outward_word(m::absolute(m::subtract(nodes[n].moment_newton_metres[k],
                                                                   target, work))
                                               .upper) < 1e-12);
                }
            }
            return;
        }
        if (bend) {
            REQUIRE(result->trials.size() == 4);
            const auto zero = m::integer(0);
            const auto one = m::integer(1);
            const auto mul = [&](const auto& a0, const auto& b0) {
                return m::multiply(a0, b0, work);
            };
            const auto sub = [&](const auto& a0, const auto& b0) {
                return m::subtract(a0, b0, work);
            };
            const auto div = [&](const auto& a0, const auto& b0) {
                return m::divide(a0, b0, work);
            };
            const auto near = [&](const auto& measured, const auto& expected,
                                  std::string_view tolerance) {
                CHECK(m::compare(m::absolute(sub(measured, expected)).upper,
                                 from(exact_decimal(tolerance)).lower) < 0);
            };
            // Use the rectangular area moment and the prescribed world couple.
            // Integrate the circular arc independently in world coordinates.
            const auto h = from(exact_decimal(section.height)), b = from(exact_decimal("0.2"));
            const auto depth = axis == 1 ? b : h;
            const auto ei =
                div(mul(m::integer(1000000), mul(mul(h, b), mul(depth, depth))), m::integer(12));
            const auto kappa = from(q(junction ? "-9" : "9", "2"));
            for (std::size_t k = 0; k < 3; ++k) {
                CHECK(result->reaction_newtons[k].sign() == 0);
                near(from(result->reaction_newton_metres[k]),
                     k == axis ? sub(zero, mul(ei, kappa)) : zero, "1e-16");
            }
            for (std::size_t i = 0; i < 4; ++i) {
                const auto& solved = result->trials.values()[i];
                if (!solved)
                    FAIL("missing bent member");
                const auto& placement = solved->placement();
                CHECK(placement.target != original[i]);
                for (std::size_t j = 0; j < 2; ++j) {
                    CAPTURE(i, j);
                    const auto& end = placement.ends[j];
                    const auto& node = result->equilibrium.nodes.values()[2 * i + j];
                    CHECK(node.target == placement.target);
                    const auto at = [](std::size_t n) {
                        return m::scale(m::integer(static_cast<std::int64_t>(n)), -2);
                    };
                    // A junction couple leaves a straight continuation along the midpoint tangent.
                    const auto curved = junction ? std::min(i + j, std::size_t{2}) : i + j;
                    const auto x = mul(kappa, at(curved));
                    const auto straight = at(i + j - curved);
                    auto sn = x, cs = one, sine = x, cosine = one;
                    // At |x|<=4.5 both first omitted terms are below 4e-41.
                    for (std::int64_t n = 2; n <= 56; n += 2) {
                        sine = div(mul(sine, mul(x, x)), m::integer(-n * (n + 1)));
                        cosine = div(mul(cosine, mul(x, x)), m::integer(-n * (n - 1)));
                        sn = m::add(sn, sine, work);
                        cs = m::add(cs, cosine, work);
                    }
                    const auto lateral = 3 - axis;
                    const auto oriented = axis == 1 ? sub(zero, sn) : sn;
                    for (std::size_t k = 0; k < 3; ++k) {
                        const auto distance = k == 0 ? sn
                                              : k == lateral
                                                  ? (axis == 1 ? sub(cs, one) : sub(one, cs))
                                                  : zero;
                        const auto direction = k == 0 ? cs : k == lateral ? oriented : zero;
                        const auto station =
                            m::add(div(distance, kappa), mul(straight, direction), work);
                        near(from(end.origin_metres[k]), station, "1e-20");
                        for (std::size_t l = 0; l < 3; ++l) {
                            const auto expected = k == l                   ? (k == axis ? one : cs)
                                                  : k == lateral && l == 0 ? oriented
                                                  : k == 0 && l == lateral ? sub(zero, oriented)
                                                                           : zero;
                            near(from(end.rotation[3 * k + l]), expected, "1e-20");
                        }
                        near(node.force_newtons[k], zero, "1e-12");
                        near(node.moment_newton_metres[k],
                             i == 0 && j == 0 && k == axis ? sub(zero, mul(ei, kappa)) : zero,
                             "1e-12");
                    }
                }
            }
            return;
        }
        // The extra 7 N at the clamp changes the reaction, but no cut force.
        const int reaction = mixed ? -37 : stronger ? 90 : compression ? 30 : -30;
        const std::size_t along = follower ? 1U : 0U;
        CHECK(result->reaction_newtons[along] == q(std::to_string(reaction)));
        CHECK(result->reaction_newtons[1 - along] == q("0"));
        CHECK(result->reaction_newtons[2] == q("0"));
        REQUIRE(result->trials.size() == 4);
        // In millimetres the four elongations are 0.375, 0.375, 0.25, 0.125.
        const auto positions =
            stronger      ? std::array{"0", "0.248875", "0.49775", "0.747", "0.996625"}
            : compression ? std::array{"0", "0.249625", "0.49925", "0.749", "0.998875"}
                          : std::array{"0", "0.250375", "0.50075", "0.751", "1.001125"};
        const auto close = [&](const auto& measured, int expected) {
            CHECK(m::compare(m::absolute(m::subtract(measured, m::integer(expected), work)).upper,
                             from(exact_decimal("1e-12")).lower) < 0);
        };
        for (std::size_t i = 0; i < 4; ++i) {
            const auto& solved = result->trials.values()[i];
            if (!solved)
                FAIL("Missing solved beam");
            const auto& placement = solved->placement();
            for (std::size_t j = 0; j < 2; ++j) {
                const auto& candidate = placement.ends[j];
                const auto& node = result->equilibrium.nodes.values()[2 * i + j];
                CHECK(node.target == placement.target);
                CHECK(placement.target != original[i]);
                CHECK(candidate.origin_metres[along] == exact_decimal(positions.at(i + j)));
                CHECK(candidate.origin_metres[1 - along].sign() == 0);
                CHECK(candidate.origin_metres[2].sign() == 0);
                CHECK(candidate.rotation == members[i].trial.placement().ends[j].rotation);
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto internal = i < 2 ? 30 : 20;
                    // Applied forces at the eight unassembled ends, before welding.
                    const std::array<int, 8> applied = mixed ? std::array{7, 0, 0, 4, 6, 0, 0, 20}
                                                       : member_loads
                                                           ? std::array{0, 0, 0, 0, 10, 0, 0, 20}
                                                           : std::array{0, 0, 0, 10, 0, 0, 0, 20};
                    const auto force = (j == 0 ? -internal : internal) - applied[2 * i + j];
                    close(node.original.world_newtons[k], k == along ? (stronger      ? -3 * force
                                                                        : compression ? -force
                                                                                      : force)
                                                                     : 0);
                    close(node.original.right_chart_newton_metres[k], 0);
                    if (node.representative == 2 * i + j) {
                        close(node.force_newtons[k], i + j == 0 && k == along ? reaction : 0);
                        close(node.moment_newton_metres[k], 0);
                    }
                }
            }
        }
        CHECK(result->scalar_work <= mass.maximum_scalar_work);
        CHECK(plan.allocated_bytes() <= capacity);
        return;
    }
    if (check == WeldCheck::Resources) {
        seed[2].rotation_radians[1] = m::integer(1);
        const auto duplicate = evaluate(limits, mass);
        REQUIRE_FALSE(duplicate);
        CHECK(duplicate.error().code == core::FailureCode::InvalidInput);
        seed[2].rotation_radians[1] = m::integer(0);
        seed[3].target = original[0];
        const auto wrong_trial = evaluate(limits, mass);
        REQUIRE_FALSE(wrong_trial);
        CHECK(wrong_trial.error().code == core::FailureCode::StaleGeneration);
        seed[3].target = original[1];
        auto edited = input;
        edited.field("model").field("joints").elements[0].set("first_end", a::string("start"));
        const auto other = checked_case_root(edited);
        const auto stale = c::evaluate_case_beam_welds(
            other, members, generations, clock, clock_limits, log, limits, mass, workspace, plan);
        REQUIRE_FALSE(stale);
        CHECK(stale.error().code == core::FailureCode::StaleGeneration);
        auto tiny = limits;
        tiny.maximum_partition_visits = 1;
        const auto short_graph = evaluate(tiny, mass);
        REQUIRE_FALSE(short_graph);
        CHECK(short_graph.error().code == core::FailureCode::ResourceExceeded);
        auto local = mass;
        local.maximum_scalar_work = 1;
        const auto short_rows = evaluate(limits, local);
        REQUIRE_FALSE(short_rows);
        CHECK(short_rows.error().code == core::FailureCode::ResourceExceeded);
        // NOLINTNEXTLINE(misc-const-correctness): MSVC 14.51 request_stop() is non-const.
        std::stop_source stop;
        stop.request_stop();
        local = mass;
        local.cancellation = stop.get_token();
        const auto cancelled = evaluate(limits, local);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == core::FailureCode::Cancelled);
        unchanged();
        return;
    }
    const auto assembled = evaluate(limits, mass);
    unchanged();
    if (check == WeldCheck::Invalid || check == WeldCheck::Shift) {
        REQUIRE_FALSE(assembled);
        CHECK(assembled.error().code == core::FailureCode::InvalidInput);
        return;
    }
    if (!assembled)
        FAIL("weld failure " << static_cast<int>(assembled.error().code));
    const auto nodes = assembled->nodes.values();
    const auto edges = assembled->edges.values();
    REQUIRE(nodes.size() == 8);
    REQUIRE(edges.size() == (axis == 0 && !axial ? 4 : 3));
    CHECK(assembled->scalar_work <= mass.maximum_scalar_work);
    const auto zero = m::integer(0);
    const auto close = [&](const auto& measured, const auto& expected) {
        CHECK(m::compare(m::absolute(m::subtract(measured, expected, work)).upper,
                         from(exact_decimal("1e-12")).lower) < 0);
    };
    for (std::size_t i = 0; i < 8; ++i) {
        REQUIRE(nodes[i].target == original[i / 2]);
        CHECK(nodes[i].beam == 1 + i / 2);
        REQUIRE(nodes[i].tangent.has_value() == (nodes[i].representative == i));
    }
    const auto tangent = [](const c::CaseBeamWeldNode& node) -> const c::CaseBeamWeldTangent& {
        if (!node.tangent)
            FAIL("Missing tangent at a representative");
        return *node.tangent;
    };
    if (axial) {
        // Balanced external loads. Each element has stiffness EA/L=80000 N/m.
        // The incremental 0.25 mm stretch per element induces 20 N at either end.
        const auto residual = c::evaluate_case_beam_welds(
            source, members, generations, clock, clock_limits, log, limits, mass, workspace, plan);
        REQUIRE(residual);
        unchanged();
        for (std::size_t i = 0; i < 8; ++i) {
            const auto& node = nodes[i];
            if (node.representative != i)
                continue;
            const auto& plain = residual->nodes.values()[i];
            CHECK_FALSE(plain.tangent);
            for (std::size_t j = 0; j < 3; ++j) {
                const auto expected = m::integer(j != 0 ? 0 : i == 0 ? -20 : i == 7 ? 20 : 0);
                close(tangent(node).force_newtons[j], expected);
                close(tangent(node).moment_newton_metres[j], zero);
                close(node.force_newtons[j],
                      check == WeldCheck::Stretch ? m::subtract(zero, expected, work) : zero);
                close(plain.force_newtons[j], node.force_newtons[j]);
                close(node.moment_newton_metres[j], zero);
                close(plain.moment_newton_metres[j], zero);
            }
        }
        return;
    }
    if (axis == 0) {
        constexpr std::array representatives{0U, 1U, 1U, 3U, 1U, 5U, 6U, 1U};
        constexpr std::array first{1U, 2U, 4U, 7U}, second{2U, 4U, 1U, 1U};
        for (std::size_t i = 0; i < 4; ++i) {
            CHECK(edges[i].joint == i + 1);
            CHECK(edges[i].first == first[i]);
            CHECK(edges[i].second == second[i]);
            CHECK(edges[i].independent == (i != 2));
        }
        for (std::size_t i = 0; i < 8; ++i) {
            CHECK(nodes[i].representative == representatives[i]);
            if (representatives[i] != i)
                continue;
            for (std::size_t j = 0; j < 3; ++j) {
                // The dead force gives dM_y = -1/2 from the mixed term
                // x y / 2 of Exp([x,y,0]) e_y. The follower couple gives
                // dM_z = -1/2 from the right Jacobian of the fixed chart.
                const auto coordinate = check == WeldCheck::BodyCouple ? 2U : 1U;
                close(tangent(nodes[i]).force_newtons[j], zero);
                close(tangent(nodes[i]).moment_newton_metres[j],
                      i == 1 && j == coordinate ? m::scale(m::integer(-1), -1) : zero);
                if (check == WeldCheck::BodyCouple) {
                    // Local +x maps to world +y under the quarter turn.
                    close(nodes[i].force_newtons[j], zero);
                    close(nodes[i].moment_newton_metres[j],
                          i == 1 && j == 1 ? m::integer(-1) : zero);
                    continue;
                }
                // Original residuals are internal minus external. A unit +x
                // force at (1,1,0) needs a -x force and +z reaction at (1,0,0).
                close(nodes[i].force_newtons[j], i == 1 && j == 0 ? m::integer(-1) : zero);
                close(nodes[i].moment_newton_metres[j], i == 1 && j == 2 ? m::integer(1) : zero);
            }
        }
        if (check == WeldCheck::BodyCouple)
            return;
        // dx=2, dtheta_z=3 gives dx_2=-1. Reaction work must be +1.
        close(m::add(m::scale(nodes[1].force_newtons[0], 1),
                     m::multiply(m::integer(3), nodes[1].moment_newton_metres[2], work), work),
              m::integer(1));
        return;
    }
    // Independent EI*kappa from the rectangle, without using a product section.
    const auto h = from(exact_decimal(section.height)), b = from(exact_decimal("0.2"));
    const auto depth = axis == 1 ? b : h;
    const auto mul = [&](const auto& x, const auto& y) { return m::multiply(x, y, work); };
    const auto moment = mul(m::integer(375000), mul(mul(b, h), mul(depth, depth)));
    for (std::size_t i = 0; i < 3; ++i) {
        CHECK(edges[i].independent);
        CHECK(edges[i].first == 2 * i + 1);
        CHECK(edges[i].second == 2 * i + 2);
    }
    for (std::size_t i = 0; i < 8; ++i) {
        const auto root = i != 0 && i % 2 == 0 ? i - 1 : i;
        REQUIRE(nodes[i].representative == root);
        for (std::size_t j = 0; j < 3; ++j) {
            const auto torque = j == axis ? moment : zero;
            close(nodes[i].original.right_chart_newton_metres[j],
                  i % 2 == 0 ? m::subtract(zero, torque, work) : torque);
            if (i == root) {
                // The rigid rotation carries each end moment with it. In the
                // fixed chart the derivative is half of e_x cross M.
                const auto spin = m::scale(moment, -1);
                const auto signed_spin = axis == 1 ? spin : m::subtract(zero, spin, work);
                const auto right = j == 3 - axis ? signed_spin : zero;
                close(tangent(nodes[i]).force_newtons[j], zero);
                close(tangent(nodes[i]).moment_newton_metres[j],
                      i == 0   ? m::subtract(zero, right, work)
                      : i == 7 ? right
                               : zero);
                close(nodes[i].force_newtons[j], zero);
                close(nodes[i].moment_newton_metres[j],
                      i == 0 ? m::subtract(zero, torque, work) : (i == 7 ? torque : zero));
            }
        }
    }
}

void clamp_chain(a::JsonToken& model) {
    model.set("supports", a::parse(R"([{"id":"1","kind":"constraint",
      "target":{"target":{"kind":"beam","id":"1"},"coordinates":[0,0,0],"side":"interior"},
      "components":[0,1,2,3,4,5],"motion":{"origin":{"origin":[0,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},
      "translation":{"kind":"constant","value":[0,0,0]},"rotation_vector":{"kind":"constant","value":[0,0,0]},"events":[]}}])"));
}

namespace {
a::JsonToken circular_input(std::size_t count) {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true, count);
    auto& model = input.field("model");
    clamp_chain(model);
    for (auto& member : model.field("beams").elements)
        member.set("section",
                   a::parse(R"({"kind":"circle","radius":0.126156626101008002412357476118284197,
        "young":1000,"poisson":0,"density":2,"effective_shear":[0.041666666666666666666666666666666667,0.041666666666666666666666666666666667],"warping":"free"})"));
    input.field("resources")
        .field("input")
        .set("maximum_typed_bytes", a::parse(std::to_string(1000000 * (count / 4))));
    configure_beam_wall_budget(input);
    return input;
}
} // namespace
void pg_mixed::joined_spectrum(std::size_t count, Shell& input) {
    auto source = circular_input(count);
    if (input.prepared)
        for (auto& beam : source.field("model").field("beams").elements)
            beam.set(
                "viscosity",
                a::parse(
                    R"([[5,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0],[0,0,0,0,0,0]])"));
    verify_weld(source, bend_sections.front(), 0, WeldCheck::RestChain, nullptr, nullptr, nullptr,
                &input);
}
pg_mixed::Chain pg_mixed::circular_chain(std::size_t count) {
    Chain result;
    verify_weld(circular_input(count), bend_sections.front(), 0, WeldCheck::RestChain, nullptr,
                nullptr, &result);
    return result;
}

TEST_CASE("Fixed-free linear tip deflections converge across three thicknesses",
          "[.beam-weld-linear-tip][V-BEAM][BM-D01][BM-D02][BM-D06][CN-D04][FD-05][verification]") {
    constexpr std::array<std::int64_t, 3> inverse_heights{10, 100, 10000};
    std::array<double, 3> previous{1., 1., 1.};
    for (const auto count : {4U, 8U, 16U, 32U}) {
        for (std::size_t i = 0; i < bend_sections.size(); ++i) {
            const auto& section = bend_sections[i];
            auto input = weld_input(section, true, count);
            clamp_chain(input.field("model"));
            input.field("resources")
                .field("input")
                .set("maximum_typed_bytes", a::parse(std::to_string(1000000 * (count / 4))));
            configure_beam_wall_budget(input);
            LinearTip tip{inverse_heights[i]};
            verify_weld(input, section, 0, WeldCheck::RestChain, nullptr, &tip);
            CAPTURE(count, section.height, tip.relative, previous[i]);
            REQUIRE(tip.relative > 0.);
            CHECK(tip.relative <= previous[i]);
            if (count == 32)
                CHECK(tip.relative <= .01);
            previous[i] = tip.relative;
        }
        const auto spread = std::ranges::minmax(previous);
        CAPTURE(count, spread.min, spread.max);
        CHECK(spread.max <= 2 * spread.min);
    }
}

TEST_CASE(
    "Welded original damping retains mixed viscosity and vanishes on rigid motion",
    "[.beam-weld-damping][V-BEAM][BM-D01][SI-D05][SI-D09][CN-D04][FD-05][verification][negative]") {
    constexpr BendSection section{"0.001", "1.666666666666666666666666667e-4",
                                  "6.645658370790637867408353926e-11"};
    auto input = weld_input(section, true, 4);
    auto& model = input.field("model");
    clamp_chain(model);
    auto& beams = model.field("beams").elements;
    const auto rank_one = a::parse(R"([[1,2,-3,4,-5,6],[2,4,-6,8,-10,12],[-3,-6,9,-12,15,-18],
                                  [4,8,-12,16,-20,24],[-5,-10,15,-20,25,-30],[6,12,-18,24,-30,36]])");
    beams[0].set("viscosity", rank_one);
    beams[1].set("viscosity", rank_one);
    beams[3].set("viscosity", a::parse(R"([[2,2,-3,4,-5,6],[2,6,-6,8,-10,12],[-3,-6,12,-12,15,-18],
                                  [4,8,-12,20,-20,24],[-5,-10,15,-20,30,-30],[6,12,-18,24,-30,42]])"));
    configure_beam_wall_budget(input);
    verify_weld(input, section, 0, WeldCheck::Damping);
}

namespace {
void add_rigid_scales(a::JsonToken& input) {
    auto& scales = input.field("numerics").field("scales").elements;
    scales.push_back(a::parse(
        R"({"kind":"uniform_components","field":"rigid_translation","targets":[],"values":[1,1,1]})"));
    scales.push_back(a::parse(
        R"({"kind":"uniform_components","field":"rigid_rotation","targets":[],"values":[1,1,1]})"));
}
} // namespace

TEST_CASE("A rigid body attached in the same tip frame adds central and offset inertia",
          "[.beam-tip-body][V-BEAM][V-JOINT][CN-D05][CN-D06][BM-D06][EIG-03][FD-05][verification]["
          "negative]") {
    constexpr BendSection section{"0.001", "1.666666666666666666666666667e-4",
                                  "6.645658370790637867408353926e-11"};
    auto input = weld_input(section, true, 4);
    auto& model = input.field("model");
    clamp_chain(model);
    configure_beam_wall_budget(input);
    add_rigid_scales(input);
    auto body = a::parse(
        R"({"kind":"rigid","id":"19","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"mass":0.00002,"center":[0.1,0,0],"inertia":[[1.2e-7,0,0],[0,1.5e-7,0],[0,0,2e-7]],"frame":{"origin":[1,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},"ledger":{"kind":"add","source":"tip","owner":{"kind":"beam","id":"4"}}})");
    auto initial = a::parse(
        R"({"rigid":"19","state":{"position":[1,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]],"linear_velocity":[0,0,0],"angular_velocity":[0,0,0]}})");
    auto check = WeldCheck::ParticleInvalid;
    SECTION("Full tip mass and all eigenvalues") {
        check = WeldCheck::RigidSpectrum;
    }
    SECTION("Quarter turn of the beam, clamp and body in the world frame") {
        check = WeldCheck::RotatedRigidSpectrum;
        const auto rotation = a::parse("[[0,-1,0],[1,0,0],[0,0,1]]");
        auto& beams = model.field("beams").elements;
        auto& states = input.field("initial").field("state").field("beams").elements;
        for (std::size_t i = 0; i < beams.size(); ++i)
            for (std::size_t j = 0; j < 2; ++j) {
                auto& node = beams[i].field("nodes").elements[j];
                auto& state = states[i].field("nodes").elements[j];
                node.set("rotation", rotation);
                state.set("rotation", rotation);
                auto& x = node.field("origin").elements;
                std::swap(x[0], x[1]);
                state.set("position", node.field("origin"));
            }
        model.field("supports")
            .elements.front()
            .field("motion")
            .field("origin")
            .set("rotation", rotation);
        body.field("frame").set("origin", a::parse("[0,1,0]"));
        body.field("frame").set("rotation", rotation);
        initial.field("state").set("position", a::parse("[0,1,0]"));
        initial.field("state").set("rotation", rotation);
    }
    SECTION("Wrong declared beam despite identical frame") {
        body.field("target").field("target").set("id", a::string("3"));
        check = WeldCheck::ParticleUnsupported;
    }
    SECTION("Near tip does not imply tip attachment") {
        body.field("target").set("coordinates", a::parse("[0.2499999999999999999999,0,0]"));
        check = WeldCheck::ParticleUnsupported;
    }
    SECTION("Different frame despite identical origin") {
        body.field("frame").set("rotation", a::parse("[[1,0,0],[0,0,-1],[0,1,0]]"));
        check = WeldCheck::ParticleUnsupported;
    }
    SECTION("Wrong owner") {
        body.field("ledger").field("owner").set("id", a::string("3"));
    }
    SECTION("Asymmetric tensor") {
        body.set("inertia", a::parse("[[1.2e-7,1e-8,0],[0,1.5e-7,0],[0,0,2e-7]]"));
    }
    SECTION("Singular tensor") {
        body.set("inertia", a::parse("[[1e-7,1e-7,0],[1e-7,1e-7,0],[0,0,2e-7]]"));
    }
    SECTION("Principal triangle violation despite admissible diagonal") {
        body.set("inertia", a::parse("[[2e-7,1.5e-7,0],[1.5e-7,2e-7,0],[0,0,2e-7]]"));
    }
    SECTION("Initial body frame disagrees with attachment") {
        initial.field("state").set("position", a::parse("[1,0.00001,0]"));
    }
    SECTION("Nonzero rigid spin at rest") {
        initial.field("state").set("angular_velocity", a::parse("[0,0,0.1]"));
    }
    model.field("masses").elements.push_back(std::move(body));
    input.field("initial").field("state").field("rigids").elements.push_back(std::move(initial));
    verify_weld(input, section, 0, check);
}

TEST_CASE("Particle masses on welded beams contribute only through centerline velocity",
          "[.beam-particles][V-BEAM][V-JOINT][CN-D05][CN-D06][BM-D06][EIG-03][FD-05]"
          "[verification][negative]") {
    constexpr BendSection section{"0.001", "1.666666666666666666666666667e-4",
                                  "6.645658370790637867408353926e-11"};
    auto input = weld_input(section, true, 4);
    auto& model = input.field("model");
    clamp_chain(model);
    configure_beam_wall_budget(input);
    auto& rows = model.field("masses").elements;
    for (std::size_t i = 0; i < 4; ++i) {
        for (const bool end : {false, true}) {
            auto particle = a::parse(
                R"({"kind":"particle","id":"1","target":{"target":{"kind":"beam","id":"1"},"coordinates":[0.0625,0,0],"side":"interior"},"mass":0.00004,"ledger":{"kind":"add","source":"quarter","owner":{"kind":"beam","id":"1"}}})");
            particle.set("id", a::string(std::to_string(rows.size() + 1)));
            particle.field("target").field("target").set("id", a::string(std::to_string(i + 1)));
            particle.field("ledger").field("owner").set("id", a::string(std::to_string(i + 1)));
            if (end) {
                particle.field("target").set("coordinates", a::parse("[0.25,0,0]"));
                particle.set("mass", a::parse("0.00002"));
                particle.field("ledger").set("source", a::string("end"));
            }
            rows.push_back(std::move(particle));
        }
    }
    auto check = WeldCheck::ParticleSpectrum;
    SECTION("Two translational masses per member") {}
    SECTION("Duplicate source on one owner") {
        rows.back().field("ledger").set("source", a::string("quarter"));
        check = WeldCheck::ParticleInvalid;
    }
    SECTION("Ledger owner differs from target") {
        rows.back().field("ledger").field("owner").set("id", a::string("1"));
        check = WeldCheck::ParticleInvalid;
    }
    SECTION("Station past the member end") {
        rows.back().field("target").set("coordinates", a::parse("[0.251,0,0]"));
        check = WeldCheck::ParticleInvalid;
    }
    SECTION("Replacement does not silently become addition") {
        rows.back().field("ledger").set("kind", a::string("replace"));
        rows.back().field("ledger").set("replaced", a::parse(R"(["7"])"));
        check = WeldCheck::ParticleUnsupported;
    }
    verify_weld(input, section, 0, check);
}

TEST_CASE("Welded beams retain every free coordinate in one generalized spectrum",
          "[.beam-weld-spectrum][N4-07][V-BEAM][BM-D01][BM-D03]"
          "[CN-D04][FD-05][EIG-03][verification][negative]") {
    constexpr BendSection section{"0.001", "1.666666666666666666666666667e-4",
                                  "6.645658370790637867408353926e-11"};
    for (const auto count : {16U, 32U, 64U}) {
        auto input = weld_input(section, true, count);
        auto& model = input.field("model");
        clamp_chain(model);
        input.field("resources")
            .field("input")
            .set("maximum_typed_bytes", a::parse(std::to_string(1000000 * (count / 4))));
        configure_beam_wall_budget(input);
        verify_weld(input, section, 0, WeldCheck::Spectrum);
        if (count == 16) {
            // Rz * Ry with both cosines 3/5 and sines 4/5. The first
            // material axis then projects onto all three world axes.
            const auto rotation = a::parse("[[0.36,-0.8,0.48],[0.48,0.6,0.64],[-0.8,0,0.6]]");
            model.field("supports")
                .elements.front()
                .field("motion")
                .field("origin")
                .set("rotation", rotation);
            auto& members = model.field("beams").elements;
            auto& states = input.field("initial").field("state").field("beams").elements;
            for (std::size_t i = 0; i < count; ++i) {
                for (std::size_t j = 0; j < 2; ++j) {
                    const auto station = static_cast<double>(i + j) / 16.;
                    const auto xyz = a::parse("[" + std::to_string(0.36 * station) + "," +
                                              std::to_string(0.48 * station) + "," +
                                              std::to_string(-0.8 * station) + "]");
                    auto& node = members[i].field("nodes").elements[j];
                    node.set("rotation", rotation);
                    node.set("origin", xyz);
                    auto& pose = states[i].field("nodes").elements[j];
                    pose.set("rotation", rotation);
                    pose.set("position", xyz);
                }
            }
            verify_weld(input, section, 0, WeldCheck::Spectrum);
        }
    }
}

TEST_CASE(
    "Explicit welded rest beams supply assembled fixed-free modal operators",
    "[.beam-weld-rest][V-BEAM][BM-D01][BM-D03][EIG-03][CN-D04][FD-05][verification][negative]") {
    constexpr BendSection section{"0.001", "1.666666666666666666666666667e-4",
                                  "6.645658370790637867408353926e-11"};
    for (const auto count : {16U, 32U, 64U}) {
        auto input = weld_input(section, true, count);
        auto& model = input.field("model");
        clamp_chain(model);
        input.field("resources")
            .field("input")
            .set("maximum_typed_bytes", a::parse(std::to_string(1000000 * (count / 4))));
        configure_beam_wall_budget(input);
        verify_weld(input, section, 0, WeldCheck::RestChain);
        if (count == 16) {
            auto& last = model.field("beams").elements.back().field("section");
            last.set("young", a::parse("2000000"));
            last.set("density", a::parse("6.9"));
            verify_weld(input, section, 0, WeldCheck::ChangedLast);
            auto& motion = model.field("supports").elements.front().field("motion").field("origin");
            motion.set("origin", a::parse("[0.01,0,0]"));
            verify_weld(input, section, 0, WeldCheck::WrongClamp);
            motion.set("origin", a::parse("[0,0,0]"));
            model.field("joints").elements.pop_back();
            verify_weld(input, section, 0, WeldCheck::BrokenChain);
        }
    }
}

void welded_spin_input(WeldCheck check) {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true, 2);
    clamp_chain(input.field("model"));
    const bool chart = check == WeldCheck::SpinChart;
    const bool event = check == WeldCheck::SpinEvent;
    input.field("resources").set("maximum_wall_seconds", a::parse("600"));
    configure_beam_wall_budget(input);
    input.field("analysis").set("loads", a::parse(R"([
        {"kind":"couple","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.5,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[0.05,0,0]}}
    ])"));
    if (event)
        input.field("analysis").field("loads").elements.front().set("series", a::parse(R"({
        "kind":"pchip","times":[0.001953125,0.00390625],"values":[[0.05,0,0],[0.15,0,0]],"outside":{"kind":"hold"}})"));
    if (chart)
        extend_beam_observations(input, {"0.00390625"});
    else {
        extend_beam_observations(
            input, {event ? "0.00390625" : "0.0029296875", "0.001953125", "0.001953125"});
        auto& points = input.field("observations").elements;
        points[2].field("comparison").set("side", a::string("right"));
        points[2].set("quantity", a::string("acceleration"));
        points[3].field("comparison").set("side", a::string("both"));
    }
    auto& intervals = input.field("analysis").field("intervals");
    intervals = a::parse(R"([
        {"start":0,"end":0.001953125,"step":0.001953125,"restart":"initial"},
        {"start":0.001953125,"end":0.00390625,"step":0.001953125,"restart":"event"}])");
    if (chart)
        intervals.elements[1].set("restart", a::string("chart_change"));
    if (!chart && !event)
        intervals.elements[1] = a::parse(
            R"({"start":0.001953125,"end":0.0029296875,"step":0.0009765625,"restart":"step_change"})");
    verify_weld(input, section, 0, check);
}

TEST_CASE("A welded shaft changes step with physical angular acceleration",
          "[.beam-weld-step][V-BEAM][BM-D05][BM-D06][CN-D04][FD-05][J1-D01][N4-05][verification]["
          "negative]") {
    welded_spin_input(WeldCheck::SpinStep);
}
TEST_CASE("A welded shaft recovers the two sides of a load event",
          "[.beam-weld-event][V-BEAM][BM-D05][BM-D06][CN-D04][FD-05][J1-D01][N4-05][verification]["
          "negative]") {
    welded_spin_input(WeldCheck::SpinEvent);
}
TEST_CASE("A welded shaft keeps two accepted states across a chart change",
          "[.beam-weld-chart][V-BEAM][BM-D05][BM-D06][CN-D04][FD-05][J1-D01][N4-05][verification]["
          "negative]") {
    welded_spin_input(WeldCheck::SpinChart);
}

namespace {
void add_moving_particles(a::JsonToken& input, bool bend) {
    auto gravity = a::parse(
        R"({"kind":"gravity","id":"2","acceleration":{"kind":"constant","value":[2,0,0]}})");
    if (bend)
        gravity.field("acceleration").set("value", a::parse("[0,2,0]"));
    input.field("analysis").field("loads").elements.push_back(std::move(gravity));
    input.field("model").set("masses", a::parse(R"([
            {"kind":"particle","id":"1","target":{"target":{"kind":"beam","id":"1"},"coordinates":[0.125,0,0],"side":"interior"},"mass":0.01,"ledger":{"kind":"add","source":"quarter","owner":{"kind":"beam","id":"1"}}},
            {"kind":"particle","id":"2","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.125,0,0],"side":"interior"},"mass":0.01,"ledger":{"kind":"add","source":"quarter","owner":{"kind":"beam","id":"2"}}}
        ])"));
}

a::JsonToken transverse_weld_input(WeldCheck check) {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true, 2);
    clamp_chain(input.field("model"));
    configure_beam_wall_budget(input);
    input.field("analysis").set("loads", a::parse(R"([
        {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.5,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[0,6,0]}}
    ])"));
    auto& point = input.field("observations").elements.front().field("point");
    point.field("target").set("id", a::string("2"));
    point.set("coordinates", a::parse("[0.5,0,0]"));
    if (check == WeldCheck::ParticleBend)
        add_moving_particles(input, true);
    if (check == WeldCheck::RigidBend) {
        add_rigid_scales(input);
        input.field("analysis")
            .set(
                "loads",
                a::parse(
                    R"([{"kind":"gravity","id":"1","acceleration":{"kind":"constant","value":[0,2,0]}}])"));
        input.field("model").set(
            "masses",
            a::parse(
                R"([{"kind":"rigid","id":"19","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.5,0,0],"side":"interior"},"mass":0.01,"center":[0.1,0,0],"inertia":[[0.00012,0,0],[0,0.00015,0],[0,0,0.0002]],"frame":{"origin":[1,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},"ledger":{"kind":"add","source":"tip","owner":{"kind":"beam","id":"2"}}}])"));
        input.field("initial").field("state").set(
            "rigids",
            a::parse(
                R"([{"rigid":"19","state":{"position":[1,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]],"linear_velocity":[0,0,0],"angular_velocity":[0,0,0]}}])"));
    }
    return input;
}

void advance_transverse_weld(WeldCheck check) {
    const auto input = transverse_weld_input(check);
    verify_weld(input, bend_sections.front(), 0, check);
}
} // namespace

TEST_CASE("Welded members bend under a transverse step force",
          "[.beam-weld-bend-time][V-BEAM][BM-D01][BM-D05][BM-D06][CN-D04][FD-05][J1-D01][N4-05]["
          "verification][negative]") {
    advance_transverse_weld(WeldCheck::PlanarTime);
}

TEST_CASE("Welded particles accelerate through rotation of the loaded centreline",
          "[.beam-particle-bend][V-BEAM][BM-D01][BM-D05][BM-D06][CN-D04][CN-D05][CN-D06][FD-05][J1-"
          "D01][N4-05][verification][negative]") {
    advance_transverse_weld(WeldCheck::ParticleBend);
}

TEST_CASE("Unequal principal moments contribute all three gyroscopic torque components",
          "[.beam-tip-gyro][V-BEAM][V-JOINT][BM-D05][CN-D05][CN-D06][FD-05][N4-05][verification]") {
    namespace m = aero::detail::p1;
    const auto evaluate = [](const a::JsonToken& input) {
        const auto source = checked_case_root(input);
        core::ResourcePlan plan{take(take(source.source_case()).get().root())
                                    .resources.record()
                                    .maximum_memory_bytes.unsigned_value()};
        const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83},
                                           pchip::PchipInputGeneration{9}};
        const c::CaseFlowClockLimits clock_limits{
            {exact_limits,
             {{256, 100000, budget, 10000}, numerics::linear::EstimateAdmission{budget}},
             100},
            1,
            3};
        const auto clock =
            take(c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan));
        const auto width = exact_decimal("1e-35");
        const structure::detail::BeamLogPrecision log{width, width};
        const c::CaseBeamMassGenerations generations{
            core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
        const c::CaseBeamMassLimits mass{768, 280'000'000, {}};
        auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
        const auto beam = take(c::prepare_case_beam_reference_input(
            source, 2, BeamSectionSymmetry::Exact, limits, plan));
        const auto law = take(c::CaseBeamConstitutiveReference::prepare(
            beam, {generations.reference, generations.precision}, log, limits, mass, plan));
        const core::AcceptancePlan assessments{
            {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
             {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
             {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
             {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
        const auto model = take(
            c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
        auto nodes = take(c::prepare_case_weld_member_nodes(source, beam, limits, plan));
        // An uncommitted operator probe, not an admitted cold initial state.
        constexpr std::array omega{"2", "-3", "5"};
        for (std::size_t i = 0; i < 3; ++i)
            nodes[1].velocity.spatial_rotation_radians_per_second[i] = {q(omega[i]), q(omega[i])};
        const auto candidate = take(c::CaseBeamStepTrial::initial(
            model, core::TrialId{1}, core::NumericalGeneration{1}, beam, generations,
            {stamp, 0, 0, pchip::RequestedSide::Right}, std::move(nodes), core::Precision::TwoWord,
            limits, plan));
        const auto target = candidate.trial().target();
        const auto result = take(c::CaseBeamInertiaNewton::evaluate_initial(
            source, beam, law, candidate.placement(), generations, clock, candidate.trial(),
            candidate.velocity(), {}, clock_limits, log, limits, mass, workspace, plan));
        CHECK(candidate.trial().target() == target);
        return result.residual_at_zero_acceleration;
    };
    auto input = transverse_weld_input(WeldCheck::RigidBend);
    const auto base = evaluate(input);
    input.field("model").field("masses").elements.front().set(
        "inertia", a::parse("[[0.00024,0,0],[0,0.00030,0],[0,0,0.0004]]"));
    const auto doubled = evaluate(input);
    // Delta I = diag(12,15,20) * 1e-5. The three products are
    // (Iz - Iy) wy wz, (Ix - Iz) wz wx and (Iy - Ix) wx wy.
    constexpr std::array gyro{"-0.00075", "-0.0008", "-0.00018"};
    m::Work work{0, 100000, {}};
    const auto from = [&](const char* value) {
        return c::case_pg_intervals::rational(exact_decimal(value),
                                              limits.algebra.maximum_value_bits, work);
    };
    const auto threshold = from("1e-12");
    const auto compare = [&](const auto& first, const auto& second, const char* expected) {
        const auto difference = m::subtract(second, first, work);
        const auto error = m::absolute(m::subtract(difference, from(expected), work));
        CAPTURE(c::enclosed_linear::outward_word(error.upper));
        CHECK(m::compare(error.upper, threshold.lower) < 0);
    };
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            CAPTURE(i, j);
            compare(base[i].world_newtons[j], doubled[i].world_newtons[j], "0");
            compare(base[i].right_chart_newton_metres[j], doubled[i].right_chart_newton_metres[j],
                    i ? gyro[j] : "0");
        }
}

TEST_CASE("Gravity alone bends welded members carrying an eccentric tip body",
          "[.beam-body-gravity][V-BEAM][V-JOINT][BM-D01][BM-D05][BM-D06][CN-D04][CN-D05][CN-D06]["
          "FD-05][J1-D01][N4-05][verification][negative]") {
    advance_transverse_weld(WeldCheck::RigidBend);
}

namespace {
a::JsonToken tip_restart_input() {
    auto input = transverse_weld_input(WeldCheck::RigidBend);
    input.field("resources").set("maximum_wall_seconds", a::parse("900"));
    configure_beam_wall_budget(input);
    extend_beam_observations(input, {"0.00390625", "0.0048828125"});
    input.field("observations").elements[1].field("comparison").set("side", a::string("both"));
    input.field("analysis").set("intervals", a::parse(R"([
        {"start":0,"end":0.00390625,"step":0.001953125,"restart":"initial"},
        {"start":0.00390625,"end":0.0048828125,"step":0.0009765625,"restart":"step_change"}])"));

    return input;
}
} // namespace

TEST_CASE("An eccentric tip body restarts after a welded BDF2 step",
          "[.beam-tip-restart][V-BEAM][V-JOINT][BM-D01][BM-D05][BM-D06][CN-D04][CN-D05][CN-D06]["
          "FD-05][J1-D01][N4-05][verification][negative]") {
    verify_weld(tip_restart_input(), bend_sections.front(), 0, WeldCheck::RigidRestart);
}

TEST_CASE("Three-axis tip inertia balances the clamp before and after a step change",
          "[.beam-tip-spin][V-BEAM][V-JOINT][BM-D01][BM-D05][BM-D06][CN-D04][CN-D05][CN-D06]["
          "FD-05][J1-D01][N4-05][verification][negative]") {

    auto input = tip_restart_input();
    auto& initial = input.field("initial").field("state");
    auto& rigid = initial.field("rigids").elements.front().field("state");
    auto& tip = initial.field("beams").elements.back().field("nodes").elements.back();
    rigid.set("angular_velocity", a::parse("[2,-3,5]"));
    verify_weld(input, bend_sections.front(), 0, WeldCheck::MismatchedSpin);
    tip.set("angular_velocity", a::parse("[2,-3,-5]"));
    verify_weld(input, bend_sections.front(), 0, WeldCheck::MismatchedSpin);
    tip.set("angular_velocity", a::parse("[2,-3,5]"));
    tip.set("rotation", a::parse("[[1,0,0],[0,0,-1],[0,1,0]]"));
    verify_weld(input, bend_sections.front(), 0, WeldCheck::MismatchedSpin);
    tip.set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,1]]"));
    verify_weld(input, bend_sections.front(), 0, WeldCheck::SpinningTip);
}

namespace {
void advance_axial_weld(bool particle) {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true, 2);
    clamp_chain(input.field("model"));
    // Preserve the 300 s allocation of the single-step fixture per
    // step for the whole two-step Case. Instrumented builds use their
    // existing wall budget. Production checks a single Case deadline.
    input.field("resources").set("maximum_wall_seconds", a::parse("600"));
    configure_beam_wall_budget(input);
    input.field("analysis").set("loads", a::parse(R"([
        {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.5,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[2,0,0]}}
    ])"));
    extend_beam_observations(input, {"0.00390625", "0.00390625"});
    auto& observations = input.field("observations").elements;
    for (std::size_t i = 1; i < 3; ++i) {
        observations[i].field("point").field("target").set("id", a::string("2"));
        observations[i].field("point").set("coordinates", a::parse("[0.5,0,0]"));
        observations[i].set("quantity", a::string(i == 1 ? "velocity" : "acceleration"));
    }
    if (particle)
        add_moving_particles(input, false);
    verify_weld(input, section, 0, particle ? WeldCheck::ParticleTime : WeldCheck::WeldTime);
}
} // namespace

TEST_CASE("Welded members advance the coupled BDF2 history with Case observations",
          "[.beam-weld-time][V-BEAM][BM-D05][BM-D06][CN-D04][FD-05][J1-D01][N4-05][verification]["
          "negative]") {
    advance_axial_weld(false);
}

TEST_CASE("Welded particles follow BDF2 motion and receive gravity at the material station",
          "[.beam-particle-time][V-BEAM][BM-D05][BM-D06][CN-D04][CN-D05][CN-D06][FD-05][J1-D01][N4-"
          "05][verification][negative]") {
    advance_axial_weld(true);
}

TEST_CASE(
    "Welded members recover initial physical acceleration under simultaneous end loads",
    "[.beam-initial-weld][V-BEAM][BM-D05][BM-D06][CN-D04][FD-05][N4-05][verification][negative]") {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true);
    clamp_chain(input.field("model"));
    if constexpr (UVLAS_BEAM_WALL_SECONDS > 0)
        input.field("resources")
            .set("maximum_wall_seconds", a::parse(std::to_string(UVLAS_BEAM_WALL_SECONDS)));
    input.field("analysis").set("loads", a::parse(R"([
        {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[2,6,-3]}},
        {"kind":"couple","id":"2","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[0.05,0,0]}}
    ])"));
    verify_weld(input, section, 0, WeldCheck::InitialAcceleration);
    input.field("initial")
        .field("state")
        .field("beams")
        .elements.front()
        .field("nodes")
        .elements[1]
        .set("linear_velocity", a::parse("[1,0,0]"));
    verify_weld(input, section, 0, WeldCheck::ColdMismatch);
}

TEST_CASE("A transverse tip force converges to the independent Cosserat boundary value solution",
          "[.beam-transverse][V-BEAM][V-RECOVER][SI-D06][BM-D01][BM-D06][BM-D08]"
          "[CN-D04][FD-05][verification][negative]") {
    const auto& section = bend_sections.front();
    TipError previous{1, 1};
    for (const std::size_t count : {4U, 8U, 16U, 32U}) {
        auto input = weld_input(section, true, count);
        input.field("resources")
            .field("input")
            .set("maximum_typed_bytes", a::parse(std::to_string(1'000'000 * (count / 4))));
        CAPTURE(count);
        clamp_chain(input.field("model"));
        if constexpr (UVLAS_BEAM_WALL_SECONDS > 0)
            input.field("resources")
                .set("maximum_wall_seconds", a::parse(std::to_string(UVLAS_BEAM_WALL_SECONDS)));
        auto force = a::parse(
            R"({"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[0,6,0]}})");
        force.field("target").field("target").set("id", a::string(std::to_string(count)));
        force.field("target").field("coordinates").elements.front() =
            a::parse(std::to_string(1.0 / static_cast<double>(count)));
        input.field("analysis").field("loads").elements.push_back(std::move(force));
        verify_weld(input, section, 2, WeldCheck::Transverse, &previous);
        if (count == 4) {
            // Exchange rectangle sides and rotate the load into the other
            // bending plane: the same reference must hold with opposite z.
            for (auto& beam : input.field("model").field("beams").elements)
                beam.field("section").set("sides", a::parse("[0.2,0.1]"));
            input.field("analysis")
                .field("loads")
                .elements.front()
                .field("series")
                .set("value", a::parse("[0,0,-6]"));
            TipError rotated{1, 1};
            verify_weld(input, section, 1, WeldCheck::Transverse, &rotated);
            CHECK(std::abs(previous.position - rotated.position) < 1e-12);
            CHECK(std::abs(previous.angle - rotated.angle) < 1e-12);
            input.field("numerics").field("newton").set("maximum_iterations", a::parse("1"));
            verify_weld(input, section, 1, WeldCheck::IterationLimit);
        }
    }
}

TEST_CASE("Static cuts follow welded physical stations in either material direction",
          "[.beam-weld][beam-reversal][V-BEAM][BM-D06][CN-D04][FD-05][verification][negative]") {
    const auto& section = bend_sections.front();
    for (auto check :
         {WeldCheck::ForwardPair, WeldCheck::ReversePair, WeldCheck::ReverseMiddle,
          WeldCheck::ReverseJunction, WeldCheck::BadWeldFrame, WeldCheck::Unsupported}) {
        CAPTURE(check);
        const bool middle = check == WeldCheck::ReverseMiddle;
        auto input = weld_input(section, true, middle ? 4 : 2);
        auto& model = input.field("model");
        clamp_chain(model);
        auto& joints = model.field("joints").elements;
        if (check != WeldCheck::ForwardPair) {
            constexpr auto turn = "[[-1,0,0],[0,-1,0],[0,0,1]]";
            for (std::size_t i = 1; i <= (middle ? 2U : 1U); ++i) {
                auto& reference_nodes = model.field("beams").elements[i].field("nodes").elements;
                auto& poses = input.field("initial")
                                  .field("state")
                                  .field("beams")
                                  .elements[i]
                                  .field("nodes")
                                  .elements;
                for (auto* pair : {&reference_nodes, &poses}) {
                    std::swap((*pair)[0], (*pair)[1]);
                    for (auto& item : *pair)
                        item.set("rotation", a::parse(turn));
                }
            }
            joints[0].set("second_end", a::string("end"));
            if (check != WeldCheck::BadWeldFrame)
                joints[0].field("relative").set("rotation", a::parse(turn));
            if (middle) {
                joints[1].set("first_end", a::string("start"));
                joints[1].set("second_end", a::string("end"));
                joints[2].set("first_end", a::string("start"));
                joints[2].field("relative").set("rotation", a::parse(turn));
            }
        }
        auto load = a::parse(
            R"({"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[20,0,0]}})");
        if (middle) {
            load.field("target").field("target").set("id", a::string("4"));
            load.field("target").set("coordinates", a::parse("[0.25,0,0]"));
        } else if (check == WeldCheck::ForwardPair || check == WeldCheck::ReverseJunction)
            load.field("target").set("coordinates", a::parse("[0.5,0,0]"));
        if (check == WeldCheck::Unsupported)
            load.field("series").set("value", a::parse("[0,6,0]"));
        auto& loads = input.field("analysis").field("loads").elements;
        loads.push_back(load);
        verify_weld(input, section, 0, check);
        if (check == WeldCheck::ForwardPair || check == WeldCheck::ReversePair || middle) {
            loads.clear();
            load.set("kind", a::string("couple"));
            load.field("series").set("value", a::parse("[0,300,0]"));
            model.field("beams").elements.back().field("loads").elements.push_back(std::move(load));
            verify_weld(input, section, 1, check);
            auto& moment = model.field("beams").elements.back().field("loads").elements.back();
            moment.field("series").set("value", a::parse("[0,0,-75]"));
            verify_weld(input, section, 2, check);
            if (check == WeldCheck::ReversePair) {
                moment.field("series").set("value", a::parse("[2,0,0]"));
                verify_weld(input, section, 0, WeldCheck::Unsupported);
                moment.field("series").set("value", a::parse("[0,300,0]"));
                moment.set("frame", a::string("body"));
                verify_weld(input, section, 0, WeldCheck::Unsupported);
            }
        }
    }
}

TEST_CASE("End couples solve a four-member welded cantilever beyond pi",
          "[.beam-weld][V-BEAM][BM-D06][CN-D04][FD-05][verification][negative]") {
    // EI times 4.5/m for each height and bending axis, in N*m.
    constexpr std::array y{"300", "30", "0.3"};
    constexpr std::array z{"75", "0.075", "0.000000075"};
    for (std::size_t i = 0; i < bend_sections.size(); ++i) {
        const auto& section = bend_sections.at(i);
        for (const std::size_t axis : {1U, 2U}) {
            auto input = weld_input(section, true);
            clamp_chain(input.field("model"));
            auto load = a::parse(
                R"({"kind":"couple","id":"1","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[0,0,0]}})");
            load.field("series").field("value").elements.at(axis) =
                a::parse(axis == 1 ? y.at(i) : z.at(i));
            auto& loads = input.field("analysis").field("loads").elements;
            loads.push_back(std::move(load));
            verify_weld(input, section, axis, WeldCheck::Bend);
            if (i == 0 && axis == 1) {
                loads.back().field("series").set("value", a::parse("[0,900,0]"));
                verify_weld(input, section, axis, WeldCheck::BendBranch);
                loads.back().field("series").set("value", a::parse("[0,300,1]"));
                verify_weld(input, section, 0, WeldCheck::Unsupported);
                loads.back().field("series").set("value", a::parse("[0,-300,0]"));
                loads.back().field("target").field("target").set("id", a::string("3"));
                loads.back().field("target").set("coordinates", a::parse("[0,0,0]"));
                input.field("model")
                    .field("beams")
                    .elements.at(2)
                    .field("loads")
                    .elements.push_back(std::move(loads.back()));
                loads.clear();
                verify_weld(input, section, axis, WeldCheck::BendJunction);
            }
        }
    }
}

a::JsonToken preload_case(const BendSection& section) {
    auto input = weld_input(section, true);
    auto& model = input.field("model");
    model.field("beams").elements.back().field("section").set("young", a::parse("2000000"));
    clamp_chain(model);
    input.field("analysis").set("loads", a::parse(R"([
       {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[10,0,0]}},
       {"kind":"point_force","id":"2","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[20,0,0]}}
    ])"));
    for (auto& beam : model.field("beams").elements)
        beam.set(
            "viscosity",
            a::parse(
                R"([[1,0,0,0,0,0],[0,2,0,0,0,0],[0,0,3,0,0,0],[0,0,0,4,0,0],[0,0,0,0,5,0],[0,0,0,0,0,6]])"));
    configure_beam_wall_budget(input);
    return input;
}

TEST_CASE(
    "Curved welded equilibria preserve the full three-dimensional mass damping and tangent",
    "[.beam-weld-curved][V-BEAM][BM-D01][BM-D06][SI-D04][SI-D05][SI-D09][CN-D04][FD-05][EIG-06]["
    "verification][negative]") {
    const auto& section = bend_sections.front();
    auto input = preload_case(section);
    auto& beams = input.field("model").field("beams").elements;
    beams.back().field("section").set("young", a::parse("1000000"));
    auto& loads = input.field("analysis").field("loads").elements;
    loads.resize(1);
    loads.front().set("kind", a::string("couple"));
    loads.front().field("target").field("target").set("id", a::string("4"));
    for (const std::size_t axis : {1U, 2U}) {
        loads.front().field("series").set("value", a::parse(axis == 1 ? "[0,300,0]" : "[0,0,75]"));
        verify_weld(input, section, axis, WeldCheck::Curved);
    }
    loads.front().set("frame", a::string("body"));
    verify_weld(input, section, 0, WeldCheck::SidePreload);
}

TEST_CASE("Following end forces retain the nonsymmetric tangent in a rotated welded chain",
          "[.beam-weld-follower][V-BEAM][BM-D01][BM-D06][SI-D04][SI-D09][CN-D04][FD-05][EIG-06]["
          "verification]["
          "negative]") {
    const auto& section = bend_sections.front();
    auto input = preload_case(section);
    auto& model = input.field("model");
    const auto rotation = a::parse("[[0,-1,0],[1,0,0],[0,0,1]]");
    model.field("supports")
        .elements.front()
        .field("motion")
        .field("origin")
        .set("rotation", rotation);
    auto& beams = model.field("beams").elements;
    auto& states = input.field("initial").field("state").field("beams").elements;
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 2; ++j) {
            auto& node = beams[i].field("nodes").elements[j];
            auto& pose = states[i].field("nodes").elements[j];
            node.set("rotation", rotation);
            pose.set("rotation", rotation);
            auto& x = node.field("origin").elements;
            std::swap(x[0], x[1]);
            pose.set("position", node.field("origin"));
        }
    }
    auto& loads = input.field("analysis").field("loads").elements;
    loads.front().field("series").set("value", a::parse("[0,4,0]"));
    loads.back().set("frame", a::string("body"));
    const auto apply = [&](std::size_t beam, const char* id, const char* value) {
        auto local = loads.back();
        local.set("id", a::string(id));
        local.field("target").field("target").set("id", a::string(std::to_string(beam + 1)));
        local.field("target").set("coordinates", a::parse("[0,0,0]"));
        local.field("series").set("value", a::parse(value));
        beams[beam].field("loads").elements.push_back(std::move(local));
    };
    apply(2, "3", "[6,0,0]");
    apply(0, "4", "[7,0,0]");
    verify_weld(input, section, 0, WeldCheck::Follower);
    auto& origin = model.field("supports").elements.front().field("motion").field("origin");
    origin.set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,1]]"));
    verify_weld(input, section, 0, WeldCheck::SidePreload);
    origin.set("rotation", rotation);
    loads.back().field("series").set("value", a::parse("[0,1,0]"));
    verify_weld(input, section, 0, WeldCheck::SidePreload);
}

TEST_CASE("The full conservative welded spectrum retains a negative mode under compression",
          "[.beam-weld-compression][N4-07][V-BEAM][BM-D06][SI-D09]"
          "[CN-D04][FD-05][EIG-03][EIG-06][verification][negative]") {
    const auto& section = bend_sections.front();
    auto input = preload_case(section);
    auto& loads = input.field("analysis").field("loads").elements;
    loads.front().field("series").set("value", a::parse("[-30,0,0]"));
    loads.back().field("series").set("value", a::parse("[-60,0,0]"));
    verify_weld(input, section, 0, WeldCheck::CompressionModes);
}

TEST_CASE("Loaded axial welds return all original operators with the clamp wrench",
          "[.beam-weld-preload][N4-07][V-BEAM][BM-D01][BM-D06][SI-D05][SI-D09]"
          "[CN-D04][FD-05][EIG-03][EIG-06][verification][negative]") {
    const auto& section = bend_sections.front();
    auto input = preload_case(section);
    verify_weld(input, section, 0, WeldCheck::Preload);
    auto& loads = input.field("analysis").field("loads").elements;
    loads.front().field("series").set("value", a::parse("[-10,0,0]"));
    loads.back().field("series").set("value", a::parse("[-20,0,0]"));
    verify_weld(input, section, 0, WeldCheck::Compression);
    for (auto& load : input.field("analysis").field("loads").elements)
        load.field("series").set("value", a::parse("[0,1,0]"));
    verify_weld(input, section, 0, WeldCheck::SidePreload);
}

ImportedBeamCase read_nastran_chain(const a::JsonToken* input = nullptr) {
    namespace rd = io::detail;
    const std::filesystem::path folder{UVLAS_NASTRAN_BEAM_DIR};
    const auto wire = input ? input->wire() : std::string{};
    const auto loaded =
        input
            ? app::validate_case_memory(std::as_bytes(std::span{wire.data(), wire.size()}), folder)
            : app::validate_case_file(folder / "case.json");
    if (!loaded)
        FAIL(loaded.error().stage << " " << loaded.error().location);
    const auto& schema = take(loaded->input.view()).schema;
    core::ResourcePlan plan{budget};
    auto si = convert_beam_case(schema, plan);
    const rd::MeshSidecarBindingLimits binding{
        {{32000,
          128,
          2048,
          2048,
          4096,
          1024,
          32000,
          {io::ParserAllocationMode::EstimateAdmission, budget}},
         exact_limits,
         2048,
         2048,
         300000},
        {32000, 128, 128, 512, 128, 128, 300000},
        {32000, 1024, 128, 128, 1024, 300000},
        {128, 128, 128, 300000},
        {128, 128, 300000},
        {128, 128, 300000},
        128,
        300000};
    const auto sidecar = take(rd::bind_external_mesh_sidecar(
        schema, loaded->references, rd::MeshGeometryId{3}, binding, plan, {}, nullptr));
    auto deck = take(rd::prepare_referenced_nastran_deck(
        loaded->references, loaded->identity, io::SourceId{1}, binding.nastran, plan, {}));
    auto coordinates =
        take(rd::NastranCoordinateCards::prepare(std::move(deck), binding.coordinates, plan, {}));
    auto shells =
        take(rd::NastranShellCards::prepare(std::move(coordinates), binding.shells, plan, {}));
    auto isotropic =
        take(rd::NastranIsotropicShellCards::prepare(std::move(shells), {32, 32000}, plan, {}));
    const auto cards =
        take(rd::NastranLaminateCards::prepare(std::move(isotropic), {32, 32000}, plan, {}));
    const structure::PgReferenceLimits pg{exact_limits, 20000000, 10000000, {}};
    const c::CasePgReferenceLimits preparation{
        {exact_limits, 4, {}},
        {exact_limits, 2000, 20000000, 100000, {}},
        {exact_limits, 8, 8, 8, 8, 8, 8, 8, 32000, 32000, 32000, {}},
        pg,
        100000,
        {}};
    const rd::ExternalSidecarPgLimits qualification{{pg, 8}, {8, 32, 32, 8, 32000}, 8, 32000};
    const c::CaseNastranReferenceInputLimits native_limits{
        {2, 5, 2},       {8, 8, 32000}, {8, 8, 32000},   {8, 32000}, {8, 8, 32000},
        {pg, 300000, 8}, {pg, 300000},  {pg, 300000, 8}, 4};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    auto native = take(c::CaseNastranReferenceInputs::prepare(
        si, sidecar, cards, preparation, qualification, native_limits, workspace, plan, nullptr));
    REQUIRE(native.beams().size() == 4);
    return {std::move(si), std::move(native)};
}

TEST_CASE("A welded chain agrees with four authenticated CBEAM records",
          "[.nastran-weld][V-BEAM][IO4-03][BM-D06][CN-D04][FD-05][verification][negative]") {
    std::ifstream file{std::filesystem::path{UVLAS_NASTRAN_BEAM_DIR} / "case.json"};
    REQUIRE(file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{file}, {}});
    auto& beams = input.field("model").field("beams").elements;
    SECTION("The analytical tip and the support balance are unchanged") {
        const auto imported = read_nastran_chain();
        core::ResourcePlan short_plan{0};
        const auto exhausted = c::prepare_case_beam_reference_input(
            imported.source, 1, BeamSectionSymmetry::Exact, limits, short_plan, &imported.native);
        REQUIRE_FALSE(exhausted);
        CHECK(exhausted.error().code == core::FailureCode::ResourceExceeded);
        auto stopped = limits;
        // NOLINTNEXTLINE(misc-const-correctness): MSVC request_stop() is non-const.
        std::stop_source stop;
        REQUIRE(stop.request_stop());
        stopped.cancellation = stop.get_token();
        core::ResourcePlan plan{budget};
        const auto cancelled = c::prepare_case_beam_reference_input(
            imported.source, 1, BeamSectionSymmetry::Exact, stopped, plan, &imported.native);
        REQUIRE_FALSE(cancelled);
        CHECK(cancelled.error().code == core::FailureCode::Cancelled);
        verify_weld(input, bend_sections.front(), 0, WeldCheck::Solve, nullptr, nullptr, nullptr,
                    nullptr, &imported);
    }
    auto& first = beams.front();
    auto& section = first.field("section");
    SECTION("Different Case with the same beam IDs and the same deck") {
        const auto imported = read_nastran_chain();
        section.set("source", a::string("other section"));
        const auto changed = read_nastran_chain(&input);
        core::ResourcePlan plan{budget};
        const auto stale = c::prepare_case_beam_reference_input(
            changed.source, 1, BeamSectionSymmetry::Exact, limits, plan, &imported.native);
        CHECK_FALSE(stale);
        if (!stale)
            CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    }
    SECTION("A valid Case member disagrees with the declared CBEAM") {
        SECTION("Wrong torsional rigidity") {
            section.field("stiffness").elements[3].elements[3] = a::parse("16");
        }
        SECTION("Wrong line density") {
            section.set("line_density", a::parse("0.047"));
        }
        SECTION("Torsion constant substituted for polar inertia") {
            section.field("inertia").elements[0].elements[0] = a::parse("0.000069");
        }
        SECTION("Wrong position of the member") {
            for (auto& node : first.field("nodes").elements)
                node.field("origin").elements[1] = a::parse("0.1");
        }
        SECTION("Right-handed frame turned around the beam axis") {
            for (auto& node : first.field("nodes").elements)
                node.set("rotation", a::parse("[[1,0,0],[0,0,-1],[0,1,0]]"));
        }
        const auto imported = read_nastran_chain(&input);
        core::ResourcePlan plan{budget};
        // Every changed section/frame is valid on its own. Only the deck disagrees.
        REQUIRE(c::prepare_case_beam_reference_input(imported.source, 1, BeamSectionSymmetry::Exact,
                                                     limits, plan));
        const auto rejected = c::prepare_case_beam_reference_input(
            imported.source, 1, BeamSectionSymmetry::Exact, limits, plan, &imported.native);
        CHECK_FALSE(rejected);
        if (!rejected)
            CHECK(rejected.error().code == core::FailureCode::InvalidInput);
    }
}

TEST_CASE("A clamped welded chain solves its position from independent tip and junction loads",
          "[.beam-weld][V-BEAM][BM-D06][CN-D04][FD-05][verification][negative]") {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true);
    auto& model = input.field("model");
    model.field("beams").elements.back().field("section").set("young", a::parse("2000000"));
    clamp_chain(model);
    input.field("analysis").set("loads", a::parse(R"([
       {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"2"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[10,0,0]}},
       {"kind":"point_force","id":"2","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[20,0,0]}}
    ])"));
    SECTION("two axial loads and a change of stiffness") {
        verify_weld(input, section, 0, WeldCheck::Solve);
    }
    auto& loads = input.field("analysis").field("loads").elements;
    auto& beams = model.field("beams").elements;
    const auto at_start = [&](const char* id, const char* owner, const char* value) {
        auto load = loads.front();
        load.set("id", a::string(id));
        load.field("target").field("target").set("id", a::string(owner));
        load.field("target").set("coordinates", a::parse("[0,0,0]"));
        load.field("series").set("value", a::parse(value));
        return load;
    };
    SECTION("beam loads on the opposite side of the weld and at the tip") {
        beams[2].field("loads").elements.push_back(at_start("1", "3", "[10,0,0]"));
        beams[3].field("loads").elements.push_back(loads.back());
        loads.clear();
        verify_weld(input, section, 0, WeldCheck::MemberLoads);
    }
    SECTION("analysis and beam loads share one weld and load the clamp directly") {
        loads.front().field("series").set("value", a::parse("[4,0,0]"));
        beams[2].field("loads").elements.push_back(at_start("3", "3", "[6,0,0]"));
        beams[0].field("loads").elements.push_back(at_start("4", "1", "[7,0,0]"));
        verify_weld(input, section, 0, WeldCheck::MixedLoads);
    }
    SECTION("a beam cannot declare a load on its neighbour") {
        beams[1].field("loads").elements.push_back(at_start("3", "3", "[6,0,0]"));
        verify_weld(input, section, 0, WeldCheck::WrongLoadOwner);
    }
    SECTION("a reordered Case cannot reuse members in the old order") {
        beams[2].field("loads").elements.push_back(at_start("3", "3", "[6,0,0]"));
        std::swap(beams[1], beams[2]);
        verify_weld(input, section, 0, WeldCheck::WrongOrder);
    }
    SECTION("combined axial and transverse force") {
        input.field("analysis")
            .field("loads")
            .elements[1]
            .field("series")
            .set("value", a::parse("[20,1,0]"));
        verify_weld(input, section, 0, WeldCheck::Unsupported);
    }
    SECTION("free rotation at the root") {
        model.field("supports").elements.front().set("components", a::parse("[0,1,2,3,4]"));
        verify_weld(input, section, 0, WeldCheck::Unsupported);
    }
    SECTION("coincident ends without a weld") {
        model.field("joints").elements.pop_back();
        verify_weld(input, section, 0, WeldCheck::Unsupported);
    }
}

TEST_CASE("A balanced axial load matches the welded tangent and extended equilibrium",
          "[.beam-weld][V-BEAM][BM-D06][CN-D04][FD-05][verification]") {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, true);
    input.field("analysis").set("loads", a::parse(R"([
       {"kind":"point_force","id":"1","target":{"target":{"kind":"beam","id":"1"},"coordinates":[0,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[-20,0,0]}},
       {"kind":"point_force","id":"2","target":{"target":{"kind":"beam","id":"4"},"coordinates":[0.25,0,0],"side":"interior"},"frame":"world","series":{"kind":"constant","value":[20,0,0]}}
    ])"));
    verify_weld(input, section, 0, WeldCheck::Stretch);
    verify_weld(input, section, 0, WeldCheck::Stretched);
}

TEST_CASE("Beam end welds retain a branch and close a rotated offset cycle",
          "[.beam-weld][V-BEAM][CN-D04][FD-05][verification]") {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, false);
    verify_weld(input, section, 0);
    auto& load = input.field("analysis").field("loads").elements.front();
    load.set("kind", a::string("couple"));
    load.set("frame", a::string("body"));
    verify_weld(input, section, 0, WeldCheck::BodyCouple);
}

TEST_CASE("Beam end welds reject inconsistent frames and retain stationary candidates",
          "[.beam-weld][V-BEAM][CN-D04][FD-05][negative][verification]") {
    const auto& section = bend_sections.front();
    auto input = weld_input(section, false);
    auto& edges = input.field("model").field("joints").elements;
    SECTION("improper relative rotation") {
        edges[2].field("relative").set("rotation", a::parse("[[0,1,0],[1,0,0],[0,0,1]]"));
        verify_weld(input, section, 0, WeldCheck::Invalid);
    }
    SECTION("rotational closure") {
        edges[2].field("relative").set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,1]]"));
        verify_weld(input, section, 0, WeldCheck::Invalid);
    }
    SECTION("translation closure") {
        edges[2].field("relative").set("origin", a::parse("[1,0,0]"));
        verify_weld(input, section, 0, WeldCheck::Invalid);
    }
    SECTION("wrong material endpoint") {
        edges[0].set("first_end", a::string("start"));
        verify_weld(input, section, 0, WeldCheck::Invalid);
    }
    SECTION("current placement") {
        verify_weld(input, section, 0, WeldCheck::Shift);
    }
    SECTION("resource and stop limits") {
        verify_weld(input, section, 0, WeldCheck::Resources);
    }
}

TEST_CASE("One four-member Case transfers the pure bend through three end welds",
          "[.beam-weld][V-BEAM][BM-D06][CN-D04][FD-05][verification]") {
    for (const auto& section : bend_sections)
        for (const auto axis : {1U, 2U})
            verify_weld(weld_input(section, true), section, axis);
}

TEST_CASE("Pure bending matches the analytic circle and both end couples across three thicknesses",
          "[.beam-bending][V-BEAM][BM-D01][BM-D06][BM-D08][verification]") {
    for (std::size_t i = 0; i < bend_sections.size(); ++i)
        check_loaded_beam_endpoints(FreeSeries::Bending, {}, i);
}

TEST_CASE("Axial and torsional patches retain the physical rectangular section",
          "[.beam-patch][V-BEAM][BM-D01][BM-D02][BM-D07][BM-D08][verification][negative]") {
    check_loaded_beam_endpoints(FreeSeries::Patch);
}

TEST_CASE(
    "Moving a material section origin preserves the eccentric beam mass and elastic work",
    "[.beam-origin][V-BEAM][BM-D01][BM-D02][BM-D03][BM-D05][BM-D06][verification][negative]") {
    namespace m = aero::detail::p1;
    using I = c::BeamMassInterval;
    auto base = std::make_unique<OriginResponse>();
    auto moved = std::make_unique<OriginResponse>();
    check_loaded_beam_endpoints(FreeSeries::Origin, {}, 0, base.get());
    check_loaded_beam_endpoints(FreeSeries::OriginShift, {}, 0, moved.get());
    m::Work work{0, 1000000, {}};
    const auto add = [&](const I& x, const I& y) { return m::add(x, y, work); };
    const auto mul = [&](const I& x, const I& y) { return m::multiply(x, y, work); };
    const auto ratio = [&](std::int64_t num, std::int64_t den) {
        return m::divide(m::integer(num), m::integer(den), work);
    };
    const auto tolerance = ratio(1, 10000000000LL);
    const auto near = [&](const I& x, const I& y) {
        const auto error = m::absolute(m::subtract(x, y, work));
        CAPTURE(c::enclosed_linear::outward_word(error.upper));
        CHECK(m::compare(error.upper, tolerance.lower) < 0);
    };
    near(base->energy, moved->energy);
    // Unit spin about x. J_c + m(c_y^2+c_z^2) and the centroid momentum.
    near(base->section_mass[21], ratio(2068, 10000));
    near(base->section_mass[9], ratio(-6, 100));
    near(base->section_mass[15], ratio(10, 100));
    near(moved->section_mass[21], ratio(2074, 10000));
    near(moved->section_mass[9], ratio(-12, 100));
    near(moved->section_mass[15], ratio(2, 100));

    // d(r+Ra) = dr + R(dtheta x a), R = I at node zero.
    const auto transform = [&](std::size_t row, std::size_t col) -> I {
        if (row == col)
            return m::integer(1);
        if (row / 6 != col / 6)
            return {};
        if (row % 6 == 0 && col % 6 == 4)
            return ratio(-3, 100);
        if (row % 6 == 0 && col % 6 == 5)
            return ratio(-4, 100);
        if (row == 1 && col == 3)
            return ratio(3, 100);
        if (row == 2 && col == 3)
            return ratio(4, 100);
        if (row == 8 && col == 9)
            return ratio(5, 100);
        return {};
    };
    const auto congruence = [&](const auto& matrix, std::size_t n, std::size_t i, std::size_t j) {
        I result{};
        for (std::size_t r = 0; r < n; ++r) {
            const auto left = transform(r, i);
            if (m::exact_zero(left))
                continue;
            for (std::size_t k = 0; k < n; ++k) {
                const auto right = transform(k, j);
                if (!m::exact_zero(right))
                    result = add(result, mul(left, mul(matrix[n * r + k], right)));
            }
        }
        return result;
    };
    const std::array offset{I{}, ratio(4, 100), ratio(-3, 100)};
    // Second derivative of R exp(theta) a, contracted with the
    // translational force in material axes.
    const auto curvature = [&](std::size_t i, std::size_t j) -> I {
        if (i / 6 != j / 6 || i % 6 < 3 || j % 6 < 3)
            return {};
        const auto n = 6 * (i / 6);
        const auto& f = moved->force;
        std::array local{f[n], f[n + 1], f[n + 2]};
        if (n != 0) {
            local[1] = add(mul(ratio(4, 5), f[7]), mul(ratio(3, 5), f[8]));
            local[2] = add(mul(ratio(-3, 5), f[7]), mul(ratio(4, 5), f[8]));
        }
        const auto r = i % 3, k = j % 3;
        auto value = m::scale(add(mul(local[r], offset[k]), mul(local[k], offset[r])), -1);
        if (i == j)
            for (std::size_t d = 0; d < 3; ++d)
                value = m::subtract(value, mul(local[d], offset[d]), work);
        return value;
    };
    bool nonzero = false;
    for (std::size_t i = 0; i < 12; ++i) {
        CAPTURE(i);
        I pulled{};
        for (std::size_t k = 0; k < 12; ++k)
            pulled = add(pulled, mul(transform(k, i), moved->force[k]));
        near(base->force[i], pulled);
        for (std::size_t j = 0; j < 12; ++j) {
            CAPTURE(j);
            if (i < 6 && j < 6)
                near(base->section_mass[6 * i + j], congruence(moved->section_mass, 6, i, j));
            near(base->mass[12 * i + j], congruence(moved->mass, 12, i, j));
            const auto geometric = curvature(i, j);
            nonzero |= m::compare(m::absolute(geometric).lower, tolerance.upper) > 0;
            near(base->tangent[12 * i + j], add(congruence(moved->tangent, 12, i, j), geometric));
        }
    }
    CHECK(nonzero);
}

TEST_CASE(
    "Recover the physical cut wrench without imposing nodal equilibrium",
    "[.beam-cut][V-BEAM][V-RECOVER][BM-D02][BM-D03][BM-D07][SI-D06][verification][negative]") {
    namespace m = aero::detail::p1;
    namespace en = c::enclosed_linear;
    using Normal = c::CaseBeamCutNormal;
    using I = c::BeamMassInterval;
    std::ifstream fixture_file(UVLAS_BEAM_LOADED_FIRST_FIXTURE);
    REQUIRE(fixture_file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{fixture_file}, {}});
    set_origin_case(input, false);
    auto& states = input.field("initial")
                       .field("state")
                       .field("beams")
                       .elements.front()
                       .field("nodes")
                       .elements;
    states.front().set("position", a::parse("[2,-1,3]"));
    states.back().set("position", a::parse("[3.8,-0.9,2.95]"));
    states.back().set("linear_velocity", a::parse("[0.5,0.2,-0.1]"));
    auto& member = input.field("model").field("beams").elements.front();
    member.field("section").set("stiffness",
                                a::parse(R"([[50,0,0,0,2,0],[0,40,0,3,0,0],[0,0,30,0,0,4],
       [0,3,0,20,0,0],[2,0,0,0,15,0],[0,0,4,0,0,10]])"));
    member.set("viscosity", a::parse(R"([[1,2,-3,4,-5,6],[2,4,-6,8,-10,12],[-3,-6,9,-12,15,-18],
       [4,8,-12,16,-20,24],[-5,-10,15,-20,25,-30],[6,12,-18,24,-30,36]])"));
    member.set("residual_energy", a::parse("5"));
    const auto source = checked_case_root(input);
    core::ResourcePlan plan{take(take(source.source_case()).get().root())
                                .resources.record()
                                .maximum_memory_bytes.unsigned_value()};
    const auto beam = take(
        c::prepare_case_beam_reference_input(source, 1, BeamSectionSymmetry::Exact, limits, plan));
    const core::AcceptancePlan assessments{
        {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
         {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
         {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
         {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
    const auto model =
        take(c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    namespace pchip = aero::detail::pchip;
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const auto step = take(c::CaseBeamStepTrial::initial(
        model, core::TrialId{1}, core::NumericalGeneration{1}, beam, generations,
        {stamp, 0, 0, pchip::RequestedSide::Right},
        take(c::prepare_case_beam_cold_start_nodes(source, beam, limits, plan)),
        core::Precision::TwoWord, limits, plan));
    const auto before = step.trial().target();
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    const auto width = exact_decimal("1e-35");
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassLimits mass{768, 70000000, {}};
    const auto law = take(c::CaseBeamConstitutiveReference::prepare(
        beam, {generations.reference, generations.precision}, log, limits, mass, plan));
    const auto stale_law = take(c::CaseBeamConstitutiveReference::prepare(
        beam, {generations.reference, core::PrecisionGeneration{3}}, log, limits, mass, plan));
    c::CaseBeamSectionCut cut{q("1", "2"), Normal::Increasing, {}};
    const auto recover = [&](const c::CaseBeamConstitutiveReference& material,
                             const c::CaseBeamMassGenerations& ids,
                             const c::CaseBeamMassLimits& allowance, core::ResourcePlan& resource) {
        return c::CaseBeamInertiaNewton::recover_section(beam, material, step, ids, cut, log,
                                                         limits, allowance, workspace, resource);
    };
    const auto reject = [&](const auto& outcome, core::FailureCode code) {
        REQUIRE_FALSE(outcome);
        CHECK(outcome.error().code == code);
        CHECK(step.trial().active());
        CHECK(step.trial().target() == before);
    };
    auto stale = generations;
    stale.chart = core::ChartGeneration{6};
    reject(recover(law, stale, mass, plan), core::FailureCode::StaleGeneration);
    reject(recover(stale_law, generations, mass, plan), core::FailureCode::StaleGeneration);
    auto short_work = mass;
    short_work.maximum_scalar_work = 1;
    reject(recover(law, generations, short_work, plan), core::FailureCode::ResourceExceeded);
    core::ResourcePlan empty{0};
    reject(recover(law, generations, mass, empty), core::FailureCode::ResourceExceeded);
    cut.normal = Normal::Unspecified;
    reject(recover(law, generations, mass, plan), core::FailureCode::InvalidInput);
    cut.normal = Normal::Increasing;
    cut.world_origin_metres[2] = {m::integer(1).lower, m::integer(0).upper};
    reject(recover(law, generations, mass, plan), core::FailureCode::InvalidInput);
    cut.world_origin_metres[2] = m::integer(0);
    for (const int index : {-1, 101}) {
        cut.fraction = q(std::to_string(index), "100");
        reject(recover(law, generations, mass, plan), core::FailureCode::InvalidInput);
    }
    m::Work work{0, 100000, {}};
    const auto near = [&](const I& actual, double expected) {
        const auto error = en::outward_word(
            m::absolute(m::subtract(actual, en::finite_word(expected), work)).upper);
        CAPTURE(error, expected);
        CHECK(error < 1.e-10);
    };
    const auto angle = std::atan2(3., 4.);
    constexpr double length = 1.75;
    const auto axial = .05 / length;
    const auto shear = angle / (8. * length);
    const auto twist = angle / length - .02;
    const auto rate = .5 / length + 10. * shear;
    using Six = std::array<double, 6>;
    const Six elastic{50. * axial,  40. * shear + 3. * twist,
                      -30. * shear, 3. * shear + 20. * twist,
                      2. * axial,   -4. * shear};
    const Six viscous{rate, 2. * rate, -3. * rate, 4. * rate, -5. * rate, 6. * rate};
    Six total{};
    for (std::size_t i = 0; i < 6; ++i)
        total[i] = elastic[i] + viscous[i];
    using Three = std::array<double, 3>;
    for (const int index : {0, 43, 100}) {
        const double ratio = index / 100.;
        const auto cosine = std::cos(ratio * angle);
        const auto sine = std::sin(ratio * angle);
        const Three point{2. + 1.8 * ratio, -1. + (sine + 1. - cosine) / 8.,
                          3. + (1. - cosine - sine) / 8.};
        const auto rotate = [&](const Six& x, std::size_t j) -> Three {
            return {x[j], cosine * x[j + 1] - sine * x[j + 2], sine * x[j + 1] + cosine * x[j + 2]};
        };
        cut.fraction = q(std::to_string(index), "100");
        for (const auto normal : {Normal::Increasing, Normal::Decreasing})
            for (const auto& origin : {Three{}, Three{1., -2., .5}}) {
                cut.normal = normal;
                const auto sign = normal == Normal::Increasing ? 1. : -1.;
                CAPTURE(index, sign, origin);
                for (std::size_t i = 0; i < 3; ++i)
                    cut.world_origin_metres[i] = en::finite_word(origin[i]);
                const auto result = take(recover(law, generations, mass, plan));
                CHECK(result.target == before);
                CHECK(result.normal == normal);
                CHECK_FALSE(result.local_stress_available);
                CHECK(result.used_work <= mass.maximum_scalar_work);
                near(result.fraction, ratio);
                for (std::size_t i = 0; i < 3; ++i) {
                    near(result.world_origin_metres[i], origin[i]);
                    near(result.frame.world_metres[i], point[i]);
                }
                const std::array<double, 9> rotation{1.,    0., 0.,   0.,    cosine,
                                                     -sine, 0., sine, cosine};
                for (std::size_t i = 0; i < 9; ++i)
                    near(result.frame.rotation[i], rotation[i]);
                const auto compare = [&](const c::CaseBeamCutWrench& out, const Six& value) {
                    const auto force = rotate(value, 0);
                    const auto moment = rotate(value, 3);
                    for (std::size_t i = 0; i < 6; ++i)
                        near(out.material[i], value[i]);
                    for (std::size_t i = 0; i < 3; ++i) {
                        const auto j = (i + 1) % 3;
                        const auto k = (i + 2) % 3;
                        near(out.world_newtons[i], sign * force[i]);
                        near(out.world_newton_metres[i],
                             sign * (moment[i] + (point[j] - origin[j]) * force[k] -
                                     (point[k] - origin[k]) * force[j]));
                    }
                };
                compare(result.elastic, elastic);
                compare(result.viscous, viscous);
                compare(result.total, total);
            }
    }
}

TEST_CASE("An eccentric material point transfers the section frame wrench and its tangent",
          "[.beam-frame][V-BEAM][BM-D01][BM-D06][BM-D08][verification][negative]") {
    namespace m = aero::detail::p1;
    namespace en = c::enclosed_linear;
    namespace ref = test::frame;
    using I = c::BeamMassInterval;
    std::ifstream fixture_file(UVLAS_BEAM_LOADED_FIRST_FIXTURE);
    REQUIRE(fixture_file.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{fixture_file}, {}});
    set_origin_case(input, false);
    auto& states = input.field("initial")
                       .field("state")
                       .field("beams")
                       .elements.front()
                       .field("nodes")
                       .elements;
    states.front().set("position", a::parse("[2,-1,3]"));
    states.back().set("position", a::parse("[3.8,-0.9,2.95]"));
    bool circle = false;
    SECTION("Declared matrix envelope") {}
    SECTION("Circular cross section") {
        circle = true;
        input.field("model").field("beams").elements.front().set(
            "section", a::parse(R"({"kind":"circle","radius":0.05,"young":1000000,"poisson":0.3,
            "density":2,"effective_shear":[0.005,0.005],"warping":"free"})"));
    }
    const auto source = checked_case_root(input);
    core::ResourcePlan plan{take(take(source.source_case()).get().root())
                                .resources.record()
                                .maximum_memory_bytes.unsigned_value()};
    const auto beam = take(
        c::prepare_case_beam_reference_input(source, 1, BeamSectionSymmetry::Exact, limits, plan));
    const core::AcceptancePlan assessments{
        {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
         {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
         {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
         {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
    const auto model =
        take(c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    namespace pchip = aero::detail::pchip;
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const auto step = take(c::CaseBeamStepTrial::initial(
        model, core::TrialId{1}, core::NumericalGeneration{1}, beam, generations,
        {stamp, 0, 0, pchip::RequestedSide::Right},
        take(c::prepare_case_beam_cold_start_nodes(source, beam, limits, plan)),
        core::Precision::TwoWord, limits, plan));
    const auto before = step.trial().target();
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    const auto width = exact_decimal("1e-35");
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassLimits mass{768, 70000000, {}};
    c::CaseBeamFrameInput request{q("43", "100"), {q("3", "100"), q("-2", "100")}};
    for (std::size_t i = 0; i < 12; ++i)
        request.placement_direction[i] = m::integer(ref::seed[i]);
    for (std::size_t i = 0; i < 3; ++i) {
        request.world_newtons[i] = en::finite_word(ref::force[i]);
        request.body_newton_metres[i] = en::finite_word(ref::moment[i]);
    }
    const auto evaluate = [&](const c::CaseBeamMassGenerations& ids,
                              const c::CaseBeamMassLimits& allowance,
                              core::ResourcePlan& resource) {
        return c::CaseBeamInertiaNewton::section_frame(beam, step, ids, request, log, limits,
                                                       allowance, workspace, resource);
    };
    const auto reject = [&](const auto& result, core::FailureCode code) {
        REQUIRE_FALSE(result);
        CHECK(result.error().code == code);
        CHECK(step.trial().active());
        CHECK(step.trial().target() == before);
    };
    auto stale = generations;
    stale.chart = core::ChartGeneration{9};
    reject(evaluate(stale, mass, plan), core::FailureCode::StaleGeneration);
    auto short_work = mass;
    short_work.maximum_scalar_work = 1;
    reject(evaluate(generations, short_work, plan), core::FailureCode::ResourceExceeded);
    core::ResourcePlan empty{0};
    reject(evaluate(generations, mass, empty), core::FailureCode::ResourceExceeded);
    request.section_yz_metres[0] = q("1", "10");
    reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
    request.section_yz_metres[0] = q("3", "100");
    request.section_yz_metres[1] = q("-1", "10");
    reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
    if (circle) {
        request.section_yz_metres[0] = q("4", "100");
        request.section_yz_metres[1] = q("-4", "100");
        reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
        request.section_yz_metres[0] = q("3", "100");
        REQUIRE(evaluate(generations, mass, plan).has_value());
    }
    request.section_yz_metres[1] = q("-2", "100");
    request.world_newtons[0] = {m::integer(1).lower, m::integer(0).upper};
    reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
    request.world_newtons[0] = en::finite_word(ref::force[0]);
    request.fraction = q("-1", "100");
    reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
    request.fraction = q("101", "100");
    reject(evaluate(generations, mass, plan), core::FailureCode::InvalidInput);
    m::Work work{0, 100000, {}};
    const auto add = [&](const I& x, const I& y) { return m::add(x, y, work); };
    const auto sub = [&](const I& x, const I& y) { return m::subtract(x, y, work); };
    const auto mul = [&](const I& x, const I& y) { return m::multiply(x, y, work); };
    const auto near = [&](const I& x, double exact) {
        const auto error = en::outward_word(m::absolute(sub(x, en::finite_word(exact))).upper);
        CAPTURE(error, exact);
        CHECK(error < 1.e-10);
    };
    for (const auto station : {0, 43, 100}) {
        CAPTURE(station);
        request.fraction = q(std::to_string(station), "100");
        const auto response = take(evaluate(generations, mass, plan));
        REQUIRE(response.columns.size() == 12);
        CHECK(response.target == before);
        CAPTURE(response.used_work);
        CHECK(response.used_work <= mass.maximum_scalar_work);
        const auto columns = response.columns.values();
        const auto pose = ref::solve(0, station / 100.);
        for (std::size_t i = 0; i < 3; ++i) {
            near(response.value.world_metres[i], pose.x[i].value);
            for (std::size_t j = 0; j < 3; ++j)
                near(response.value.rotation[3 * i + j], pose.frame[i][j].value);
        }
        I work_sum{};
        double expected_work{};
        for (std::size_t col = 0; col < 12; ++col) {
            CAPTURE(col);
            const auto expected = ref::solve(col, station / 100.);
            const auto& actual = columns[col];
            near(actual.generalized_load, expected.work);
            near(actual.directional_load, expected.derivative);
            work_sum =
                add(work_sum, mul(request.placement_direction[col], actual.generalized_load));
            for (std::size_t i = 0; i < 3; ++i) {
                near(actual.gradient.world_metres[i], expected.x[i].v);
                near(actual.directional_gradient.world_metres[i], expected.x[i].dv);
                for (std::size_t j = 0; j < 3; ++j) {
                    near(actual.gradient.rotation[3 * i + j], expected.frame[i][j].v);
                    near(actual.directional_gradient.rotation[3 * i + j], expected.frame[i][j].dv);
                }
            }
        }
        const auto left = ref::pose(0, 0), right = ref::pose(6, 0);
        for (std::size_t i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            near(add(columns[i].generalized_load, columns[6 + i].generalized_load), ref::force[i]);
            const auto arm = [&](const auto& at, std::size_t n) {
                return sub(mul(en::finite_word(at[j]), columns[n + k].generalized_load),
                           mul(en::finite_word(at[k]), columns[n + j].generalized_load));
            };
            auto torque = add(arm(ref::first, 0), arm(ref::last, 6));
            auto target = pose.x[j].value * ref::force[k] - pose.x[k].value * ref::force[j];
            expected_work += pose.x[i].d * ref::force[i];
            for (std::size_t r = 0; r < 3; ++r) {
                torque = add(
                    torque,
                    add(mul(en::finite_word(left[i][r].value), columns[3 + r].generalized_load),
                        mul(en::finite_word(right[i][r].value), columns[9 + r].generalized_load)));
                target += pose.frame[i][r].value * ref::moment[r];
                expected_work += ref::moment[i] * pose.frame[r][k].value * pose.frame[r][j].d;
            }
            near(torque, target);
        }
        near(work_sum, expected_work);
    }
}

TEST_CASE("Four prescribed beam elements balance three shared nodes through 4.5 radians",
          "[.beam-bending][V-BEAM][BM-D01][BM-D06][BM-D08][verification]") {
    for (std::size_t i = 0; i < bend_sections.size(); ++i)
        check_loaded_beam_endpoints(FreeSeries::BendChain, {}, i);
}

TEST_CASE("An eccentric beam observes its screw centerline in translated world frames",
          "[.beam-material][V-BEAM][BM-D01][BM-D06][BM-D08][N4-05][verification]") {
    namespace m = aero::detail::p1;
    std::array<WorldPoint, 11> original{}, shifted{};
    check_loaded_beam_endpoints(FreeSeries::Material, original);
    check_loaded_beam_endpoints(FreeSeries::Shifted, shifted);
    m::Work work{0, 10'000, {}};
    const auto threshold = m::divide(m::integer(1), m::integer(1'000'000'000'000), work);
    constexpr std::array offset{2, -1, 3};
    for (std::size_t i = 0; i < original.size(); ++i)
        for (std::size_t j = 0; j < offset.size(); ++j) {
            const auto change = m::subtract(shifted[i][j], original[i][j], work);
            CHECK(
                m::compare(
                    m::absolute(m::subtract(change, m::integer(i < 3 ? offset[j] : 0), work)).upper,
                    threshold.lower) < 0);
        }
}

TEST_CASE("An eccentric loaded free beam advances with world velocity and spin histories",
          "[.beam-loaded-second][V-BEAM][J1-D01][J1-D06][J1-D08][N4-05][verification]") {
    check_loaded_beam_endpoints(FreeSeries::Continuous);
}

TEST_CASE("A rotating eccentric beam retains both physical histories across chart changes",
          "[.beam-loaded-chart][V-BEAM][J1-D01][J1-D06][J1-D08][N4-05][verification][negative]") {
    check_loaded_beam_endpoints(FreeSeries::UnequalChart);
    check_loaded_beam_endpoints(FreeSeries::Chart);
}

namespace {
enum class SupportedBeamStep : std::uint8_t {
    Initial,
    First,
    Series,
    Restart,
    LoadEvent,
    UnsplitLoad,
    Modes,
    LoadedModes,
    ShortRest,
    FixedFree
};

void check_supported_beam(SupportedBeamStep requested, std::size_t elements = 0) {
    namespace linear = numerics::linear;
    namespace enclosed_linear = coupling::detail::enclosed_linear;
    namespace m = aero::detail::p1;
    namespace pchip = aero::detail::pchip;
    std::ifstream fixture(UVLAS_BEAM_LOADED_FIRST_FIXTURE);
    REQUIRE(fixture.good());
    auto input = a::parse(std::string{std::istreambuf_iterator<char>{fixture}, {}});
    if (requested == SupportedBeamStep::Series) {
        extend_beam_observations(input, {"0.00390625", "0.005859375", "0.0078125", "0.00390625"});
        // The last declared observation is at step two. Keep the four-step
        // analysis window independent of observation declaration order.
        input.field("analysis")
            .field("intervals")
            .elements.front()
            .set("end", a::parse("0.0078125"));
        auto& midpoint = input.field("observations").elements.back();
        midpoint.field("point").set("coordinates", a::parse("[0.875,0,0]"));
        midpoint.set("quantity", a::string("acceleration"));
    }
    const bool load_event = requested == SupportedBeamStep::LoadEvent;
    if (load_event || requested == SupportedBeamStep::UnsplitLoad) {
        extend_beam_observations(input, {"0.00390625", "0.005859375"});
        input.field("analysis")
            .set(
                "intervals",
                load_event
                    ? a::parse(R"([
          {"start":0,"end":0.001953125,"step":0.001953125,"restart":"initial"},
          {"start":0.001953125,"end":0.005859375,"step":0.001953125,"restart":"event"}])")
                    : a::parse(
                          R"([{"start":0,"end":0.005859375,"step":0.001953125,"restart":"initial"}])"));
        input.field("resources").set("maximum_wall_seconds", a::parse("600"));
    }
    if (requested == SupportedBeamStep::Restart) {
        extend_beam_observations(input, {"0.0029296875", "0.00390625"});
        input.field("analysis").set("intervals", a::parse(R"([
          {"start":0,"end":0.001953125,"step":0.001953125,"restart":"initial"},
          {"start":0.001953125,"end":0.00390625,"step":0.0009765625,"restart":"step_change"}])"));
        input.field("resources").set("maximum_wall_seconds", a::parse("600"));
    }
    auto& model_input = input.field("model");
    model_input.field("beams").elements.front().field("section").set("center", a::parse("[0,0,0]"));
    model_input.set("supports", a::parse(R"([{"id":"2","kind":"constraint",
      "target":{"target":{"kind":"beam","id":"1"},"coordinates":[0,0,0],"side":"interior"},
      "components":[0],"motion":{"origin":{"origin":[0,0,0],"rotation":[[1,0,0],[0,1,0],[0,0,1]]},
      "translation":{"kind":"constant","value":[0,0,0]},"rotation_vector":{"kind":"constant","value":[0,0,0]},"events":[]}}])"));
    input.field("analysis").set("loads", a::parse(R"([{"id":"1","kind":"point_force",
      "target":{"target":{"kind":"beam","id":"1"},"coordinates":[1.75,0,0],"side":"interior"},
      "frame":"world","series":{"kind":"constant","value":[7,0,0]}}])"));
    if (load_event || requested == SupportedBeamStep::UnsplitLoad)
        input.field("analysis").field("loads").elements.front().set("series", a::parse(R"({
            "kind":"pchip","times":[0.001953125,0.005859375],
            "values":[[7,0,0],[21,0,0]],"outside":{"kind":"hold"}})"));
    if (requested == SupportedBeamStep::Modes || requested == SupportedBeamStep::ShortRest ||
        requested == SupportedBeamStep::FixedFree)
        input.field("analysis").set("loads", a::array());
    auto& nodes =
        input.field("initial").field("state").field("beams").elements.front().field("nodes");
    for (auto& node : nodes.elements) {
        node.set("rotation", a::parse("[[1,0,0],[0,1,0],[0,0,1]]"));
        node.set("linear_velocity", a::parse("[0,0,0]"));
        node.set("angular_velocity", a::parse("[0,0,0]"));
    }
    nodes.elements[1].set("position", a::parse("[1.75,0,0]"));
    if (requested == SupportedBeamStep::ShortRest || requested == SupportedBeamStep::FixedFree) {
        auto& member = model_input.field("beams").elements.front();
        if (requested == SupportedBeamStep::FixedFree) {
            REQUIRE((elements == 16 || elements == 32 || elements == 64));
            // Frozen v4 rectangle, with shear areas 5A/6 and 201-term Saint-Venant J.
            member.set("section", a::parse(R"({"kind":"rectangle","sides":[0.001,0.2],
                "young":1000000,"poisson":0.3,"density":2.3,
                "effective_shear":[1.666666666666666666666666667e-4,1.666666666666666666666666667e-4],
                "torsion":6.645658370790637867408353926e-11,"warping":"free"})"));
        }
        const std::string length = elements == 16   ? "0.0625"
                                   : elements == 32 ? "0.03125"
                                                    : "0.015625";
        member.field("coordinate").set("length", a::parse(length));
        const auto tip = a::parse("[" + length + ",0,0]");
        member.field("nodes").elements[1].set("origin", tip);
        nodes.elements[1].set("position", tip);
        input.field("observations").elements.front().field("point").set("coordinates", tip);
    }
    for (auto& scale : input.field("numerics").field("scales").elements) {
        if (scale.field("kind").text() == "physical_layout_policy") {
            scale.set("constraint", a::parse(R"({"kind":"physical",
              "position":{"kind":"values","values":[1,1,1]},"orientation":{"kind":"none"},
              "multiplier_work_scale":1,"reaction_force":[1,1,1],"reaction_moment":[1,1,1]})"));
        }
    }
    auto expected_error = std::optional<core::FailureCode>{};
    bool invalid_reaction_scale = false;
    bool invalid_support_units = false;
    bool invalid_state_accuracy = false;
    bool require_free_beam = false;
    SECTION("the exact axial reference") {}
    if (requested == SupportedBeamStep::Initial) {
        SECTION("position outside the original support tolerance") {
            nodes.elements[0].set("position", a::parse("[0.000001,0,0]"));
            expected_error = core::FailureCode::LinearUnconverged;
        }
        SECTION("velocity outside the original support tolerance") {
            nodes.elements[0].set("linear_velocity", a::parse("[0.000001,0,0]"));
            expected_error = core::FailureCode::LinearUnconverged;
        }
        SECTION("reaction scale exceeds the Case declaration") {
            invalid_reaction_scale = true;
            expected_error = core::FailureCode::InvalidInput;
        }
        SECTION("support acceleration units are wrong") {
            invalid_support_units = true;
            expected_error = core::FailureCode::InvalidInput;
        }
        SECTION("initial support tolerance exceeds the Case declaration") {
            invalid_state_accuracy = true;
            expected_error = core::FailureCode::InvalidInput;
        }
        SECTION("support accuracy is missing") {
            require_free_beam = true;
            expected_error = core::FailureCode::Unsupported;
        }
    }

    configure_beam_wall_budget(input);
    const auto source = checked_case_root(input);
    core::ResourcePlan plan{take(take(source.source_case()).get().root())
                                .resources.record()
                                .maximum_memory_bytes.unsigned_value()};
    const auto beam = take(
        c::prepare_case_beam_reference_input(source, 1, BeamSectionSymmetry::Exact, limits, plan));
    const core::AcceptancePlan assessments{
        {{core::ObservationId{101}, core::ScopeId{1}, 1, core::Precision::TwoWord},
         {core::ObservationId{102}, core::ScopeId{2}, 1, core::Precision::TwoWord},
         {core::ObservationId{103}, core::ScopeId{3}, 1, core::Precision::TwoWord},
         {core::ObservationId{104}, core::ScopeId{4}, 1, core::Precision::TwoWord}}};
    const auto model =
        take(c::prepare_case_beam_step_model(beam, core::ModelGeneration{1}, assessments, plan));
    const pchip::PchipInputStamp stamp{pchip::PchipIssuerId{83}, pchip::PchipInputGeneration{9}};
    const c::CaseFlowClockLimits clock_limits{
        {exact_limits, {{256, 100000, budget, 10000}, linear::EstimateAdmission{budget}}, 100},
        2,
        4};
    if (requested == SupportedBeamStep::UnsplitLoad) {
        const auto invalid =
            c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan);
        REQUIRE_FALSE(invalid);
        CHECK(invalid.error().code == core::FailureCode::InvalidInput);
        return;
    }
    const auto clock =
        take(c::prepare_case_reference_clock(source, stamp, clock_limits, 100000, plan));
    const auto width = take(R::from_decimal("1e-35", exact_limits, plan));
    const structure::detail::BeamLogPrecision log{width, width};
    const c::CaseBeamMassGenerations generations{
        core::GeometryGeneration{81}, core::ChartGeneration{3}, core::PrecisionGeneration{2}};
    const c::CaseBeamMassLimits mass{768, 70'000'000, {}};
    const auto law = take(c::CaseBeamConstitutiveReference::prepare(
        beam, {generations.reference, generations.precision}, log, limits, mass, plan));
    auto workspace = take(c::CaseBeamInertiaWorkspace::create(plan));
    std::array<double, 13> unknown_scale{}, residual_scale{};
    unknown_scale.fill(1.);
    residual_scale.fill(1.);
    if (invalid_reaction_scale)
        unknown_scale.back() = 2.;
    std::array<linear::UnitDimensions, 13> unknown_units{}, residual_units{};
    for (std::size_t i = 0; i < 12; ++i) {
        unknown_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, -2, 0, 0, 0, 0};
        residual_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 2), 1, -2, 0, 0, 0, 0};
    }
    unknown_units.back() = residual_units.front();
    residual_units.back() = invalid_support_units ? residual_units.front() : unknown_units.front();
    const linear::Context context{
        {model.fingerprint(), model.generation(), generations.reference, generations.chart,
         core::SparsityGeneration{4}, core::NumericalGeneration{1}, core::ScaleGeneration{6},
         generations.precision, core::Precision::Binary64, core::WakePolicyGeneration{8},
         core::TimeIntervalGeneration{9}, core::BackendGeneration{10}},
        core::TrialId{1},
        core::ScopeId{12},
        core::ScopeId{13},
        0.};
    const BeamAlgebraicConsumer consumer;
    const c::CaseBeamEndpointBalanceRequest recovery{
        {unknown_scale, residual_scale, unknown_units, residual_units, context},
        {linear::RetainedPrecision{core::NumericalGeneration{31}}, {}, consumer},
        {linear::Norm::Infinity, 1e-12, 0., 1e-12, core::ObservationId{20},
         core::ObservationId{21}},
        {13, 1, 5, 5, linear::EstimateAdmission{1U << 20U}},
        {1e-12, 1e-12, 5e-13, 0.},
        core::RhsGeneration{32},
        100'000,
        c::J1EndpointRefinement{core::RhsGeneration{33}, core::NumericalGeneration{34}}};
    m::Work work{0, 10'000, {}};
    const auto threshold = m::divide(m::integer(1), m::integer(10'000'000'000'000), work);
    const auto position_fraction = invalid_state_accuracy ? m::integer(1) : threshold;
    const c::CaseBeamInitialStateAccuracy accuracy{position_fraction, threshold,
                                                   c::CaseBeamCaseTranslationRateScales{}};
    const auto initial = c::CaseBeamLoadedInitial::initialize(
        source, beam, law, clock, generations, model,
        {core::TrialId{1}, core::NumericalGeneration{1}, core::AcceptedStateId{1}}, clock_limits,
        log, limits, mass, recovery, workspace, plan, require_free_beam ? nullptr : &accuracy);
    if (expected_error) {
        REQUIRE_FALSE(initial);
        CHECK(initial.error().code == *expected_error);
        return;
    }
    REQUIRE(initial);
    CHECK(initial->state().accepted().id().value() == 1);
    const auto& physical = initial->physical();
    CHECK(physical.supports.target == initial->state().placement().target);
    CHECK(physical.supports.time.address.side == pchip::RequestedSide::Right);
    REQUIRE(physical.supports.rows.size() == 1);
    const auto& support = physical.supports.rows.values().front();
    CHECK(support.support == 2);
    CHECK(support.endpoint == 0);
    CHECK(support.component == 0);
    REQUIRE(physical.physical.original_residual.size() == 13);
    for (const auto& row : physical.physical.original_residual.values()) {
        if (!row) {
            FAIL("missing original beam residual");
            continue;
        }
        CHECK(m::compare(m::absolute(enclosed_linear::physical_enclosure(*row, work)).upper,
                         threshold.lower) < 0);
    }
    const auto near = [&](const c::BeamMassInterval& value, const c::BeamMassInterval& exact) {
        CHECK(m::compare(m::absolute(m::subtract(value, exact, work)).upper, threshold.lower) < 0);
    };
    if (!physical.qualified_initial_support) {
        FAIL("missing initial support qualification");
        return;
    }
    near(physical.qualified_initial_support->maximum_position_fraction, m::integer(0));
    near(physical.qualified_initial_support->maximum_velocity_fraction, m::integer(0));
    if (requested == SupportedBeamStep::ShortRest || requested == SupportedBeamStep::FixedFree) {
        const auto original = take(c::CaseBeamInertiaNewton::linearize_rest(
            source, *initial, beam, law, generations, log, limits, mass, workspace, plan));
        REQUIRE(original.stiffness.size() == 144);
        REQUIRE(original.mass.size() == 144);
        if (requested == SupportedBeamStep::FixedFree) {
            test::fixed_free::verify(original, elements);
            return;
        }
        // Axial stiffness EA/L and consistent mass rho*L/6 times [[2,1],[1,2]].
        for (const auto i : {0U, 6U})
            for (const auto j : {0U, 6U}) {
                near(original.stiffness.values()[12 * i + j], m::integer(i == j ? 3200 : -3200));
                near(original.mass.values()[12 * i + j],
                     m::divide(m::integer(i == j ? 2 : 1), m::integer(192), work));
            }
        return;
    }
    if (requested == SupportedBeamStep::Modes || requested == SupportedBeamStep::LoadedModes) {
        namespace eig = numerics::eigen;
        auto modal_context = context;
        modal_context.cache.representation = core::Precision::TwoWord;
        std::array<double, 11> components{};
        components.fill(1.);
        const auto modal_units = std::span{unknown_units}.subspan(1, 11);
        std::array<linear::UnitDimensions, 11> position{};
        for (std::size_t index = 0; index < position.size(); ++index)
            position[index] = {modal_units[index][0], 0, 0, 0, 0, 0, 0};
        const eig::GeneralizedRequest request{
            {{components, 1.},
             1.,
             position,
             {0, 0, -2, 0, 0, 0, 0},
             {2, 1, 0, 0, 0, 0, 0},
             modal_context},
            {{1e-12, core::ObservationId{20}, core::ScopeId{21}},
             {1e-12, core::ObservationId{22}, core::ScopeId{23}},
             {1e-12, core::ObservationId{24}, core::ScopeId{25}},
             eig::NotRequested{}},
            {core::Precision::TwoWord,
             linear::RetainedPrecision{core::NumericalGeneration{52}},
             {},
             nullptr},
            {11, 11, {11, 0, 0, 1}, linear::EstimateAdmission{1U << 20U}},
            {},
            false};
        const auto solve_modes = [&](const eig::GeneralizedRequest& policy) {
            return c::solve_case_beam_rest_modes(source, *initial, beam, law, generations, policy,
                                                 log, limits, mass, 100'000, workspace, plan);
        };
        if (requested == SupportedBeamStep::LoadedModes) {
            const auto rejected = solve_modes(request);
            REQUIRE_FALSE(rejected);
            CHECK(rejected.error().code == core::FailureCode::Unsupported);
            return;
        }
        const auto spectrum_result = solve_modes(request);
        if (!spectrum_result)
            FAIL("Rest generalized spectrum failure "
                 << static_cast<int>(spectrum_result.error().code));
        const auto& spectrum = *spectrum_result;
        CHECK(spectrum.original.target == initial->state().placement().target);
        REQUIRE(spectrum.original.stiffness.size() == 144);
        REQUIRE(spectrum.original.mass.size() == 144);
        REQUIRE(spectrum.free_coordinates.size() == 11);
        CHECK(spectrum.residual_upper <= request.accuracy.residual.budget);
        CHECK(spectrum.normalization_upper <= request.accuracy.normalization.budget);
        CHECK(spectrum.orthogonality_upper <= request.accuracy.orthogonality.budget);
        for (std::size_t index = 0; index < 11; ++index)
            CHECK(spectrum.free_coordinates.values()[index] == index + 1);
        const auto& eigenvalues =
            std::get<numerics::TwoWord<double>>(spectrum.eigenvalues.storage());
        REQUIRE(eigenvalues.hi.values().size() == 11);
        const auto eigenvalue = [&](std::size_t i) {
            return enclosed_linear::word_enclosure(
                aero::detail::DoubleWord{eigenvalues.hi.values()[i], eigenvalues.lo.values()[i]},
                work);
        };
        for (std::size_t index = 0; index < 5; ++index)
            near(eigenvalue(index), m::integer(0));
        // These are the discrete stationary element's modes. Independently integrate the
        // linear axial/torsional shape functions and the quadratic transverse shape from
        // constant shear strain, then solve the two exact rank-two bending pencils.
        constexpr std::array reference_eigenvalues{
            "24.48979591836734693877551020408163",  "78.04217122533660767211448894910661",
            "146.17743470445172887807972930104684", "158.77551020408163265306122448979592",
            "178.36734693877551020408163265306122", "391.83673469387755102040816326530612"};
        for (std::size_t index = 0; index < reference_eigenvalues.size(); ++index) {
            const auto expected =
                take(R::from_decimal(reference_eigenvalues[index], exact_limits, plan));
            near(eigenvalue(index + 5),
                 c::case_pg_intervals::rational(expected, limits.algebra.maximum_value_bits, work));
        }
        near(spectrum.original.stiffness.values()[6 * 12 + 6],
             m::divide(m::integer(200), m::integer(7), work));
        near(spectrum.original.mass.values()[6 * 12 + 6],
             m::divide(m::integer(7), m::integer(6), work));
        auto boundary = request;
        boundary.accuracy.residual.budget = 1e-10;
        const auto at_limit = solve_modes(boundary);
        REQUIRE(at_limit);
        CHECK(at_limit->residual_upper <= boundary.accuracy.residual.budget);
        boundary.accuracy.residual.budget = std::nextafter(1e-10, 1.);
        const auto too_loose = solve_modes(boundary);
        REQUIRE_FALSE(too_loose);
        CHECK(too_loose.error().code == core::FailureCode::InvalidInput);
        auto stale = request;
        stale.scales.context.trial = core::TrialId{53};
        const auto mismatched = solve_modes(stale);
        REQUIRE_FALSE(mismatched);
        CHECK(mismatched.error().code == core::FailureCode::StaleGeneration);
        auto coverage = request;
        coverage.require_physical_coverage = true;
        const auto unqualified = solve_modes(coverage);
        REQUIRE_FALSE(unqualified);
        CHECK(unqualified.error().code == core::FailureCode::EigenCoverageUnresolved);
        auto insufficient = request;
        insufficient.limits.maximum_results = 10;
        const auto capacity_failure = solve_modes(insufficient);
        REQUIRE_FALSE(capacity_failure);
        CHECK(capacity_failure.error().code == core::FailureCode::ResourceExceeded);
        return;
    }
    near(support.position, m::integer(0));
    near(support.velocity, m::integer(0));
    // Consistent axial mass is (rho*L/6)*[[2,1],[1,2]], with rho*L=7/2 kg.
    // Root acceleration is zero; tip force 7 N gives a_tip=6 m/s² and lambda=-7/2 N
    // in M*a+G^T*lambda=f. The physical support reaction on the beam is +7/2 N.
    for (std::size_t end = 0; end < 2; ++end)
        for (std::size_t axis = 0; axis < 3; ++axis) {
            near(physical.physical_world[end].translation_metres_per_second_squared[axis],
                 m::integer(end == 1 && axis == 0 ? 6 : 0));
            near(physical.physical_world[end].spatial_rotation_radians_per_second_squared[axis],
                 m::integer(0));
        }
    const auto exact_root_force = m::divide(m::integer(7), m::integer(2), work);
    for (std::size_t end = 0; end < 2; ++end)
        for (std::size_t axis = 0; axis < 3; ++axis)
            near(physical.support_force_newtons[end][axis],
                 end == 0 && axis == 0 ? exact_root_force : m::integer(0));
    REQUIRE(physical.physical.original_multipliers.size() == 1);
    const auto lambda = physical.physical.original_multipliers.values().front();
    near(enclosed_linear::word_enclosure(aero::detail::DoubleWord{lambda[0], lambda[1]}, work),
         m::divide(m::integer(-7), m::integer(2), work));

    if (requested == SupportedBeamStep::Initial)
        return;

    const auto bytes = initial->state().accepted().payload();
    const std::vector<std::byte> parent_payload{bytes.begin(), bytes.end()};
    auto correction = recovery;
    std::array<linear::UnitDimensions, 12> placement_units{};
    for (std::size_t i = 0; i < placement_units.size(); ++i)
        placement_units[i] = {static_cast<std::int8_t>(i % 6 < 3 ? 1 : 0), 0, 0, 0, 0, 0, 0};
    correction.scales = {std::span{unknown_scale}.first(12), std::span{residual_scale}.first(12),
                         placement_units, std::span{residual_units}.first(12), context};
    if (requested == SupportedBeamStep::Restart || load_event) {
        const auto run = [&](const c::CaseFlowClockLimits& allowed) {
            return c::run_case_beam_loaded_interval(source, beam, law, clock, generations, *initial,
                                                    allowed, log, limits, mass, correction,
                                                    recovery, workspace, plan);
        };
        auto insufficient = clock_limits;
        insufficient.maximum_intervals = 1;
        const auto rejected = run(insufficient);
        REQUIRE_FALSE(rejected);
        CHECK(rejected.error().code == core::FailureCode::ResourceExceeded);
        auto solved = run(clock_limits);
        if (!solved)
            FAIL("Interval restart failed with " << static_cast<int>(solved.error().code));
        const auto result = take(std::move(solved));
        CHECK(std::ranges::equal(initial->state().accepted().payload(), parent_payload));
        REQUIRE(result.boundaries.size() == 1);
        REQUIRE(result.history.size() == 2);
        REQUIRE(result.observations.size() == 3);
        const auto& boundary = result.boundaries.values().front();
        const auto& start = result.history.values().front();
        const auto& end = result.history.values().back();
        if (!boundary || !start || !end) {
            FAIL("missing accepted interval boundary");
            return;
        }
        const auto& restart_state = std::get<c::CaseBeamPhysicalRestart>(*boundary);
        const auto& left = std::get<c::CaseBeamLoadedFirst>(restart_state.left);
        const auto& right = restart_state.right;
        const auto& first = std::get<c::CaseBeamLoadedFirst>(*start);
        const auto& second = std::get<c::CaseBeamLoadedBdf2>(*end);
        CHECK(left.state.velocity().time.side == pchip::RequestedSide::Left);
        CHECK(right.state().velocity().time.side == pchip::RequestedSide::Right);
        const auto restart =
            load_event ? c::CaseClockRestart::ItemEvent : c::CaseClockRestart::ItemStepChange;
        CHECK(right.physical().supports.time.restart == restart);
        CHECK(left.endpoint.physical.supports.time.restart == c::CaseClockRestart::ItemInitial);
        CHECK(right.state().velocity().time.interval == 1);
        CHECK(right.state().velocity().time.step == 0);
        CHECK(left.endpoint.physical.supports.time.seconds ==
              right.physical().supports.time.seconds);
        CHECK(right.state().history().velocity.predecessor ==
              left.state.history().velocity.accepted);
        CHECK(first.state.history().velocity.predecessor ==
              right.state().history().velocity.accepted);
        CHECK(second.state.history().velocity.predecessor ==
              first.state.history().velocity.accepted);
        CHECK(second.start == right.state().history().velocity.accepted);
        CHECK(second.total_iterations == left.iterations + first.iterations + second.iterations);
        CHECK(right.prior_steps() == 1);
        CHECK(second.state.velocity().time.step == 2);
        CHECK(second.state.velocity().time.side == pchip::RequestedSide::Left);
        for (std::size_t n = 0; n < 2; ++n) {
            CHECK(left.state.placement().ends[n].origin_metres ==
                  right.state().placement().ends[n].origin_metres);
            CHECK(left.state.placement().ends[n].rotation ==
                  right.state().placement().ends[n].rotation);
            for (std::size_t axis = 0; axis < 3; ++axis) {
                const auto& before = left.state.velocity().ends[n];
                const auto& after = right.state().velocity().ends[n];
                CHECK(before.translation_metres_per_second[axis].lower ==
                      after.translation_metres_per_second[axis].lower);
                CHECK(before.translation_metres_per_second[axis].upper ==
                      after.translation_metres_per_second[axis].upper);
                CHECK(before.spatial_rotation_radians_per_second[axis].lower ==
                      after.spatial_rotation_radians_per_second[axis].lower);
                CHECK(before.spatial_rotation_radians_per_second[axis].upper ==
                      after.spatial_rotation_radians_per_second[axis].upper);
            }
        }
        // Scalar axial balance, independent of the beam chart and Newton iteration.
        // At each right limit the auxiliary prior values use the NEW step.
        const auto ratio = [&](int a0, int b0) {
            return m::divide(m::integer(a0), m::integer(b0), work);
        };
        const auto mass_tip = ratio(7, 6), stiffness = ratio(200, 7);
        auto q_now = m::integer(0), u_now = m::integer(0), a_now = m::integer(6);
        auto q_old = q_now, u_old = u_now;
        const auto interval = [&](const R& x) {
            return c::case_pg_intervals::rational(x, limits.algebra.maximum_value_bits, work);
        };
        const auto verify = [&](std::size_t index, const c::CaseBeamStepState& state,
                                const auto& acceleration, const auto& reaction) {
            // The two-point PCHIP is linear between samples and holds 7 N before
            // its first knot. Thus the three exact endpoint forces are 7, 14, 21 N.
            const auto h = ratio(1, index == 0 || load_event ? 512 : 1024);
            const auto force = m::integer(load_event ? 7 * (1 + static_cast<int>(index)) : 7);
            if (index < 2) {
                q_old = m::subtract(q_now, m::multiply(h, u_now, work), work);
                u_old = m::subtract(u_now, m::multiply(h, a_now, work), work);
            }
            const auto rate = m::divide(ratio(3, 2), h, work);
            const auto past = [&](const auto& now, const auto& old) {
                return m::divide(m::subtract(m::scale(now, 2), old, work), m::scale(h, 1), work);
            };
            const auto q_rhs = past(q_now, q_old), u_rhs = past(u_now, u_old);
            const auto rhs = m::add(
                force,
                m::multiply(mass_tip, m::add(m::multiply(rate, q_rhs, work), u_rhs, work), work),
                work);
            q_old = q_now;
            u_old = u_now;
            q_now = m::divide(
                rhs,
                m::add(stiffness, m::multiply(mass_tip, m::multiply(rate, rate, work), work), work),
                work);
            u_now = m::subtract(m::multiply(rate, q_now, work), q_rhs, work);
            a_now = m::subtract(m::multiply(rate, u_now, work), u_rhs, work);
            const auto expected = m::add(ratio(7, 4), q_now, work);
            near(interval(state.placement().ends[1].origin_metres[0]), expected);
            near(interval(state.velocity().ends[1].translation_metres_per_second[0].lower), u_now);
            near(acceleration, a_now);
            near(reaction, m::subtract(m::multiply(ratio(7, 12), a_now, work),
                                       m::multiply(stiffness, q_now, work), work));
            const auto& sample = result.observations.values()[index];
            if (!sample) {
                FAIL("missing interval sample");
                return;
            }
            const auto& x = std::get<io::ScaledTwoWord>(sample->world_components[0]);
            near(m::scale(
                     enclosed_linear::word_enclosure(aero::detail::DoubleWord{x.high, x.low}, work),
                     m::exponent(x.exponent2)),
                 expected);
        };
        verify(0, left.state,
               left.endpoint.physical.physical_world[1].translation_metres_per_second_squared[0],
               left.endpoint.physical.support_force_newtons[0][0]);
        near(right.physical().physical_world[1].translation_metres_per_second_squared[0], a_now);
        near(right.physical().support_force_newtons[0][0],
             left.endpoint.physical.support_force_newtons[0][0]);
        verify(1, first.state,
               first.endpoint.physical.physical_world[1].translation_metres_per_second_squared[0],
               first.endpoint.physical.support_force_newtons[0][0]);
        verify(2, second.state,
               second.endpoint.physical_world[1].translation_metres_per_second_squared[0],
               second.endpoint.physical_support_force_newtons[0][0]);
        return;
    }
    if (requested == SupportedBeamStep::First) {
        auto wrong_recovery_scale = recovery;
        auto inflated = unknown_scale;
        inflated.back() = 2.;
        wrong_recovery_scale.scales.unknown = inflated;
        const auto rejected = c::advance_case_beam_first_newton(
            source, beam, law, clock, generations, *initial, core::TrialId{2},
            core::NumericalGeneration{2}, clock_limits, log, limits, mass, correction,
            wrong_recovery_scale, workspace, plan);
        REQUIRE_FALSE(rejected);
        CHECK(rejected.error().code == core::FailureCode::InvalidInput);
        CHECK(std::ranges::equal(initial->state().accepted().payload(), parent_payload));
    }
    const auto terminal = take(c::advance_case_beam_first_newton(
        source, beam, law, clock, generations, *initial, core::TrialId{2},
        core::NumericalGeneration{2}, clock_limits, log, limits, mass, correction, recovery,
        workspace, plan));
    CHECK(std::ranges::equal(initial->state().accepted().payload(), parent_payload));
    CHECK(terminal.state.accepted().id().value() == 2);
    CHECK(terminal.state.history().velocity.predecessor ==
          initial->state().history().velocity.accepted);
    CHECK(terminal.endpoint.physical.supports.target == terminal.state.placement().target);
    REQUIRE(terminal.endpoint.physical.supports.rows.size() == 1);
    if (requested == SupportedBeamStep::First)
        CHECK(terminal.endpoint.physical.supports.time.address.side == pchip::RequestedSide::Left);
    near(terminal.endpoint.physical.supports.rows.values().front().position, m::integer(0));
    near(terminal.endpoint.physical.supports.rows.values().front().velocity, m::integer(0));
    REQUIRE(terminal.endpoint.physical.physical.original_residual.size() == 13);
    for (const auto& row : terminal.endpoint.physical.physical.original_residual.values()) {
        if (!row) {
            FAIL("missing original beam residual");
            continue;
        }
        near(enclosed_linear::physical_enclosure(*row, work), m::integer(0));
    }
    for (const auto& row : terminal.endpoint.algorithmic_original_momentum)
        near(row, m::integer(0));
    for (const auto bound : terminal.qualification_upper)
        CHECK(bound <= 1.);

    // A constant 7 N tip force with K=EA/L, consistent axial mass, and
    // the first BDF2 Taylor starter gives (K + 9*m/(4*h^2)) q = 7 + m*a0/2.
    const auto ratio = [&](int numerator, int denominator) {
        return m::divide(m::integer(numerator), m::integer(denominator), work);
    };
    const auto h = ratio(1, 512), mass_tip = ratio(7, 6), stiffness = ratio(200, 7);
    const auto rate = m::divide(ratio(3, 2), h, work);
    const auto denominator =
        m::add(stiffness, m::multiply(mass_tip, m::multiply(rate, rate, work), work), work);
    const auto q_tip = m::divide(ratio(21, 2), denominator, work);
    const auto elastic = m::multiply(stiffness, q_tip, work);
    const auto a_tip = m::divide(m::subtract(m::integer(7), elastic, work), mass_tip, work);
    const auto velocity = c::case_pg_intervals::rational(
        terminal.state.velocity().ends[1].translation_metres_per_second[0].lower,
        limits.algebra.maximum_value_bits, work);
    near(velocity, m::multiply(rate, q_tip, work));
    const auto reaction = m::subtract(m::multiply(ratio(7, 12), a_tip, work), elastic, work);
    near(terminal.endpoint.algorithmic_support_force_newtons[0][0], reaction);
    near(terminal.endpoint.physical.support_force_newtons[0][0], reaction);
    near(terminal.endpoint.algorithmic[1].translation_metres_per_second_squared[0], a_tip);
    near(terminal.endpoint.physical.physical_world[1].translation_metres_per_second_squared[0],
         a_tip);
    const auto tip =
        c::case_pg_intervals::rational(terminal.state.placement().ends[1].origin_metres[0],
                                       limits.algebra.maximum_value_bits, work);
    near(tip, m::add(ratio(7, 4), q_tip, work));
    REQUIRE(terminal.observations.size() == (requested == SupportedBeamStep::Series ? 5 : 1));
    REQUIRE(terminal.observations.values().front().has_value());
    if (requested != SupportedBeamStep::Series)
        return;

    auto second = take(c::advance_case_beam_second_newton(
        source, beam, law, clock, generations, *initial, terminal, core::TrialId{30},
        core::NumericalGeneration{30}, clock_limits, log, limits, mass, correction, recovery,
        workspace, plan));
    CHECK(initial->state().accepted().id().value() == 1);
    CHECK(terminal.state.accepted().id().value() == 2);
    CHECK(second.state.accepted().id().value() == 3);
    CHECK(second.state.history().velocity.predecessor ==
          terminal.state.history().velocity.accepted);
    CHECK(second.endpoint.supports.target == second.state.placement().target);
    CHECK(second.endpoint.algorithmic.target == second.state.placement().target);
    REQUIRE(second.endpoint.supports.rows.size() == 1);
    CHECK(second.state.velocity().time.side == pchip::RequestedSide::Automatic);
    near(second.endpoint.supports.rows.values().front().position, m::integer(0));
    near(second.endpoint.supports.rows.values().front().velocity, m::integer(0));
    REQUIRE(second.endpoint.physical.original_residual.size() == 13);
    for (const auto& row : second.endpoint.physical.original_residual.values()) {
        if (!row) {
            FAIL("missing original beam residual");
            continue;
        }
        near(enclosed_linear::physical_enclosure(*row, work), m::integer(0));
    }
    for (const auto& row : second.endpoint.algorithmic_original_momentum)
        near(row, m::integer(0));
    for (const auto bound : second.qualification_upper)
        CHECK(bound <= 1.);

    // D_h q2 = (3*q2 - 4*q1 + q0)/(2*h), with q0=u0=0. The
    // independent expected values use q1 from the closed form above.
    const auto two_over_h = m::divide(m::integer(2), h, work);
    const auto u1 = m::multiply(rate, q_tip, work);
    const auto rhs_rate =
        m::multiply(two_over_h, m::add(m::multiply(rate, q_tip, work), u1, work), work);
    const auto q2 = m::divide(m::add(m::integer(7), m::multiply(mass_tip, rhs_rate, work), work),
                              denominator, work);
    const auto u2 =
        m::subtract(m::multiply(rate, q2, work), m::multiply(two_over_h, q_tip, work), work);
    const auto elastic2 = m::multiply(stiffness, q2, work);
    const auto a2 = m::divide(m::subtract(m::integer(7), elastic2, work), mass_tip, work);
    const auto reaction2 = m::subtract(m::multiply(ratio(7, 12), a2, work), elastic2, work);
    near(second.endpoint.algorithmic_support_force_newtons[0][0], reaction2);
    near(second.endpoint.physical_support_force_newtons[0][0], reaction2);
    near(second.endpoint.physical_world[1].translation_metres_per_second_squared[0], a2);
    const auto interval = [&](const R& exact) {
        return c::case_pg_intervals::rational(exact, limits.algebra.maximum_value_bits, work);
    };
    const auto& algorithmic =
        second.endpoint.algorithmic.ends[1].translation_metres_per_second_squared[0];
    near({interval(algorithmic.lower).lower, interval(algorithmic.upper).upper}, a2);
    near(interval(second.state.placement().ends[1].origin_metres[0]),
         m::add(ratio(7, 4), q2, work));
    near(interval(second.state.velocity().ends[1].translation_metres_per_second[0].lower), u2);
    REQUIRE(second.observations.size() == 5);
    // Straight axial motion, root fixed in x. The second BDF2 endpoint
    // has physical tip acceleration (7 - K*q2)/M and a linear axial field.
    const auto& acceleration_sample = second.observations.values()[4];
    if (!acceleration_sample) {
        FAIL("missing supported point acceleration");
        return;
    }
    CHECK(acceleration_sample->observation.value() == 5);
    CHECK(acceleration_sample->quantity == c::CaseBeamPointQuantity::Acceleration);
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto& x = std::get<io::ScaledTwoWord>(acceleration_sample->world_components[axis]);
        const auto words =
            enclosed_linear::word_enclosure(aero::detail::DoubleWord{x.high, x.low}, work);
        const auto error = enclosed_linear::finite_word(x.radius);
        const m::Interval enclosed{m::subtract(words, error, work).lower,
                                   m::add(words, error, work).upper};
        near(m::scale(enclosed, m::exponent(x.exponent2)),
             axis == 0 ? m::scale(a2, -1) : m::integer(0));
    }
    REQUIRE(second.observations.values()[1].has_value());
    CHECK(second.total_iterations == terminal.iterations + second.iterations);

    const auto next = [&](const c::CaseBeamStepState& older, const c::CaseBeamLoadedBdf2& current) {
        const auto target = current.state.placement().target;
        return c::advance_case_beam_next_newton(
            source, beam, law, clock, generations, *initial, older, current,
            core::TrialId{target.trial.value() + 1},
            core::NumericalGeneration{target.numerical_generation.value() + 1}, clock_limits, log,
            limits, mass, correction, recovery, workspace, plan);
    };
    const auto original_bytes = second.state.accepted().payload();
    const std::vector<std::byte> original_copy{original_bytes.begin(), original_bytes.end()};
    const auto stale = next(initial->state(), second);
    REQUIRE_FALSE(stale);
    CHECK(stale.error().code == core::FailureCode::StaleGeneration);
    const auto spent = second.total_iterations;
    second.total_iterations = 1000;
    const auto exhausted = next(terminal.state, second);
    REQUIRE_FALSE(exhausted);
    CHECK(exhausted.error().code == core::FailureCode::ResourceExceeded);
    second.total_iterations = spent;
    CHECK(std::ranges::equal(second.state.accepted().payload(), original_copy));

    // Independent one-coordinate balance with D_h q = u and m D_h u + k q = 7.
    // Both historical displacements and velocities are now nonzero.
    auto q_old = q_tip, q_last = q2, u_old = u1, u_last = u2;
    const auto verify_next = [&](const c::CaseBeamStepState& older,
                                 const c::CaseBeamLoadedBdf2& current, std::size_t index) {
        CAPTURE(index, plan.allocated_bytes());
        auto advanced = next(older, current);
        if (!advanced)
            FAIL("Beam continuation failure " << static_cast<int>(advanced.error().code));
        auto actual = take(std::move(advanced));
        const auto history_term = [&](const auto& last, const auto& old) {
            return m::divide(m::subtract(m::multiply(m::integer(4), last, work), old, work),
                             m::scale(h, 1), work);
        };
        const auto dq = history_term(q_last, q_old), du = history_term(u_last, u_old);
        const auto rhs = m::add(
            m::integer(7),
            m::multiply(mass_tip, m::add(m::multiply(rate, dq, work), du, work), work), work);
        const auto displacement = m::divide(rhs, denominator, work);
        const auto speed = m::subtract(m::multiply(rate, displacement, work), dq, work);
        const auto acceleration = m::subtract(m::multiply(rate, speed, work), du, work);
        const auto root_reaction = m::subtract(m::multiply(ratio(7, 12), acceleration, work),
                                               m::multiply(stiffness, displacement, work), work);
        const auto position = m::add(ratio(7, 4), displacement, work);
        CHECK(actual.state.accepted().id().value() == index + 1);
        CHECK(actual.state.history().velocity.predecessor ==
              current.state.history().velocity.accepted);
        CHECK(actual.state.velocity().time.step == index);
        CHECK(actual.state.velocity().time.side ==
              (index == 4 ? pchip::RequestedSide::Left : pchip::RequestedSide::Automatic));
        CHECK(actual.total_iterations == current.total_iterations + actual.iterations);
        CHECK(actual.endpoint.supports.target == actual.state.placement().target);
        CHECK(actual.endpoint.algorithmic.target == actual.state.placement().target);
        near(interval(actual.state.placement().ends[1].origin_metres[0]), position);
        near(interval(actual.state.velocity().ends[1].translation_metres_per_second[0].lower),
             speed);
        near(actual.endpoint.physical_world[1].translation_metres_per_second_squared[0],
             acceleration);
        const auto& acc =
            actual.endpoint.algorithmic.ends[1].translation_metres_per_second_squared[0];
        near({interval(acc.lower).lower, interval(acc.upper).upper}, acceleration);
        near(actual.endpoint.algorithmic_support_force_newtons[0][0], root_reaction);
        near(actual.endpoint.physical_support_force_newtons[0][0], root_reaction);
        REQUIRE(actual.endpoint.physical.original_residual.size() == 13);
        for (const auto& row : actual.endpoint.physical.original_residual.values()) {
            if (!row) {
                FAIL("missing original beam residual");
                continue;
            }
            near(enclosed_linear::physical_enclosure(*row, work), m::integer(0));
        }
        for (const auto& row : actual.endpoint.algorithmic_original_momentum)
            near(row, m::integer(0));
        for (const auto upper : actual.qualification_upper)
            CHECK(upper <= 1.);
        REQUIRE(actual.observations.size() == 5);
        CHECK_FALSE(actual.observations.values()[4]);
        for (std::size_t i = 0; i < 4; ++i)
            REQUIRE(actual.observations.values()[i].has_value() == (i + 1 == index));
        const auto& point = actual.observations.values()[index - 1];
        if (!point) {
            FAIL("missing supported beam observation");
            return actual;
        }
        const auto& observed = std::get<io::ScaledTwoWord>(point->world_components[0]);
        near(m::scale(enclosed_linear::word_enclosure(
                          aero::detail::DoubleWord{observed.high, observed.low}, work),
                      m::exponent(observed.exponent2)),
             position);
        q_old = q_last;
        q_last = displacement;
        u_old = u_last;
        u_last = speed;
        return actual;
    };
    const auto third = verify_next(terminal.state, second, 3);
    const auto fourth = verify_next(second.state, third, 4);
    const auto past_end = next(third.state, fourth);
    REQUIRE_FALSE(past_end);
    CHECK(past_end.error().code == core::FailureCode::StaleGeneration);
    CHECK(std::ranges::equal(second.state.accepted().payload(), original_copy));
}
} // namespace

TEST_CASE("A supported loaded beam commits its original right-limit balance and reaction",
          "[V-BEAM][BM-D06][CN-D03][J1-D03][N4-05][verification][negative]") {
    check_supported_beam(SupportedBeamStep::Initial);
}

TEST_CASE(
    "A supported loaded beam commits its first physical time step",
    "[.beam-supported-first][V-BEAM][BM-D06][CN-D03][J1-D03][N4-05][verification][negative]") {
    check_supported_beam(SupportedBeamStep::First);
}

TEST_CASE(
    "A supported loaded beam restarts from a new physical right limit after a step change",
    "[.beam-supported-restart][V-BEAM][BM-D06][CN-D03][J1-D03][N4-05][verification][negative]") {
    check_supported_beam(SupportedBeamStep::Restart);
}

TEST_CASE(
    "A supported loaded beam restarts at a held PCHIP load event",
    "[.beam-supported-event][V-BEAM][BM-D06][CN-D03][J1-D03][N4-05][verification][negative]") {
    check_supported_beam(SupportedBeamStep::UnsplitLoad);
    check_supported_beam(SupportedBeamStep::LoadEvent);
}

TEST_CASE("A supported loaded beam advances through consecutive BDF2 histories",
          "[.beam-supported-second][V-BEAM][BM-D06][CN-D03][J1-D03][N4-05][verification]") {
    check_supported_beam(SupportedBeamStep::Series);
}

TEST_CASE("A fixed supported rest beam exposes its full original generalized spectrum",
          "[V-BEAM][BM-D01][BM-D03][EIG-03][N4-05][verification][negative]") {
    SECTION("unloaded stationary Case") {
        check_supported_beam(SupportedBeamStep::Modes);
    }
    SECTION("a 1/64 metre element retains its original axial operators") {
        check_supported_beam(SupportedBeamStep::ShortRest);
    }
    SECTION("loaded Case is outside the rest linearization") {
        check_supported_beam(SupportedBeamStep::LoadedModes);
    }
}

TEST_CASE("Rest beam element operators reproduce all fixed-free modal families",
          "[.beam-fixed-free][V-BEAM][BM-D01][BM-D03][EIG-03][verification]") {
    for (const auto elements : {16U, 32U, 64U})
        check_supported_beam(SupportedBeamStep::FixedFree, elements);
}

TEST_CASE("Beam logarithm rounds wide composed fractions outward before narrowing",
          "[V-BEAM][BM-D01][verification][structure]") {
    namespace sd = structure::detail;
    core::ResourcePlan plan{budget};
    const sd::BeamMatrix3 identity{q("1"), q("0"), q("0"), q("0"), q("1"),
                                   q("0"), q("0"), q("0"), q("1")};
    const sd::BeamVector origin{q("0"), q("0"), q("0")};
    const auto width = exact_decimal("1e-35");
    const auto measure = [&](const sd::BeamVector& tip) {
        return sd::qualify_beam_reference_log(
            {identity, origin}, {identity, tip}, q("1"), {q("1", "10"), q("1", "20")},
            sd::BeamTubeShape::Rectangle, {width, width}, limits, plan);
    };
    const auto decimal = [](std::size_t zeros) { return "1" + std::string(zeros, '0'); };
    const auto n = decimal(239) + "1";
    const auto d = decimal(240);
    const sd::BeamVector tip{q(n, d), q("-" + n, d), q("1", d)};
    const auto log = take(measure(tip));
    for (std::size_t i = 0; i < 3; ++i) {
        const auto& x = log.translation_metres[i];
        CHECK(std::is_lt(take(x.lower.compare(tip[i], exact_limits, plan))));
        CHECK(std::is_gt(take(x.upper.compare(tip[i], exact_limits, plan))));
    }
    for (const auto& bad :
         std::array{q("1", decimal(480)), q(decimal(439) + "1", decimal(440)), q(decimal(90))}) {
        const auto result = measure({q("1"), take(bad.clone(exact_limits, plan)), q("0")});
        REQUIRE_FALSE(result);
        CHECK(result.error().code == core::FailureCode::ResourceExceeded);
    }
}
