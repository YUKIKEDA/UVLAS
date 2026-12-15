#include "case_beam_reference.hpp"

#include "case_nastran_reference_inputs.hpp"
#include "io/si_case_detail.hpp"
#include "structure/pg_reference_polynomials.hpp"

#include <algorithm>

namespace uvlas::coupling::detail {
CaseBeamLoadList case_beam_analysis_loads(const io::schema::Case& root) {
    return std::visit([](const auto& analysis) { return analysis.loads; }, root.analysis.record());
}

bool case_beam_matches_target(const io::schema::Target& target, std::uint64_t beam) noexcept {
    const auto kind = target.kind.selected();
    return kind == decltype(kind)::ItemBeam && target.id.unsigned_value() == beam;
}

bool case_beam_receives_analysis_load(const CaseBeamLoad& load, std::uint64_t beam) {
    return std::visit(
        [beam](const auto& item) {
            using Load = std::remove_cvref_t<decltype(item)>;
            if constexpr (std::is_same_v<Load, io::schema::LoadGravity>) {
                return true;
            } else if constexpr (std::is_same_v<Load, io::schema::LoadPointForce> ||
                                 std::is_same_v<Load, io::schema::LoadCouple>) {
                return case_beam_matches_target(item.target.record().target.record(), beam);
            } else {
                return case_beam_matches_target(item.region.record().target.record(), beam);
            }
        },
        load);
}

namespace {
namespace s = structure;
namespace q = structure::detail;
namespace schema = io::schema;
using core::FailureCode;
using q::partition_fail;
using q::partition_index;
using q::partition_take;
using R = s::ExactRational;
constexpr auto operation = core::Operation::PrepareModel;
constexpr io::SchemaDimension length{{1, 0, 0, 0}}, dimensionless{{0, 0, 0, 0}};
constexpr io::SchemaDimension pressure{{-1, 1, -2, 0}}, mass_per_volume{{-3, 1, 0, 0}};
constexpr io::SchemaDimension area{{2, 0, 0, 0}}, fourth_length{{4, 0, 0, 0}};
constexpr io::SchemaDimension line_density{{-1, 1, 0, 0}}, line_inertia{{1, 1, 0, 0}};
constexpr io::SchemaDimension energy_per_length{{1, 1, -2, 0}};
constexpr io::SchemaDimension inverse_length{{-1, 0, 0, 0}};

template <class Field>
R exact(const io::SiCase& config, Field field, io::SchemaDimension units,
        q::ReferenceArithmetic& arithmetic) {
    arithmetic.charge();
    const auto recipe = partition_take(config.quantity(field)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::InvalidInput);
    return partition_take(
        io::materialize_rational(recipe, arithmetic.leaf_limits, arithmetic.plan));
}

template <std::size_t N, class Field>
std::array<R, N> values(const io::SiCase& config, Field field, io::SchemaDimension units,
                        q::ReferenceArithmetic& arithmetic) {
    std::array<R, N> out;
    for (std::size_t i = 0; i < out.size(); ++i)
        out[i] = exact(config, partition_take(field.at(partition_index(i))), units, arithmetic);
    return out;
}

template <std::size_t N, class Field, class Dimensions>
std::array<R, N * N> matrix(const io::SiCase& config, Field field, Dimensions dimensions,
                            q::ReferenceArithmetic& arithmetic) {
    std::array<R, N * N> out;
    for (std::size_t i = 0; i < N; ++i) {
        const auto row = partition_take(field.at(partition_index(i)));
        for (std::size_t j = 0; j < N; ++j)
            out[i * N + j] = exact(config, partition_take(row.at(partition_index(j))),
                                   dimensions(i, j), arithmetic);
    }
    return out;
}

io::SchemaDimension section_units(std::size_t i, std::size_t j, std::int8_t time) {
    const auto length_exponent = static_cast<std::int8_t>(1 + (i >= 3) + (j >= 3));
    return {{length_exponent, 1, time, 0}};
}

template <class Shape>
q::BeamIsotropicSection isotropic(const io::SiCase& config, const Shape& in,
                                  q::ReferenceArithmetic& arithmetic) {
    return {exact(config, in.young, pressure, arithmetic),
            exact(config, in.poisson, dimensionless, arithmetic),
            exact(config, in.density, mass_per_volume, arithmetic),
            values<2>(config, in.effective_shear, area, arithmetic)};
}

} // namespace
CaseBeamReferenceEndpoint case_beam_read_frame(const io::SiCase& config, const schema::Frame& input,
                                               const R& L, q::ReferenceArithmetic& arithmetic) {
    CaseBeamReferenceEndpoint out{
        matrix<3>(
            config, input.rotation, [](auto, auto) { return dimensionless; }, arithmetic),
        values<3>(config, input.origin, length, arithmetic)};
    q::validate_frame(arithmetic, {out.rotation, out.origin_metres, L});
    return out;
}

namespace {
CaseBeamReferenceData prepare(const io::SiCase& config, const schema::Beam& beam,
                              std::uint64_t load_count, io::SchemaIdentity source,
                              q::BeamSectionSymmetry symmetry, q::ReferenceArithmetic& arithmetic) {
    auto [L, alpha] = std::visit(
        [&](const auto& coordinate) {
            auto material_length = exact(config, coordinate.length, length, arithmetic);
            using C = std::decay_t<decltype(coordinate)>;
            if constexpr (std::is_same_v<C, schema::BeamCoordinateScaled>)
                return std::pair{std::move(material_length),
                                 exact(config, coordinate.arc_scale, dimensionless, arithmetic)};
            else
                return std::pair{std::move(material_length), arithmetic.constant("1")};
        },
        beam.coordinate.record());
    if (L.sign() <= 0 || alpha.sign() <= 0)
        partition_fail(FailureCode::InvalidInput);
    const auto arc_length = arithmetic.mul(L, alpha);
    std::array<CaseBeamReferenceEndpoint, 2> reference{
        case_beam_read_frame(config, partition_take(beam.nodes.at(0)).record(), L, arithmetic),
        case_beam_read_frame(config, partition_take(beam.nodes.at(1)).record(), L, arithmetic)};
    if (reference[0].origin_metres == reference[1].origin_metres)
        partition_fail(FailureCode::GeometryInvalid);
    CaseBeamSectionKind kind{};
    core::PlannedBuffer<char> declared_source;
    auto section = std::visit(
        [&](const auto& input) -> q::BeamSectionData {
            using T = std::decay_t<decltype(input)>;
            if constexpr (std::is_same_v<T, schema::SectionMatrix>) {
                kind = CaseBeamSectionKind::Matrix;
                const auto name = input.source.text();
                if (name.empty())
                    partition_fail(FailureCode::InvalidInput);
                arithmetic.charge(name.size());
                declared_source = partition_take(
                    arithmetic.plan.allocate<char>(partition_index(name.size()), operation));
                std::ranges::copy(name, declared_source.values().begin());
                return q::beam_matrix_section(
                    matrix<6>(
                        config, input.stiffness,
                        [](auto i, auto j) { return section_units(i, j, -2); }, arithmetic),
                    exact(config, input.line_density, line_density, arithmetic),
                    values<3>(config, input.center, length, arithmetic),
                    matrix<3>(
                        config, input.inertia, [](auto, auto) { return line_inertia; }, arithmetic),
                    values<2>(config, input.envelope, length, arithmetic), arc_length, symmetry,
                    arithmetic);
            } else if constexpr (std::is_same_v<T, schema::SectionCircle>) {
                kind = CaseBeamSectionKind::Circle;
                return q::beam_circle_section(isotropic(config, input, arithmetic),
                                              exact(config, input.radius, length, arithmetic),
                                              arithmetic);
            } else {
                kind = CaseBeamSectionKind::Rectangle;
                return q::beam_rectangle_section(
                    isotropic(config, input, arithmetic),
                    values<2>(config, input.sides, length, arithmetic),
                    exact(config, input.torsion, fourth_length, arithmetic), arithmetic);
            }
        },
        beam.section.record());

    auto viscosity = matrix<6>(
        config, beam.viscosity, [](auto i, auto j) { return section_units(i, j, -1); }, arithmetic);
    q::check_beam_viscosity(viscosity, arithmetic);
    std::array<R, 6> e_star;
    for (std::size_t i = 0; i < e_star.size(); ++i) {
        auto entry = exact(config, partition_take(beam.initial_strain.at(partition_index(i))),
                           i < 3 ? dimensionless : inverse_length, arithmetic);
        e_star[i] = arithmetic.mul(entry, alpha);
    }
    auto density =
        arithmetic.mul(exact(config, beam.residual_energy, energy_per_length, arithmetic), alpha);
    for (auto& value : viscosity)
        value = arithmetic.div(value, alpha);
    q::beam_scale_section(section, alpha, arithmetic);
    arithmetic.cancel();
    return {std::move(reference),
            std::move(L),
            std::move(alpha),
            std::move(density),
            std::move(section),
            std::move(e_star),
            std::move(viscosity),
            std::move(declared_source),
            source,
            beam.id.unsigned_value(),
            load_count,
            kind,
            symmetry,
            partition_take(partition_take(config.source_case()).get().root())
                    .model.record()
                    .masses.size() != 0,
            arithmetic.info()};
}
} // namespace

CaseBeamFixedSupportSelection
case_beam_fixed_support_selection(const io::SiCase& source, const schema::SupportConstraint& fixed,
                                  const CaseBeamReferenceData& ref,
                                  q::ReferenceArithmetic& arithmetic) {
    const auto point = fixed.target.record();
    if (!case_beam_matches_target(point.target.record(), ref.beam))
        partition_fail(FailureCode::StaleGeneration);
    if (point.side.selected() != decltype(point.side.selected())::ItemInterior)
        partition_fail(FailureCode::Unsupported);
    const auto longitudinal =
        exact(source, partition_take(point.coordinates.at(0)), length, arithmetic);
    if (partition_take(point.coordinates.at(1)).number().sign != 0 ||
        partition_take(point.coordinates.at(2)).number().sign != 0 || longitudinal.sign() < 0 ||
        arithmetic.compare(longitudinal, ref.material_length_metres) > 0)
        partition_fail(FailureCode::InvalidInput);
    if (longitudinal.sign() != 0 && longitudinal != ref.material_length_metres)
        partition_fail(FailureCode::Unsupported);

    CaseBeamFixedSupportSelection result;
    result.support = fixed.id.unsigned_value();
    result.endpoint = longitudinal.sign() == 0 ? 0 : 1;
    const auto n = fixed.components.size();
    if (n == 0 || n > result.components.size())
        partition_fail(FailureCode::InvalidInput);
    result.size = static_cast<std::uint8_t>(n);
    unsigned selected = 0;
    for (std::size_t i = 0; i < n; ++i) {
        const auto axis = partition_take(fixed.components.at(partition_index(i))).unsigned_value();
        if (axis >= 6 || (selected & (1U << axis)) != 0)
            partition_fail(FailureCode::InvalidInput);
        selected |= 1U << axis;
        result.components[i] = static_cast<std::uint8_t>(axis);
    }
    constexpr unsigned rotation_components = 0b111000;
    const auto angular = selected & rotation_components;
    if (angular != 0 && angular != rotation_components)
        partition_fail(FailureCode::Unsupported);
    result.rotation = angular != 0;
    const auto motion = fixed.motion.record();
    const auto offset = motion.translation.record();
    const auto spin = motion.rotation_vector.record();
    if (!std::holds_alternative<schema::TimeSeriesConstant>(offset))
        partition_fail(FailureCode::Unsupported);
    if (result.rotation) {
        const auto* constant = std::get_if<schema::TimeSeriesConstant>(&spin);
        if (!constant)
            partition_fail(FailureCode::Unsupported);
        for (core::Index i = 0; i < 3; ++i)
            if (partition_take(constant->value.at(i)).number().sign != 0)
                partition_fail(FailureCode::Unsupported);
    }
    return result;
}

core::Result<std::reference_wrapper<const CaseBeamReferenceData>>
CaseBeamReference::view() const& noexcept {
    const auto rows = data_.values();
    if (rows.size() != 1 || !rows.front())
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    return std::cref(*rows.front());
}

namespace {
// A straight, prismatic CBEAM with coincident mass, neutral and shear axes.
// Equal principal moments and shear factors remove any plane-number ambiguity.
void check_nastran_beam(const CaseNastranReferenceInputs& input,
                        const CaseBeamReferenceData& member, q::ReferenceArithmetic& math) {
    if (!io::detail::same_identity(member.case_source, input.sidecar_source().parent) ||
        !io::detail::same_identity(member.case_source, input.deck_source().parent))
        partition_fail(FailureCode::StaleGeneration);
    const io::detail::NastranSiBeamInput* found = nullptr;
    for (const auto& card : input.beams()) {
        math.visit(1);
        if (!card || card->binding.target.value() != member.beam)
            continue;
        if (found)
            partition_fail(FailureCode::InvalidInput);
        if (card->binding.element != card->physical.beam.id)
            partition_fail(FailureCode::StaleGeneration);
        found = &card->physical;
    }
    if (!found)
        partition_fail(FailureCode::InvalidInput);
    const auto& native = *found;
    if (!io::detail::same_identity(member.case_source, native.source.location.parent) ||
        native.source.location.source != input.deck_source().source ||
        native.source.digest != input.deck_digest())
        partition_fail(FailureCode::StaleGeneration);
    const R zero;
    const auto one = math.constant("1");
    const auto equal = [&](const R& left, const R& right) {
        if (math.compare(left, right) != std::strong_ordering::equal)
            partition_fail(FailureCode::InvalidInput);
    };
    const auto point = [&](const io::detail::NastranCartesianInterval& bound, const R& value) {
        if (bound.lower != bound.upper)
            partition_fail(FailureCode::PrecisionUnresolved);
        equal(bound.lower, value);
    };
    const auto& section = member.section;
    if (member.section_kind != CaseBeamSectionKind::Matrix || member.arc_scale != one ||
        section.stiffness_correction_squared.sign() != 0 ||
        section.inertia_correction_squared.sign() != 0 || native.stations.size() != 1 ||
        !native.material.density_kg_per_m3)
        partition_fail(FailureCode::Unsupported);
    const auto& station = native.stations.values().front();
    const auto& props = station.section;
    const auto& k = station.stiffness;
    const auto& offsets = native.section_offsets;
    const auto nonzero = [](const R& value) { return value.sign() != 0; };
    if (!station.line_mass_kg_per_m || props.plane1_m4 != props.plane2_m4 ||
        props.product_m4.sign() != 0 || k.shear_plane1_n != k.shear_plane2_n ||
        props.nonstructural_kg_per_m.sign() != 0 ||
        std::ranges::any_of(offsets.nonstructural_mass_centre_metres, nonzero) ||
        std::ranges::any_of(offsets.neutral_axis_metres, nonzero) ||
        std::ranges::any_of(offsets.nonstructural_rotary_kg_m, nonzero))
        partition_fail(FailureCode::Unsupported);
    point(native.length_metres, member.material_length_metres);
    for (std::size_t n = 0; n < 2; ++n) {
        const auto& node = member.endpoints[n];
        const auto& end = n == 0 ? native.a : native.b;
        for (std::size_t axis = 0; axis < 3; ++axis) {
            if (end.offset_metres[axis].lower.sign() != 0 ||
                end.offset_metres[axis].upper.sign() != 0)
                partition_fail(FailureCode::Unsupported);
            point(end.shear_centre_metres[axis], node.origin_metres[axis]);
            for (std::size_t column = 0; column < 3; ++column)
                point(native.axes[column][axis], node.rotation[3 * axis + column]);
        }
    }
    // K6: Gamma_x/y/z, kappa_x/y/z. PBEAM J is not a polar mass moment.
    const std::array diagonal{&k.axial_n,     &k.shear_plane1_n,  &k.shear_plane2_n,
                              &k.torsion_nm2, &k.bend_plane2_nm2, &k.bend_plane1_nm2};
    for (std::size_t i = 0; i < section.stiffness.size(); ++i)
        equal(section.stiffness[i].rational, i % 7 == 0 ? *diagonal[i / 7] : zero);
    equal(section.line_density.rational, *station.line_mass_kg_per_m);
    for (const auto& center : section.center)
        equal(center, zero);
    const auto transverse = math.mul(*native.material.density_kg_per_m3, props.plane1_m4);
    const auto polar = math.add(transverse, transverse);
    for (std::size_t i = 0; i < section.centroid_inertia.size(); ++i)
        equal(section.centroid_inertia[i].rational, i == 0       ? polar
                                                    : i % 4 == 0 ? transverse
                                                                 : zero);
    math.cancel();
}
} // namespace

core::Result<CaseBeamReference>
prepare_case_beam_reference_input(const io::SiCase& config, std::uint64_t id,
                                  q::BeamSectionSymmetry symmetry,
                                  const s::PgReferenceLimits& limits, core::ResourcePlan& plan,
                                  const CaseNastranReferenceInputs* imported) noexcept {
    auto result = q::partition_entry([&]() -> core::Result<CaseBeamReference> {
        q::ReferenceArithmetic arithmetic{limits, plan};
        arithmetic.admit(512);
        const auto& input = partition_take(config.source_case()).get();
        const auto identity = partition_take(input.identity());
        const auto root = partition_take(input.root());
        const auto fields = root.model.record().beams;
        for (std::size_t i = 0; i < fields.size(); ++i) {
            arithmetic.visit(1);
            const auto beam = partition_take(fields.at(partition_index(i))).record();
            if (beam.id.unsigned_value() == id) {
                auto load_count = beam.loads.size();
                const auto analysis = case_beam_analysis_loads(root);
                for (std::size_t j = 0; j < analysis.size(); ++j) {
                    arithmetic.visit(1);
                    const auto load = partition_take(analysis.at(partition_index(j))).record();
                    if (case_beam_receives_analysis_load(load, id))
                        load_count = q::partition_add(load_count, 1);
                }
                auto data = partition_take(
                    plan.allocate<std::optional<CaseBeamReferenceData>>(1, operation));
                data.values().front().emplace(
                    prepare(config, beam, load_count, identity, symmetry, arithmetic));
                if (imported) {
                    auto& member = *data.values().front();
                    check_nastran_beam(*imported, member, arithmetic);
                    member.work = arithmetic.info();
                }
                return CaseBeamReference{std::move(data)};
            }
        }
        partition_fail(FailureCode::InvalidInput);
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
core::Result<q::BeamReferenceLog> qualify_case_beam_reference_log(
    const CaseBeamReference& owner, const q::BeamLogPrecision& precision,
    const s::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    const auto held = owner.view();
    if (!held)
        return std::unexpected(held.error());
    const auto& data = held->get();
    const auto& a = data.endpoints[0];
    const auto& b = data.endpoints[1];
    return q::qualify_beam_reference_log(
        {a.rotation, a.origin_metres}, {b.rotation, b.origin_metres}, data.material_length_metres,
        data.section.envelope,
        data.section_kind == CaseBeamSectionKind::Rectangle ? q::BeamTubeShape::Rectangle
                                                            : q::BeamTubeShape::BoundingEnvelope,
        precision, limits, plan);
}
} // namespace uvlas::coupling::detail
