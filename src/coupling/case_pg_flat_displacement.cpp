#include "case_pg_flat_displacement.hpp"

#include "case_material_reference.hpp"
#include "case_pg_flat_observation_fields.hpp"
#include "structure/pg_conditioned_volume_row.hpp"

#include <utility>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace schema = io::schema;
using namespace pg::detail;
using core::FailureCode;
using Position = pg::PgCartesianExactPosition;
using R = pg::ExactRational;
using Side = decltype(std::declval<schema::MaterialPoint>().side.selected());

Position read_coordinates(const io::SiCase& si, const schema::MaterialPoint& point,
                          ReferenceArithmetic& m) {
    Position result;
    for (core::Index i = 0; i < 3; ++i)
        result[static_cast<std::size_t>(i)] = read_case_pg_flat_observation_scalar(
            si, partition_take(point.coordinates.at(i)), io::SchemaDimension{}, m);
    return result;
}

core::Index select_layer(std::span<const pg::PgPartitionOwnedLayer> layers, const R& zeta,
                         Side side, ReferenceArithmetic& m) {
    for (std::size_t i = 0; i < layers.size(); ++i) {
        m.visit(1);
        const auto lower = m.compare(zeta, layers[i].lower);
        const auto upper = m.compare(zeta, layers[i].upper);
        if ((side == Side::ItemLower && lower == 0) || (side == Side::ItemUpper && upper == 0) ||
            (side == Side::ItemInterior && lower > 0 && upper < 0))
            return partition_index(i);
    }
    partition_fail(FailureCode::GeometryInvalid);
}

pg::PgReferencePoint locate(const pg::PgIntegrationPartition& partition, core::Index triangle,
                            core::Index layer, Side side, const Position& local,
                            ReferenceArithmetic& m) {
    if (side == Side::ItemInterior) {
        const auto volumes = partition_take(partition.volumes());
        for (std::size_t i = 0; i < volumes.size(); ++i) {
            m.visit(1);
            if (volumes[i].triangle == triangle && volumes[i].layer == layer)
                return pg::PgReferenceVolumePoint{partition_index(i), local[0], local[1], local[2]};
        }
    } else {
        const auto faces = partition_take(partition.horizontal_faces());
        const auto outward = side == Side::ItemLower ? pg::PgPartitionFaceSide::Lower
                                                     : pg::PgPartitionFaceSide::Upper;
        for (std::size_t i = 0; i < faces.size(); ++i) {
            m.visit(1);
            if (faces[i].triangle == triangle && faces[i].layer == layer &&
                faces[i].side == outward)
                return pg::PgReferenceHorizontalPoint{partition_index(i), local[0], local[1]};
        }
    }
    partition_fail(FailureCode::GeometryInvalid);
}

R flatten(const pg::PgReferenceScalar& value, ReferenceArithmetic& m) {
    return m.add(value.rational, value.radical);
}

struct PointRow {
    core::PlannedBuffer<R> shape;
    Position reference;
};

PointRow prepare_row(const pg::PgPreparedPatch& patch, core::Index columns, const Position& point,
                     Side side, ReferenceArithmetic& m) {
    const auto* basis = partition_take(patch.conditioning().reference_basis());
    const auto source = partition_take(basis->source());
    const auto& partition = source.partition;
    const auto layers = partition_take(partition.layers());
    const auto layer = select_layer(layers, point[2], side, m);
    const auto& range = layers[static_cast<std::size_t>(layer)];
    const auto depth = m.div(m.sub(point[2], range.lower), m.sub(range.upper, range.lower));
    const auto triangles = partition_take(partition.triangles());
    const auto vertices = partition_take(partition.vertices());
    auto row = partition_take(m.plan.allocate<R>(columns, core::Operation::PrepareModel));
    const auto& q0 = patch.reference_coordinates();
    bool found = false;
    Position reference;
    for (std::size_t i = 0; i < triangles.size(); ++i) {
        const auto& triangle = triangles[i];
        const auto uv =
            case_material_triangle_coordinates(m, triangle, vertices, point[0], point[1]);
        if (!uv)
            continue;
        const Position local{m.div((*uv)[0], triangle.twice_area),
                             m.div((*uv)[1], triangle.twice_area), m.copy(depth)};
        const auto query = locate(partition, partition_index(i), layer, side, local, m);
        auto remaining = m.limits;
        remaining.maximum_scalar_operations -= m.scalar_operations;
        remaining.maximum_partition_visits -= m.partition_visits;
        m.reserve_nested_rationals(remaining.algebra,
                                   partition_add(partition_mul(4, row.size()), 24));
        // Displacements consume N and the physical position, never the
        // spatial derivatives of each shape. Preserve the selected face or
        // volume so the layer and incident-row checks remain independent.
        const auto sampled = partition_take(
            PgConditionedVolumeRow::evaluate(patch.conditioning(), query, remaining, m.plan));
        m.charge(sampled.work.scalar_operations);
        m.visit(sampled.work.partition_visits);
        const auto& observed = sampled.reference;
        const auto one = m.constant("1");
        if (m.compare(observed.g, one) != 0)
            partition_fail(FailureCode::Unsupported);
        if (observed.layer != range.id || sampled.values.size() != row.size() ||
            q0.size() != row.size())
            partition_fail(FailureCode::StaleGeneration);
        // A flat point keeps exact rational shape values, including on a
        // partition cut. The incident rows must agree in the same basis.
        for (std::size_t j = 0; j < row.size(); ++j) {
            m.visit(1);
            auto shape = flatten(sampled.values.values()[j], m);
            if (!found)
                row.values()[j] = std::move(shape);
            else if (m.compare(shape, row.values()[j]) != 0)
                partition_fail(FailureCode::GeometryInvalid);
        }
        for (std::size_t a = 0; a < 3; ++a) {
            auto coordinate = flatten(observed.position_metres[a], m);
            if (!found)
                reference[a] = std::move(coordinate);
            else if (m.compare(coordinate, reference[a]) != 0)
                partition_fail(FailureCode::GeometryInvalid);
        }
        found = true;
    }
    if (!found)
        partition_fail(FailureCode::GeometryInvalid);
    Position from_coefficients;
    for (std::size_t j = 0; j < row.size(); ++j) {
        m.visit(1);
        for (std::size_t a = 0; a < 3; ++a)
            from_coefficients[a] = m.add(from_coefficients[a], m.mul(row.values()[j], q0[j][a]));
    }
    for (std::size_t a = 0; a < 3; ++a)
        if (m.compare(from_coefficients[a], reference[a]) != 0)
            partition_fail(FailureCode::GeometryInvalid);
    return {std::move(row), std::move(reference)};
}
} // namespace

core::Result<CasePgFlatDisplacement>
CasePgFlatDisplacement::prepare(const io::SiCase& si, const CasePgChart& owner,
                                core::ObservationId id, const pg::PgReferenceLimits& limits,
                                core::ResourcePlan& plan) noexcept {
    return prepare_row_for(si, owner, id, limits, plan, false);
}

core::Result<CasePgFlatPosition> CasePgFlatPosition::prepare(const io::SiCase& si,
                                                             const CasePgChart& owner,
                                                             core::ObservationId id,
                                                             const pg::PgReferenceLimits& limits,
                                                             core::ResourcePlan& plan) noexcept {
    auto row = CasePgFlatDisplacement::prepare_row_for(si, owner, id, limits, plan, true);
    if (!row)
        return std::unexpected(row.error());
    return CasePgFlatPosition{std::move(*row)};
}

core::Result<pg::PgShellCartesianEnclosure>
CasePgFlatPosition::recover(const CasePgChart& owner, pg::PgSparseChartInput accepted,
                            const pg::PgReferenceLimits& limits,
                            core::ResourcePlan& plan) const noexcept {
    auto sampled = row_.evaluate(owner, accepted, false, limits, plan);
    if (!sampled)
        return std::unexpected(sampled.error());
    return std::move(sampled->displacement_metres);
}

core::Result<CasePgFlatDisplacement>
CasePgFlatDisplacement::prepare_row_for(const io::SiCase& si, const CasePgChart& owner,
                                        core::ObservationId id, const pg::PgReferenceLimits& limits,
                                        core::ResourcePlan& plan, bool position) noexcept {
    constexpr auto operation = core::Operation::PrepareModel;
    auto prepared = partition_entry([&]() -> core::Result<CasePgFlatDisplacement> {
        ReferenceArithmetic m{limits, plan};
        m.cancel();
        const auto& typed = partition_take(si.source_case()).get();
        const auto input = partition_take(typed.root());
        const auto observation =
            find_case_pg_flat_observation<schema::ObservationPoint>(input.observations, id, m);
        const auto quantity = observation.quantity.selected();
        if (quantity !=
            (position ? decltype(quantity)::ItemPosition : decltype(quantity)::ItemDisplacement))
            partition_fail(FailureCode::Unsupported);
        m.admit(reference_live_rationals);
        const auto basis = observation.basis.record();
        require_case_pg_flat_observation_condition(si, basis, observation.comparison.record(), m);
        const auto point = observation.point.record();
        const auto target = point.target.record();
        if (target.kind.selected() != decltype(target.kind.selected())::ItemShell)
            partition_fail(FailureCode::Unsupported);
        const auto shell = numerics::PatchId{target.id.unsigned_value()};
        m.visit(partition_mul(2, owner.patch_count()));
        const auto bound = partition_take(
            owner.static_point_patch(shell, owner.patch_count(), limits.cancellation));
        const auto source = partition_take(typed.identity());
        if (!io::detail::same_identity(bound.source(), source))
            partition_fail(FailureCode::StaleGeneration);
        const auto info =
            partition_take(owner.shell_reference(shell, owner.patch_count(), limits.cancellation));
        const auto columns = info.columns();
        if (columns.count <= 0)
            partition_fail(FailureCode::StaleGeneration);
        // Per column: the prepared row, three q0 coordinates and both parts of N.
        const auto count = static_cast<std::uint64_t>(columns.count);
        m.leaf_limits = m.limits.algebra;
        m.admit(partition_add(reference_live_rationals + 74, partition_mul(6, count)));
        const auto coordinates = read_coordinates(si, point, m);
        auto row = prepare_row(bound.patch(), columns.count, coordinates, point.side.selected(), m);
        auto axes = read_flat_observation_axes(si, basis, m);
        const auto global = partition_take(owner.chart().original().info());
        m.cancel();
        return CasePgFlatDisplacement{source,
                                      info.chart_identity(),
                                      id,
                                      columns,
                                      global.columns,
                                      std::move(row.shape),
                                      std::move(row.reference),
                                      std::move(axes)};
    });
    if (!prepared)
        prepared.error().operation = operation;
    return prepared;
}

core::Result<CasePgFlatDisplacementSample>
CasePgFlatDisplacement::recover(const CasePgChart& owner, pg::PgSparseChartInput accepted,
                                const pg::PgReferenceLimits& limits,
                                core::ResourcePlan& plan) const noexcept {
    return evaluate(owner, accepted, true, limits, plan);
}

core::Result<CasePgFlatDisplacementSample> CasePgFlatDisplacement::recover_direction(
    const CasePgChart& owner, pg::PgSparseChartInput direction, const pg::PgReferenceLimits& limits,
    core::ResourcePlan& plan) const noexcept {
    return evaluate(owner, direction, false, limits, plan);
}

core::Result<CasePgFlatDisplacementSample>
CasePgFlatDisplacement::evaluate(const CasePgChart& owner, pg::PgSparseChartInput accepted,
                                 bool subtract_reference, const pg::PgReferenceLimits& limits,
                                 core::ResourcePlan& plan) const noexcept {
    auto recovered = partition_entry([&]() -> core::Result<CasePgFlatDisplacementSample> {
        ReferenceArithmetic m{limits, plan};
        m.cancel();
        if (accepted.identity != chart_ || owner.motion() != nullptr || row_.size() == 0 ||
            partition_take(owner.chart().identity()) != chart_)
            partition_fail(FailureCode::StaleGeneration);
        m.visit(owner.patch_count());
        const auto bound = partition_take(
            owner.static_point_patch(columns_.id, owner.patch_count(), limits.cancellation));
        if (!io::detail::same_identity(bound.source(), source_) ||
            partition_take(bound.patch().info()).identity != columns_.basis)
            partition_fail(FailureCode::StaleGeneration);
        if (!std::cmp_equal(accepted.values.size(), original_columns_))
            partition_fail(FailureCode::InvalidInput);
        const auto q =
            accepted.values.subspan(static_cast<std::size_t>(columns_.first), row_.size());
        m.admit(partition_add(reference_live_rationals + 12, partition_mul(4, row_.size())));
        Position displacement;
        for (std::size_t j = 0; j < row_.size(); ++j) {
            m.visit(1);
            for (std::size_t a = 0; a < 3; ++a)
                displacement[a] = m.add(displacement[a], m.mul(row_.values()[j], q[j][a]));
        }
        CasePgFlatDisplacementSample result{id_, {}, {}};
        for (std::size_t a = 0; a < 3; ++a) {
            auto value = subtract_reference ? m.sub(displacement[a], reference_[a])
                                            : std::move(displacement[a]);
            result.displacement_metres[a] = {m.copy(value), std::move(value)};
        }
        if (axes_.size() != 0)
            express_flat_observation(axes_.values().front(), result.displacement_metres, m);
        m.cancel();
        result.work = m.info();
        return result;
    });
    if (!recovered)
        recovered.error().operation = core::Operation::AdvanceTrial;
    return recovered;
}

} // namespace uvlas::coupling::detail
