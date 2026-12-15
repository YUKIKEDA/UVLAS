#pragma once

#include "case_beam_axial.hpp"
#include "case_pg_flat_equilibrium.hpp"
#include "case_pg_flat_observation_fields.hpp"
#include "flat_external_mesh.hpp"

namespace uvlas::coupling::detail::static_axial {
using namespace structure::detail;
using core::FailureCode;
using R = structure::ExactRational;
using Row = CasePgFlatEquilibriumObservation;
using Kind = CasePgFlatObservationKind;
constexpr io::SchemaDimension metres{{1, 0, 0, 0}};
constexpr auto operation = core::Operation::LinearizeEquilibrium;

inline const CaseBeamReferenceData& member(const CaseBeamChainReference& chain, std::size_t i) {
    const auto& ref = chain.members.values()[i];
    if (!ref)
        partition_fail(FailureCode::StaleGeneration);
    return partition_take(ref->view()).get();
}

// Integrate the section forces, then reconstruct each force from the resulting
// end positions. The straight, untwisted reference and uncoupled K11 give zero
// transverse forces and couples. The axial arm cross axial force vanishes.
inline R equilibrate(const CaseBeamChainReference& chain, std::span<R> displacements,
                     ReferenceArithmetic& math) {
    const auto loads = chain.axial_loads.values();
    for (std::size_t i = 0; i < loads.size(); ++i)
        displacements[i] = math.copy(loads[i]);
    accumulate_chain_cuts(displacements, math);
    auto reaction = math.neg(displacements[0]);
    displacements[0] = R{};
    auto previous = math.neg(reaction);
    for (std::size_t i = 0; i < chain.members.size(); ++i) {
        math.visit(1);
        const auto& ref = member(chain, i);
        const auto& left = displacements[i];
        auto& right = displacements[i + 1];
        right = axial_right(ref, right, left, math);
        R current;
        const auto& a = ref.endpoints[0];
        const auto& b = ref.endpoints[1];
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& axis = a.rotation[3 * k];
            const auto x = math.add(a.origin_metres[k], math.mul(axis, left));
            const auto y = math.add(b.origin_metres[k], math.mul(axis, right));
            current = math.add(current, math.mul(axis, math.sub(y, x)));
        }
        const auto strain = math.sub(math.div(current, ref.material_length_metres), ref.arc_scale);
        auto force = math.mul(ref.section.stiffness[0].rational, strain);
        if (math.sub(previous, force) != loads[i])
            partition_fail(FailureCode::PrecisionUnresolved);
        previous = std::move(force);
    }
    if (previous != loads.back())
        partition_fail(FailureCode::PrecisionUnresolved);
    return reaction;
}

inline void exact(Row& row, std::size_t i, R value, ReferenceArithmetic& math) {
    row.values[i] = {math.copy(value), std::move(value)};
}

inline void sample_point(const io::SiCase& source, const CaseBeamChainReference& chain,
                         std::span<const R> u, const io::schema::ObservationPoint& observation,
                         Row& row, ReferenceArithmetic& math) {
    const auto point = observation.point.record();
    if (point.side.text() != "interior" ||
        partition_take(point.coordinates.at(1)).number().sign != 0 ||
        partition_take(point.coordinates.at(2)).number().sign != 0)
        partition_fail(FailureCode::Unsupported);
    row.kind = flat_point_kind(observation);
    const auto s = read_case_pg_flat_observation_scalar(
        source, partition_take(point.coordinates.at(0)), metres, math);
    for (std::size_t i = 0; i < chain.members.size(); ++i) {
        math.visit(1);
        const auto& ref = member(chain, i);
        if (!case_beam_matches_target(point.target.record(), ref.beam))
            continue;
        const auto& length = ref.material_length_metres;
        if (s.sign() < 0 || math.compare(s, length) > 0)
            partition_fail(FailureCode::InvalidInput);
        const auto displacement =
            math.add(u[i], math.mul(math.div(s, length), math.sub(u[i + 1], u[i])));
        const auto& origin = ref.endpoints[0];
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& axis = origin.rotation[3 * k];
            auto value = math.mul(displacement, axis);
            if (row.kind == Kind::Position)
                value = math.add(value, math.add(origin.origin_metres[k],
                                                 math.mul(axis, math.mul(s, ref.arc_scale))));
            exact(row, k, std::move(value), math);
        }
        return;
    }
    partition_fail(FailureCode::InvalidInput);
}

inline void sample_support(const io::SiCase& source, const io::schema::Case& root,
                           const CaseBeamChainReference& chain, const R& reaction,
                           const io::schema::ObservationReaction& observation, Row& row,
                           ReferenceArithmetic& math) {
    const auto support = partition_take(root.model.record().supports.at(0)).record();
    const auto* fixed = std::get_if<io::schema::SupportConstraint>(&support);
    if (!fixed || fixed->id.unsigned_value() != observation.support.unsigned_value())
        partition_fail(FailureCode::InvalidInput);
    const auto& clamp = member(chain, 0).endpoints[0];
    row.kind = Kind::Reaction;
    BeamVector arm;
    for (std::size_t k = 0; k < 3; ++k) {
        exact(row, k, math.mul(clamp.rotation[3 * k], reaction), math);
        arm[k] = math.sub(
            clamp.origin_metres[k],
            read_case_pg_flat_observation_scalar(
                source, partition_take(observation.origin.at(partition_index(k))), metres, math));
    }
    for (std::size_t k = 0; k < 3; ++k) {
        const auto i = (k + 1) % 3;
        const auto j = (k + 2) % 3;
        exact(
            row, k + 3,
            math.sub(math.mul(arm[i], row.values[j].lower), math.mul(arm[j], row.values[i].lower)),
            math);
    }
}

// The Case basis columns are world vectors. Resolve the wrench only after
// shifting its moment to the Case origin; the two triples transform separately.
inline void express(const FlatObservationAxes& axes, Row& row, ReferenceArithmetic& math) {
    const std::size_t count = row.kind == Kind::Reaction ? 6 : 3;
    for (std::size_t offset = 0; offset < count; offset += 3) {
        structure::PgShellCartesianEnclosure vector;
        for (std::size_t i = 0; i < 3; ++i)
            vector[i] = std::move(row.values[offset + i]);
        express_flat_observation(axes, vector, math);
        for (std::size_t i = 0; i < 3; ++i)
            row.values[offset + i] = std::move(vector[i]);
    }
}

inline core::Result<core::PlannedBuffer<Row>> solve(const io::SiCase& source,
                                                    const io::detail::ReferencedCase& references,
                                                    const CasePgReferenceLimits& limits,
                                                    core::ResourcePlan& plan) noexcept {
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto chain =
        prepare_static_beam_chain(source, references, limits, workspace, plan, limits.cancellation);
    if (!chain)
        return std::unexpected(chain.error());
    auto result = partition_entry([&]() -> core::Result<core::PlannedBuffer<Row>> {
        ReferenceArithmetic math{limits.geometry, plan};
        const auto root = partition_take(partition_take(source.source_case()).get().root());
        const auto n = root.observations.size();
        const auto ends = chain->axial_loads.size();
        if (!chain->members.size() || ends != partition_add(chain->members.size(), 1))
            partition_fail(FailureCode::StaleGeneration);
        math.admit(partition_add(reference_live_rationals,
                                 partition_add(partition_mul(12, n), partition_mul(2, ends))));
        const auto axes = chain->observation_axes.values();
        if (!axes.empty() && axes.size() != n)
            partition_fail(FailureCode::StaleGeneration);
        for (const auto& frame : axes) {
            math.visit(1);
            if (frame.size())
                math.reserve_nested_rationals(math.leaf_limits, 9);
        }
        auto u = partition_take(plan.allocate<R>(partition_index(ends), operation));
        const auto reaction = equilibrate(*chain, u.values(), math);
        auto rows = partition_take(plan.allocate<Row>(partition_index(n), operation));
        for (std::size_t i = 0; i < rows.size(); ++i) {
            math.visit(1);
            auto& row = rows.values()[i];
            const auto definition =
                partition_take(root.observations.at(partition_index(i))).record();
            const auto qualify = [&](const auto& observation) {
                const auto basis = observation.basis.record();
                const bool prepared = !axes.empty() && axes[i].size() == 1;
                if (std::holds_alternative<io::schema::BasisExplicit>(basis) != prepared)
                    partition_fail(FailureCode::StaleGeneration);
                require_case_pg_flat_observation_condition(source, basis,
                                                           observation.comparison.record(), math);
                row.id = core::ObservationId{observation.id.unsigned_value()};
            };
            if (const auto* point = std::get_if<io::schema::ObservationPoint>(&definition)) {
                qualify(*point);
                sample_point(source, *chain, u.values(), *point, row, math);
            } else if (const auto* support =
                           std::get_if<io::schema::ObservationReaction>(&definition)) {
                qualify(*support);
                sample_support(source, root, *chain, reaction, *support, row, math);
            } else
                partition_fail(FailureCode::Unsupported);
            if (!axes.empty() && axes[i].size())
                express(axes[i].values().front(), row, math);
        }
        math.cancel();
        return rows;
    });
    if (!result)
        result.error().operation = operation;
    return result;
}
} // namespace uvlas::coupling::detail::static_axial
