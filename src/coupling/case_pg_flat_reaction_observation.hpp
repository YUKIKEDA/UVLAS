#pragma once

#include "case_pg_flat_reaction.hpp"
#include "structure/pg_flat_reduction.hpp"

namespace uvlas::coupling::detail {

struct CasePgFlatReactionObservationSample {
    core::ObservationId id;
    io::SchemaIdentity source;
    structure::PgSparseChartIdentity chart;
    structure::PgConstraintId support;
    /// Declared-basis Fx,Fy,Fz in N, then Mx,My,Mz in N·m about the configured origin.
    std::array<structure::PgMaterialEnclosure, 6> values;
    structure::PgReferenceCallInfo work;
};

/// Fixed instantaneous FD-09 support reaction at time zero, right side.
class CasePgFlatReactionObservation {
public:
    CasePgFlatReactionObservation(CasePgFlatReactionObservation&&) noexcept = default;
    CasePgFlatReactionObservation& operator=(CasePgFlatReactionObservation&&) noexcept = default;

    [[nodiscard]] static core::Result<CasePgFlatReactionObservation>
    prepare(const io::SiCase&, const CasePgChart&, core::ObservationId,
            const structure::PgRigidSupportLimits&, core::Workspace&, core::ResourcePlan&) noexcept;

    [[nodiscard]] const structure::PgCartesianExactPosition& origin_metres() const& noexcept {
        return origin_;
    }
    [[nodiscard]] const structure::PgCartesianExactPosition& origin_metres() const&& = delete;

    /// The caller supplies the accepted placement and its own original physical residual.
    [[nodiscard]] core::Result<CasePgFlatReactionObservationSample>
    recover(const CasePgChart&, structure::PgSparseChartInput accepted,
            structure::detail::PgFlatOriginalResidual, const structure::PgReferenceLimits&,
            core::Workspace&, core::ResourcePlan&) const noexcept;

private:
    CasePgFlatReactionObservation(
        core::ObservationId id, io::SchemaIdentity source, structure::PgSparseChartIdentity chart,
        structure::PgConstraintId support, structure::PgCartesianExactPosition&& origin,
        CasePgFlatReaction&& reaction,
        core::PlannedBuffer<std::array<structure::ExactRational, 9>>&& axes) noexcept
        : id_(id),
          source_(source),
          chart_(chart),
          support_(support),
          origin_(std::move(origin)),
          reaction_(std::move(reaction)),
          axes_(std::move(axes)) {}

    core::ObservationId id_;
    io::SchemaIdentity source_;
    structure::PgSparseChartIdentity chart_;
    structure::PgConstraintId support_;
    structure::PgCartesianExactPosition origin_;
    CasePgFlatReaction reaction_;
    core::PlannedBuffer<std::array<structure::ExactRational, 9>> axes_;
};

} // namespace uvlas::coupling::detail
