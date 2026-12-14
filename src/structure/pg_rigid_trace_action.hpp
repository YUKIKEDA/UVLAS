#pragma once

#include <uvlas/structure/pg_rigid_support_rows.hpp>

namespace uvlas::structure::detail {

/// A full-position trace on a single moving frame. All three arrays are
/// ordered by the same original chart, before elimination or row scaling.
struct PgRigidTraceInput {
    PgSparseChartIdentity chart;
    std::span<const PgCartesianExactPosition> coordinates, direction, multipliers;
    const PgCartesianExactPosition& reference_origin;
    const PgCartesianExactPosition& origin;
    /// Row major, reference world axes to current world axes. The local
    /// rotation perturbation acts on the right at the supplied rotation.
    const std::array<ExactRational, 9>& rotation;
    const PgCartesianExactPosition& delta_origin;
    const PgCartesianExactPosition& delta_angle;
};

struct PgRigidTraceAction {
    core::PlannedBuffer<PgCartesianExactPosition> gap, differential;
    /// J^T lambda in shell coefficients and in the frame's mixed coordinates.
    core::PlannedBuffer<PgCartesianExactPosition> shell_force;
    PgCartesianExactPosition world_force, local_moment;
    /// Row-major rotational Hessian of lambda^T gap. All other blocks vanish.
    std::array<ExactRational, 9> geometric;
    PgReferenceCallInfo work;
};

[[nodiscard]] core::Result<PgRigidTraceAction>
evaluate_pg_rigid_trace(const PgRigidSupportRows&, const PgRigidTraceInput&,
                        const PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::structure::detail
