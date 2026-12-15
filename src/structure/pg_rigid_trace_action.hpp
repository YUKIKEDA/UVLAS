#pragma once

#include "beam_reference_log.hpp"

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

/// Explicit endpoint and attachment frames. Their relative rigid transform
/// must be exactly the same in the reference and current configurations.
struct PgBeamTraceInput {
    PgSparseChartIdentity chart;
    std::span<const PgCartesianExactPosition> coordinates, direction, multipliers;
    BeamReferenceFrame reference_endpoint, endpoint;
    BeamReferenceFrame reference_attachment, attachment;
    const BeamVector& delta_endpoint_metres;
    const BeamVector& delta_endpoint_right_radians;
};

/// The force is in world axes. The moment and geometric block are conjugate
/// to rotation on the right of the current endpoint, at zero local increment.
[[nodiscard]] core::Result<PgRigidTraceAction> evaluate_pg_beam_trace(const PgRigidSupportRows&,
                                                                      const PgBeamTraceInput&,
                                                                      const PgReferenceLimits&,
                                                                      core::ResourcePlan&) noexcept;

/// Instantaneous physical motion in the same chart as the attachment.
struct PgBeamTraceMotion {
    PgSparseChartIdentity chart;
    std::span<const PgCartesianExactPosition> coordinates, velocity, acceleration, multipliers;
    BeamReferenceFrame reference_endpoint, endpoint;
    BeamReferenceFrame reference_attachment, attachment;
    const BeamVector& world_velocity;
    const BeamVector& world_acceleration;
    const BeamVector& body_omega;
    const BeamVector& body_alpha;
};

struct PgBeamTraceRates {
    /// The direction is the physical velocity, so differential is Cdot.
    PgRigidTraceAction action;
    core::PlannedBuffer<PgCartesianExactPosition> acceleration_gap;
    /// Power of the residual terms +J^T lambda, in watts. The physical
    /// forces applied by the connection have the opposite sign.
    ExactRational shell_power, endpoint_power;
};

[[nodiscard]] core::Result<PgBeamTraceRates> evaluate_pg_beam_motion(const PgRigidSupportRows&,
                                                                     const PgBeamTraceMotion&,
                                                                     const PgReferenceLimits&,
                                                                     core::ResourcePlan&) noexcept;
} // namespace uvlas::structure::detail
