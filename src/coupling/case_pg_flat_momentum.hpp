#pragma once

#include "case_pg_flat_trial.hpp"

namespace uvlas::coupling::detail {

/// Independent coordinates in a single affine chart with stationary support.
struct PgFlatMotionSample {
    const structure::ExactRational& seconds;
    structure::PgSparseChartInput position_metres;
    structure::PgSparseChartInput velocity_metres_per_second;
};

struct PgFlatBdf2Step {
    PgFlatMotionSample current, previous, older;
    structure::PgSparseChartInput delta_position, delta_velocity;
};

struct PgFlatMomentumLimits {
    structure::PgReferenceLimits assembly;
    structure::PgReferenceLimits chart_call; // At most four lifts and one transpose.
    CasePgFlatTrialLimits trial;
    structure::PgReferenceLimits action_call; // Two mass actions and one elastic action.
};

struct PgFlatMomentum {
    structure::PgSparseChartIdentity chart;
    core::PlannedBuffer<structure::PgCartesianExactPosition> kinematic, delta_kinematic;
    core::PlannedBuffer<structure::PgShellCartesianEnclosure> original_newtons;
    structure::PgSparseChartDual delta_newtons;
    core::PlannedBuffer<structure::PgCartesianExactPosition> original_delta;
    io::SchemaIdentity source;
    std::optional<structure::PgPreparedPatchIdentity> single_shell;
    structure::ExactRational seconds;
};

/// Evaluate the fixed-step structural block and its action at the same endpoint.
/// Retain the full momentum residual (including reactions) for interval reduction.
/// Only the flat elastic material and dead traction of the prepared Case apply.
/// Fixed J allows D_h v = J D_h u. This does not apply to moving supports.
[[nodiscard]] core::Result<PgFlatMomentum>
evaluate_pg_flat_momentum(const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
                          const PgFlatBdf2Step&, const PgFlatMomentumLimits&, core::Workspace&,
                          core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
