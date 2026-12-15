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

/// Exact BDF2 back-substitution in free coordinates. The accepted histories,
/// current trial and position increment are borrowed for the lifetime of the
/// correction and its views. Only the velocity increment is newly owned.
class PgFlatBdf2Correction {
public:
    [[nodiscard]] static core::Result<PgFlatBdf2Correction>
    solve(const CasePgChart&, const PgFlatMotionSample& current, const PgFlatMotionSample& previous,
          const PgFlatMotionSample& older, structure::PgSparseChartInput delta_position,
          const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;
    [[nodiscard]] PgFlatBdf2Step step() const& noexcept {
        return {current_, previous_, older_, position_, {position_.identity, velocity_.values()}};
    }
    [[nodiscard]] PgFlatBdf2Step step() const&& = delete;

private:
    using Values = core::PlannedBuffer<structure::PgCartesianExactPosition>;
    PgFlatBdf2Correction(const PgFlatMotionSample& current, const PgFlatMotionSample& previous,
                         const PgFlatMotionSample& older, structure::PgSparseChartInput position,
                         Values&& velocity) noexcept
        : current_(current),
          previous_(previous),
          older_(older),
          position_(position),
          velocity_(std::move(velocity)) {}
    PgFlatMotionSample current_, previous_, older_;
    structure::PgSparseChartInput position_;
    Values velocity_;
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

struct PgFlatEffectiveLimits {
    structure::PgReferenceLimits assembly, elastic_call;
    std::uint64_t maximum_entries{};
};

/// Fixed chart, constant time step. Assemble K + (3 / (2 h))^2 M before
/// constraint reduction. Does not include the aerodynamic load derivative.
[[nodiscard]] core::Result<structure::detail::PgFlatSparseTangent>
assemble_pg_flat_bdf2_tangent(const CasePgFlatTrial&, const structure::ExactRational& step_seconds,
                              const PgFlatEffectiveLimits&, core::ResourcePlan&) noexcept;

struct PgFlatStructuralLimits {
    PgFlatMomentumLimits motion;
    PgFlatEffectiveLimits effective;
    structure::detail::PgFlatReductionLimits reduction;
};

/// Original fixed-support structural block after exact velocity elimination.
/// Includes the inhomogeneous kinematic correction on the right-hand side.
/// The caller must add any aerodynamic residuals and coupling derivatives.
[[nodiscard]] core::Result<structure::detail::PgFlatReducedSystem> prepare_pg_flat_structural_step(
    const CasePgChart&, std::span<const CasePgFlatTrialPatch>, const PgFlatMotionSample& current,
    const PgFlatMotionSample& previous, const PgFlatMotionSample& older,
    core::NumericalGeneration rhs_generation, const PgFlatStructuralLimits&, core::Workspace&,
    core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
