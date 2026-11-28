#pragma once

#include "case_pg_flat_convergence.hpp"
#include "case_pg_flat_trial.hpp"

#include <uvlas/structure/pg_rigid_support_rows.hpp>
#include <variant>

namespace uvlas::coupling::detail {

struct CasePgFlatEquilibriumLimits {
    CasePgFlatTrialLimits trial;
    structure::PgRigidSupportLimits reaction;
    structure::detail::PgFlatReductionLimits reduction;
    std::uint64_t maximum_original_stiffness_entries;
};

struct CasePgFlatEquilibriumLinear {
    numerics::linear::Context seed;
    core::RhsGeneration first_rhs;
    core::NumericalGeneration first_rhs_buffer, first_correction;
    core::ObservationId residual, backward_error;
    const numerics::linear::ConsumerEvaluator<double>& evaluator;
};

struct CasePgFlatEquilibriumObservation {
    core::ObservationId id{0};
    CasePgFlatObservationKind kind{};
    std::array<structure::PgMaterialEnclosure, 6> values;
};

struct CasePgFlatEquilibriumAccepted {
    core::TrialId trial;
    CasePgFlatIterate iterate;
    core::PlannedBuffer<CasePgFlatEquilibriumObservation> observations;
    CasePgFlatConvergenceReport convergence;
    structure::detail::PgFlatSparseTangent original_stiffness;
    structure::detail::PgFlatReducedSystem reduced;
};

enum class CasePgFlatEquilibriumStage : std::uint8_t {
    AssembleTangent,
    ReduceSystem,
    SolveCorrection,
    RecoverObservations,
    EvaluateConvergence,
    AdvanceCandidate,
    IterationLimit
};

struct CasePgFlatEquilibriumUnconverged {
    core::Failure failure;
    CasePgFlatEquilibriumStage stage;
    core::TrialId last_trial;
    CasePgFlatIterate last_accepted;
    std::optional<CasePgFlatConvergenceReport> convergence;
};

using CasePgFlatEquilibriumOutcome =
    std::variant<CasePgFlatEquilibriumAccepted, CasePgFlatEquilibriumUnconverged>;

/// Solve the prepared flat structural Case on one fixed chart from its reference seed.
/// Preparation errors have no iterate. Subsequent failures retain the last admitted
/// position and original force; only the accepted alternative qualifies as equilibrium.
[[nodiscard]] core::Result<CasePgFlatEquilibriumOutcome> solve_case_pg_flat_equilibrium(
    const io::SiCase&, const CasePgChart&, std::span<const CasePgFlatTrialPatch>,
    const structure::ExactRational& fixed_scaled_force_reference_lower,
    const CasePgFlatEquilibriumLinear&, const CasePgFlatEquilibriumLimits&, core::Workspace&,
    core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
