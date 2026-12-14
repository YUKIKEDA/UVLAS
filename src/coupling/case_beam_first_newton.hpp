#pragma once

#include "case_beam_loaded_startup.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamFirstPoint {
    core::ObservationId observation;
    std::array<io::SiEnclosure, 3> world_position;
};

struct CaseBeamFirstNewtonResult {
    CaseBeamStepTrial candidate;
    CaseBeamInertiaNewton stage;
    CaseBeamBdf2Kinematics kinematic;
    CaseBeamStructuralAction momentum;
    std::uint64_t iterations;
    double correction_upper;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
};

/// Solve the fixed-chart first endpoint of a loaded beam with optional fixed
/// Cartesian translation rows. The true initial
/// state stays unchanged. The result retains its physical trial and original
/// residuals for the Case's endpoint recovery and observation qualification.
[[nodiscard]] core::Result<CaseBeamFirstNewtonResult> solve_case_beam_first_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    core::TrialId, core::NumericalGeneration, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest& correction,
    CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

struct CaseBeamLoadedFirst {
    CaseBeamStepState state;
    CaseBeamFirstEndpointBalance endpoint;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
    std::array<double, 4> qualification_upper;
    std::uint64_t iterations;
};

/// Evaluate and commit a converged first endpoint of a structural beam.
/// The Case's world endpoint position observations are evaluated on the retained
/// candidate. Their iteration changes are checked under the declared Newton budgets.
[[nodiscard]] core::Result<CaseBeamLoadedFirst> advance_case_beam_first_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    core::TrialId, core::NumericalGeneration, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

struct CaseBeamLoadedSecond {
    CaseBeamStepState state;
    CaseBeamEndpointBalance endpoint;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
    std::array<double, 4> qualification_upper;
    std::uint64_t iterations;
};

/// Advance the second endpoint of the same interval from both actual accepted
/// physical states. The original BDF2 kinematics and momentum are evaluated
/// before separate physical endpoint recovery and same-target qualification.
[[nodiscard]] core::Result<CaseBeamLoadedSecond> advance_case_beam_second_newton(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const CaseBeamLoadedInitial&,
    const CaseBeamLoadedFirst&, core::TrialId, core::NumericalGeneration,
    const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
    const CaseBeamEndpointBalanceRequest& correction,
    const CaseBeamEndpointBalanceRequest& physical_endpoint, CaseBeamInertiaWorkspace&,
    core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
