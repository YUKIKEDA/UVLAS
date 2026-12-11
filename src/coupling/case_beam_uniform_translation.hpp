#pragma once

#include "case_beam_step_state.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamUniformObservation {
    core::ObservationId id;
    std::array<io::SiEnclosure, 3> world_position;
};

struct CaseBeamUniformTranslation {
    CaseBeamStepState initial, first, second;
    CaseBeamEndpointBalance endpoint;
    core::PlannedBuffer<std::optional<CaseBeamUniformObservation>> observations;
};

/// Qualify two startup nodes of the exact free-motion branch. The Case must
/// declare a stress-free cold start, constant common translational velocity,
/// zero angular velocity, no supports or loads, and world endpoint observations
/// at the final node. Both committed histories are produced by this entry point.
[[nodiscard]] core::Result<CaseBeamUniformTranslation> run_case_beam_uniform_translation(
    const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
    const case_clock_detail::Grid&, CaseBeamMassGenerations, const core::Model&,
    const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
    const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
    const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
