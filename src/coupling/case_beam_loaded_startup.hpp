#pragma once

#include "case_beam_step_state.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamStartupIdentity {
    core::TrialId trial;
    core::NumericalGeneration numerical;
    core::AcceptedStateId accepted;
};

/// One real retained cold start and its same-trial, recovered physical acceleration.
class CaseBeamLoadedInitial {
public:
    CaseBeamLoadedInitial(CaseBeamLoadedInitial&&) noexcept = default;
    CaseBeamLoadedInitial& operator=(CaseBeamLoadedInitial&&) noexcept = default;
    CaseBeamLoadedInitial(const CaseBeamLoadedInitial&) = delete;
    CaseBeamLoadedInitial& operator=(const CaseBeamLoadedInitial&) = delete;

    [[nodiscard]] const CaseBeamStepState& state() const& noexcept {
        return state_;
    }
    [[nodiscard]] const CaseBeamStepState& state() const&& = delete;
    [[nodiscard]] const CaseBeamInitialAccelerationBalance& physical() const& noexcept {
        return physical_;
    }
    [[nodiscard]] const CaseBeamInitialAccelerationBalance& physical() const&& = delete;

    /// Fixed Cartesian supports require explicit initial position/rate accuracy and
    /// matching original balance scales. This commits only the initial right limit.
    [[nodiscard]] static core::Result<CaseBeamLoadedInitial>
    initialize(const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
               const case_clock_detail::Grid&, CaseBeamMassGenerations, const core::Model&,
               CaseBeamStartupIdentity, const CaseFlowClockLimits&,
               const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
               const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&,
               CaseBeamInertiaWorkspace&, core::ResourcePlan&,
               const CaseBeamInitialStateAccuracy* = nullptr) noexcept;

    [[nodiscard]] std::uint64_t prior_iterations() const noexcept {
        return iterations_;
    }
    [[nodiscard]] std::uint64_t prior_steps() const noexcept {
        return steps_;
    }

private:
    friend struct CaseBeamIntervalRestart;
    [[nodiscard]] static core::Result<CaseBeamLoadedInitial>
    prepare(const io::SiCase&, const CaseBeamReference&, const CaseBeamConstitutiveReference&,
            const case_clock_detail::Grid&, CaseBeamMassGenerations, const core::Model&,
            CaseBeamStartupIdentity, const CaseFlowClockLimits&,
            const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
            const CaseBeamMassLimits&, const CaseBeamEndpointBalanceRequest&,
            CaseBeamInertiaWorkspace&, core::ResourcePlan&, const CaseBeamInitialStateAccuracy*,
            const CaseBeamStepState*, std::uint64_t prior_steps,
            std::uint64_t prior_iterations) noexcept;

    CaseBeamLoadedInitial(CaseBeamStepState&& state, CaseBeamInitialAccelerationBalance&& physical,
                          const CaseBeamInitialStateAccuracy* accuracy, std::uint64_t steps,
                          std::uint64_t iterations) noexcept
        : state_(std::move(state)),
          physical_(std::move(physical)),
          accuracy_(accuracy ? std::optional{*accuracy} : std::nullopt),
          steps_(steps),
          iterations_(iterations) {}

    CaseBeamStepState state_;
    CaseBeamInitialAccelerationBalance physical_;
    std::optional<CaseBeamInitialStateAccuracy> accuracy_;
    std::uint64_t steps_, iterations_;
};

struct CaseBeamFirstChartCoordinates {
    structure::detail::BeamVector translation_metres;
    structure::detail::BeamVector right_increment_radians;
};

struct CaseBeamFirstProjectionLimits {
    BeamMassInterval chart_rotation_radians;
    BeamMassInterval world_angular_velocity_radians_per_second;
};

struct CaseBeamFirstTaylorEnd {
    CaseBeamFirstChartCoordinates increment;
    structure::detail::BeamVector world_metres_per_second;
    structure::detail::BeamVector right_chart_radians_per_second;
};

/// Realize the Taylor seed on SO(3), preserving the explicit independent
/// translation and chart rates. This only prepares physical nodes.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>> realize_case_beam_first_taylor(
    const CaseBeamCurrentPlacement&, const CaseBeamProjectedWorldVelocity&,
    const structure::ExactRational& step_seconds, const std::array<CaseBeamFirstTaylorEnd, 2>&,
    core::Precision, const CaseBeamFirstProjectionLimits&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

/// Resolve a first-step candidate in the accepted start's fixed right chart.
/// Translational and angular rates use the kinematic elimination of D_h r-u.
/// Every stored rotation is an exact proper rotation; the change introduced by
/// realizing the requested angle is checked against the explicit Case budgets.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_case_beam_first_candidate(
    const CaseBeamLoadedInitial&, const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>&, core::Precision,
    const CaseBeamFirstProjectionLimits&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

/// The state already owns the qualified cold parent. Acceleration is used in
/// the momentum stage, never to eliminate the first velocity.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>> resolve_case_beam_first_candidate(
    const CaseBeamStepState&, const structure::ExactRational& step_seconds,
    const std::array<CaseBeamFirstChartCoordinates, 2>&, core::Precision,
    const CaseBeamFirstProjectionLimits&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, core::ResourcePlan&) noexcept;

/// Resolve a BDF2 candidate using the actual two-state ancestry. The current
/// chart is anchored on the immediately preceding physical orientation.
[[nodiscard]] core::Result<std::array<CaseBeamPhysicalNode, 2>>
resolve_case_beam_bdf2_candidate(const CaseBeamStepState& parent, const CaseBeamStepState& older,
                                 const structure::ExactRational& step_seconds,
                                 const std::array<CaseBeamFirstChartCoordinates, 2>&,
                                 core::Precision, const CaseBeamFirstProjectionLimits&,
                                 const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                                 core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
