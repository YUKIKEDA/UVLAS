#pragma once
#include "case_wing_geometry.hpp"
#include "discrete_nonpenetration.hpp"
#include "wake_strength_transition.hpp"

namespace uvlas::coupling::detail {
/// Right-hand initial state. The tangent is normalized by one second, so its
/// solution is Gamma-dot in m²/s² and its original residual is in m/s².
class CaseWingStart {
public:
    [[nodiscard]] const CaseWingGeometry& wing() const& noexcept {
        return wing_;
    }
    [[nodiscard]] const CaseWingGeometry& wing() const&& = delete;
    [[nodiscard]] const DiscreteCirculationLinearization& rate() const& noexcept {
        return rate_;
    }
    [[nodiscard]] const DiscreteCirculationLinearization& rate() const&& = delete;
    [[nodiscard]] const DiscreteCirculationLoads& loads() const& noexcept {
        return loads_;
    }
    [[nodiscard]] const DiscreteCirculationLoads& loads() const&& = delete;

private:
    friend struct NonpenetrationBuilder;
    CaseWingStart(CaseWingGeometry&& wing, DiscreteCirculationLinearization&& rate,
                  DiscreteCirculationLoads&& loads) noexcept
        : wing_(std::move(wing)), rate_(std::move(rate)), loads_(std::move(loads)) {}
    CaseWingGeometry wing_;
    DiscreteCirculationLinearization rate_;
    DiscreteCirculationLoads loads_;
};

/// An indivisible trial. The retained load supplies both real circulation
/// levels for the next BDF2 difference, independent of the window length.
class CaseWingStep {
public:
    [[nodiscard]] const CaseWingGeometry& wing() const& noexcept {
        return wing_;
    }
    [[nodiscard]] const CaseWingGeometry& wing() const&& = delete;
    [[nodiscard]] const WakeStrengthTransition& wake() const& noexcept {
        return wake_;
    }
    [[nodiscard]] const WakeStrengthTransition& wake() const&& = delete;
    [[nodiscard]] const DiscreteCirculationLoads& loads() const& noexcept {
        return loads_;
    }
    [[nodiscard]] const DiscreteCirculationLoads& loads() const&& = delete;

private:
    friend struct NonpenetrationBuilder;
    CaseWingStep(CaseWingGeometry&& wing, WakeStrengthTransition&& wake,
                 DiscreteCirculationLoads&& loads, core::NumericalGeneration previous) noexcept
        : wing_(std::move(wing)),
          wake_(std::move(wake)),
          loads_(std::move(loads)),
          previous_(previous) {}
    CaseWingGeometry wing_;
    WakeStrengthTransition wake_;
    DiscreteCirculationLoads loads_;
    core::NumericalGeneration previous_;
};
using CaseWingParent = std::variant<std::reference_wrapper<const CaseWingStart>,
                                    std::reference_wrapper<const CaseWingStep>>;

/// Advance by one prescribed release from the owner's complete previous solve.
[[nodiscard]] core::Result<CaseWingStep>
advance_case_wing(const io::SiCase&, const aero::detail::GeometryContext&, core::AcceptedStateId,
                  CaseFlowClockQuery, CaseWingParent, const CaseWingProjection&,
                  const CaseWingLimits&, const DiscreteNonpenetrationLimits&,
                  const DiscreteCirculationRequest&, const NonpenetrationVector&,
                  aero::detail::GeometryWorkspace&, aero::detail::GlobalWorkspace&,
                  aero::detail::pchip::CurveWorkspace&, aero::detail::UniformFlowWorkspace&,
                  aero::detail::SharedP1Workspace&, aero::detail::LocalPacketWorkspace&,
                  aero::detail::P1Workspace&, core::ResourcePlan&) noexcept;

/// Prescribed convection, constant ambient, fixed or uniformly translating
/// panels. Build the geometry, circulation, rate and loads from one Case.
/// The clock starts on the right of the first interval. No rate is imported.
[[nodiscard]] core::Result<CaseWingStart> solve_case_wing_start(
    const io::SiCase&, const aero::detail::GeometryContext&, core::AcceptedStateId,
    aero::detail::pchip::PchipInputStamp, const CaseWingProjection&, const CaseWingLimits&,
    const DiscreteNonpenetrationLimits&, const DiscreteCirculationRequest& primal,
    const DiscreteCirculationRequest& tangent, const NonpenetrationVector& moment_origin,
    aero::detail::GeometryWorkspace&, aero::detail::GlobalWorkspace&,
    aero::detail::pchip::CurveWorkspace&, aero::detail::UniformFlowWorkspace&,
    aero::detail::SharedP1Workspace&, aero::detail::LocalPacketWorkspace&,
    aero::detail::P1Workspace&, core::ResourcePlan&) noexcept;
} // namespace uvlas::coupling::detail
