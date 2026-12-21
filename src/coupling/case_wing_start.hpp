#pragma once
#include "case_wing_geometry.hpp"
#include "discrete_nonpenetration.hpp"

namespace uvlas::coupling::detail {
/// Right-hand initial state. The tangent is normalized by one second, so its
/// solution is Gamma-dot in m²/s² and its original residual is in m/s².
struct CaseWingStart {
    CaseWingGeometry wing;
    DiscreteCirculationLinearization rate;
    DiscreteCirculationLoads loads;
};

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
