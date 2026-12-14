#pragma once
#include "case_beam_first_newton.hpp"
#include "case_beam_weld.hpp"

namespace uvlas::coupling::detail {
struct CaseBeamWeldFrame {
    core::PlannedBuffer<std::optional<CaseBeamStepState>> states;
    core::PlannedBuffer<CaseBeamWorldAccelerationBounds> physical;
    core::PlannedBuffer<std::optional<CaseBeamFirstPoint>> observations;
    std::array<BeamMassInterval, 6> reaction{};
    std::array<double, 4> qualification{};
    std::uint64_t iterations{};
};

struct CaseBeamWeldInterval {
    core::PlannedBuffer<CaseBeamWeldFrame> frames;
    std::uint64_t iterations{};
};

/// Coincident end-to-start welds with common frame at each junction.
/// The six rows of the first start are clamped. The returned interval
/// owns the initial and all subsequent accepted states in Case order.
[[nodiscard]] core::Result<CaseBeamWeldInterval> run_case_beam_weld_interval(
    const io::SiCase&, std::span<const CaseBeamWeldMember>, CaseBeamMassGenerations,
    const case_clock_detail::Grid&, const CaseFlowClockLimits&,
    const structure::detail::BeamLogPrecision&, const structure::PgReferenceLimits&,
    const CaseBeamMassLimits&, const CaseBeamInitialStateAccuracy&,
    const CaseBeamEndpointBalanceRequest&, CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;
} // namespace uvlas::coupling::detail
