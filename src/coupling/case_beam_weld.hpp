#pragma once

#include "case_beam_step_state.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamWeldMember {
    CaseBeamReference reference;
    CaseBeamConstitutiveReference law;
    CaseBeamStepTrial trial;
};

struct CaseBeamWeldEdge {
    std::uint64_t joint{};
    std::size_t first{}, second{};
    bool independent{};
};

struct CaseBeamWeldNode {
    std::uint64_t beam{};
    std::size_t representative{};
    std::optional<core::EvaluationTarget> target;
    CaseBeamMassRow original{};
    // Populated only at representatives. Both vectors use world axes.
    std::array<BeamMassInterval, 3> force_newtons{}, moment_newton_metres{};
};

struct CaseBeamWeldAssembly {
    core::PlannedBuffer<CaseBeamWeldNode> nodes;
    core::PlannedBuffer<CaseBeamWeldEdge> edges;
    structure::PgReferenceCallInfo graph_work;
    std::uint64_t scalar_work{};
};

/// Assemble original zero-acceleration balances for stationary prescribed
/// trials in Case order. Node 2*i is start, 2*i+1 is end. The exact limits
/// apply to the graph and separately to each local evaluation. The scalar
/// work ceiling and resource plan cover the whole assembly.
[[nodiscard]] core::Result<CaseBeamWeldAssembly>
evaluate_case_beam_welds(const io::SiCase&, std::span<const CaseBeamWeldMember>,
                         CaseBeamMassGenerations, const case_clock_detail::Grid&,
                         const CaseFlowClockLimits&, const structure::detail::BeamLogPrecision&,
                         const structure::PgReferenceLimits&, const CaseBeamMassLimits&,
                         CaseBeamInertiaWorkspace&, core::ResourcePlan&) noexcept;
} // namespace uvlas::coupling::detail
