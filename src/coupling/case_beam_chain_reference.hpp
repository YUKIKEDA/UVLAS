#pragma once

#include "case_beam_reference.hpp"

namespace uvlas::coupling::detail {
/// Case-order axial members and world loads resolved along their common first axis.
/// Span-adjacent ends share all six coordinates and the first start is fixed.
struct CaseBeamChainReference {
    core::PlannedBuffer<std::optional<CaseBeamReference>> members;
    core::PlannedBuffer<structure::ExactRational> axial_loads;
    // Empty for an all-world Case; otherwise index by declaration, not output slot.
    core::PlannedBuffer<core::PlannedBuffer<structure::detail::BeamMatrix3>> observation_axes;
};

[[nodiscard]] core::Result<CaseBeamChainReference>
prepare_case_beam_chain_reference(const io::SiCase&, const CaseNastranReferenceInputs*,
                                  const structure::PgReferenceLimits&,
                                  core::ResourcePlan&) noexcept;
} // namespace uvlas::coupling::detail
