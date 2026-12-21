#pragma once

#include "case_pg_flat_equilibrium.hpp"
#include "io/reference_resolution.hpp"

namespace uvlas::coupling::detail {

struct CaseBeamChainReference;

/// Encode the accepted static sample in FD-11 output order, qualified against FD-09 component
/// budgets. An empty selection yields an empty buffer and no CSV file.
[[nodiscard]] core::Result<core::PlannedBuffer<char>>
encode_flat_observations(const io::SiCase&, const CasePgFlatEquilibriumAccepted&,
                         std::uint64_t checkpoint_number, const structure::PgReferenceLimits&,
                         core::ResourcePlan&) noexcept;

[[nodiscard]] core::Result<core::PlannedBuffer<char>>
run_beam_observations(const io::SiCase& source, const CaseBeamChainReference& chain,
                      const CasePgReferenceLimits& limits, core::ResourcePlan& plan) noexcept;
} // namespace uvlas::coupling::detail
