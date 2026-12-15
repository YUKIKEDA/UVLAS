#pragma once

#include "case_pg_flat_equilibrium.hpp"

namespace uvlas::coupling::detail {

/// Encode the accepted static sample in FD-11 output order, qualified against FD-09 component
/// budgets. An empty selection yields an empty buffer and no CSV file.
[[nodiscard]] core::Result<core::PlannedBuffer<char>>
encode_flat_observations(const io::SiCase&, const CasePgFlatEquilibriumAccepted&,
                         std::uint64_t checkpoint_number, const structure::PgReferenceLimits&,
                         core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
