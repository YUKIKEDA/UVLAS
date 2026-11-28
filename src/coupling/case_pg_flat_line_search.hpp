#pragma once

#include "structure/pg_flat_line_search.hpp"

#include <uvlas/io/si_case.hpp>

namespace uvlas::coupling::detail {

/// Applies the dimensionless FD-10 Newton line-search limits retained by a
/// structural-static Case. The coefficient and slope inputs refer to one
/// candidate Newton direction from the caller's accepted parent.
[[nodiscard]] core::Result<structure::detail::PgFlatLineSearch>
prepare_case_pg_flat_line_search(const io::SiCase&,
                                 const std::array<structure::PgMaterialEnclosure, 5>& potential,
                                 const structure::PgMaterialEnclosure& force_direction_dual,
                                 const structure::PgReferenceLimits&, core::ResourcePlan&) noexcept;

} // namespace uvlas::coupling::detail
