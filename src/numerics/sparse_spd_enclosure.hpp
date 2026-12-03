#pragma once

#include <span>
#include <uvlas/numerics/sparse_solve.hpp>

namespace uvlas::numerics::linear::detail {

/// Qualify every symmetric member of the componentwise enclosure about center.
/// Radii are finite, nonnegative, and aligned with the complete center CSC.
/// Omitted coordinates have both zero center and zero radius. The caller owns
/// the enclosure of the physical operator, including its symmetry.
/// Success returns an outward spectral-norm bound for the radius matrix.
/// PrecisionUnresolved conveys insufficient proof for the enclosure.
/// The unshifted center and radii remain unchanged and are used for the solve.
[[nodiscard]] core::Result<double> inspect_sparse_spd_enclosure(const SparseOperator& center,
                                                                std::span<const double> radii,
                                                                const Limits&,
                                                                core::ResourcePlan&) noexcept;

} // namespace uvlas::numerics::linear::detail
