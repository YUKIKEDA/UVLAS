#pragma once

#include "pg_flat_placement.hpp"

namespace uvlas::structure::detail {

struct PgFlatOrientationCertificate {
    std::uint64_t subdivisions;
    PgReferenceCallInfo work;
};

/// Certifies det F > 0 throughout one closed triangle × layer. The coefficients
/// of the row-major Cartesian gradient are unique in (depth, u+v, u) order,
/// with surface degree at most 9 and layer degree at most 2. No projection of the
/// exact determinant or of its Bernstein coefficients is made.
/// A nonpositive vertex is GeometryInvalid; exhaustion of the subdivision budget
/// without a proof is PrecisionUnresolved. A multi-cell caller can pass the remaining
/// budget and account for the reported subdivisions before continuing. The input is read-only.
[[nodiscard]] core::Result<PgFlatOrientationCertificate>
certify_pg_flat_orientation(std::span<const PgFlatGradientTerm> gradient,
                            std::uint64_t maximum_subdivisions, const PgReferenceLimits& limits,
                            core::ResourcePlan& memory) noexcept;

} // namespace uvlas::structure::detail
