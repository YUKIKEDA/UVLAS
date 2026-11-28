#pragma once

#include <array>
#include <span>
#include <uvlas/structure/pg_reference_geometry.hpp>

namespace uvlas::structure::detail {

/// Exact coefficient and its three powers on a canonical triangle × layer interval.
struct PgFlatOrientationTerm {
    unsigned u;
    unsigned v;
    unsigned depth;
    ExactRational coefficient;
};

struct PgFlatOrientationCertificate {
    std::uint64_t subdivisions;
    PgReferenceCallInfo work;
};

/// Certifies det F > 0 throughout one closed triangle × layer. Terms are unique in
/// ascending (depth, u+v, u) order. Zero is expressed by an empty list. The
/// supplied coefficients use the physical Cartesian deformation gradient, composed
/// with the triangle/layer map. Surface degree 27 and thickness degree 6 are the
/// determinant bounds of the flat static contract.
/// A nonpositive vertex is GeometryInvalid; exhaustion of the subdivision budget
/// without a proof is PrecisionUnresolved. A multi-cell caller can pass the remaining
/// budget and account for the reported subdivisions before continuing. The input is read-only.
[[nodiscard]] core::Result<PgFlatOrientationCertificate>
certify_pg_flat_orientation(std::span<const PgFlatOrientationTerm> terms,
                            std::uint64_t maximum_subdivisions, const PgReferenceLimits& limits,
                            core::ResourcePlan& memory) noexcept;

/// Row-major Cartesian deformation gradient on the same canonical cell.
/// Each of the nine entries follows the term order above and has surface
/// degree at most 9 and layer degree at most 2.
using PgFlatGradient = std::array<std::span<const PgFlatOrientationTerm>, 9>;

[[nodiscard]] core::Result<PgFlatOrientationCertificate> certify_pg_flat_gradient_orientation(
    const PgFlatGradient& gradient, std::uint64_t maximum_subdivisions,
    const PgReferenceLimits& limits, core::ResourcePlan& memory) noexcept;

} // namespace uvlas::structure::detail
