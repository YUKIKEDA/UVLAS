#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_rank.hpp"

namespace uvlas::structure {
using PgTriple = std::array<Rational, 3>;
struct PgFrame {
    std::array<PgTriple, 3> rotation; // row-major, right-handed
    PgTriple origin;                  // m
    Rational length;                  // m
};
struct PgVolumeTriangle {
    unsigned cell_s, cell_t;
    std::array<PgPoint, 3> vertices; // positive orientation, one half-cell
    PgTriple thickness;              // full thickness in metres at those vertices
    Rational lower, upper;           // layer interval in [-1,1]
    std::uint64_t layer, piece;
};
struct PgVolumeLocation {
    Rational u, v, depth; // barycentric (1-u-v,u,v), layer fraction
};
struct PgBasisIndex {
    unsigned value;
};
struct PgReferenceLimits {
    std::uint64_t visits, integer_bits;
};
struct PgRadical {
    Rational a, b; // a+b*sqrt(g), with the common positive root
};
using PgVector = std::array<PgRadical, 3>;
struct PgGeometry {
    PgVolumeTriangle triangle;
    PgFrame frame;
    PgPoint chart;
    Rational zeta, thickness, thickness_s, thickness_t, g;
    PgVector position, normal;
    std::array<PgVector, 3> jacobian; // rows xyz, columns s,t,zeta
    PgRadical determinant;            // physical volume Jacobian, m^3
    Rational lower_bound;             // whole triangle, before triangle/layer mapping
    std::uint64_t visits;
};
struct PgReferencePoint : PgGeometry {
    PgBasisIndex column;
    PgRadical value;               // selected unconditioned N
    PgVector derivative, gradient; // s,t,zeta and global xyz [1/m]
};
// Evaluate one supplied volume triangle against the selected rank's own
// graph and ordered domain. This does not certify a whole partition.
// Limits bound visits and stored rational widths, not allocator overhead.
[[nodiscard]] numeric::Result<PgReferencePoint>
pg_reference(const PgRank&, PgBasisIndex, const PgFrame&, const PgVolumeTriangle&,
             const PgVolumeLocation&, PgReferenceLimits, const std::stop_token& stop = {}) noexcept;
// One unconditioned row for integration. The caller supplies storage
// for exactly the selected columns and may use it only on success.
namespace detail {
[[nodiscard]] numeric::Result<PgGeometry>
pg_value_row(const PgRank&, const PgFrame&, const PgVolumeTriangle&, const PgVolumeLocation&,
             std::span<PgRadical>, PgReferenceLimits, const std::stop_token&) noexcept;
}
class PgTransform;
struct PgSample {
    PgVolumeTriangle triangle;
    PgVolumeLocation location;
};
struct PgShape {
    PgRadical value;
    PgVector gradient;
};
struct PgSamples {
    std::size_t columns;
    numeric::Array<PgGeometry> geometry;
    numeric::Array<PgShape> shapes; // point-major, transformed columns
    std::uint64_t visits;
};
// Grids supplied to the transform must describe this same physical reference.
// Bounds cover result storage, not allocator overhead or the parent basis.
[[nodiscard]] numeric::Result<PgSamples> pg_samples(const PgTransform&, const PgFrame&,
                                                    std::span<const PgSample>, PgReferenceLimits,
                                                    std::uint64_t output_bytes,
                                                    const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure
