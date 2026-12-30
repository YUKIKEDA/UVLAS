#pragma once
#include "structure/pg_material.hpp"

namespace uvlas::structure::shell {
// Local reference frame, SI. At span y the chord is root - taper*y,
// a = x - origin.x - sweep*y, z = origin.z + rise*y + camber*a*(chord-a).
// Each skin has uniform density and constant thickness along its normal.
struct WingSkin {
    Scalar x, z, span, root, taper, sweep, rise, camber, thickness, density;
};
// One static PG geometry in an axis-aligned frame, on
// (0,0),(1,0),(tip_width,1),(0,1), with uniform thickness and density.
struct WingTile {
    PgFrame frame;
    PgGraph graph;
    Rational tip_width, thickness, density;
};
struct WingGrid {
    std::span<const WingTile> tiles; // span-major, from root and leading edge
    unsigned rows, columns;
    Scalar coordinate_tolerance; // m, for decimal origins and reference lengths
};
struct WingRib {
    Scalar y, start_fraction, end_fraction;
};
// Rectangular beam at a fixed horizontal chord fraction, measured
// vertically down from the actual underside. Uses the box density.
struct WingSpar {
    Scalar fraction, width, height, offset;
};
// Continuous rear web at a fixed chord fraction, ribs normal to y.
// Thickness is normal to each vertical plane, depth vertically down.
struct WingBox {
    Scalar web_fraction, thickness, depth, density;
    std::span<const WingRib> ribs;
    std::optional<WingSpar> spar{};
};
struct MassMoments {
    Scalar mass{};
    Vec first{};
    Tensor second{}; // integral of x_i x_j dm, about the frame origin
};
struct WingMass {
    MassMoments skin, web, spar;
    std::vector<MassMoments> ribs;
    MassMoments total;
    Scalar root_split{}; // r at the junction of original and trimmed web root faces
    Scalar root_cut_volume{}, tip_cut_volume{}; // excluded from web
};
// Fixed-order reference geometry integration for tapered quadratic skins.
// Supports weak normal offsets, swept webs and disjoint interior ribs.
// Returns Unsupported outside the projection and separation bounds.
// Not a certificate of quadrature accuracy or a constrained mass matrix.
[[nodiscard]] numeric::Result<WingMass> pg_wing_mass(const WingSkin&, std::optional<WingBox>,
                                                     const std::stop_token& stop = {}) noexcept;
// Replace the analytic skin integral by the sum over actual PG patches.
// Check each slot against the common reference used by the web and ribs.
// This tests consistency, not exact matching for a bonded interface.
[[nodiscard]] numeric::Result<WingMass>
pg_tiled_wing_mass(const WingSkin&, WingGrid, std::optional<WingBox>,
                   const std::stop_token& stop = {}) noexcept;
// Sum components expressed about a common origin in the same frame.
[[nodiscard]] numeric::Result<MassMoments> pg_mass_sum(std::span<const MassMoments>) noexcept;
struct WingInertia {
    Vec centre;
    Tensor about_centre;
};
// Finite-volume bodies only. A singular central second moment is rejected.
[[nodiscard]] numeric::Result<WingInertia> pg_wing_inertia(const MassMoments&) noexcept;
} // namespace uvlas::structure::shell
