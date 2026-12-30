#pragma once
#include "structure/pg_material.hpp"

namespace uvlas::structure::shell {
// Local reference frame, SI. At span y the chord is root - taper*y,
// a = x - origin.x - sweep*y, z = origin.z + rise*y + camber*a*(chord-a).
// Each skin has uniform density and constant thickness along its normal.
struct WingSkin {
    Scalar x, z, span, root, taper, sweep, rise, camber, thickness, density;
};
struct WingRib {
    Scalar y, start_fraction, end_fraction;
};
// Continuous rear web at a fixed chord fraction, ribs normal to y.
// Thickness is normal to each vertical plane, depth vertically down.
struct WingBox {
    Scalar web_fraction, thickness, depth, density;
    std::span<const WingRib> ribs;
};
struct MassMoments {
    Scalar mass{};
    Vec first{};
    Tensor second{}; // integral of x_i x_j dm, about the frame origin
};
struct WingMass {
    MassMoments skin, web;
    std::vector<MassMoments> ribs;
    MassMoments total;
    Scalar root_cut_volume{}, tip_cut_volume{}; // excluded from web
};
// Fixed-order reference geometry integration for tapered quadratic skins.
// Supports weak normal offsets, swept webs and disjoint interior ribs.
// Returns Unsupported outside the projection and separation bounds.
// Not a certificate of quadrature accuracy or a constrained mass matrix.
[[nodiscard]] numeric::Result<WingMass> pg_wing_mass(const WingSkin&, std::optional<WingBox>,
                                                     const std::stop_token& stop = {}) noexcept;
// Sum components expressed about a common origin in the same frame.
[[nodiscard]] numeric::Result<MassMoments> pg_mass_sum(std::span<const MassMoments>) noexcept;
} // namespace uvlas::structure::shell
