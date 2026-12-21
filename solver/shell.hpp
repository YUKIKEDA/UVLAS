#pragma once

#include "types.hpp"

#include <Eigen/SparseCore>

namespace uvlas {
struct Assembly {
    Points internal;
    Eigen::SparseMatrix<double> tangent;
    double energy{};
};

// Node (i,j) has rows r, d, b at 3*(i*(2*ny+1)+j). All three are lengths.
// Sparse operators act on the flattened, row-major coordinates.
[[nodiscard]] Points reference(const Plate&);
[[nodiscard]] Eigen::SparseMatrix<double> mass(const Plate&);
[[nodiscard]] Assembly assemble(const Plate&, const Points&);
[[nodiscard]] Assembly assemble(const Plate&, const Points&, int order);
// Retain small displacements independently of the absolute coordinates.
// The internal force uses grad(u) directly, avoiding a round trip through X+u.
[[nodiscard]] Assembly assemble_displacement(const Plate&, const Points& u, int order = 5);
struct LayerStress {
    Eigen::Matrix3d material, global;
};
// Second Piola-Kirchhoff stress (Pa) from displacements. Zero-based element
// and layer indices. xi,eta in [-1,1]; t ranges from -1 to +1 within that
// layer. Sample an interface twice: +1 below, -1 above. An isotropic
// plate has one layer, with axes given by the local surface frame.
[[nodiscard]] LayerStress layer_stress(const Plate&, const Points& u, int i, int j, double xi,
                                       double eta, std::size_t layer, double t);
// Clamp the full thickness along the first span station. Keep the original equations for reactions.
[[nodiscard]] Points correction(const Plate&, const Assembly&, const Points& load);
} // namespace uvlas
