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
// Clamp the full thickness at y=0. Keep the original equations for reactions.
[[nodiscard]] Points correction(const Plate&, const Assembly&, const Points& load);
} // namespace uvlas
