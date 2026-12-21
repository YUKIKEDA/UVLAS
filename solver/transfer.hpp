#pragma once

#include "types.hpp"

namespace uvlas {
/// Interpolate aerodynamic vertices and intermediate samples on the plate.
/// Row (i,j) = i*(2*ny+1)+j; structural columns store r, d, b per Q2 node.
/// zeta is the signed material coordinate through the thickness, from -1 to 1.
/// With cosine spacing, map every normalized coordinate t (including
/// collocation points) to (1-cos(pi*t))/2 before evaluating the Q2 basis.
/// Use H*q for positions, H*v for velocities and H.transpose()*loads for forces.
[[nodiscard]] Eigen::SparseMatrix<double> transfer(const Plate& plate, int nx, int ny,
                                                   double zeta = 0.0, bool cosine = false);
} // namespace uvlas
