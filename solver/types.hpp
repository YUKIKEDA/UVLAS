#pragma once

#include <Eigen/Core>
#include <Eigen/SparseCore>

#include <array>
#include <optional>
#include <vector>

namespace uvlas {
using Points = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;
// SI, material axis 1 rotates from the first surface tangent towards the second about the local
// normal (radians). nu12 is -strain_2/strain_1 in a uniaxial test along axis 1.
struct Layer {
    double thickness, angle, density;
    double e1, e2, e3, nu12, nu13, nu23, g12, g13, g23;
    // Stress-free Green strain in the material frame. Tensor components
    // (11,22,33,12,13,23); shear components are not doubled.
    std::array<double, 6> initial{};
};

struct Plate {
    int nx, ny;
    double chord, span, thickness, young, poisson, density;
    // From -thickness/2 to +thickness/2. An empty stack selects the
    // homogeneous isotropic material (young, poisson, density) above.
    std::vector<Layer> layers{};
    // Optional total reference coefficients r,d,b at every surface node.
    // Layer boundaries divide zeta by the fractions thickness_k/thickness.
    std::optional<Points> geometry{};
};
} // namespace uvlas
