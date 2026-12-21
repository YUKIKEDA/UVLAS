#pragma once
#include "shell.hpp"

namespace uvlas {
struct Modes {
    Eigen::VectorXd hz;
    Eigen::MatrixXd shape;
};
// Full-thickness clamp at y=0. Shapes have unit generalized mass.
[[nodiscard]] Modes vibration(const Plate&, const Assembly&, int count);
} // namespace uvlas
