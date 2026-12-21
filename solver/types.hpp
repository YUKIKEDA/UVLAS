#pragma once

#include <Eigen/Core>
#include <Eigen/SparseCore>

namespace uvlas {
using Points = Eigen::Matrix<double, Eigen::Dynamic, 3, Eigen::RowMajor>;
struct Plate {
    int nx, ny;
    double chord, span, thickness, young, poisson, density;
};
} // namespace uvlas
