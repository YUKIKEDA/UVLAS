#pragma once
#include <Eigen/Core>
namespace pg_fold {
using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
constexpr int powers = 10, cell_size = 3 * powers;
struct Field {
    int n, layers, twentieths;
    Matrix free;
};
struct Result {
    double tip, residual, gap;
};
Result solve(const Field&);
Result single_layer_response(int twentieths);
double reference(int twentieths, int divisions);
} // namespace pg_fold
