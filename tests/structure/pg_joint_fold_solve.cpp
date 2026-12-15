#include "pg_joint_fold.hpp"

#include <Eigen/Cholesky>
#include <Eigen/QR>
#include <catch2/catch_test_macros.hpp>

#include <cmath>

namespace pg_fold {
namespace {
using Pair = Eigen::RowVector2d;
double legendre(int degree, double x) {
    double value = 1, last = 0;
    for (int i = 0; i < degree; ++i) {
        const auto next = ((2 * i + 1) * x * value - i * last) / (i + 1);
        last = value;
        value = next;
    }
    return value;
}
double holdout(const Field& field, const Matrix& u) {
    const int cells = 2 * field.n, layers = field.layers;
    const auto evaluate = [&](int p, double s, double depth) {
        const auto cell = std::min(cells - 1, static_cast<int>(s * cells));
        const auto x = 2 * (s * cells - cell) - 1;
        Pair v = Pair::Zero();
        for (int d = 0; d < 3; ++d)
            for (int a = 0; a < powers; ++a)
                v += legendre(d, depth) * legendre(a, x) *
                     u.row((p * cells + cell) * cell_size + d * powers + a);
        return v;
    };
    double gap = 0;
    const auto measure = [&](const Pair& g) {
        REQUIRE(g.allFinite());
        gap = std::max(gap, g.cwiseAbs().maxCoeff());
    };
    for (int j = 0; j < layers; ++j)
        for (int i = 0; i < 23; ++i) {
            const auto s = (i + .37) / 23;
            const auto z = 2 * s - 1;
            measure(evaluate(j, 0, z));
            measure(evaluate(j, 1, z) - evaluate(layers + j, 0, z));
            measure(evaluate(2 * layers - 1, (s + j) / layers, 1) -
                    evaluate(2 * layers + j, 0, -z));
            if (j + 1 < layers)
                for (int p = 0; p < 3; ++p) {
                    const int side = p == 2 ? -1 : 1;
                    measure(evaluate(p * layers + j, s, side) -
                            evaluate(p * layers + j + 1, s, -side));
                }
        }
    return gap;
}
} // namespace
Result solve(const Field& field) {
    const int cells = 2 * field.n, layers = field.layers;
    const double h = field.twentieths / 20., thickness = h / layers;
    const auto rows = field.free.rows(), cols = field.free.cols();
    Vector norm(rows), load = Vector::Zero(rows);
    Matrix dx = Matrix::Zero(cell_size, cell_size), dz = dx;
    for (int d = 0; d < 3; ++d)
        for (int a = 0; a < powers; ++a) {
            const auto row = d * powers + a;
            for (int j = a + 1; j < powers; j += 2)
                dx(row, d * powers + j) = 2 * a + 1;
            for (int j = d + 1; j < 3; j += 2)
                dz(row, j * powers + a) = 2 * d + 1;
        }
    const auto length = [&](int p) {
        return (p < layers ? 1 - h : p < 2 * layers ? h : .5) / cells;
    };
    // The integral of P_i^2 over the physical cell is its length divided by 2i+1.
    for (int p = 0; p < 3 * layers; ++p)
        for (int s = 0; s < cells; ++s) {
            const auto start = (p * cells + s) * cell_size;
            for (int d = 0; d < 3; ++d)
                for (int a = 0; a < powers; ++a) {
                    const int i = start + d * powers + a;
                    norm[i] = std::sqrt(.2 * length(p) * thickness / ((2 * a + 1) * (2 * d + 1)));
                    if (p >= 2 * layers && s == cells - 1 && d == 0)
                        load[i] = 1. / layers;
                }
        }
    const Eigen::HouseholderQR<Matrix> qr(norm.asDiagonal() * field.free);
    REQUIRE(qr.matrixQR().diagonal().cwiseAbs().minCoeff() > 1e-14);
    const Matrix q = qr.householderQ() * Matrix::Identity(rows, cols);
    const Matrix basis = norm.cwiseInverse().asDiagonal() * q;
    Matrix gx(rows, cols), gz(rows, cols);
    for (int p = 0; p < 3 * layers; ++p)
        for (int s = 0; s < cells; ++s) {
            const auto start = (p * cells + s) * cell_size;
            const auto b = basis.middleRows(start, cell_size);
            const auto w = norm.segment(start, cell_size).asDiagonal();
            const bool rib = p >= 2 * layers;
            auto x = gx.middleRows(start, cell_size), z = gz.middleRows(start, cell_size);
            (rib ? z : x).noalias() = w * (dx * b) * (2 / length(p));
            (rib ? x : z).noalias() = w * (dz * b) * ((rib ? -2 : 2) / thickness);
        }
    const Matrix xx = 500 * (gx.transpose() * gx), zz = 500 * (gz.transpose() * gz);
    Matrix k(2 * cols, 2 * cols);
    k.topLeftCorner(cols, cols) = 2 * xx + zz;
    k.bottomRightCorner(cols, cols) = xx + 2 * zz;
    k.bottomLeftCorner(cols, cols).noalias() = 500 * (gx.transpose() * gz);
    k.topRightCorner(cols, cols) = k.bottomLeftCorner(cols, cols).transpose();
    Vector f = Vector::Zero(2 * cols);
    f.head(cols).noalias() = basis.transpose() * load;
    const Eigen::LLT<Matrix> factor(k);
    REQUIRE(factor.info() == Eigen::Success);
    const Vector u = factor.solve(f);
    const auto residual = (k * u - f).norm() / f.norm();
    Matrix values(rows, 2);
    values.col(0).noalias() = basis * u.head(cols);
    values.col(1).noalias() = basis * u.tail(cols);
    return {f.dot(u), residual, holdout(field, values)};
}
} // namespace pg_fold
