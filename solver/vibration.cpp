#include "vibration.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/SparseCholesky>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <random>
#include <stdexcept>

namespace uvlas {
Modes vibration(const Plate& p, const Assembly& equilibrium, int count) {
    const auto full = mass(p);
    const auto n = full.rows();
    const auto& tangent = equilibrium.tangent;
    if (count < 1 || tangent.rows() != n || tangent.cols() != n || !tangent.isCompressed() ||
        !tangent.coeffs().allFinite())
        throw std::invalid_argument("invalid modal problem");
    Eigen::VectorXi free(n);
    int size = 0;
    for (Eigen::Index i = 0; i < n; ++i)
        free[i] = i / 9 % (2 * p.ny + 1) == 0 ? -1 : size++;
    if (count > size)
        throw std::invalid_argument("too many requested modes");
    using Sparse = Eigen::SparseMatrix<double>;
    auto reduce = [&](const Sparse& s) {
        Sparse a(size, size);
        a.reserve(s.nonZeros());
        for (int i = 0; i < n; ++i) {
            if (free[i] < 0)
                continue;
            a.startVec(free[i]);
            for (Sparse::InnerIterator it(s, i); it; ++it)
                if (free[it.row()] >= 0)
                    a.insertBack(free[it.row()], free[i]) = it.value();
        }
        a.finalize();
        return a;
    };
    const auto k = reduce(tangent), m = reduce(full);
    if (!k.isApprox(Eigen::SparseMatrix<double>(k.transpose()), 1e-12))
        throw std::invalid_argument("nonsymmetric modal stiffness");
    const Eigen::SimplicialLLT<Sparse> factor(k);
    if (factor.info() != Eigen::Success)
        throw std::domain_error("modal stiffness must be positive definite");
    // Inverse subspace iteration with Rayleigh-Ritz projection in the mass metric.
    const int width = count + std::min(size - count, 6);
    std::mt19937 engine(479);
    Eigen::MatrixXd x(size, width);
    for (Eigen::Index j = 0; j < x.size(); ++j)
        x.data()[j] = static_cast<double>(engine()) / std::mt19937::max() - .5;
    for (int step = 0; step < 80; ++step) {
        const Eigen::MatrixXd y = factor.solve(m * x);
        if (factor.info() != Eigen::Success || !y.allFinite())
            throw std::domain_error("inverse iteration failed");
        const Eigen::MatrixXd q =
            y.householderQr().householderQ() * Eigen::MatrixXd::Identity(size, width);
        const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> eig(
            q.transpose() * (k * q), q.transpose() * (m * q));
        if (eig.info() != Eigen::Success || !(eig.eigenvalues().minCoeff() > 0) ||
            !eig.eigenvalues().allFinite())
            throw std::domain_error("invalid projected spectrum");
        x.noalias() = q * eig.eigenvectors();
        const auto values = eig.eigenvalues().head(count);
        const Eigen::MatrixXd elastic = k * x.leftCols(count);
        const Eigen::MatrixXd inertial = (m * x.leftCols(count)) * values.asDiagonal();
        if (!elastic.allFinite() || !inertial.allFinite())
            throw std::domain_error("invalid mode");
        bool ok = true;
        for (int j = 0; j < count; ++j)
            ok = ok && (elastic.col(j) - inertial.col(j)).stableNorm() <=
                           1e-7 * elastic.col(j).stableNorm();
        if (!ok)
            continue;
        Modes result{values.cwiseSqrt() / (2 * std::numbers::pi), Eigen::MatrixXd::Zero(n, count)};
        for (int i = 0; i < n; ++i)
            if (free[i] >= 0)
                result.shape.row(i) = x.row(free[i]).head(count);
        return result;
    }
    throw std::runtime_error("modal iteration limit");
}
} // namespace uvlas
