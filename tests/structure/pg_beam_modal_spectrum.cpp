#include "pg_beam_modal.hpp"

#include <Eigen/Cholesky>
#include <Eigen/SVD>

#include <stdexcept>

namespace pg_mixed {
Modes modes(const M& basis, const M& root, const M& mass) {
    const M reduced = basis.transpose() * mass * basis;
    const Eigen::LLT<M> gram(reduced);
    if (gram.info() != Eigen::Success)
        throw std::runtime_error("Indefinite reduced mass");
    const M normalized = gram.matrixL().solve((root * basis).transpose()).transpose();
    const Eigen::JacobiSVD<M, Eigen::ComputeFullV> spectrum(normalized);
    if (spectrum.info() != Eigen::Success)
        throw std::runtime_error("Singular values did not converge");
    const M vectors = gram.matrixU().solve(spectrum.matrixV().rowwise().reverse());
    return {spectrum.singularValues().reverse().array().square().matrix(), basis * vectors};
}
} // namespace pg_mixed
