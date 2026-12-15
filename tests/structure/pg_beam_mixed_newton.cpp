#include "pg_beam_mixed.hpp"

#include <Eigen/Geometry>
#include <Eigen/LU>
#include <Eigen/QR>

#include <stdexcept>

namespace pg_mixed {
namespace {
Rotation hat(const Triple& x) {
    Rotation r;
    r << 0, -x[2], x[1], x[2], 0, -x[0], -x[1], x[0], 0;
    return r;
}
Rotation exp_rotation(const Triple& x) {
    if (x.isZero(0.0))
        return Rotation::Identity();
    return Eigen::AngleAxisd(x.norm(), x.normalized()).toRotationMatrix();
}
V flat(const M& a) {
    V result(a.size());
    for (Eigen::Index i = 0; i < a.rows(); ++i)
        result.segment<3>(3 * i) = a.row(i).transpose();
    return result;
}
M triples(const V& a) {
    M result(a.size() / 3, 3);
    for (Eigen::Index i = 0; i < result.rows(); ++i)
        result.row(i) = a.segment<3>(3 * i).transpose();
    return result;
}
M expand(const M& a) {
    M result = M::Zero(3 * a.rows(), 3 * a.cols());
    for (Eigen::Index i = 0; i < a.rows(); ++i)
        for (Eigen::Index j = 0; j < a.cols(); ++j)
            result.block<3, 3>(3 * i, 3 * j).diagonal().setConstant(a(i, j));
    return result;
}
M rigid(const Model& data, const Rotation& r) {
    const M arm = data.reference - data.translation * Triple::UnitX().transpose();
    M result = M::Zero(3 * arm.rows(), 6);
    for (Eigen::Index i = 0; i < arm.rows(); ++i) {
        result.block<3, 3>(3 * i, 0).diagonal().setConstant(data.translation[i]);
        result.block<3, 3>(3 * i, 3) = -r * hat(arm.row(i).transpose());
    }
    return result;
}
Rotation hessian(const Model& data, const Rotation& r, const V& force) {
    const M arm = data.reference - data.translation * Triple::UnitX().transpose();
    const Rotation sum = arm.transpose() * triples(force) * r;
    return .5 * (sum + sum.transpose()) - sum.trace() * Rotation::Identity();
}
V correction(const M& a, const V& rhs) {
    const V scaling = a.diagonal().cwiseAbs().cwiseMax(1e-12).cwiseSqrt().cwiseInverse();
    const M scaled = scaling.asDiagonal() * a * scaling.asDiagonal();
    const V step = scaling.asDiagonal() * scaled.partialPivLu().solve(scaling.asDiagonal() * rhs);
    if (!step.allFinite())
        throw std::runtime_error("Nonfinite Newton correction");
    return step;
}
} // namespace
Result solve(const Model& data, const Rule& rule, const Triple& force, bool elimination) {
    const auto n = data.reference.rows(), m = data.trace.rows(), size = 3 * n + 6;
    const auto free_count = 3 * (n - m);
    const M t = expand(data.trace);
    const auto qr = data.trace.transpose().householderQr();
    const M z = expand(qr.householderQ() * M::Identity(n, n).rightCols(n - m));
    const auto lift = [&](const Triple& p, const Rotation& r) -> M {
        return data.translation * (p - Triple::UnitX()).transpose() +
               (data.reference - data.translation * Triple::UnitX().transpose()) *
                   (r - Rotation::Identity()).transpose();
    };
    State state;
    auto& [p, r, u, lambda] = state;
    p = Triple{1.0001, -.00002, .00003};
    r = exp_rotation({.003, -.002, .001});
    u = lift(p, r);
    lambda = M::Zero(m, 3);
    V v = V::Zero(free_count);
    V external = V::Zero(size);
    external.tail(3 * n) = flat(data.face * force.transpose());
    Result result{};
    for (const double fraction : {.25, .5, 1.}) {
        for (int iteration = 0;; ++iteration) {
            if (elimination)
                u = lift(p, r) + triples(z * v);
            V residual = V::Zero(size);
            M tangent = M::Zero(size, size);
            beam(p, r, tangent, residual);
            shell(rule, u, tangent, residual);
            residual -= fraction * external;
            // Original trace rows use the attachment vectors from the exact
            // support. The elimination path differentiates the full extension.
            const V gap = flat(data.trace * u - data.weights * (p - Triple::UnitX()).transpose() -
                               data.arms * (r - Rotation::Identity()).transpose());
            M jacobian = M::Zero(3 * m, size);
            for (Eigen::Index i = 0; i < m; ++i) {
                jacobian.block<3, 3>(3 * i, 0).diagonal().setConstant(-data.weights[i]);
                jacobian.block<3, 3>(3 * i, 3) = r * hat(data.arms.row(i).transpose());
            }
            jacobian.rightCols(3 * n) = t;
            M a;
            V rhs;
            if (elimination) {
                M projection = M::Zero(size, free_count + 6);
                projection.topLeftCorner<6, 6>().setIdentity();
                projection.bottomLeftCorner(3 * n, 6) = rigid(data, r);
                projection.bottomRightCorner(3 * n, free_count) = z;
                rhs = -projection.transpose() * residual;
                a = projection.transpose() * tangent * projection;
                a.block<3, 3>(3, 3) += hessian(data, r, residual.tail(3 * n));
            } else {
                rhs.resize(size + 3 * m);
                rhs.head(size) = -residual - jacobian.transpose() * flat(lambda);
                rhs.tail(3 * m) = -gap;
                a = M::Zero(size + 3 * m, size + 3 * m);
                a.topLeftCorner(size, size) = tangent;
                a.bottomLeftCorner(3 * m, size) = jacobian;
                a.topRightCorner(size, 3 * m) = jacobian.transpose();
                const Rotation outer = data.arms.transpose() * lambda * r;
                result.geometric =
                    outer.trace() * Rotation::Identity() - .5 * (outer + outer.transpose());
                a.block<3, 3>(3, 3) += result.geometric;
            }
            const auto error =
                rhs.head(elimination ? free_count + 6 : size).norm() / (fraction * external.norm());
            result.gap = gap.cwiseAbs().maxCoeff();

            if (error < 2e-10 && result.gap < 1e-11) {
                if (elimination) {
                    lambda = qr.solve(-triples(residual.tail(3 * n)));
                    result.geometric = -hessian(data, r, t.transpose() * flat(lambda));
                }
                result.reaction = jacobian.transpose() * flat(lambda);
                result.imbalance = residual + result.reaction;
                result.residual = result.imbalance.norm() / (fraction * external.norm());
                break;
            }
            if (iteration == 19)
                throw std::runtime_error("Mixed Newton did not converge");
            const V step = correction(a, rhs);
            ++result.updates;
            p += step.head<3>();
            r = r * exp_rotation(step.segment<3>(3));
            if (elimination)
                v += step.tail(free_count);
            else {
                u += triples(step.segment(6, 3 * n));
                lambda += triples(step.tail(3 * m));
            }
        }
    }
    result.state = std::move(state);
    return result;
}
} // namespace pg_mixed
