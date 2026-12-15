#include "pg_joint_step.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Geometry>
#include <Eigen/QR>
#include <catch2/catch_test_macros.hpp>

namespace pg_step {
namespace {
using Index = Eigen::Index;
double power(double x, unsigned n) {
    double v = 1;
    for (unsigned i = 0; i < n; ++i)
        v *= x;
    return v;
}
double moment(double h, unsigned degree) {
    return degree % 2U == 0U ? 2 * power(h, degree + 1) / (degree + 1) : 0.;
}
M gradient_block(const Model& data, double half, unsigned first, unsigned second) {
    const auto n = data.reference.rows();
    M block = M::Zero(n, n);
    const std::array scale{4., 20., 5.};
    for (unsigned cell = 0; cell < 4; ++cell) {
        std::vector<const Term*> terms;
        for (const auto& q : data.basis)
            if (q.cell == cell)
                terms.push_back(&q);
        const Index count = static_cast<Index>(terms.size());
        M coefficients(count, n), gram = M::Zero(count, count);
        const auto powers = [](const Term& term) { return std::array{term.i, term.j, term.k}; };
        for (Index i = 0; i < count; ++i) {
            const auto& t = *terms[static_cast<std::size_t>(i)];
            coefficients.row(i) = (t.k == 2 ? .5 : 1.) * t.values.transpose();
            const auto a = powers(t);
            for (Index j = 0; j < count; ++j) {
                const auto b = powers(*terms[static_cast<std::size_t>(j)]);
                if (!a[first] || !b[second])
                    continue;
                std::array<unsigned, 3> sum{a[0] + b[0], a[1] + b[1], a[2] + b[2]};
                --sum[first];
                --sum[second];
                gram(i, j) = scale[first] * scale[second] * a[first] * b[second] *
                             moment(1, sum[0]) * moment(1, sum[1]) * moment(half, sum[2]) / 400;
            }
        }
        block.noalias() += coefficients.transpose() * gram * coefficients;
    }
    return block;
}
M stiffness(const Model& data, double half) {
    const auto n = data.reference.rows();
    M k = M::Zero(3 * n, 3 * n);
    for (unsigned a = 0; a < 3; ++a)
        for (unsigned b = 0; b < 3; ++b) {
            const M values = 500 * gradient_block(data, half, b, a);
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < n; ++j) {
                    k(3 * i + a, 3 * j + b) += values(i, j);
                    if (a == b)
                        k.block<3, 3>(3 * i, 3 * j).diagonal().array() += values(i, j);
                }
        }
    return k;
}
V shape(const Model& data, double u, double y, double z) {
    const unsigned cell = (u > 0 ? 2U : 0U) + (y > .5 ? 1U : 0U);
    const auto v = 4 * y - (y > .5 ? 3 : 1);
    V row = V::Zero(data.reference.rows());
    for (const auto& t : data.basis)
        if (t.cell == cell)
            row +=
                power(u, t.i) * power(v, t.j) * power(5 * z, t.k) * (t.k == 2 ? .5 : 1.) * t.values;
    return row;
}
} // namespace
void check(const Face& left, const Face& right, const M& trace) {
    const auto n = left.model.reference.rows(), m = right.model.reference.rows(), total = n + m;
    M k = M::Zero(3 * total, 3 * total);
    k.topLeftCorner(3 * n, 3 * n) = stiffness(left.model, .25);
    k.bottomRightCorner(3 * m, 3 * m) = stiffness(right.model, .125);
    const auto joined = [&](const M& a, const M& b) {
        V value(3 * total);
        for (Index i = 0; i < total; ++i)
            value.segment<3>(3 * i) = (i < n ? a.row(i) : b.row(i - n)).transpose();
        return value;
    };
    const V affine = joined(left.displacement, right.displacement);
    const V load = joined(left.external, right.external);
    const V expected = joined(left.reaction, right.reaction);
    const auto qr = trace.transpose().householderQr();
    const M homogeneous =
        qr.householderQ() * M::Identity(total, total).rightCols(total - trace.rows());
    M z = M::Zero(3 * total, 3 * homogeneous.cols());
    for (Index i = 0; i < total; ++i)
        for (Index j = 0; j < homogeneous.cols(); ++j)
            z.block<3, 3>(3 * i, 3 * j).diagonal().setConstant(homogeneous(i, j));
    const Eigen::LLT<M> factor(z.transpose() * k * z);
    REQUIRE(factor.info() == Eigen::Success);
    const V u = affine + z * factor.solve(z.transpose() * (load - k * affine));
    const V residual = k * u - load;
    const double error = (u - affine).norm() / affine.norm(),
                 reaction = (residual - expected).norm() / expected.norm(),
                 free = (z.transpose() * residual).norm() / load.norm();
    const double work = std::abs((u - affine).dot(residual) / u.dot(load));
    Triple force = Triple::Zero(), moment_sum = Triple::Zero();
    const Eigen::Map<const M> displacements(u.data(), 3, total);
    for (Index i = 0; i < total; ++i) {
        const auto& data = i < n ? left.model : right.model;
        const auto j = i < n ? i : i - n;
        const Triple point = data.reference.row(j).transpose(),
                     fi = load.segment<3>(3 * i) + residual.segment<3>(3 * i);
        force += data.translation[j] * fi;
        moment_sum += point.cross(fi);
    }
    const double balance = std::max(force.norm(), moment_sum.norm()) / load.norm();
    double gap = 0;
    for (int i = 0; i < 39; ++i) {
        const auto y = (i + .25) / 39, zeta = ((17 * i) % 39 + .5) / 39;
        const auto a = shape(left.model, 1, y, .05 * (zeta - .5)),
                   b = shape(right.model, -1, y, .05 * (zeta - .5));
        const Triple delta =
            left.model.reference.transpose() * a - right.model.reference.transpose() * b;
        REQUIRE(delta.norm() < 1e-12);
        const Triple jump = displacements.leftCols(n) * a - displacements.rightCols(m) * b;
        gap = std::max(gap, jump.norm());
    }
    CAPTURE(error, reaction, free, work, balance, gap);
    CHECK(error < 1e-8);
    CHECK(reaction < 1e-8);
    CHECK(free < 1e-8);
    CHECK(work < 1e-8);
    CHECK(balance < 1e-8);
    CHECK(gap < 1e-9);
}
} // namespace pg_step
