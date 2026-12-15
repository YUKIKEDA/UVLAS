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
M gradient_block(const Model& data, double half, int branch, unsigned first, unsigned second) {
    const auto n = data.reference.rows();
    M block = M::Zero(n, n);
    const std::array scale{branch ? 8. : 4., 20., 5.};
    double multiplier = branch ? 1. / 800 : 1. / 400;
    if (branch) {
        for (auto* axis : {&first, &second}) {
            if (*axis != 1) {
                multiplier *= *axis == 0 ? -branch : branch;
                *axis = 2 - *axis;
            }
        }
    }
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
                             moment(1, sum[0]) * moment(1, sum[1]) * moment(half, sum[2]) *
                             multiplier;
            }
        }
        block.noalias() += coefficients.transpose() * gram * coefficients;
    }
    return block;
}
M stiffness(const Model& data, double half, int branch) {
    const auto n = data.reference.rows();
    M k = M::Zero(3 * n, 3 * n);
    for (unsigned a = 0; a < 3; ++a)
        for (unsigned b = 0; b < 3; ++b) {
            const M values = 500 * gradient_block(data, half, branch, b, a);
            for (Index i = 0; i < n; ++i)
                for (Index j = 0; j < n; ++j) {
                    k(3 * i + a, 3 * j + b) += values(i, j);
                    if (a == b)
                        k.block<3, 3>(3 * i, 3 * j).diagonal().array() += values(i, j);
                }
        }
    return k;
}
V shape(const Model& data, double x, double y, double z) {
    const double u = 4 * x - (x > .5 ? 3 : 1);
    const unsigned cell = (x > .5 ? 2U : 0U) + (y > .5 ? 1U : 0U);
    const auto v = 4 * y - (y > .5 ? 3 : 1);
    V row = V::Zero(data.reference.rows());
    for (const auto& t : data.basis)
        if (t.cell == cell)
            row +=
                power(u, t.i) * power(v, t.j) * power(5 * z, t.k) * (t.k == 2 ? .5 : 1.) * t.values;
    return row;
}
} // namespace
void check(Joint joint, const std::vector<Face>& faces, const M& trace) {
    const auto n = faces.front().model.reference.rows(),
               total = n * static_cast<Index>(faces.size());
    M k = M::Zero(3 * total, 3 * total);
    V affine(3 * total), load(3 * total), expected(3 * total);
    for (std::size_t i = 0; i < faces.size(); ++i) {
        const auto& item = faces[i];
        const auto start = static_cast<Index>(i) * n;
        const bool thin = i == 1 && joint == Joint::Step;
        REQUIRE(item.model.reference.rows() == n);
        k.block(3 * start, 3 * start, 3 * n, 3 * n) = stiffness(item.model, thin ? .125 : .25,
                                                                i == 0 || thin ? 0
                                                                : i == 1       ? 1
                                                                               : -1);
        for (Index j = 0; j < n; ++j) {
            affine.segment<3>(3 * (start + j)) = item.displacement.row(j).transpose();
            load.segment<3>(3 * (start + j)) = item.external.row(j).transpose();
            expected.segment<3>(3 * (start + j)) = item.reaction.row(j).transpose();
        }
    }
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
        const auto& data = faces[static_cast<std::size_t>(i / n)].model;
        const auto j = i % n;
        const Triple point = data.reference.row(j).transpose(),
                     fi = load.segment<3>(3 * i) + residual.segment<3>(3 * i);
        force += data.translation[j] * fi;
        moment_sum += point.cross(fi);
    }
    const double balance = std::max(force.norm(), moment_sum.norm()) / load.norm();
    double gap = 0;
    for (std::size_t index = 1; index < faces.size(); ++index) {
        const auto& left = faces.front().model;
        const auto& right = faces[index].model;
        const bool step = joint == Joint::Step;
        const double centre = joint == Joint::Fold ? .95 : .5, sign = index == 1 ? 1. : -1.;
        for (int i = 0; i < 39; ++i) {
            const auto y = (i + .25) / 39,
                       depth = (step ? .05 : .1) * (((17 * i) % 39 + .5) / 39 - .5);
            const auto a =
                shape(left, step ? 1. : centre - sign * depth, y, step ? depth : sign * .05);
            const auto b = shape(right, 0., y, depth);
            const Triple delta = left.reference.transpose() * a - right.reference.transpose() * b;
            REQUIRE(delta.norm() < 1e-12);
            const V trial =
                homogeneous.topRows(n).transpose() * a -
                homogeneous.middleRows(static_cast<Index>(index) * n, n).transpose() * b;
            CHECK(trial.norm() < 1e-10 * (a.norm() + b.norm()));
            const Triple jump = displacements.leftCols(n) * a -
                                displacements.middleCols(static_cast<Index>(index) * n, n) * b;
            gap = std::max(gap, jump.norm());
        }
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
