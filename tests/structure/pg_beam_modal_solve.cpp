#include "pg_beam_modal.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Geometry>
#include <Eigen/QR>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cmath>
#include <numbers>

namespace pg_mixed {
namespace {
using Index = Eigen::Index;
M triples(const M& a) {
    M b = M::Zero(3 * a.rows(), 3 * a.cols());
    for (Index i = 0; i < a.rows(); ++i)
        for (Index j = 0; j < a.cols(); ++j)
            b.block<3, 3>(3 * i, 3 * j).diagonal().setConstant(a(i, j));
    return b;
}
M extension(const M& arms, const V& weights) {
    M result = M::Zero(3 * arms.rows(), 6);
    for (Index i = 0; i < arms.rows(); ++i) {
        result.block<3, 3>(3 * i, 0).diagonal().setConstant(weights[i]);
        const Triple lever = arms.row(i).transpose();
        for (Index j = 0; j < 3; ++j)
            result.block<3, 1>(3 * i, 3 + j) = Triple::Unit(j).cross(lever);
    }
    return result;
}
M kernel(const M& jacobian) {
    M identity = M::Identity(jacobian.cols(), jacobian.cols());
    const auto qr = jacobian.transpose().householderQr();
    return qr.householderQ() * identity.rightCols(jacobian.cols() - jacobian.rows());
}
M pack(const Chain::Blocks& values, Index count) {
    M block = M::Zero(6 * count, 6 * count);
    for (Index node = 1; node <= count; ++node) {
        const auto copy = [&](Index i, Index j, Index k) {
            const auto& stored = values.at(static_cast<std::size_t>(3 * node + k));
            for (Index a = 0; a < 6; ++a)
                for (Index b = 0; b < 6; ++b)
                    block(6 * (i - 1) + a, 6 * (j - 1) + b) =
                        stored[static_cast<std::size_t>(6 * a + b)];
        };
        copy(node, node, 0);
        if (node < count) {
            copy(node, node + 1, 1);
            copy(node + 1, node, 2);
        }
    }
    REQUIRE(block.isApprox(block.transpose(), 1e-14));
    return block;
}
M shell_factor(const Rule& rule) {
    const auto n = rule.values.cols();
    // Mandel components of sqrt(E dV) sym(grad u), in the same interleaved
    // coefficient order as the full Cartesian trace.
    M b = M::Zero(6 * rule.weights.size(), 3 * n);
    for (Index i = 0; i < rule.weights.size(); ++i) {
        const double weight = std::sqrt(1000 * rule.weights[i]);
        for (Index a = 0; a < 3; ++a) {
            const auto j = (a + 1) % 3, k = (a + 2) % 3;
            for (Index c = 0; c < n; ++c) {
                b(6 * i + a, 3 * c + a) = weight * rule.gradients(3 * i + a, c);
                b(6 * i + 3 + a, 3 * c + j) =
                    weight * rule.gradients(3 * i + k, c) / std::numbers::sqrt2;
                b(6 * i + 3 + a, 3 * c + k) =
                    weight * rule.gradients(3 * i + j, c) / std::numbers::sqrt2;
            }
        }
    }
    const Eigen::HouseholderQR<M> qr(b);
    return qr.matrixQR().topRows(3 * n).triangularView<Eigen::Upper>();
}
std::vector<double> lower_rows(const M& matrix) {
    std::vector<double> values;
    for (Index i = 0; i < matrix.rows(); ++i)
        for (Index j = 0; j <= i; ++j)
            values.push_back(matrix(i, j));
    return values;
}
M root_coupling(const Chain::Blocks& blocks) {
    M matrix(6, 6);
    for (Index i = 0; i < 6; ++i)
        for (Index j = 0; j < 6; ++j)
            matrix(i, j) = blocks.at(1).at(static_cast<std::size_t>(6 * i + j));
    return matrix;
}
void check_modes(const Modes& modes, const M& basis, const M& stiffness, const M& mass,
                 const M& jacobian) {
    const auto& v = modes.vectors;
    const auto& values = modes.squared;
    const M elastic = stiffness * v;
    const M inertia = mass * v;
    const M defect = elastic - inertia * values.asDiagonal();
    const double orthogonal = (v.transpose() * inertia - M::Identity(v.cols(), v.cols()))
                                  .cwiseAbs()
                                  .rowwise()
                                  .sum()
                                  .maxCoeff();
    const double residual = (basis.transpose() * defect).norm() / elastic.norm();
    const double gap = (jacobian * v).cwiseAbs().maxCoeff();
    CAPTURE(orthogonal, residual, gap);
    CHECK(orthogonal < 1e-8);
    CHECK(residual < 1e-8);
    CHECK(gap < 1e-9);
    REQUIRE(values.minCoeff() > 0);
}
} // namespace
void check_series(const Model& data, const Rule& rule, const PreparedChart* prepared) {
    const auto n = data.reference.rows(), m = data.trace.rows();
    const M shell_root = shell_factor(rule);
    M tangent = M::Zero(6 + 3 * n, 6 + 3 * n);
    V force = V::Zero(6 + 3 * n);
    shell(rule, M::Zero(n, 3), tangent, force);
    const auto reference_k = tangent.bottomRightCorner(3 * n, 3 * n);
    const double factor_error =
        (shell_root.transpose() * shell_root - reference_k).norm() / reference_k.norm();
    CAPTURE(factor_error);
    CHECK(factor_error < 1e-12);
    const M scalar_mass = rule.values.transpose() * (2 * rule.weights).asDiagonal() * rule.values;
    const M shell_mass = triples(scalar_mass);
    const auto joint = extension(data.arms, data.weights);
    const auto rigid = extension(data.reference - data.translation * Triple::UnitX().transpose(),
                                 data.translation);
    const M homogeneous = triples(kernel(data.trace));
    const V distance = rule.values * data.reference.col(0) - V::Ones(rule.values.rows());
    const auto angle = std::atan(1 / std::numbers::sqrt2);
    const std::array waves{angle, std::numbers::pi - angle, std::numbers::pi + angle};
    std::array<double, 3> previous{1, 1, 1};
    for (const Index count : {4, 8, 16}) {
        const Index beam_size = 6 * count, size = beam_size + 3 * n;
        CAPTURE(count);
        const auto chain = circular_chain(static_cast<std::size_t>(count));
        const auto kb = pack(chain.stiffness, count), mb = pack(chain.mass, count);
        // A centred circular section has four uncoupled families:
        // extension, two bending planes and torsion. An interval
        // containing zero must not erase a physical diagonal.
        constexpr std::array<Index, 6> family{0, 1, 2, 3, 2, 1};
        double cross_family = 0;
        for (Index i = 0; i < beam_size; ++i)
            for (Index l = 0; l < beam_size; ++l)
                if (family[static_cast<std::size_t>(i % 6)] !=
                    family[static_cast<std::size_t>(l % 6)])
                    cross_family = std::max({cross_family, std::abs(kb(i, l)), std::abs(mb(i, l))});
        CHECK(cross_family == 0);
        REQUIRE(kb.diagonal().minCoeff() > 0);
        REQUIRE(mb.diagonal().minCoeff() > 0);
        const Eigen::LLT<M> beam_factor(kb);
        REQUIRE(beam_factor.info() == Eigen::Success);
        M root = M::Zero(size, size), mass = M::Zero(size, size);
        root.topLeftCorner(beam_size, beam_size) = beam_factor.matrixU();
        mass.topLeftCorner(beam_size, beam_size) = mb;
        root.bottomRightCorner(3 * n, 3 * n) = shell_root;
        mass.bottomRightCorner(3 * n, 3 * n) = shell_mass;
        const M stiffness = root.transpose() * root;
        M j = M::Zero(3 * m, size);
        j.middleCols(beam_size - 6, 6) = -joint;
        j.rightCols(3 * n) = triples(data.trace);
        const M z = kernel(j);
        M g = M::Zero(size, size - 3 * m);
        g.topLeftCorner(beam_size, beam_size).setIdentity();
        g.block(beam_size, beam_size - 6, 3 * n, 6) = rigid;
        g.bottomRightCorner(3 * n, 3 * (n - m)) = homogeneous;
        const auto direct = modes(z, root, mass);
        const auto reduced = modes(g, root, mass);
        check_modes(direct, z, stiffness, mass, j);
        check_modes(reduced, g, stiffness, mass, j);
        const double spectral = ((direct.squared - reduced.squared).cwiseAbs().array() /
                                 direct.squared.cwiseMax(1.).array())
                                    .maxCoeff();
        CAPTURE(spectral);
        CHECK(spectral < 1e-8);
        const auto p = g.cols();
        Shell assembly;
        assembly.interior = static_cast<std::size_t>(homogeneous.cols());
        assembly.stiffness = lower_rows(homogeneous.transpose() * reference_k * homogeneous);
        const auto lift = g.bottomRightCorner(3 * n, 6 + homogeneous.cols());
        assembly.mass = lower_rows(lift.transpose() * shell_mass * lift);
        M physical = g;
        if (prepared) {
            assembly.prepared = &prepared->shell;
            physical.bottomRightCorner(3 * n, homogeneous.cols()) = triples(prepared->homogeneous);
        }
        joined_spectrum(static_cast<std::size_t>(count), assembly);
        const auto unpack = [](const auto& entries, Index rows, Index cols) -> M {
            REQUIRE(entries.size() == static_cast<std::size_t>(rows * cols));
            return Eigen::Map<const M>(entries.data(), rows, cols);
        };
        const V solved = unpack(assembly.eigenvalues, p, 1);
        const M basis = unpack(assembly.basis, p, p);
        const M stored_k = unpack(assembly.physical_k, p, p);
        const M stored_m = unpack(assembly.physical_m, p, p);
        const M stored_c = unpack(assembly.physical_c, p, p);
        if (prepared) {
            // Each axial dashpot gives 5 / L times the squared relative
            // speed. The plate dissipates 3||dev sym grad v||^2.
            M axial = M::Zero(count, beam_size);
            for (Index i = 0; i < count; ++i) {
                axial(i, 6 * i) = 1.;
                if (i)
                    axial(i, 6 * (i - 1)) = -1.;
            }
            const M cb = (5. * static_cast<double>(count)) * axial.transpose() * axial;
            M divergence = M::Zero(rule.weights.size(), 3 * n);
            for (Index i = 0; i < rule.weights.size(); ++i)
                for (Index c = 0; c < n; ++c)
                    for (Index axis = 0; axis < 3; ++axis)
                        divergence(i, 3 * c + axis) = rule.gradients(3 * i + axis, c);
            const M cs = .003 * reference_k -
                         divergence.transpose() * rule.weights.asDiagonal() * divergence;
            M original_c = M::Zero(size, size);
            original_c.topLeftCorner(beam_size, beam_size) = cb;
            original_c.bottomRightCorner(3 * n, 3 * n) = cs;
            const M target_c = physical.transpose() * original_c * physical;
            const double difference = (stored_c - target_c).norm() / target_c.norm();
            CAPTURE(difference);
            CHECK(difference < 1e-12);
            CHECK(stored_c.topRightCorner(beam_size, p - beam_size).isZero(0.));
            const M modal_work = basis.transpose() * stored_c * basis;
            CHECK(modal_work.diagonal().minCoeff() >= 0.);
            const V velocity = V::LinSpaced(p, -.25, .5);
            const V action = stored_c * velocity;
            const V original_action = physical.transpose() * (original_c * (physical * velocity));
            CHECK(action.isApprox(original_action, 1e-12));
            const double power = velocity.dot(action);
            CHECK(power >= 0.);
            const V native = physical * velocity;
            const Eigen::Map<const M> velocities(native.data() + beam_size, 3, n);
            double rate = (5. * static_cast<double>(count)) *
                          (axial * velocity.head(beam_size)).squaredNorm();
            for (Index i = 0; i < rule.weights.size(); ++i) {
                const Eigen::Matrix3d gradient =
                    velocities * rule.gradients.middleRows(3 * i, 3).transpose();
                const Eigen::Matrix3d deviator =
                    .5 * (gradient + gradient.transpose()) -
                    (gradient.trace() / 3) * Eigen::Matrix3d::Identity();
                rate += 3. * rule.weights[i] * deviator.squaredNorm();
            }
            CAPTURE(power, rate);
            CHECK(std::abs(power - rate) < 1e-12 * rate);
        } else {
            CHECK(stored_c.isZero(0.));
        }
        const M reactions = unpack(assembly.reactions, 6, p);
        CHECK(stored_k.isApprox(physical.transpose() * stiffness * physical, 1e-12));
        CHECK(stored_m.isApprox(physical.transpose() * mass * physical, 1e-12));
        const M root_force = root_coupling(chain.stiffness) * basis.topRows(6) -
                             root_coupling(chain.mass) * basis.topRows(6) * solved.asDiagonal();
        CHECK(reactions.isApprox(root_force, 1e-12));
        const auto product_difference =
            ((direct.squared - solved).cwiseAbs().array() / direct.squared.cwiseMax(1.).array())
                .maxCoeff();
        CAPTURE(product_difference);
        CHECK(product_difference < 1e-8);
        const Modes product{solved, physical * basis};
        check_modes(product, z, stiffness, mass, j);
        std::array<Index, 3> indices{};
        for (std::size_t k = 0; k < waves.size(); ++k) {
            const auto wave = waves[k];
            const double tip = std::sin(wave) / (50 * wave);
            V target = V::Zero(size);
            for (Index i = 1; i <= count; ++i)
                target[6 * (i - 1)] =
                    std::sin(wave * static_cast<double>(i) / static_cast<double>(count)) /
                    (50 * wave);
            const V exact = tip * (wave * distance.array()).cos() +
                            std::cos(wave) / (100 * wave) * (wave * distance.array()).sin();
            const V projected = scalar_mass.llt().solve(rule.values.transpose() *
                                                        (2 * rule.weights.cwiseProduct(exact)));
            for (Index i = 0; i < n; ++i)
                target[beam_size + 3 * i] = projected[i];
            const V dual = mass * target;
            const V mac = (direct.vectors.transpose() * dual).array().square() / target.dot(dual);
            const auto best = mac.maxCoeff(&indices[k]);
            const double error = std::abs(std::sqrt(direct.squared[indices[k]] / 500.) / wave - 1.);
            CAPTURE(k, indices[k], best, error);
            Index selected{};
            const V product_mac =
                (product.vectors.transpose() * dual).array().square() / target.dot(dual);
            const auto product_best = product_mac.maxCoeff(&selected);
            const double product_error = std::abs(std::sqrt(solved[selected] / 500.) / wave - 1.);
            CAPTURE(selected, product_best, product_error);
            CHECK(selected == indices[k]);
            CHECK(product_best > (count == 16 ? .99 : .9));
            if (count == 16)
                CHECK(product_error < .004);
            CHECK(best > (count == 16 ? .99 : .9));
            CHECK(error < previous[k]);
            if (count == 16)
                CHECK(error < .004);
            previous[k] = error;
        }
        CHECK(indices[0] < indices[1]);
        CHECK(indices[1] < indices[2]);
    }
}
} // namespace pg_mixed
