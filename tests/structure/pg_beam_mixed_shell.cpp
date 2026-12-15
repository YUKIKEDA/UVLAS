#include "pg_beam_mixed.hpp"

#include <Eigen/LU>

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace pg_mixed {
namespace {
struct Node {
    double x, w;
};

std::vector<Node> gauss(unsigned order) {
    std::vector<Node> result;
    for (unsigned i = 0; i < order; ++i) {
        double x = std::cos(std::numbers::pi * (i + .75) / (order + .5)), derivative = 0;
        for (int update = 0; update < 12; ++update) {
            double previous = 1, current = x;
            for (unsigned k = 2; k <= order; ++k) {
                const double next = ((2 * k - 1) * x * current - (k - 1) * previous) / k;
                previous = current;
                current = next;
            }
            derivative = order * (previous - x * current) / (1 - x * x);
            x -= current / derivative;
        }
        result.push_back({x, 2 / ((1 - x * x) * derivative * derivative)});
    }
    return result;
}

double power(double x, unsigned n) {
    double y = 1;
    for (unsigned i = 0; i < n; ++i)
        y *= x;
    return y;
}
} // namespace
Rule prepare(const Model& data) {
    unsigned degree = 0;
    for (const auto& term : data.basis)
        degree = std::max({degree, term.i, term.j});
    const auto plane = gauss(2 * degree + 1), depth = gauss(5);
    const auto count = static_cast<Eigen::Index>(4 * plane.size() * plane.size() * depth.size());
    Rule rule{M::Zero(3 * count, data.reference.rows()), M::Zero(count, data.reference.rows()),
              V(count)};
    Eigen::Index point = 0;
    for (unsigned cell = 0; cell < 4; ++cell)
        for (const auto& x : plane)
            for (const auto& y : plane)
                for (const auto& z : depth) {
                    rule.weights[point] = x.w * y.w * z.w * .25 * .25 * .05;
                    auto g = rule.gradients.middleRows<3>(3 * point);
                    for (const auto& term : data.basis) {
                        if (term.cell != cell)
                            continue;
                        const auto [a, b, c] = std::array{term.i, term.j, term.k};
                        const auto u = power(x.x, a), v = power(y.x, b), w = power(.05 * z.x, c);
                        const double scale = c == 2 ? .5 : 1;
                        rule.values.row(point) += (scale * u * v * w) * term.values.transpose();
                        if (a > 0)
                            g.row(0) += (4 * a * power(x.x, a - 1) * v * w * scale) *
                                        term.values.transpose();
                        if (b > 0)
                            g.row(1) += (4 * b * u * power(y.x, b - 1) * w * scale) *
                                        term.values.transpose();
                        if (c > 0)
                            g.row(2) += (u * v * c * power(.05 * z.x, c - 1) * scale) *
                                        term.values.transpose();
                    }
                    ++point;
                }
    if (std::abs(rule.weights.sum() - .1) > 1e-13)
        throw std::runtime_error("Incorrect shell volume");
    for (Eigen::Index i = 0; i < count; ++i) {
        const Rotation ref = rule.gradients.middleRows<3>(3 * i) * data.reference;
        if (ref.isApprox(Rotation::Identity(), 1e-11))
            continue;
        throw std::runtime_error("Inconsistent physical gradients");
    }
    return rule;
}

void shell(const Rule& rule, const M& displacement, M& tangent, V& residual) {
    const M& g = rule.gradients;
    const M gradient = g * displacement;
    const auto n = displacement.rows(), count = rule.weights.size();
    M stress(3 * count, 3), product(3 * count, n);
    std::vector<Rotation> f(static_cast<std::size_t>(count)), s(f.size());
    for (Eigen::Index k = 0; k < count; ++k) {
        const auto j = static_cast<std::size_t>(k);
        f[j] = Rotation::Identity() + gradient.middleRows<3>(3 * k).transpose();
        if (!(f[j].determinant() > 0))
            throw std::runtime_error("Nonpositive Jacobian");
        s[j] = 500 * (f[j].transpose() * f[j] - Rotation::Identity());
        stress.middleRows<3>(3 * k) = rule.weights[k] * s[j] * f[j].transpose();
    }
    const M force = g.transpose() * stress;
    for (Eigen::Index i = 0; i < n; ++i)
        residual.segment<3>(6 + 3 * i) = force.row(i).transpose();
    for (Eigen::Index a = 0; a < 3; ++a)
        for (Eigen::Index b = a; b < 3; ++b) {
            for (Eigen::Index k = 0; k < count; ++k) {
                const auto j = static_cast<std::size_t>(k);
                Rotation d = 500 * f[j].row(b).transpose() * f[j].row(a);
                d.diagonal().array() += 500 * f[j].row(a).dot(f[j].row(b));
                if (a == b)
                    d += s[j];
                product.middleRows<3>(3 * k).noalias() =
                    (rule.weights[k] * d) * g.middleRows<3>(3 * k);
            }
            const M block = g.transpose() * product;
            for (Eigen::Index i = 0; i < n; ++i)
                for (Eigen::Index j = 0; j < n; ++j) {
                    tangent(6 + 3 * i + a, 6 + 3 * j + b) = block(i, j);
                    tangent(6 + 3 * j + b, 6 + 3 * i + a) = block(i, j);
                }
        }
}
} // namespace pg_mixed
