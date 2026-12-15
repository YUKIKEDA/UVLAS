#include "pg_joint_fold.hpp"

#include <Eigen/SparseCholesky>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <map>

namespace pg_fold {
namespace {
using Point = std::array<int, 2>;
using Corners = std::array<Point, 3>;
using Nodes = std::map<Point, int>;
using Entries = std::vector<Eigen::Triplet<double>>;
using Gradient = Eigen::Vector2d;

int node(Nodes& nodes, Point p) {
    if (p[0] == 0)
        return -1;
    return nodes.try_emplace(p, 2 * static_cast<int>(nodes.size())).first->second;
}
// Integer coordinates count half steps. The map determinant cancels the
// inverse squared element length in the strain product.
void triangle(Nodes& nodes, Entries& entries, const Corners& corners) {
    std::array<int, 6> ix{};
    std::array<Gradient, 3> gradient{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto a = corners[i], b = corners[(i + 1) % 3], c = corners[(i + 2) % 3];
        ix[i] = node(nodes, a);
        ix[i + 3] = node(nodes, {(a[0] + b[0]) / 2, (a[1] + b[1]) / 2});
        gradient[i] = Gradient{(b[1] - c[1]) / 2.0, (c[0] - b[0]) / 2.0};
    }
    for (std::size_t k = 0; k < 3; ++k) {
        std::array<double, 3> l{1. / 6, 1. / 6, 1. / 6};
        l[k] = 2. / 3;
        std::array<Gradient, 6> g{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3;
            g[i] = (4 * l[i] - 1) * gradient[i];
            g[i + 3] = 4 * (l[j] * gradient[i] + l[i] * gradient[j]);
        }
        // lambda=0, mu=500 Pa. Each point carries one third of the triangle.
        constexpr auto weight = 0.2 * 500 / 6;
        for (std::size_t i = 0; i < 6; ++i)
            for (std::size_t j = 0; j < 6; ++j) {
                if (ix[i] < 0 || ix[j] < 0)
                    continue;
                for (int a = 0; a < 2; ++a)
                    for (int b = 0; b < 2; ++b) {
                        const auto value =
                            weight * (g[i][b] * g[j][a] + (a == b ? g[i].dot(g[j]) : 0));
                        if (value != 0)
                            entries.emplace_back(ix[i] + a, ix[j] + b, value);
                    }
            }
    }
}
} // namespace
double reference(int twentieths, int divisions) {
    Nodes nodes;
    Entries entries;
    const auto nx = 20 * divisions / twentieths, nz = divisions + nx / 2;
    for (int z = 0; z < nz; ++z)
        for (int x = z < divisions ? 0 : nx - divisions; x < nx; ++x) {
            const Point a{2 * x, 2 * z}, b{2 * x + 2, 2 * z}, c{2 * x + 2, 2 * z + 2},
                d{2 * x, 2 * z + 2};
            triangle(nodes, entries, {a, b, c});
            triangle(nodes, entries, {a, c, d});
        }
    const auto size = 2 * static_cast<int>(nodes.size());
    Eigen::SparseMatrix<double> k(size, size);
    k.setFromTriplets(entries.begin(), entries.end());
    Vector f = Vector::Zero(size);
    for (int i = nx - divisions; i < nx; ++i)
        for (int j = 0; j < 3; ++j)
            f[nodes.at({2 * i + j, 2 * nz})] += (j == 1 ? 4. : 1.) / (6 * divisions);
    CHECK(std::abs(f.sum() - 1) < 1e-14);
    const Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver(k);
    REQUIRE(solver.info() == Eigen::Success);
    REQUIRE(solver.vectorD().minCoeff() > 0);
    const Vector u = solver.solve(f);
    const auto residual = (k * u - f).norm() / f.norm();
    const auto tip = f.dot(u);
    CAPTURE(twentieths, divisions, tip, residual, size);
    CHECK(residual < 1e-8);
    return tip;
}
} // namespace pg_fold
