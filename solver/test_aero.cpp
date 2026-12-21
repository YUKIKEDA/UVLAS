#include "aero.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace uvlas;
using Vec = Eigen::Vector3d;

void check(bool passed, const char* what) {
    if (!passed)
        throw std::runtime_error(what);
}

template <class F>
void rejected(F f) {
    try {
        f();
    } catch (const std::logic_error&) {
        return;
    }
    throw std::runtime_error("invalid geometry or state accepted");
}

Points plate(int nx, int ny, const Vec& origin = Vec::Zero()) {
    Points grid((2 * nx + 1) * (2 * ny + 1), 3);
    for (int i = 0; i <= 2 * nx; ++i)
        for (int j = 0; j <= 2 * ny; ++j)
            grid.row(i * (2 * ny + 1) + j) =
                (origin + Vec{i / (2. * nx), j / (2. * ny), 0}).transpose();
    return grid;
}

// Independent finite-wire expression in axial distance and perpendicular offset.
Vec wire(const Vec& a, const Vec& b, const Vec& x) {
    const Vec axis = (b - a).normalized();
    const double u = axis.dot(x - a), v = axis.dot(x - b);
    const Vec h = x - a - axis * u;
    if (h.squaredNorm() == 0 && u * v > 0)
        return Vec::Zero();
    return axis.cross(h) *
           ((u / (x - a).norm() - v / (x - b).norm()) / (4 * std::numbers::pi * h.squaredNorm()));
}

void square() {
    std::array<Vec, 4> ring{Vec{-1, -1, 0}, Vec{1, -1, 0}, Vec{1, 1, 0}, Vec{-1, 1, 0}};
    const Vec expected{0, 0, std::sqrt(2.) / std::numbers::pi};
    check((ring_velocity(ring, Vec::Zero()) - expected).norm() < 1e-14, "square induction");
    std::reverse(ring.begin(), ring.end());
    check((ring_velocity(ring, Vec::Zero()) + expected).norm() < 1e-14, "reversed ring");
    rejected([&] { ring_velocity(ring, {0, -1, 0}); });
}

void prescribed() {
    // docs/verification/new-solver/coupled.py: aero on [0,1]^2, 2 x 3 panels.
    // Compare the six circulations and all corner loads. Reflection in y
    // reverses the y component only. Values below use SI units.
    const auto grid = plate(2, 3);
    const Vec wind{20, 0, 1};
    const auto loads = aerodynamic(grid, 2, 3, wind, 1.225, 128);
    const std::array<double, 6> gamma{-0.7560006971949516, -0.8889317954102182,
                                      -0.7560006971949512, -0.8854189947277376,
                                      -1.0563278380024632, -0.8854189947277369};
    const std::array<Vec, 6> left{
        Vec{-0.15435014234396927, -0.23152521351595393, 3.0870028468793853},
        Vec{-0.3358403839068888, -0.04071014882842541, 6.716807678137776},
        Vec{-0.026422902412943816, -0.5026847806513236, 0.5284580482588765},
        Vec{-0.06059959444219387, -0.09305098208131019, 1.211991888843877},
        Vec{0, -0.27115956713536965, 0},
        Vec{0, -0.052340833252884744, 0}};
    check(loads.forces.rows() == grid.rows() && loads.circulation.size() == 6, "grid shape");
    check(loads.residual < 1e-12, "nonpenetration");
    for (std::size_t i = 0; i < gamma.size(); ++i)
        check(std::abs(loads.circulation[static_cast<Eigen::Index>(i)] - gamma[i]) < 1e-12,
              "circulation");
    for (int i = 0; i < 5; ++i) {
        for (int j = 0; j < 7; ++j) {
            Vec expected = Vec::Zero();
            if (i % 2 == 0 && j % 2 == 0) {
                expected = left.at(static_cast<std::size_t>(i + std::min(j, 6 - j) / 2));
                if (j > 3)
                    expected.y() = -expected.y();
            }
            check((loads.forces.row(7 * i + j).transpose() - expected).norm() < 1e-11,
                  "prescribed nodal load");
        }
    }
    const auto level = aerodynamic(grid, 2, 3, {20, 0, 0}, 1.225, 128);
    check(level.circulation.isZero(0) && level.forces.isZero(0), "level flight");
    const auto negative = aerodynamic(grid, 2, 3, {20, 0, -1}, 1.225, 128);
    check((loads.circulation + negative.circulation).norm() < 1e-12, "opposite incidence");
    check((loads.forces.col(2) + negative.forces.col(2)).norm() < 1e-11, "lift sign");
}

// Each one-panel wing with a straight wake is a single longer rectangle.
// This reference has no trailing-edge segment at all.
Vec rectangle(const Points& grid, const Vec& x, int exclude = -1) {
    const Vec a = grid.row(0).transpose(), b = grid.row(6).transpose(), c = grid.row(8).transpose(),
              d = grid.row(2).transpose();
    const Vec p = b + Vec{4, 0, 0}, q = c + Vec{4, 0, 0};
    Vec v = wire(p, q, x);
    if (exclude == 0)
        v += wire(b, p, x);
    else
        v += wire(a, p, x);
    if (exclude == 2)
        v += wire(q, c, x);
    else
        v += wire(q, d, x);
    if (exclude != 3)
        v += wire(d, a, x);
    return v;
}

void interaction() {
    const auto main = plate(1, 1), tail = plate(1, 1, {2, 0.125, 0.4});
    const std::array wings{AeroGrid{main, 1, 1}, AeroGrid{tail, 1, 1}};
    const Vec wind{20, 0, 1};
    const auto result = aerodynamic(wings, wind, 1.2, 4, EdgeVelocity::IncludeInduction);
    check(result.size() == 2, "two wings");
    const auto alone = aerodynamic(main, 1, 1, wind, 1.2, 4);
    const double g0 = result[0].circulation[0], g1 = result[1].circulation[0];
    check(std::abs(alone.circulation[0] - g0) > 1e-5, "tail feedback absent");
    for (std::size_t i = 0; i < 2; ++i) {
        const auto& own = wings[i].points;
        const auto& other = wings[1 - i].points;
        const Vec center = own.row(4).transpose();
        const double g = result[i].circulation[0], h = result[1 - i].circulation[0];
        const double no_other = wind.z() + g * rectangle(own, center).z();
        check(std::abs(no_other) > 1e-5, "insensitive to missing cross influence");
        check(std::abs(no_other + h * rectangle(other, center).z()) < 1e-12,
              "independent normal defect");
        const std::array<int, 4> indices{0, 6, 8, 2};
        Points expected = Points::Zero(9, 3);
        for (const std::size_t k : {0U, 2U, 3U}) {
            const auto a = indices[k], b = indices[(k + 1) % 4];
            const Vec x = own.row(a).transpose(), y = own.row(b).transpose();
            const Vec p = (x + y) / 2;
            const Vec v =
                wind + g * rectangle(own, p, static_cast<int>(k)) + h * rectangle(other, p);
            const Vec f = 0.6 * g * v.cross(y - x);
            expected.row(a) += f.transpose();
            expected.row(b) += f.transpose();
        }
        check((result[i].forces - expected).norm() < 1e-11,
              "midpoint self-exclusion and edge load");
    }
    const auto known = aerodynamic(wings, wind, 1.2, 4, EdgeVelocity::Prescribed);
    check((result[0].forces - known[0].forces).norm() > 1e-4, "induction not exercised");
    check(std::abs(g0 - g1) > 1e-4, "interference symmetry");
    // Reverse the span indexing only, preserving which side is the trailing edge.
    Points flipped = main;
    for (int i = 0; i < 3; ++i)
        flipped.row(3 * i).swap(flipped.row(3 * i + 2));
    const auto reverse = aerodynamic(flipped, 1, 1, wind, 1.2, 4);
    check(std::abs(reverse.circulation[0] + alone.circulation[0]) < 1e-12, "normal orientation");
    check((reverse.forces.colwise().sum() - alone.forces.colwise().sum()).norm() < 1e-11,
          "orientation-invariant load");
}

void invalid() {
    auto grid = plate(1, 1);
    const auto solve = [&] { return aerodynamic(grid, 1, 1, {20, 0, 1}, 1.2, 4); };
    rejected([&] { aerodynamic(grid, 0, 1, {20, 0, 1}, 1.2, 4); });
    rejected([&] { aerodynamic(grid, 1, 1, {20, 0, 1}, 1.2, 0); });
    rejected([&] { aerodynamic(grid, 1, 1, {20, 0, 1}, -1, 4); });
    const std::array duplicate{AeroGrid{grid, 1, 1}, AeroGrid{grid, 1, 1}};
    rejected([&] { aerodynamic(duplicate, {20, 0, 1}, 1.2, 4, EdgeVelocity::Prescribed); });
    auto piercing = plate(1, 1, {0.125, 0.125, -0.25});
    piercing.col(2) += piercing.col(1);
    const std::array crossing{AeroGrid{grid, 1, 1}, AeroGrid{piercing, 1, 1}};
    rejected([&] { aerodynamic(crossing, {20, 0, 1}, 1.2, 4, EdgeVelocity::Prescribed); });
    grid.row(6).swap(grid.row(8));
    rejected(solve);
    grid = plate(1, 1);
    grid.row(4) = grid.row(0);
    rejected(solve);
    grid(4, 0) = std::numeric_limits<double>::quiet_NaN();
    rejected(solve);
}
} // namespace

int main() {
    try {
        square();
        prescribed();
        interaction();
        invalid();
        std::cout << "G1.3 vortex, loads, interference and invalid cases passed\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
