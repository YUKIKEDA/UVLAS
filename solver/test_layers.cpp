#include "shell.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>

namespace {
using namespace uvlas;
using Matrix6 = Eigen::Matrix<double, 6, 6>;
using Layers = std::initializer_list<std::pair<int, int>>;

void check(bool condition, const char* message) {
    if (!condition)
        throw std::runtime_error(message);
}

Plate plate(Layers layers) {
    Plate p{1, 1, .05, .08, .002, 0, 0, 0};
    for (auto [angle, microns] : layers)
        p.layers.push_back({microns * 1e-6, angle * std::numbers::pi / 180, 1600, 130e9, 10e9, 8e9,
                            .25, 0, 0, 5e9, 4e9, 3e9});
    return p;
}

// Closed forms for 0, 90 and +/-45 degrees. Setting nu13=nu23=0 makes
// the restriction of the 3D tangent to these modes equal to plane stress.
Eigen::Matrix3d reduced(int angle) {
    constexpr double d = 1 - .25 * .25 / 13;
    constexpr double a = 130e9 / d, b = 2.5e9 / d, c = 10e9 / d, g = 5e9;
    if (angle == 0 || angle == 90)
        return Eigen::Matrix3d{{angle == 0 ? a : c, b, 0}, {b, angle == 0 ? c : a, 0}, {0, 0, g}};
    check(std::abs(angle) == 45, "unsupported reference angle");
    constexpr double t = (a + 2 * b + c) / 4;
    const double s = (a - c) / 4 * (angle / 45.);
    return Eigen::Matrix3d{{t + g, t - g, s}, {t - g, t + g, s}, {s, s, (a - 2 * b + c) / 4}};
}

Matrix6 analytical(Layers layers) {
    Matrix6 ref = Matrix6::Zero();
    double z = -.001;
    for (auto [angle, microns] : layers) {
        const auto q = reduced(angle);
        const double end = z + microns * 1e-6;
        ref.topLeftCorner<3, 3>() += (end - z) * q;
        ref.topRightCorner<3, 3>() += (end * end - z * z) / 2 * q;
        ref.bottomRightCorner<3, 3>() += (end * end * end - z * z * z) / 3 * q;
        z = end;
    }
    ref.bottomLeftCorner<3, 3>() = ref.topRightCorner<3, 3>();
    return ref;
}
// Column order: ex, ey, gamma_xy, kx, ky, kxy (engineering twist).
// Nodal rows are Cartesian vectors r, d, b for 1, zeta, zeta^2.
Eigen::Matrix<double, 81, 6> modes(double a, double b, double h) {
    Eigen::Matrix<double, 81, 6> V = Eigen::Matrix<double, 81, 6>::Zero();
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double x = a * (i - 1) / 2, y = b * (j - 1) / 2;
            const int r = 9 * (3 * i + j);
            V(r, 0) = x;
            V(r + 1, 1) = y;
            V(r, 2) = y / 2;
            V(r + 1, 2) = x / 2;
            V(r + 2, 3) = -x * x / 2;
            V(r + 2, 4) = -y * y / 2;
            V(r + 2, 5) = -x * y / 2;
            V(r + 3, 3) = h * x / 2;
            V(r + 4, 4) = h * y / 2;
            V(r + 3, 5) = h * y / 4;
            V(r + 4, 5) = h * x / 4;
        }
    return V;
}

Matrix6 response(Layers layers, int order = 5) {
    const auto p = plate(layers);
    const auto state = assemble(p, reference(p), order);
    check(state.energy == 0 && state.internal.isZero(0), "undeformed stack");
    const auto v = modes(p.chord, p.span, p.thickness);
    return v.transpose() * state.tangent * v / (p.chord * p.span);
}

double discrepancy(const Matrix6& actual, const Matrix6& ref) {
    check(actual.allFinite(), "nonfinite ABD");
    double error = 0;
    for (int i = 0; i < 6; ++i)
        for (int j = 0; j < 6; ++j)
            error = std::max(error,
                             std::abs(actual(i, j) - ref(i, j)) / std::sqrt(ref(i, i) * ref(j, j)));
    return error;
}

void laminate() {
    const Layers cross{{0, 1000}, {90, 1000}}, symmetric{{0, 500}, {90, 1000}, {0, 500}},
        plus{{45, 2000}}, minus{{-45, 2000}}, mixed{{0, 400}, {45, 800}, {90, 500}, {-45, 300}},
        reverse{{-45, 300}, {90, 500}, {45, 800}, {0, 400}},
        split{{0, 400}, {45, 300}, {45, 500}, {90, 500}, {-45, 300}};
    double error = 0;
    for (const auto& layers : {cross, symmetric, plus, minus, mixed, reverse, split})
        for (const int order : {5, 6})
            error = std::max(error, discrepancy(response(layers, order), analytical(layers)));
    std::cout << "max normalized ABD error " << error << '\n';
    check(error < 1e-9, "membrane, bending or coupling stiffness");
    Matrix6 flipped = response(reverse);
    flipped.topRightCorner<3, 3>() *= -1;
    flipped.bottomLeftCorner<3, 3>() *= -1;
    check(discrepancy(flipped, response(mixed)) < 1e-9, "reversed coupling");
    check(discrepancy(response(split), response(mixed)) < 1e-9, "layer split");
    check(discrepancy(response(reverse), analytical(mixed)) > .1,
          "wrong layer order went unnoticed");
    check(discrepancy(response(minus), analytical(plus)) > .1,
          "wrong material angle went unnoticed");
}

void layer_mass() {
    auto p = plate({{0, 1000}, {90, 1000}});
    p.layers[1].density = 2400;
    const auto m = mass(p);
    // Integrated r/d inertia contains the odd moment of density in zeta.
    Eigen::VectorXd r = Eigen::VectorXd::Zero(81), d = r;
    for (int i = 0; i < 81; i += 9) {
        r[i] = 1;
        d[i + 3] = 1;
    }
    const double volume = p.chord * p.span * p.thickness;
    check(std::abs(r.dot(m * r) / volume - 2000) < 1e-9 &&
              std::abs(r.dot(m * d) / volume - 200) < 1e-9,
          "density moments");
}

void nonlinear() {
    const Plate p{1, 1, .05, .08, .002, 10e9, .25, 1200};
    Plate stack = p;
    stack.layers = {{.0007, .66, 1200, 10e9, 10e9, 10e9, .25, .25, .25, 4e9, 4e9, 4e9},
                    {.0013, -.31, 1200, 10e9, 10e9, 10e9, .25, .25, .25, 4e9, 4e9, 4e9}};
    Points u(27, 3), v(27, 3);
    for (int i = 0; i < u.size(); ++i) {
        u.data()[i] = 1e-5 * std::sin(2.3 * i);
        v.data()[i] = 1e-4 * std::cos(.37 * i);
    }
    const auto homogeneous = assemble_displacement(p, u);
    const auto iso = assemble_displacement(stack, u);
    check(std::abs(iso.energy / homogeneous.energy - 1) < 1e-12 &&
              (iso.internal - homogeneous.internal).norm() < 1e-12 * homogeneous.internal.norm() &&
              (iso.tangent - homogeneous.tangent).norm() < 1e-12 * homogeneous.tangent.norm(),
          "isotropic limit");
    auto mixed = plate({{45, 1200}, {0, 800}});
    mixed.layers.front().nu13 = .16;
    mixed.layers.front().nu23 = .29;
    const auto state = assemble_displacement(mixed, u);
    constexpr double h = 1e-5;
    const auto plus = assemble_displacement(mixed, u + h * v),
               minus = assemble_displacement(mixed, u - h * v);
    const Eigen::VectorXd action =
        state.tangent * Eigen::Map<const Eigen::VectorXd>(v.data(), v.size());
    const Points derivative = (plus.internal - minus.internal) / (2 * h);
    const double work = (state.internal.array() * v.array()).sum();
    check(std::abs((plus.energy - minus.energy) / (2 * h) - work) < 1e-8 * std::abs(work),
          "energy derivative");
    check((derivative - Eigen::Map<const Points>(action.data(), 27, 3)).norm() <
              1e-8 * action.norm(),
          "stress derivative");
}

void invalid() {
    const auto reject = [](auto modify) {
        auto p = plate({{0, 1000}, {90, 1000}});
        modify(p.layers.back());
        try {
            (void)reference(p);
        } catch (const std::invalid_argument&) {
            return;
        }
        throw std::runtime_error("invalid layer accepted");
    };
    reject([](Layer& layer) { layer.angle = std::numeric_limits<double>::infinity(); });
    reject([](Layer& layer) { layer.nu23 = std::numeric_limits<double>::quiet_NaN(); });
    reject([](Layer& layer) { layer.nu12 = 4.; });
    reject([](Layer& layer) { layer.thickness = 0.; });
    reject([](Layer& layer) { layer.thickness = .00101; });
    reject([](Layer& layer) { layer.g13 = -1.; });
    reject([](Layer& layer) { layer.e3 = 0.; });
    reject([](Layer& layer) { layer.density = 0.; });
}
} // namespace

int main() {
    try {
        laminate();
        layer_mass();
        nonlinear();
        invalid();
    } catch (const std::exception& err) {
        std::cerr << err.what() << '\n';
        return 1;
    }
}
