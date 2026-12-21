#include "shell.hpp"

#include <Eigen/Dense>

#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using namespace uvlas;
using Matrix = Eigen::Matrix3d;

void check(bool ok, const char* msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
template <class Error, class Call>
void reject(Call call) {
    try {
        call();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("invalid shell accepted");
}

// X=(x,(1+x)y,x^2+h*(zeta/2+zeta^2/20)). Relative volume factor
// (1+x)*(1+zeta/5) depends both on element number and layer.
Plate curved() {
    Plate p{2, 1, .2, .06, .004, 1e8, .25, 1000};
    p.layers = {{.001, 0, 1000, 10e9, 8e9, 6e9, 0, 0, 0, 3e9, 2e9, 1e9},
                {.003, std::numbers::pi / 2, 2000, 10e9, 8e9, 6e9, 0, 0, 0, 3e9, 2e9, 1e9}};
    auto q = reference(p);
    for (Eigen::Index i = 0; i < q.rows(); i += 3) {
        const double x = q(i, 0);
        q(i, 1) *= 1 + x;
        q(i, 2) = x * x;
        q(i + 2, 2) = p.thickness / 20;
    }
    p.geometry = q;
    return p;
}

void rigid_and_mass() {
    const auto p = curved();
    const auto x = reference(p);
    const Matrix rotation =
        Eigen::AngleAxisd(.7, Eigen::Vector3d(2, 3, -1).normalized()).toRotationMatrix();
    Points q = x * rotation.transpose();
    Eigen::VectorXd shift = Eigen::VectorXd::Zero(x.size());
    for (Eigen::Index i = 0; i < x.rows(); i += 3) {
        q.row(i) += Eigen::RowVector3d(.1, -.05, .2);
        shift[3 * i] = 1;
    }
    const auto result = assemble(p, q);
    const auto stress = layer_stress(p, q - x, 1, 0, .38, -.4, 1, .26);
    check(result.energy < 1e-22 && result.internal.norm() < 1e-6 && stress.global.norm() < 1e-3,
          "rigid motion on curved reference");
    // Integral over zeta in [-1,-.5] is 0.2125 of the whole thickness.
    const double expected = p.chord * p.span * p.thickness * 1.1 * (.2125 * 1000 + .7875 * 2000);
    check(std::abs(shift.dot(mass(p) * shift) / expected - 1) < 1e-12, "curved mass");
}

void eigenstrain() {
    auto p = curved();
    p.layers[0].initial = {.001, .002, .003, -.004, .005, -.006};
    p.layers[1].initial = {.005, 0, 0, 0, 0, 0};
    const auto x = reference(p);
    constexpr double e = .0202;
    const Points u = .02 * x;
    const auto below = layer_stress(p, u, 1, 0, 0, 0, 0, 1);
    const auto above = layer_stress(p, u, 1, 0, 0, 0, 1, -1);
    const Matrix bottom{{10e9 * (e - .001), 24e6, -20e6},
                        {24e6, 8e9 * (e - .002), 12e6},
                        {-20e6, 12e6, 6e9 * (e - .003)}};
    const Matrix top = Eigen::Vector3d(10e9 * (e - .005), 8e9 * e, 6e9 * e).asDiagonal();
    Matrix frame;
    frame.col(0) = Eigen::Vector3d(1, .03, .3).normalized();
    frame.col(2) = Eigen::Vector3d(-.3, 0, 1).normalized();
    frame.col(1) = frame.col(2).cross(frame.col(0));
    const Matrix rotated = frame * Matrix{{0, -1, 0}, {1, 0, 0}, {0, 0, 1}};
    check((below.material - bottom).norm() < 1e-4 && (above.material - top).norm() < 1e-4,
          "layer stress in material axes");
    check((below.global - frame * bottom * frame.transpose()).norm() < 1e-4 &&
              (above.global - rotated * top * rotated.transpose()).norm() < 1e-4,
          "layer stress in global axes");
    const Matrix first{{e - .001, .004, -.005}, {.004, e - .002, .006}, {-.005, .006, e - .003}};
    const double w1 = .5 * bottom.cwiseProduct(first).sum();
    const double w2 = .5 * ((e - .005) * top(0, 0) + e * (top(1, 1) + top(2, 2)));
    const auto state = assemble_displacement(p, u);
    const double energy = p.chord * p.span * p.thickness * 1.1 * (.2125 * w1 + .7875 * w2);
    check(std::abs(state.energy / energy - 1) < 1e-12, "initial strain energy");
    Points v(x.rows(), 3);
    for (Eigen::Index i = 0; i < v.size(); ++i)
        v.data()[i] = .001 * std::sin(1.8 * static_cast<double>(i));
    constexpr double h = 1e-6;
    const auto plus = assemble_displacement(p, u + h * v),
               minus = assemble_displacement(p, u - h * v);
    const Points derivative = (plus.internal - minus.internal) / (2 * h);
    const Eigen::VectorXd action =
        state.tangent * Eigen::Map<const Eigen::VectorXd>(v.data(), v.size());
    const double work = (state.internal.array() * v.array()).sum();
    check(std::abs((plus.energy - minus.energy) / (2 * h) - work) < 2e-8 * std::abs(work),
          "energy derivative");
    check((derivative - Eigen::Map<const Points>(action.data(), x.rows(), 3)).norm() <
              1e-8 * action.norm(),
          "curved tangent");
}

// u_z = .01*h*zeta/2. At x=0 the only nonzero component of grad u is
// du_z/dZ = .01/(1+zeta/5), sensitive to the within-layer location.
void through_thickness() {
    auto p = curved();
    Points u = Points::Zero(reference(p).rows(), 3);
    for (Eigen::Index i = 1; i < u.rows(); i += 3)
        u(i, 2) = .01 * p.thickness / 2;
    const auto expected = [](double z) {
        const double g = .01 / (1 + z / 5);
        return g + .5 * g * g;
    };
    for (const double t : {-1., -.13, 1.}) {
        const auto lower = layer_stress(p, u, 0, 0, -1, -1, 0, t);
        const auto upper = layer_stress(p, u, 0, 0, -1, -1, 1, t);
        check(std::abs(lower.global(2, 2) / 6e9 - expected(-.75 + .25 * t)) < 1e-14 &&
                  std::abs(upper.global(2, 2) / 6e9 - expected(.25 + .75 * t)) < 1e-14,
              "local layer coordinate");
    }
    p.layers.clear();
    const Matrix target = Eigen::Vector3d(4e7, 4e7, 12e7).asDiagonal();
    const auto iso = layer_stress(p, u, 0, 0, -1, -1, 0, .5);
    check((iso.global - expected(.5) * target).norm() < 1e-7, "isotropic curved stress");
}

void invalid() {
    auto p = curved();
    const auto x = reference(p);
    const Points zero = Points::Zero(x.rows(), 3);
    reject<std::invalid_argument>([&] { (void)layer_stress(p, zero, 2, 0, 0, 0, 0, 0); });
    reject<std::invalid_argument>([&] { (void)layer_stress(p, zero, 0, 0, 0, 0, 2, 0); });
    reject<std::invalid_argument>([&] { (void)layer_stress(p, zero, 0, 0, 0, 0, 1, 1.1); });
    p.layers[1].initial[4] = std::numeric_limits<double>::quiet_NaN();
    reject<std::invalid_argument>([&] { (void)reference(p); });
    p = curved();
    // Positive at all five- and six-point Gauss samples, negative at zeta=-1.
    Points bad = x;
    for (Eigen::Index i = 2; i < x.rows(); i += 3)
        bad(i, 2) = .251 * p.thickness;
    reject<std::domain_error>([&] { (void)layer_stress(p, bad - x, 0, 0, 0, 0, 1, 0); });
    p.geometry = bad;
    reject<std::domain_error>([&] { (void)assemble(p, x); });
    reject<std::domain_error>([&] { (void)mass(p); });
    p.geometry = Points::Zero(3, 3);
    reject<std::invalid_argument>([&] { (void)reference(p); });
}
} // namespace

int main() {
    try {
        rigid_and_mass();
        eigenstrain();
        through_thickness();
        invalid();
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
