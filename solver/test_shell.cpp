#include "shell.hpp"

#include <Eigen/Dense>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>

namespace {
using uvlas::Plate;
using uvlas::Points;
constexpr Plate single{1, 1, .5, 1., .025, 1e8, .25, 2700.};

void check(bool ok, const char* text) {
    if (!ok)
        throw std::runtime_error(text);
}

template <class Error, class Test>
void reject(Test test) {
    try {
        test();
    } catch (const Error&) {
        return;
    }
    throw std::runtime_error("invalid shell accepted");
}

void element() {
    const auto p = single;
    const auto x = reference(p);
    const auto m = mass(p);
    // Exact integrals of the three Lagrange functions and thickness monomials.
    constexpr int gram[3][3] = {{4, 2, -1}, {2, 16, 2}, {-1, 2, 4}};
    const double total = p.chord * p.span * p.thickness * p.density;
    check(m.rows() == 81 && m.cols() == 81, "mass dimension");
    for (int i = 0; i < 81; ++i)
        for (int j = 0; j < 81; ++j) {
            const int row = i / 27, column = j / 27;
            const int power = i / 3 % 3 + j / 3 % 3;
            const double expected =
                i % 3 == j % 3 && power % 2 == 0
                    ? total * gram[row][column] * gram[i / 9 % 3][j / 9 % 3] / 900 / (power + 1)
                    : 0.;
            check(std::abs(m.coeff(i, j) - expected) < 1e-13 * total, "consistent mass");
        }

    Points q = x;
    q.col(0) *= 1.002;
    const auto state = assemble(p, q);
    const double stretch = 1.002;
    const double strain = (stretch * stretch - 1) / 2;
    const double mu = p.young / (2 * (1 + p.poisson));
    const double lambda = 2 * mu * p.poisson / (1 - 2 * p.poisson);
    const double modulus = 2 * mu + lambda;
    const double volume = p.span * p.chord * p.thickness;
    const double energy = volume * modulus * strain * strain / 2;
    check(std::abs(state.energy - energy) < 1e-10 * energy, "uniaxial energy");

    // Integrate the three normal tractions over all six faces.
    constexpr std::array weights{1. / 6, 4. / 6, 1. / 6};
    Points expected = Points::Zero(27, 3);
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const int n = 9 * i + 3 * j;
            const auto wx = weights[static_cast<std::size_t>(i)];
            const auto wy = weights[static_cast<std::size_t>(j)];
            expected(n, 0) = stretch * modulus * strain * p.span * p.thickness * wy * (i - 1);
            expected(n, 1) = lambda * strain * p.chord * p.thickness * wx * (j - 1);
            expected.row(n + 2) = expected.row(n) / 3;
            expected(n + 1, 2) = 2 * lambda * strain * p.chord * p.span * wx * wy;
        }
    check((state.internal - expected).norm() < 1e-10 * expected.norm(), "uniaxial tractions");
    Points direction = Points::Zero(27, 3);
    direction.col(0) = x.col(0);
    const Eigen::Map<const Eigen::VectorXd> d(direction.data(), 81);
    const double stiffness = volume * modulus * (strain + stretch * stretch);
    check(std::abs(d.dot(state.tangent * d) - stiffness) < 1e-10 * stiffness,
          "geometric stiffness");

    // A spatially nonuniform deformation exercises shear, bending and all
    // thickness coefficients. Central differences of a cubic force have an
    // exact Richardson extrapolation in real arithmetic.
    for (int i = 0; i < 81; ++i) {
        q.data()[i] += 1.e-5 * std::sin(i + 1.);
        direction.data()[i] = std::cos(2. * i + 1.);
    }
    const auto deformed = assemble(p, q);
    const auto derivative = [&](double h) -> Points {
        return (assemble(p, q + h * direction).internal - assemble(p, q - h * direction).internal) /
               (2 * h);
    };
    const Points fd = (4 * derivative(.00005) - derivative(.0001)) / 3.;
    check((deformed.tangent * d - fd.reshaped<Eigen::RowMajor>()).norm() < 1e-10 * fd.norm(),
          "deformed tangent");
    check((assemble(p, q, 6).internal - deformed.internal).norm() <
              1e-10 * deformed.internal.norm(),
          "quadrature refinement");
    Eigen::Matrix3d r;
    r << 0., -1., 0., 1., 0., 0., 0., 0., 1.;
    Points moved = x * r;
    for (int i = 0; i < 27; i += 3)
        moved.row(i) += Eigen::RowVector3d{2., -1., 3.};
    const auto rigid = assemble(p, moved);
    check(rigid.energy < 1.e-18 && rigid.internal.norm() < 1.e-6, "rigid displacement");
    const Eigen::SelfAdjointEigenSolver<Eigen::MatrixXd> eigen(
        Eigen::MatrixXd(assemble(p, x).tangent));
    check(eigen.info() == Eigen::Success, "element eigensolve");
    const auto& values = eigen.eigenvalues();
    const double tolerance = values[80] * 1.e-11;
    check(values.head(6).cwiseAbs().maxCoeff() < tolerance && values[6] > tolerance,
          "six rigid modes");
}

void small_displacement() {
    constexpr double strain = 0x1p-60;
    const auto p = single;
    const auto initial = reference(p);
    Points u = Points::Zero(initial.rows(), 3);
    u.col(0) = strain * initial.col(0);
    const Points rounded = initial + u;
    check((rounded - initial).isZero(0.), "sub-ulp test setup");
    const auto result = assemble_displacement(p, u);
    const double modulus = p.young * (1 - p.poisson) / ((1 + p.poisson) * (1 - 2 * p.poisson));
    const double force = modulus * strain * p.span * p.thickness;
    const double energy = .5 * force * p.chord * strain;
    double traction = 0;
    for (int j = 0; j < 3; ++j)
        traction += result.internal(18 + 3 * j, 0);
    check(std::abs(traction - force) < 1.e-12 * force, "small displacement traction");
    check(std::abs(result.energy - energy) < 1.e-12 * energy, "small displacement energy");
    reject<std::invalid_argument>([&] { (void)assemble_displacement(p, Points{}); });
    u(1, 1) = std::numeric_limits<double>::infinity();
    reject<std::invalid_argument>([&] { (void)assemble_displacement(p, u); });
}

void orientation() {
    auto p = single;
    const auto x = reference(p);
    auto flipped = x;
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) {
            const double xi = i - 1.;
            flipped(9 * i + 3 * j, 0) = xi - .525 * xi * xi;
        }
    // 1-1.05 xi is positive at all five Gauss points and negative at xi=1.
    reject<std::domain_error>([&] { (void)assemble(p, flipped); });
    for (const double bias : {.05, -.01}) {
        auto interior = x;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j < 3; ++j) {
                const double t = i - 1.25;
                interior(9 * i + 3 * j, 1) *= t * t + bias;
            }
        if (bias > 0)
            (void)assemble(p, interior);
        else
            reject<std::domain_error>([&] { (void)assemble(p, interior); });
    }
    flipped(0, 0) = std::numeric_limits<double>::quiet_NaN();
    reject<std::invalid_argument>([&] { (void)assemble(p, flipped); });
    reject<std::invalid_argument>([&] { (void)assemble(p, x, 1); });
    p.poisson = .5;
    reject<std::invalid_argument>([&] { (void)reference(p); });
    p = single;
    p.nx = std::numeric_limits<int>::max();
    reject<std::length_error>([&] { (void)reference(p); });
}

int tip(const Plate& p, int i) {
    return 3 * (i * (2 * p.ny + 1) + 2 * p.ny);
}

void cantilever() {
    constexpr Plate p{1, 4, .5, 1., .02, 1.e8, 0., 2700.};
    const auto initial = reference(p);
    Points u = Points::Zero(initial.rows(), 3);
    constexpr double strain = .001;
    const double force = p.young * strain * (1 + strain / 2) * (1 + strain) * p.chord * p.thickness;
    Points load = Points::Zero(u.rows(), 3);
    for (int i = 0; i < 3; ++i) {
        load(tip(p, i), 1) = force * (i == 1 ? 4 : 1) / 6;
        load(tip(p, i) + 2, 1) = load(tip(p, i), 1) / 3;
    }
    for (int k = 0; k < 5; ++k)
        u += correction(p, assemble_displacement(p, u), load);
    const auto state = assemble_displacement(p, u);
    const Points q = initial + u;
    Points residual = state.internal - load;
    Eigen::RowVector3d reaction = Eigen::RowVector3d::Zero();
    for (int i = 0; i < 3; ++i) {
        const int root = 3 * i * (2 * p.ny + 1);
        reaction += residual.row(root);
        residual.middleRows(root, 3).setZero();
    }
    check(residual.norm() < force * 1e-9, "original equilibrium");
    check((reaction + Eigen::RowVector3d{0., force, 0.}).norm() < force * 1e-9, "support reaction");
    check(std::abs(q(tip(p, 1), 1) - p.span * (1 + strain)) < 1.e-12, "axial extension");
    auto bad = state;
    bad.tangent.setZero();
    reject<std::runtime_error>([&] { (void)correction(p, bad, load); });
    std::cout << "axial force " << force << " reaction " << reaction << " free residual "
              << residual.norm() << '\n';
}

double bending(double h, int ny) {
    const Plate p{1, ny, .5, 1., h, 1.e8, 0., 2700.};
    const auto q = reference(p);
    const auto state = assemble(p, q);
    const double rigidity = p.young * p.chord * h * h * h / 12;
    Points load = Points::Zero(q.rows(), 3);
    // Uniform pure end couple, exact linear bending displacement z=y^2/2.
    for (int i = 0; i < 3; ++i)
        load(tip(p, i) + 1, 1) = -2 * rigidity / h * (i == 1 ? 4 : 1) / 6;
    const auto pure = correction(p, state, load);
    const double pure_ratio = 2 * pure(tip(p, 1), 2) / (p.span * p.span);
    check(std::abs(pure_ratio - 1) < 1.e-5, "thin bending patch");

    // A uniform end shear requires a cubic deflection in the thin limit.
    // Normalize by the Kirchhoff tip deflection for nu=0.
    load.setZero();
    for (int i = 0; i < 3; ++i) {
        load(tip(p, i), 2) = (i == 1 ? 4. : 1.) / 6;
        load(tip(p, i) + 2, 2) = load(tip(p, i), 2) / 3;
    }
    const auto shear = correction(p, state, load);
    const double ratio = 3 * rigidity * shear(tip(p, 1), 2) / (p.span * p.span * p.span);
    std::cout << "h " << h << " ny " << ny << " pure " << pure_ratio << " tip ratio " << ratio
              << '\n';
    return ratio;
}
} // namespace

int main() {
    try {
        std::cout.precision(12);
        element();
        small_displacement();
        orientation();
        cantilever();
        for (const double thickness : {.02, .002}) {
            const double coarse = bending(thickness, 2);
            const double fine = bending(thickness, 8);
            check(std::abs(fine - 1) < .01 && std::abs(fine - 1) < std::abs(coarse - 1),
                  "thin limit");
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
