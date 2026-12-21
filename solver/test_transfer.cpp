#include "transfer.hpp"

#include <Eigen/Geometry>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>

namespace {
using uvlas::Plate;
using uvlas::Points;
using uvlas::transfer;
using Vec = Eigen::Vector3d;
constexpr Plate plate{2, 3, 1.7, 4.2, 0.08, 70e9, 0.3, 2700.0};
constexpr double tolerance = 1e-11;

void check(bool ok, const char* message) {
    if (!ok)
        throw std::runtime_error(message);
}

template <class Exception, class F>
void rejects(F operation) {
    try {
        operation();
    } catch (const Exception&) {
        return;
    }
    throw std::runtime_error("invalid grid or coordinate accepted");
}

// A continuous piecewise polynomial, with kinks at two different cell boundaries.
// Sample it directly in physical coordinates, without shape functions.
Vec position(double x, double y, double z) {
    const double bend = std::max(0.0, x - 0.5) * std::max(0.0, y - 1.0 / 3.0);
    return {plate.chord * x + 0.2 * y * y + 0.05 * z * y,
            plate.span * y - 0.1 * x * x * y + 0.02 * z * z,
            0.3 * x * y + bend + 0.5 * plate.thickness * z + 0.01 * z * z * x * x * y * y};
}

Vec variation(double x, double y, double z) {
    return {y * (x + z * z), x * y * y * z, 2.0 * y + 0.5 * x * x * y * z};
}

// Recover nodal r,d,b from three through-thickness samples.
Points samples(Vec (*field)(double, double, double)) {
    Points q(3 * (2 * plate.nx + 1) * (2 * plate.ny + 1), 3);
    int row = 0;
    for (int i = 0; i <= 2 * plate.nx; ++i) {
        for (int j = 0; j <= 2 * plate.ny; ++j) {
            const double x = i / (2.0 * plate.nx), y = j / (2.0 * plate.ny);
            const Vec bottom = field(x, y, -1), middle = field(x, y, 0), top = field(x, y, 1);
            q.row(row++) = middle.transpose();
            q.row(row++) = ((top - bottom) * 0.5).transpose();
            q.row(row++) = ((top + bottom) * 0.5 - middle).transpose();
        }
    }
    return q;
}

void verify(int nx, int ny, double z, bool cosine) {
    const auto h = transfer(plate, nx, ny, z, cosine);
    const auto q = samples(position);
    const auto dq = samples(variation);
    check(h.rows() == (2 * nx + 1) * (2 * ny + 1) && h.cols() == q.rows(), "transfer dimensions");
    const Points x = h * q;
    const auto coordinate = [cosine](int point, int count) {
        const double t = point / (2.0 * count);
        return cosine ? (1.0 - std::cos(std::numbers::pi * t)) * 0.5 : t;
    };
    const Points uniform = transfer(plate, nx, ny, z) * q;
    if (cosine)
        check((x - uniform).norm() > 0.01, "cosine spacing not applied");
    else
        check((x - uniform).isZero(0), "default spacing changed");
    const Points dx = h * dq;
    Points loads(x.rows(), 3);
    const Vec origin{-0.7, 0.3, 0.2};
    Vec force = Vec::Zero(), moment = Vec::Zero();
    double work = 0;
    int row = 0;
    for (int i = 0; i <= 2 * nx; ++i) {
        for (int j = 0; j <= 2 * ny; ++j) {
            const double u = coordinate(i, nx), v = coordinate(j, ny);
            const Vec p = position(u, v, z), delta = variation(u, v, z);
            check((x.row(row).transpose() - p).norm() < tolerance, "position or orientation");
            check((dx.row(row).transpose() - delta).norm() < tolerance, "virtual displacement");
            const Vec f{0.3 + u, v - 0.2, 1 + u * v};
            loads.row(row++) = f.transpose();
            force += f;
            moment += (p - origin).cross(f);
            work += delta.dot(f);
        }
    }
    const Points back = h.transpose() * loads;
    Vec net = Vec::Zero(), torque = Vec::Zero();
    for (Eigen::Index k = 0; k < q.rows(); ++k) {
        Vec arm = q.row(k).transpose();
        const Vec f = back.row(k).transpose();
        if (k % 3 == 0) {
            arm -= origin;
            net += f;
        }
        torque += arm.cross(f);
    }
    check((net - force).norm() < tolerance * force.norm(), "net force");
    check((torque - moment).norm() < tolerance * moment.norm(), "moment at shifted origin");
    const double back_work = (dq.array() * back.array()).sum();
    check(std::abs(back_work - work) < tolerance * std::abs(work), "virtual work");
    check(std::abs(-back_work - work) > 1, "reversed load went undetected");
    check((x.row(0) - x.row(2 * ny)).norm() > 1, "span reversal went undetected");
    if (z != 0) {
        const Points wrong = transfer(plate, nx, ny, -z, cosine) * q;
        check((wrong - x).norm() > 0.01, "flipped offset went undetected");
    }
}

void invalid_inputs() {
    rejects<std::invalid_argument>([] { (void)transfer(plate, -1, 2); });
    rejects<std::invalid_argument>([] { (void)transfer(plate, 1, 0); });
    rejects<std::invalid_argument>([] { (void)transfer(plate, 1, 2, -1.1); });
    rejects<std::invalid_argument>(
        [] { (void)transfer(plate, 1, 2, std::numeric_limits<double>::quiet_NaN()); });
    rejects<std::length_error>([] { (void)transfer(plate, std::numeric_limits<int>::max(), 2); });
    auto invalid = plate;
    invalid.nx = 0;
    rejects<std::invalid_argument>([&] { (void)transfer(invalid, 1, 2); });
    invalid = plate;
    invalid.thickness = -0.1;
    rejects<std::invalid_argument>([&] { (void)transfer(invalid, 1, 2); });
    invalid = plate;
    invalid.ny = std::numeric_limits<int>::max();
    rejects<std::length_error>([&] { (void)transfer(invalid, 1, 2); });
}
} // namespace

int main() {
    try {
        for (double z : {-1.0, -0.375, 0.0, 0.625, 1.0}) {
            for (bool cosine : {false, true}) {
                verify(3, 5, z, cosine);
                verify(1, 2, z, cosine);
                verify(2, 3, z, cosine);
            }
        }
        invalid_inputs();
        std::cout << "Transfer: 30 grid/spacing/offset cases and invalid inputs passed\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
