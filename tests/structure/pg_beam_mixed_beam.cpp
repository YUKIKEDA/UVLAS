#include "pg_beam_mixed.hpp"

#include <Eigen/Geometry>

#include <numbers>
#include <stdexcept>

namespace pg_mixed {
namespace {
using Transform = Eigen::Matrix4d;
using Six = Eigen::Matrix<double, 6, 1>;
struct Jet {
    Transform value = Transform::Zero();
    std::array<Transform, 6> first{};
    std::array<Transform, 36> second{};
    Jet() {
        first.fill(Transform::Zero());
        second.fill(Transform::Zero());
    }
};
Six extract(const Transform& a) {
    Six result;
    result << a(0, 3), a(1, 3), a(2, 3), a(2, 1), a(0, 2), a(1, 0);
    return result;
}
} // namespace
void beam(const Triple& p, const Rotation& rotation, M& tangent, V& residual) {
    Jet x;
    x.value.topLeftCorner<3, 3>() = rotation - Rotation::Identity();
    x.value.topRightCorner<3, 1>() = p;
    if (x.value.topLeftCorner<3, 3>().norm() > .5 || p.norm() > 2)
        throw std::runtime_error("Outside logarithm test range");
    std::array<Rotation, 3> axes{};
    for (std::size_t i = 0; i < 3; ++i) {
        x.first[i](static_cast<Eigen::Index>(i), 3) = 1;
        axes[i] = Rotation::Zero();
        for (Eigen::Index j = 0; j < 3; ++j)
            axes[i].col(j) = Triple::Unit(static_cast<Eigen::Index>(i)).cross(Triple::Unit(j));
        x.first[i + 3].topLeftCorner<3, 3>() = rotation * axes[i];
    }
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j)
            x.second[6 * (i + 3) + j + 3].topLeftCorner<3, 3>() =
                .5 * rotation * (axes[i] * axes[j] + axes[j] * axes[i]);
    // Direct log(I+X) on SE(3), differentiated twice in the right chart.
    Jet log;
    for (int k = 80; k > 0; --k) {
        log.value.diagonal().array() += (k % 2 == 1 ? 1. : -1.) / k;
        for (std::size_t i = 0; i < 6; ++i)
            for (std::size_t j = 0; j < 6; ++j) {
                auto& h = log.second[6 * i + j];
                h = x.second[6 * i + j] * log.value + x.first[i] * log.first[j] +
                    x.first[j] * log.first[i] + x.value * h;
            }
        for (std::size_t i = 0; i < 6; ++i)
            log.first[i] = x.first[i] * log.value + x.value * log.first[i];
        log.value = x.value * log.value;
    }
    Six strain = extract(log.value);
    strain[0] -= 1;
    const double bending = 1000 * .05 * .05 / (4 * std::numbers::pi);
    Six stiffness;
    stiffness << 50., 125. / 6, 125. / 6, bending, bending, bending;
    const Six force = stiffness.cwiseProduct(strain);
    for (std::size_t i = 0; i < 6; ++i) {
        const auto a = static_cast<Eigen::Index>(i);
        const Six di = extract(log.first[i]);
        residual[a] = force.dot(di);
        for (std::size_t j = 0; j < 6; ++j)
            tangent(a, static_cast<Eigen::Index>(j)) =
                di.dot(stiffness.cwiseProduct(extract(log.first[j]))) +
                force.dot(extract(log.second[6 * i + j]));
    }
}
} // namespace pg_mixed
