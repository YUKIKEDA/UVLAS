#pragma once
#include "beam_frame_reference.hpp"

#include <array>
#include <cstddef>

namespace uvlas::test::spin {
using Vector = std::array<double, 3>;
using Wrench = std::array<double, 6>;
using frame::Matrix;

inline Vector cross(const Vector& x, const Vector& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}

// Both independent parameters shift time. The mixed coefficient is
// the second derivative, including the centripetal term.
inline Matrix pose(const Vector& x, const std::array<double, 9>& rotation, const Vector& speed,
                   const Vector& spin, const Vector& a, const Vector& alpha) {
    Matrix result{};
    result[3][3].value = 1.;
    for (std::size_t i = 0; i < 3; ++i) {
        result[i][3] = {x[i], speed[i], speed[i], a[i]};
        const Vector axis{rotation[i], rotation[3 + i], rotation[6 + i]};
        const auto rate = cross(spin, axis);
        const auto tangential = cross(alpha, axis);
        const auto normal = cross(spin, rate);
        for (std::size_t j = 0; j < 3; ++j)
            result[j][i] = {axis[j], rate[j], rate[j], tangential[j] + normal[j]};
    }
    return result;
}

struct Balance {
    Wrench reaction{};
    double inertia_work{};
};

// Newton-Euler balance about the fixed world origin. All input inertias
// are central principal moments in the material frame.
inline Balance body(const Matrix& r, double mass, const Vector& inertia, double eccentricity) {
    Vector x{}, force{}, angular{}, acceleration{}, momentum{};
    for (std::size_t i = 0; i < 3; ++i) {
        x[i] = r[i][3].value + eccentricity * r[i][0].value;
        force[i] = mass * (r[i][3].dv + eccentricity * r[i][0].dv - (i == 1 ? 2. : 0.));
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        for (std::size_t n = 0; n < 3; ++n) {
            angular[i] += r[n][k].value * r[n][j].d;
            acceleration[i] += r[n][k].value * r[n][j].dv + r[n][k].d * r[n][j].d;
        }
        momentum[i] = inertia[i] * angular[i];
    }
    const auto gyro = cross(angular, momentum);
    const auto lever = cross(x, force);
    constexpr Vector shift{1., 2., -1.}, turn{1., -1., 2.};
    const auto orbit = cross(turn, x);
    Balance out{};
    for (std::size_t i = 0; i < 3; ++i) {
        double moment{};
        for (std::size_t j = 0; j < 3; ++j)
            moment += r[i][j].value * (inertia[j] * acceleration[j] + gyro[j]);
        out.reaction[i] = force[i];
        out.reaction[i + 3] = moment + lever[i];
        out.inertia_work +=
            (force[i] + (i == 1 ? 2. * mass : 0.)) * (shift[i] + orbit[i]) + moment * turn[i];
    }
    return out;
}

// Integrate each 0.5 m member by 8-point Gauss-Legendre quadrature.
// The 0.1 m and 0.2 m sides lie along local y and z, respectively.
inline Wrench distributed(const std::array<Matrix, 4>& ends, int panels) {
    constexpr Vector inertia{.046 * (.01 + .04) / 12, .046 * .04 / 12, .046 * .01 / 12};
    constexpr std::array nodes{.1834346424956498, .5255324099163290, .7966664774136267,
                               .9602898564975362};
    constexpr std::array weights{.3626837833783620, .3137066458778873, .2223810344533745,
                                 .1012285362903763};
    Wrench result{};
    for (std::size_t i = 0; i < 4; i += 2)
        for (int p = 0; p < panels; ++p)
            for (std::size_t j = 0; j < nodes.size(); ++j)
                for (const int sign : {-1, 1}) {
                    const auto t = (p + .5 * (1. + sign * nodes[j])) / panels;
                    const auto point = frame::interpolate(ends[i], ends[i + 1], t);
                    const auto local = body(point, .046, inertia, 0.);
                    for (std::size_t k = 0; k < 6; ++k)
                        result[k] += .25 * weights[j] * local.reaction[k] / panels;
                }
    return result;
}

inline double inferred_work(const Matrix& tip, const Wrench& residual) {
    constexpr Vector shift{1., 2., -1.}, turn{1., -1., 2.};
    Vector x{};
    for (std::size_t i = 0; i < 3; ++i)
        x[i] = tip[i][3].value + .1 * tip[i][0].value;
    double result = .02 * (shift[1] + cross(turn, x)[1]);
    for (std::size_t i = 0; i < 3; ++i)
        result += shift[i] * residual[i] + turn[i] * residual[i + 3];
    return result;
}
} // namespace uvlas::test::spin
