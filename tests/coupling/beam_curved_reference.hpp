#pragma once

#include "beam_preload_reference.hpp"

#include <boost/multiprecision/cpp_dec_float.hpp>

#include <array>
#include <cstddef>
#include <stdexcept>
#include <vector>

namespace uvlas::test::curved {

// Independent boundary-value problem for the body displacement field.
// No finite perturbations or product element operators are used.
using Real = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<50>,
                                           boost::multiprecision::et_off>;
template <std::size_t N>
using Rows = std::array<std::array<Real, N>, 6>;
using Field = Rows<12>;
using Map = Rows<6>;
constexpr std::size_t order = 48;

template <std::size_t N>
Rows<N> advance(const Map& generator, const Rows<N>& input, std::size_t divisor) {
    Rows<N> result{};
    for (std::size_t i = 0; i < 6; ++i)
        for (std::size_t k = 0; k < 6; ++k) {
            if (generator[i][k] == 0)
                continue;
            for (std::size_t j = 0; j < N; ++j)
                result[i][j] += generator[i][k] * input[k][j] / divisor;
        }
    return result;
}

// With constant unknown integrated strain variation B, the body field
// follows H' = A H + B. F maps H'(0) to H(1)-H(0).
inline Field initial_rate(const Map& generator, Field jump) {
    Map integral{};
    for (std::size_t i = 0; i < 6; ++i)
        integral[i][i] = 1;
    auto term = integral;
    for (std::size_t k = 2; k <= order; ++k) {
        term = advance(generator, term, k);
        for (std::size_t i = 0; i < 6; ++i)
            for (std::size_t j = 0; j < 6; ++j)
                integral[i][j] += term[i][j];
    }
    // For this two-axis series the pivots are bounded away from zero.
    for (std::size_t k = 0; k < 6; ++k) {
        const Real pivot = integral[k][k];
        if (abs(pivot) < Real{"0.5"})
            throw std::runtime_error("singular curved beam reference");
        for (auto& entry : integral[k])
            entry /= pivot;
        for (auto& entry : jump[k])
            entry /= pivot;
        for (std::size_t i = 0; i < 6; ++i) {
            if (i == k)
                continue;
            const Real weight = integral[i][k];
            for (std::size_t j = 0; j < 6; ++j)
                integral[i][j] -= weight * integral[k][j];
            for (std::size_t j = 0; j < 12; ++j)
                jump[i][j] -= weight * jump[k][j];
        }
    }
    return jump;
}

inline Field boundary(std::size_t end, std::size_t axis, const Real& angle) {
    Field value{};
    const auto offset = 6 * end;
    for (std::size_t k = 0; k < 6; ++k)
        value[k][offset + k] = 1;
    const auto u = (axis + 1) % 3, v = (axis + 2) % 3;
    value[u][offset + u] = value[v][offset + v] = cos(angle);
    value[u][offset + v] = sin(angle);
    value[v][offset + u] = -sin(angle);
    return value;
}

inline preload::Q rational(const Real& x) {
    using boost::multiprecision::cpp_int;
    return preload::Q((x * Real{"1e30"}).convert_to<cpp_int>()) /
           preload::Q{"1000000000000000000000000000000"};
}

inline void assemble(preload::Reference& result, std::size_t element, std::size_t axis) {
    const Real length{"0.25"}, angle{"1.125"}, young{1000000}, shear = young * 5 / 13;
    const Real area{"0.02"}, iy = Real{1} / 15000, iz = Real{1} / 60000;
    const Real torsion{"4.573633542401426e-5"}, density{"2.3"};
    const std::array<Real, 6> law{young * area,    shear * area * 5 / 6, shear * area * 5 / 6,
                                  shear * torsion, young * iy,           young * iz};
    const std::array<Real, 6> inertia{area, area, area, iy + iz, iy, iz};
    const Real moment = axis == 1 ? 300 : 75;
    // A = -ad_(L e_x, angle e_axis)
    const auto u = (axis + 1) % 3, v = (axis + 2) % 3;
    Map generator{};
    generator[u][v] = generator[3 + u][3 + v] = angle;
    generator[v][u] = generator[3 + v][3 + u] = -angle;
    generator[1][5] = length;
    generator[2][4] = -length;
    const auto first = boundary(0, axis, angle * element);
    const auto last = boundary(1, axis, angle * (element + 1));
    Field jump{};
    for (std::size_t k = 0; k < 6; ++k)
        for (std::size_t i = 0; i < 12; ++i)
            jump[k][i] = last[k][i] - first[k][i];
    std::vector<Field> h(order + 1);
    h[0] = first;
    h[1] = initial_rate(generator, jump);
    Field strain = h[1], mean{};
    const auto drift = advance(generator, first, 1);
    for (std::size_t n = 2; n <= order; ++n)
        h[n] = advance(generator, h[n - 1], n);
    for (std::size_t k = 0; k < 6; ++k)
        for (std::size_t i = 0; i < 12; ++i) {
            strain[k][i] -= drift[k][i];
            for (std::size_t n = 0; n <= order; ++n)
                mean[k][i] += h[n][k][i] / (n + 1);
        }
    const auto cross = [&](const Field& a, std::size_t i, const Field& b, std::size_t j) {
        return a[3 + u][i] * b[3 + v][j] - a[3 + v][i] * b[3 + u][j];
    };
    for (std::size_t i = 0; i < 12; ++i)
        for (std::size_t j = 0; j < 12; ++j) {
            Real stiffness{}, mass{}, damping{};
            for (std::size_t k = 0; k < 6; ++k) {
                const auto product = strain[k][i] * strain[k][j] / length;
                stiffness += law[k] * product;
                damping += (k + 1) * product;
                for (std::size_t n = 0; n <= order; ++n) {
                    if (h[n][k][i] == 0)
                        continue;
                    Real integral{};
                    for (std::size_t m = 0; m <= order; ++m)
                        if (h[m][k][j] != 0)
                            integral += h[m][k][j] / (n + m + 1);
                    mass += inertia[k] * h[n][k][i] * integral;
                }
            }
            // Differentiate the angular boundary-value equation along
            // column j and project onto the constant moment axis.
            stiffness += moment * (cross(strain, j, mean, i) +
                                   (cross(first, j, first, i) - cross(last, j, last, i)) / 2);
            if (element == 3)
                stiffness += moment * cross(last, i, last, j) / 2;
            const auto row = 6 * element + i, col = 6 * element + j;
            result.stiffness[row][col] += rational(stiffness);
            result.mass[row][col] += rational(mass * density * length);
            result.damping[row][col] += rational(damping);
        }
}
} // namespace uvlas::test::curved
