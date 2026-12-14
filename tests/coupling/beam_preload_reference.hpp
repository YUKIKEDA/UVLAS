#pragma once

#include <boost/multiprecision/cpp_int.hpp>

#include <array>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

namespace uvlas::test::preload {
using Q = boost::multiprecision::number<boost::multiprecision::cpp_rational_backend,
                                        boost::multiprecision::et_off>;
using Matrix = std::array<std::array<Q, 30>, 30>;
struct Reference {
    Matrix stiffness{}, mass{}, damping{};
};

// Analytic integration on the deformed straight line in material coordinates.
// The first and second variations are derived in beam-weld-preload.md.
inline void assemble(Reference& out, std::size_t element, int load_multiplier) {
    const Q young = element == 3 ? 2000000 : 1000000;
    const Q shear = young * 5 / 13, area = Q{1} / 50, density = Q{23} / 10;
    const Q length = Q{1} / 4, force = load_multiplier * (element < 2 ? 30 : 20);
    const Q chord = length * (1 + force / (young * area));
    const Q iy = Q{1} / 15000, iz = Q{1} / 60000;
    const Q twist = Q{4573633542401426LL} / Q{"100000000000000000000"};
    for (std::size_t i = 0; i < 2; ++i)
        for (std::size_t j = 0; j < 2; ++j) {
            const auto row = 6 * (element + i), col = 6 * (element + j);
            const Q sign = i == j ? 1 : -1;
            const Q weight = length * density * (i == j ? 2 : 1) / 6;
            out.stiffness[row][col] += young * area * sign / length;
            out.stiffness[row + 3][col + 3] += shear * twist * sign / length;
            out.mass[row][col] += area * weight;
            out.mass[row + 3][col + 3] += (iy + iz) * weight;
            out.damping[row][col] += sign / length;
            out.damping[row + 3][col + 3] += 4 * sign / length;
        }
    for (std::size_t axis = 1; axis <= 2; ++axis) {
        const auto rot = 6 - axis;
        const Q moment = axis == 1 ? iz : iy;
        const Q s = axis == 1 ? 1 : -1;
        const auto base = element * 6;
        const std::array index{base + axis, base + rot, base + axis + 6, base + rot + 6};
        const std::array<Q, 4> delta{-1, 0, 1, 0}, mean{0, s / 2, 0, s / 2}, turn{0, -s, 0, s};
        using Poly = std::array<Q, 3>;
        const std::array<Poly, 4> shift{Poly{1, -1, 0}, Poly{0, s * chord / 2, -s * chord / 2},
                                        Poly{0, 1, 0}, Poly{0, -s * chord / 2, s * chord / 2}};
        const std::array<Poly, 4> spin{Poly{}, Poly{1, -1, 0}, Poly{}, Poly{0, 1, 0}};
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                const auto row = index[i], col = index[j];
                const Q gamma = (delta[i] - chord * mean[i]) * (delta[j] - chord * mean[j]);
                const Q kappa = turn[i] * turn[j];
                const Q geometric = delta[i] * mean[j] + mean[i] * delta[j] -
                                    chord * mean[i] * mean[j] + chord * kappa / 12;
                out.stiffness[row][col] +=
                    (shear * area * 5 / 6 * gamma + young * moment * kappa) / length +
                    force * geometric;
                out.damping[row][col] += ((axis + 1) * gamma + (rot + 1) * kappa) / length;
                for (std::size_t k = 0; k < 3; ++k)
                    for (std::size_t l = 0; l < 3; ++l)
                        out.mass[row][col] +=
                            density * length *
                            (area * shift[i][k] * shift[j][l] + moment * spin[i][k] * spin[j][l]) /
                            (k + l + 1);
            }
    }
}

// Quarter turn about z: world translation is (-y,x,z); right-chart
// rotations still use the section axes. Apply the signed permutation
// before adding the derivatives of the three section-following forces.
inline void follow(Reference& out) {
    const auto turn = [](Matrix& matrix) {
        for (std::size_t n = 0; n < 30; n += 6) {
            for (std::size_t i = 0; i < 30; ++i) {
                std::swap(matrix[n][i], matrix[n + 1][i]);
                matrix[n][i] = -matrix[n][i];
            }
            for (auto& row : matrix) {
                std::swap(row[n], row[n + 1]);
                row[n] = -row[n];
            }
        }
    };
    turn(out.stiffness);
    turn(out.mass);
    turn(out.damping);
    // Each load points along +y. A positive section y rotation takes
    // it toward -z, and a positive section z rotation toward -x.
    constexpr std::array forces{7, 0, 6, 0, 20};
    for (std::size_t i = 0; i < forces.size(); ++i) {
        out.stiffness[6 * i][6 * i + 5] += forces[i];
        out.stiffness[6 * i + 2][6 * i + 4] += forces[i];
    }
}

// The fixed start is not a mode. Count negative pivots of the remaining
// exact rational K - x M by congruence, without using product matrices.
inline std::size_t below(const Reference& ref, const Q& x) {
    constexpr std::size_t n = 24;
    std::vector<std::array<Q, n>> a(n);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = 0; j <= i; ++j)
            a[i][j] = ref.stiffness[6 + i][6 + j] - x * ref.mass[6 + i][6 + j];
    std::size_t count{};
    for (std::size_t k = 0; k < n; ++k) {
        if (a[k][k] == 0)
            throw std::runtime_error("zero pivot in axial mode count");
        if (a[k][k] < 0)
            ++count;
        for (std::size_t i = k + 1; i < n; ++i) {
            if (a[i][k] == 0)
                continue;
            const Q ratio = a[i][k] / a[k][k];
            for (std::size_t j = k + 1; j <= i; ++j)
                a[i][j] -= ratio * a[j][k];
        }
    }
    return count;
}
} // namespace uvlas::test::preload
