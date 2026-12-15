#pragma once

#include <boost/multiprecision/cpp_dec_float.hpp>
#include <catch2/catch_test_macros.hpp>

#include <array>
#include <cstddef>

namespace uvlas::test::weld_spectrum {

// Independent discrete pencil. Inertia of K - x M counts all eigenvalues below
// x. Condense one node at a time without using product matrices or eigenvectors.
template <unsigned Digits>
struct Reference {
    using Real = boost::multiprecision::number<boost::multiprecision::cpp_dec_float<Digits>,
                                               boost::multiprecision::et_off>;
    using Matrix = std::array<std::array<Real, 4>, 4>;
    struct Plane {
        Matrix stiffness{}, mass{};
    };
    std::size_t elements;
    const Real length, young{1000000}, shear{young / Real{"2.6"}}, density{"2.3"};
    const Real height{"0.001"}, width{"0.2"}, area{height * width};
    const Real line{density * area}, polar{area * (height * height + width * width) / 12};
    const Real torsion{"6.645658370790637867408353926e-11"};
    const Real quarter_mass, tip_mass;
    const Real body_mass, lever{"0.1"}, body_x, body_y, body_z;
    Plane weak, strong;

    explicit Reference(std::size_t n, bool particles = false, bool rigid = false)
        : elements(n),
          length(Real{1} / n),
          quarter_mass(particles ? Real{"0.00004"} : Real{}),
          tip_mass(particles ? Real{"0.00002"} : Real{}),
          body_mass(rigid ? Real{"0.00002"} : Real{}),
          body_x(rigid ? Real{"0.00000012"} : Real{}),
          body_y(rigid ? Real{"0.00000015"} : Real{}),
          body_z(rigid ? Real{"0.0000002"} : Real{}),
          weak(bending(area * height * height / 12)),
          strong(bending(area * width * width / 12)) {}

    [[nodiscard]] Plane bending(const Real& inertia) const {
        using Polynomial = std::array<Real, 3>;
        const auto half = length / 2;
        // Unit-coordinate centerline and rotation shape functions.
        const std::array y{Polynomial{1, -1, 0}, Polynomial{0, half, -half}, Polynomial{0, 1, 0},
                           Polynomial{0, -half, half}};
        const std::array r{Polynomial{}, Polynomial{1, -1, 0}, Polynomial{}, Polynomial{0, 1, 0}};
        const auto integral = [](const Polynomial& a, const Polynomial& b) {
            Real value{};
            for (std::size_t i = 0; i < 3; ++i)
                for (std::size_t j = 0; j < 3; ++j)
                    value += a[i] * b[j] / (i + j + 1);
            return value;
        };
        const auto strain = [&](std::size_t i) { return y[i][1] / length - r[i][0]; };
        const std::array<Real, 4> quarter{Real{3} / 4, 3 * length / 32, Real{1} / 4,
                                          -3 * length / 32};
        Plane out;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                out.mass[i][j] = length * (line * integral(y[i], y[j]) +
                                           density * inertia * integral(r[i], r[j]));
                out.mass[i][j] += quarter_mass * quarter[i] * quarter[j];
                if (i == 2 && j == 2)
                    out.mass[i][j] += tip_mass;
                out.stiffness[i][j] = length * shear * area * 5 / 6 * strain(i) * strain(j) +
                                      young * inertia * r[i][1] * r[j][1] / length;
            }
        return out;
    }
    [[nodiscard]] std::size_t rod(const Real& x, const Real& elastic, const Real& mass,
                                  bool axial = false) const {
        const Real a = elastic / length - x * mass * length / 3,
                   b = -elastic / length - x * mass * length / 6;
        const Real left = axial ? a - x * quarter_mass * 9 / 16 : a;
        const Real right = axial ? a - x * (quarter_mass / 16 + tip_mass) : a;
        const Real adjacent = axial ? b - x * quarter_mass * 3 / 16 : b;
        Real correction{};
        std::size_t count{};
        for (std::size_t i = 1; i <= elements; ++i) {
            const Real pivot =
                (i == elements ? right - x * (axial ? body_mass : body_x) : left + right) -
                correction;
            if (pivot == 0)
                FAIL("singular rod pivot in reference");
            if (pivot < 0)
                ++count;
            correction = adjacent * adjacent / pivot;
        }
        return count;
    }
    [[nodiscard]] std::size_t plane(const Real& x, const Plane& data, const Real& spin) const {
        const auto a = [&](std::size_t i, std::size_t j) {
            return data.stiffness[i][j] - x * data.mass[i][j];
        };
        const auto u = a(0, 2), v = a(0, 3), w = a(1, 2), z = a(1, 3);
        Real xx{}, xy{}, yy{};
        std::size_t count{};
        for (std::size_t i = 1; i <= elements; ++i) {
            const auto diagonal = [&](std::size_t r, std::size_t c) {
                if (i != elements)
                    return a(r + 2, c + 2) + a(r, c);
                // The end body's transverse speed is displacement rate
                // plus the lever times the signed bending rate.
                const auto extra = body_mass * (r ? lever : Real{1}) * (c ? lever : Real{1}) +
                                   (r && c ? spin : Real{});
                return a(r + 2, c + 2) - x * extra;
            };
            const Real p = diagonal(0, 0) - xx, q = diagonal(0, 1) - xy, s = diagonal(1, 1) - yy;
            const Real det = p * s - q * q;
            if (det == 0)
                FAIL("singular bending pivot in reference");
            count += det < 0 ? 1U : p < 0 ? 2U : 0U;
            // B^T D^{-1} B where B = [[u,v],[w,z]].
            xx = (s * u * u - 2 * q * u * w + p * w * w) / det;
            xy = (s * u * v - q * (u * z + v * w) + p * w * z) / det;
            yy = (s * v * v - 2 * q * v * z + p * z * z) / det;
        }
        return count;
    }
    [[nodiscard]] Real particle_element_mass(std::size_t row, std::size_t column) const {
        const auto i = row % 6, j = column % 6;
        const auto a = row / 6, b = column / 6;
        if (i == 0 && j == 0) {
            const Real particle = quarter_mass * (a ? 1 : 3) * (b ? 1 : 3) / 16;
            return line * length * (a == b ? 2 : 1) / 6 + particle + (a && b ? tip_mass : Real{});
        }
        if (i == 3 && j == 3)
            return density * polar * length * (a == b ? 2 : 1) / 6;
        if ((i == 1 || i == 5) && (j == 1 || j == 5))
            return weak.mass[2 * a + (i == 5 ? 1 : 0)][2 * b + (j == 5 ? 1 : 0)];
        if ((i == 2 || i == 4) && (j == 2 || j == 4))
            return strong.mass[2 * a + (i == 4 ? 1 : 0)][2 * b + (j == 4 ? 1 : 0)] *
                   (i == j ? 1 : -1);
        return {};
    }
    [[nodiscard]] Real body_entry(std::size_t i, std::size_t j) const {
        if (i == j) {
            if (i < 3)
                return body_mass;
            if (i == 3)
                return body_x;
            return (i == 4 ? body_y : body_z) + body_mass * lever * lever;
        }
        if ((i == 1 && j == 5) || (i == 5 && j == 1))
            return body_mass * lever;
        if ((i == 2 && j == 4) || (i == 4 && j == 2))
            return -body_mass * lever;
        return {};
    }
    [[nodiscard]] std::size_t below(const Real& x) const {
        return rod(x, young * area, line, true) + rod(x, shear * torsion, density * polar) +
               plane(x, weak, body_z) + plane(x, strong, body_y);
    }
    void verify(std::size_t i, double hi, double lo) const {
        const Real lambda = Real{hi} + Real{lo}, delta = lambda * Real{"1e-8"};
        CHECK(below(lambda - delta) == i);
        CHECK(below(lambda + delta) == i + 1);
    }
};

} // namespace uvlas::test::weld_spectrum
