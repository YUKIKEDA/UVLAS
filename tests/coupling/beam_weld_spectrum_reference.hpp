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
    Plane weak, strong;

    explicit Reference(std::size_t n)
        : elements(n),
          length(Real{1} / n),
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
        Plane out;
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                out.mass[i][j] = length * (line * integral(y[i], y[j]) +
                                           density * inertia * integral(r[i], r[j]));
                out.stiffness[i][j] = length * shear * area * 5 / 6 * strain(i) * strain(j) +
                                      young * inertia * r[i][1] * r[j][1] / length;
            }
        return out;
    }
    [[nodiscard]] std::size_t rod(const Real& x, const Real& elastic, const Real& mass) const {
        const Real a = elastic / length - x * mass * length / 3,
                   b = -elastic / length - x * mass * length / 6;
        Real correction{};
        std::size_t count{};
        for (std::size_t i = 1; i <= elements; ++i) {
            const Real pivot = (i == elements ? a : 2 * a) - correction;
            if (pivot == 0)
                FAIL("singular rod pivot in reference");
            if (pivot < 0)
                ++count;
            correction = b * b / pivot;
        }
        return count;
    }
    [[nodiscard]] std::size_t plane(const Real& x, const Plane& data) const {
        const auto a = [&](std::size_t i, std::size_t j) {
            return data.stiffness[i][j] - x * data.mass[i][j];
        };
        const auto u = a(0, 2), v = a(0, 3), w = a(1, 2), z = a(1, 3);
        Real xx{}, xy{}, yy{};
        std::size_t count{};
        for (std::size_t i = 1; i <= elements; ++i) {
            const auto diagonal = [&](std::size_t r, std::size_t c) {
                return a(r + 2, c + 2) + (i == elements ? Real{} : a(r, c));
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
    [[nodiscard]] std::size_t below(const Real& x) const {
        return rod(x, young * area, line) + rod(x, shear * torsion, density * polar) +
               plane(x, weak) + plane(x, strong);
    }
    void verify(std::size_t i, double hi, double lo) const {
        const Real lambda = Real{hi} + Real{lo}, delta = lambda * Real{"1e-8"};
        CHECK(below(lambda - delta) == i);
        CHECK(below(lambda + delta) == i + 1);
    }
};

} // namespace uvlas::test::weld_spectrum
