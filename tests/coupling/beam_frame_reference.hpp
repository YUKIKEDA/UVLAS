#pragma once

#include <array>
#include <cstddef>

namespace uvlas::test::frame {
// Independent bivariate Taylor coefficients of a 4x4 homogeneous matrix.
// d is the selected direction and v one virtual endpoint coordinate.
struct Pair {
    double value{}, d{}, v{}, dv{};
    Pair& operator+=(const Pair& y) {
        value += y.value;
        d += y.d;
        v += y.v;
        dv += y.dv;
        return *this;
    }
};
inline Pair operator*(const Pair& a, const Pair& b) {
    return {a.value * b.value, a.value * b.d + a.d * b.value, a.value * b.v + a.v * b.value,
            a.value * b.dv + a.d * b.v + a.v * b.d + a.dv * b.value};
}
using Matrix = std::array<std::array<Pair, 4>, 4>;
inline Matrix product(const Matrix& a, const Matrix& b) {
    Matrix out{};
    for (std::size_t i = 0; i < 4; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            for (std::size_t k = 0; k < 4; ++k)
                out[i][j] += a[i][k] * b[k][j];
    return out;
}
constexpr std::array seed{1, 2, -1, 2, -1, 3, -2, 1, 3, -1, 2, 1};
constexpr std::array offset{0., .03, -.02};
constexpr std::array force{.7, -.4, .2};
constexpr std::array moment{.3, .5, -.2};
constexpr std::array first{2., -1., 3.};
constexpr std::array last{3.8, -.9, 2.95};

inline Matrix pose(std::size_t start, std::size_t column) {
    Matrix base{}, spin{};
    for (std::size_t i = 0; i < 4; ++i)
        base[i][i].value = 1.;
    if (start != 0) {
        base[1][1].value = base[2][2].value = .8;
        base[1][2].value = -.6;
        base[2][1].value = .6;
    }
    const auto unit = [&](std::size_t i) {
        return Pair{0., static_cast<double>(seed[start + i]), column == start + i ? 1. : 0., 0.};
    };
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        spin[k][j] = unit(3 + i);
        spin[j][k] = Pair{-1.} * unit(3 + i);
    }
    // At a chart origin higher powers do not enter the mixed derivative.
    const auto square = product(spin, spin);
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j)
            spin[i][j] += Pair{.5} * square[i][j];
        spin[i][i].value = 1.;
    }
    auto out = product(base, spin);
    for (std::size_t i = 0; i < 3; ++i) {
        out[i][3] = unit(i);
        out[i][3].value = start == 0 ? first[i] : last[i];
    }
    return out;
}

struct Point {
    Matrix frame;
    std::array<Pair, 3> x;
    double work{}, derivative{};
};

inline Matrix interpolate(const Matrix& left, const Matrix& right, double fraction) {
    Matrix inverse{};
    inverse[3][3].value = 1.;
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 3; ++j) {
            inverse[i][j] = left[j][i];
            inverse[i][3] += Pair{-1.} * left[j][i] * left[j][3];
        }
    auto increment = product(inverse, right);
    Matrix sum{};
    for (std::size_t i = 0; i < 4; ++i) {
        increment[i][i].value -= 1.;
        sum[i][i].value = 1.;
    }
    auto term = sum;
    for (int k = 1; k <= 384; ++k) {
        term = product(term, increment);
        for (std::size_t i = 0; i < 4; ++i)
            for (std::size_t j = 0; j < 4; ++j) {
                term[i][j] = Pair{(fraction - k + 1) / k} * term[i][j];
                sum[i][j] += term[i][j];
            }
    }
    return product(left, sum);
}

inline Point solve(std::size_t column, double fraction) {
    Point result{interpolate(pose(0, column), pose(6, column), fraction), {}};
    const auto& r = result.frame;
    for (std::size_t i = 0; i < 3; ++i) {
        result.x[i] = r[i][3];
        for (std::size_t j = 0; j < 3; ++j)
            result.x[i] += r[i][j] * Pair{offset[j]};
        result.work += force[i] * result.x[i].v;
        result.derivative += force[i] * result.x[i].dv;
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        for (std::size_t a = 0; a < 3; ++a) {
            result.work += moment[i] * r[a][k].value * r[a][j].v;
            result.derivative += moment[i] * (r[a][k].d * r[a][j].v + r[a][k].value * r[a][j].dv);
        }
    }
    return result;
}
} // namespace uvlas::test::frame
