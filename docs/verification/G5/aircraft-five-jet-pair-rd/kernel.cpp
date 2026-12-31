// Two-word arithmetic for the fixed tail quadrature. Inputs are contiguous arrays.
#include <cmath>
#include <cstddef>
#include <limits>
namespace {
using std::size_t;
struct Pair {
    double hi{}, lo{};
};
Pair sum(double a, double b) {
    const double c = a + b, x = c - a;
    return {c, (a - (c - x)) + (b - x)};
}
Pair operator+(Pair a, Pair b) {
    const Pair s = sum(a.hi, b.hi);
    return sum(s.hi, s.lo + (a.lo + b.lo));
}
Pair operator*(Pair a, double b) {
    const double p = a.hi * b;
    return sum(p, std::fma(a.hi, b, -p) + a.lo * b);
}
Pair operator*(Pair a, Pair b) {
    const double p = a.hi * b.hi;
    return sum(p, std::fma(a.hi, b.hi, -p) + a.lo * b.hi + a.hi * b.lo + a.lo * b.lo);
}
Pair read_pair(const double* ptr, size_t i) {
    return {ptr[2 * i], ptr[2 * i + 1]};
}
void put(double* ptr, size_t i, Pair a) {
    ptr[2 * i] = a.hi;
    ptr[2 * i + 1] = a.lo;
}
} // namespace
extern "C" void combine(size_t n, bool multiply, const double* a, const double* b, double* dst) {
    for (size_t i = 0; i < n; ++i) {
        const Pair x = read_pair(a, i), y = read_pair(b, i);
        put(dst, i, multiply ? x * y : x + y);
    }
}
extern "C" void project(size_t rows, size_t inner, size_t columns, const double* matrix,
                        const double* src, double* dst) {
    for (size_t i = 0; i < rows; ++i) {
        for (size_t j = 0; j < columns; ++j) {
            Pair s{};
            for (size_t k = 0; k < inner; ++k)
                s = s + read_pair(src, k * columns + j) * matrix[i * inner + k];
            put(dst, i * columns + j, s);
        }
    }
}
extern "C" double integrate(size_t count, const double* v, const double* t, const double* frame,
                            const double* dv, const double* law, double* dst) {
    constexpr size_t index[3][3] = {{0, 5, 4}, {5, 1, 3}, {4, 3, 2}};
    double minimum = std::numeric_limits<double>::infinity();
    for (size_t p = 0; p < count; ++p) {
        Pair force[9][3]{};
        for (size_t z = 0; z < 56; ++z) {
            const size_t q = p * 56 + z;
            Pair delta[3][3]{}, f[3][3]{}, g[3][3]{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j) {
                    for (size_t k = 0; k < 9; ++k)
                        delta[i][j] =
                            delta[i][j] + read_pair(v, p * 27 + k * 3 + i) * t[q * 27 + k * 3 + j];
                    f[i][j] = Pair{frame[q * 9 + i * 3 + j]} + delta[i][j];
                }
            double det = 0;
            for (size_t i = 0; i < 3; ++i) {
                const size_t j = (i + 1) % 3, k = (i + 2) % 3;
                det += f[0][i].hi * (f[1][j].hi * f[2][k].hi - f[1][k].hi * f[2][j].hi);
            }
            if (!std::isfinite(det))
                return det;
            if (det < minimum)
                minimum = det;
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k) {
                        const Pair half = Pair{frame[q * 9 + k * 3 + i]} + delta[k][i] * 0.5;
                        g[i][j] = g[i][j] + half * delta[k][j];
                    }
            const Pair e[] = {g[0][0],           g[1][1],           g[2][2],
                              g[1][2] + g[2][1], g[0][2] + g[2][0], g[0][1] + g[1][0]};
            Pair stress[6]{}, flux[3][3]{};
            for (size_t i = 0; i < 6; ++i) {
                for (size_t j = 0; j < 6; ++j)
                    stress[i] = stress[i] + e[j] * law[j * 6 + i];
                stress[i] = stress[i] * dv[q];
            }
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k)
                        flux[i][j] = flux[i][j] + stress[index[i][k]] * f[j][k];
            for (size_t i = 0; i < 9; ++i)
                for (size_t j = 0; j < 3; ++j)
                    for (size_t k = 0; k < 3; ++k)
                        force[i][j] = force[i][j] + flux[k][j] * t[q * 27 + i * 3 + k];
        }
        for (size_t i = 0; i < 9; ++i)
            for (size_t j = 0; j < 3; ++j)
                put(dst, p * 27 + i * 3 + j, force[i][j]);
    }
    return minimum;
}
