// Independent binary128 residual at fixed integration data.
#include <cstddef>
namespace {
using std::size_t;
using Q = __float128;
static_assert(sizeof(Q) == 16 && __FLT128_MANT_DIG__ == 113);
Q join(const double* words, size_t i) {
    return Q(words[2 * i]) + words[2 * i + 1];
}
} // namespace
extern "C" void expand(const double* map, const double* state, Q* out) {
    for (size_t i = 0; i < 1595; ++i)
        for (size_t j = 0; j < 3; ++j) {
            Q x = 0;
            for (size_t k = 1110; k-- > 0;)
                x += join(state, 3 * k + j) * map[1110 * i + k];
            out[3 * i + j] = x;
        }
}

extern "C" void cell(size_t size, const double* shape, const double* top, const double* frame,
                     const double* grad, const double* weights, const double* law,
                     const double* ref, const double* area, const Q* state, Q* out) {
    for (size_t p = 256; p-- > 0;) {
        Q point[9][3]{}, force[9][3]{};
        for (size_t b = 0; b < 9; ++b)
            for (size_t j = 0; j < 3; ++j)
                for (size_t k = size; k-- > 0;)
                    point[b][j] += state[3 * k + j] * shape[(p * 9 + b) * size + k];
        for (size_t l = 56; l-- > 0;) {
            const auto q = p * 56 + l;
            const auto* a = frame + 9 * q;
            const auto* t = grad + 27 * q;
            Q f[3][3]{};
            for (size_t i = 0; i < 3; ++i)
                for (size_t j = 0; j < 3; ++j) {
                    f[i][j] = a[3 * i + j];
                    for (size_t b = 9; b-- > 0;)
                        f[i][j] += point[b][i] * t[3 * b + j];
                }
            constexpr size_t m[] = {0, 1, 2, 1, 0, 0}, n[] = {0, 1, 2, 2, 2, 1};
            Q strain[6]{}, s[3][3]{};
            for (size_t u = 0; u < 6; ++u) {
                for (size_t j = 0; j < 3; ++j)
                    strain[u] += f[j][m[u]] * f[j][n[u]] - Q(a[3 * j + m[u]]) * a[3 * j + n[u]];
                if (u < 3)
                    strain[u] /= 2;
            }
            for (size_t u = 0; u < 6; ++u) {
                Q z = 0;
                for (size_t j = 6; j-- > 0;)
                    z += law[6 * j + u] * strain[j];
                s[m[u]][n[u]] = s[n[u]][m[u]] = z * weights[q];
            }
            for (size_t b = 1; b < 9; ++b)
                for (size_t j = 0; j < 3; ++j) {
                    Q projection = 0;
                    for (size_t i = 0; i < 3; ++i)
                        projection += t[3 * b + i] * s[i][j];
                    for (size_t r = 0; r < 3; ++r)
                        force[b][r] += projection * f[r][j];
                }
        }
        Q xy[2][3]{};
        for (size_t i = 0; i < 2; ++i)
            for (size_t j = 0; j < 3; ++j) {
                xy[i][j] = ref[6 * p + 2 * j + i];
                for (size_t b = 3; b-- > 0;)
                    xy[i][j] += point[3 + 3 * i + b][j];
            }
        for (size_t r = 0; r < 3; ++r) {
            const auto u = (r + 1) % 3, v = (r + 2) % 3;
            const auto pressure = -10 * area[p] * (xy[0][u] * xy[1][v] - xy[0][v] * xy[1][u]);
            for (size_t k = 0; k < size; ++k) {
                out[6 * k + 3 + r] += pressure * top[size * p + k];
                for (size_t b = 9; b-- > 1;)
                    out[6 * k + r] += force[b][r] * shape[(p * 9 + b) * size + k];
            }
        }
    }
}
extern "C" void collect(const double* map, const Q* force, Q* shared, Q* local) {
    for (size_t i = 0; i < 1110; ++i) {
        auto* dst = i >= 642 ? shared + (i - 642) * 6 : local + i * 6;
        for (size_t j = 1595; j-- > 0;)
            for (size_t k = 0; k < 6; ++k)
                dst[k] += map[j * 1110 + i] * force[6 * j + k];
    }
}
extern "C" void finish(const Q* force, const double* gravity, double step, double* rhs,
                       double* residual) {
    for (size_t i = 0; i < 14886; ++i) {
        const auto j = i / 3 * 6 + i % 3;
        const auto f = step * (force[j + 3] + gravity[i]);
        rhs[i] = double(f);
        residual[i] = double(force[j] - f);
    }
}
