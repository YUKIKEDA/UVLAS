#include "numeric/owned_array.hpp"
#include "structure/pg_positive.hpp"
#include "structure/pg_stiffness_detail.hpp"

namespace uvlas::structure::shell {
namespace {
using namespace stiffness_detail;
using Field = std::array<Z, 9>;
using Products = std::array<Z, 45>;
struct Kernel {
    Products ff;
    Field stress, left;
};
unsigned packed(unsigned i, unsigned j) {
    if (i > j)
        std::swap(i, j);
    return j * (j + 1) / 2 + i;
}
struct Input {
    numeric::Array<std::array<Z, 3>> x;
    Q delta, maximum;
};
Input project(const Data& d, PgChartInput q, Work& work) {
    validate(q, d.id, d.n, work);
    storage<std::array<Z, 3>>(work, d.n, 3);
    Input state;
    state.x.resize(d.n);
    Z sum = 0;
    for (unsigned i = 0; i < d.n; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const auto& x = q.values[i][j];
            auto& y = state.x[i][j];
            y = (numerator(x) << d.bits) / denominator(x);
            inspect(y, work);
            sum += abs(y);
        }
    // Truncation of the affine lift and its product on the grid, plus
    // the separate projection of every free gradient and coordinate.
    const Q bound = Q(sum + 3 * d.n, d.den);
    state.delta = (d.powers.size() * (2 + bound) + d.n * d.gradient_max) / d.den;
    work.check(state.delta);
    return state;
}
Q deformation(const Data& d, const Cell& cell, const Input& state, numeric::Array<Field>& f,
              Work& work) {
    Field norm{};
    for (const auto& row : cell) {
        work.charge(row.weights.size());
        for (unsigned a = 0; a < 3; ++a) {
            const unsigned axis = 3 * a + row.axis;
            auto& x = f[row.power][axis];
            x = row.shift[a] * d.den;
            for (const auto& w : row.weights)
                x += w.value * state.x[w.column][a];
            x /= d.den;
            inspect(x, work);
            norm[axis] += abs(x);
        }
    }
    return Q(*std::ranges::max_element(norm), d.den) + state.delta;
}
void products(const Data& d, const numeric::Array<Field>& f, numeric::Array<Products>& ff,
              Work& work) {
    for (unsigned i = 0; i < f.size(); ++i)
        for (unsigned j = 0; j < f.size(); ++j) {
            auto& values = ff[d.pair(i, j)];
            work.charge(45);
            for (unsigned b = 0; b < 9; ++b) {
                if (f[j][b] == 0)
                    continue;
                for (unsigned a = 0; a <= b; ++a)
                    values[packed(a, b)] += f[i][a] * f[j][b];
            }
        }
}
void orientation(const Data& d, const numeric::Array<Field>& f, const numeric::Array<Products>& ff,
                 const Q& delta, const Q& maximum, unsigned& splits, Work& work) {
    // The determinant contains six signed triple products. Bound the
    // perturbation of each by 3 * max|F|^2 * delta over the entire cell.
    std::map<Exponent, Z> det;
    for (unsigned i = 0; i < ff.size(); ++i)
        for (unsigned j = 0; j < f.size(); ++j) {
            work.charge(3);
            Z x = 0;
            for (unsigned a = 0; a < 3; ++a) {
                const unsigned b = (a + 1) % 3, c = (a + 2) % 3;
                x += f[j][a] * (ff[i][packed(3 + b, 6 + c)] - ff[i][packed(3 + c, 6 + b)]);
            }
            if (x != 0) {
                const auto e = plus(d.pairs[i], d.powers[j]);
                auto it = det.find(e);
                if (it == det.end()) {
                    storage<decltype(det)::value_type>(work, 1, 1);
                    it = det.try_emplace(e).first;
                }
                it->second += x;
            }
        }
    const Q error = 18 * maximum * maximum * delta * d.den * d.den * d.den;
    certify_det(det, error, splits, work);
}
// All moments use denominator 2*material*common*den^2 for the stress
// and tangent tensor. Diagonalize neither the material nor the strain.
void kernels(const Data& d, const numeric::Array<Products>& ff, unsigned zero,
             numeric::Array<Kernel>& k, Work& work) {
    for (unsigned i = 0; i < k.size(); ++i) {
        auto& m = k[i];
        Z unit = 0;
        for (const auto& w : d.moments[i]) {
            work.charge(45);
            if (w.column == zero)
                unit = w.value * d.den * d.den;
            for (unsigned j = 0; j < 45; ++j)
                if (ff[w.column][j] != 0)
                    m.ff[j] += w.value * ff[w.column][j];
        }
        Z trace = -3 * unit;
        for (unsigned j = 0; j < 9; ++j)
            trace += m.ff[packed(j, j)];
        for (unsigned a = 0; a < 3; ++a)
            for (unsigned b = 0; b < 3; ++b) {
                Z right = 0, left = 0;
                for (unsigned j = 0; j < 3; ++j) {
                    right += m.ff[packed(3 * j + a, 3 * j + b)];
                    left += m.ff[packed(3 * a + j, 3 * b + j)];
                }
                auto& s = m.stress[3 * a + b];
                s = 2 * d.mu * right;
                if (a == b)
                    s += d.lambda * trace - 2 * d.mu * unit;
                m.left[3 * a + b] = 2 * d.mu * left;
                inspect(s, work);
            }
    }
}
Z elasticity(const Data& d, const Kernel& m, unsigned a, unsigned b, unsigned i, unsigned j) {
    Z value = 2 * (d.lambda * m.ff[packed(3 * a + i, 3 * b + j)] +
                   d.mu * m.ff[packed(3 * a + j, 3 * b + i)]);
    if (a == b)
        value += m.stress[3 * i + j];
    if (i == j)
        value += m.left[3 * a + b];
    return value;
}
void assemble_cell(const Data& d, const Cell& cell, const numeric::Array<Field>& f,
                   const numeric::Array<Kernel>& kernel, unsigned zero, PlateSystem& out,
                   std::span<Z> tmp, Work& work) {
    // First Piola against each gradient monomial. The same contraction
    // yields 4W = (F^T F - I):S for the StVK energy.
    Z energy = 0;
    for (unsigned a = 0; a < 3; ++a) {
        energy -= kernel[zero].stress[3 * a + a] * d.den * d.den;
        for (const auto& row : cell) {
            work.charge(3 * f.size() + row.weights.size());
            Z value = 0;
            for (unsigned j = 0; j < f.size(); ++j) {
                const auto& s = kernel[d.pair(row.power, j)].stress;
                for (unsigned b = 0; b < 3; ++b)
                    value += s[3 * row.axis + b] * f[j][3 * a + b];
            }
            energy += value * f[row.power][3 * a + row.axis];
            for (const auto& x : row.weights)
                out.force[3 * x.column + a] += x.value * value;
        }
    }
    out.energy += out.scale * energy / 4;
    work.check(out.energy);
    // Contract A_(ai,bj) = delta_ab S_ij + lambda F_ai F_bj
    //     + mu F_aj F_bi + mu delta_ij (F F^T)_ab.
    // Share the inner contraction over all nonzero coefficients of a row.
    for (unsigned a = 0; a < 3; ++a)
        for (unsigned b = a; b < 3; ++b)
            for (const auto& row : cell) {
                if (row.weights.empty())
                    continue;
                std::ranges::fill(tmp, 0);
                for (const auto& col : cell) {
                    work.charge();
                    if (col.weights.empty())
                        continue;
                    const auto& m = kernel[d.pair(row.power, col.power)];
                    const auto v = elasticity(d, m, a, b, row.axis, col.axis);
                    if (v == 0)
                        continue;
                    work.charge(col.weights.size());
                    for (const auto& w : col.weights)
                        tmp[w.column] += v * w.value;
                }
                for (const auto& x : row.weights) {
                    work.charge(d.n);
                    for (unsigned j = a == b ? x.column : 0; j < d.n; ++j) {
                        if (tmp[j] != 0)
                            out.tangent[packed(3 * x.column + a, 3 * j + b)] += x.value * tmp[j];
                    }
                }
            }
}
void enclose(const Data& d, const Input& state, PlateSystem& out, Work& work) {
    const Q eg = Q(d.powers.size(), d.den);
    const Q g = d.gradient_max + eg;
    const auto& f = state.maximum;
    const auto& ef = state.delta;
    const Q lambda(abs(d.lambda), d.material), mu(d.mu, d.material);
    const Q s = mu * (3 * f * f + 1) + lambda * (9 * f * f + 3) / 2;
    const Q es = (6 * mu + 9 * lambda) * f * ef;
    const Q k = s + (lambda + 4 * mu) * f * f;
    const Q ek = es + 2 * (lambda + 4 * mu) * f * ef;
    const Q volume = 9 * d.volume * d.cells.size();
    out.energy_error = volume * ((3 * f * f + 1) * es + 6 * f * ef * s) / 4;
    out.force_error = volume * (eg * s * f + g * es * f + g * s * ef);
    out.tangent_error = volume * (2 * eg * g * k + g * g * ek);
    work.check(out.energy_error);
    work.check(out.force_error);
    work.check(out.tangent_error);
}
} // namespace
numeric::Result<PlateSystem> PlateStiffness::assemble(PgChartInput q, PgTraceLimits limits,
                                                      const std::stop_token& stop) const noexcept {
    return attempt([&] {
        Work work{limits, stop};
        work.charge();
        if (!data_)
            throw Code::InvalidInput;
        const auto& d = *data_;
        auto state = project(d, q, work);
        PlateSystem out{};
        out.order = 3 * d.n;
        const Size n = out.order, terms = n * (n + 1) / 2;
        if (n > limits.rows || terms > limits.nonzeros)
            throw Code::ResourceExceeded;
        storage<Z>(work, n + terms, 1);
        out.force.resize(n);
        out.tangent.resize(terms);
        out.scale = d.volume / (2 * d.material * d.common * d.den * d.den * d.den * d.den);
        work.check(out.scale);
        const auto it = std::ranges::find(d.pairs, Exponent{});
        if (it == d.pairs.end())
            throw Code::InvalidInput;
        const auto zero = static_cast<unsigned>(it - d.pairs.begin());
        unsigned splits = d.determinant_splits;
        // The polynomial index sets are global. Only the force, energy
        // and tangent in out survive a cell; workspace never escapes.
        storage<Field>(work, d.powers.size(), 9);
        storage<Products>(work, d.pairs.size(), 45);
        storage<Kernel>(work, d.pairs.size(), 63);
        storage<Z>(work, d.n, 1);
        numeric::Array<Field> f(d.powers.size());
        numeric::Array<Products> ff(d.pairs.size());
        numeric::Array<Kernel> k(d.pairs.size());
        numeric::Array<Z> tmp(d.n);
        for (const auto& cell : d.cells) {
            // A cell can omit powers present in its predecessor. Products
            // and kernel moments also accumulate from zero on each cell.
            work.charge(d.powers.size() + 2 * d.pairs.size());
            std::ranges::fill(f, Field{});
            std::ranges::fill(ff, Products{});
            std::ranges::fill(k, Kernel{});
            const auto maximum = deformation(d, cell, state, f, work);
            state.maximum = std::max(state.maximum, maximum);
            products(d, f, ff, work);
            orientation(d, f, ff, state.delta, maximum, splits, work);
            kernels(d, ff, zero, k, work);
            assemble_cell(d, cell, f, k, zero, out, tmp, work);
        }
        for (const auto& x : out.force)
            inspect(x, work);
        for (const auto& x : out.tangent)
            inspect(x, work);
        enclose(d, state, out, work);
        out.actions = work.actions;
        out.bytes = work.bytes;
        work.charge(0);
        return out;
    });
}
} // namespace uvlas::structure::shell
