#include "structure/pg_material.hpp"

#include <algorithm>
#include <utility>

namespace uvlas::structure::shell {
namespace {
using numeric::Code;
using numeric::Failure;
using S = Scalar;
constexpr std::array<std::array<unsigned, 2>, 3> shear{{{1, 2}, {0, 2}, {0, 1}}};
void check(const S& x) {
    if (!isfinite(x))
        throw Failure(Code::Nonfinite, "pg.material.scalar");
}
template <class T, std::size_t N>
void check(const std::array<T, N>& x) {
    for (const auto& v : x)
        check(v);
}
template <std::size_t N>
S dot(const Vector<N>& a, const Vector<N>& b) {
    S value = 0;
    for (std::size_t i = 0; i < N; ++i)
        value += a[i] * b[i];
    return value;
}
Vec cross(const Vec& x, const Vec& y) {
    return {x[1] * y[2] - x[2] * y[1], x[2] * y[0] - x[0] * y[2], x[0] * y[1] - x[1] * y[0]};
}
S det(const Tensor& a) {
    return dot(a[0], cross(a[1], a[2]));
}
Vec unit(Vec x) {
    check(x);
    const auto norm = sqrt(dot(x, x));
    check(norm);
    if (norm == 0)
        throw Failure(Code::InvalidInput, "pg.material.axis");
    for (auto& v : x)
        v /= norm;
    return x;
}
Tensor transpose(const Tensor& a) {
    Tensor b{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            b[i][j] = a[j][i];
    return b;
}
Tensor product(const Tensor& a, const Tensor& b) {
    const auto bt = transpose(b);
    Tensor c{};
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            c[i][j] = dot(a[i], bt[j]);
    return c;
}
Tensor sum(Tensor a, const Tensor& b) {
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            a[i][j] += b[i][j];
    return a;
}
Tensor rotate(const Tensor& a, const Tensor& x) {
    return product(product(a, x), transpose(a));
}
Mandel components(const Tensor& a) {
    Mandel m{};
    for (unsigned k = 0; k < 3; ++k) {
        const auto [i, j] = shear[k];
        m[k] = a[k][k];
        m[k + 3] = (a[i][j] + a[j][i]) / sqrt(S(2));
    }
    return m;
}
Tensor tensor(const Mandel& x) {
    Tensor m{};
    for (unsigned k = 0; k < 3; ++k) {
        const auto [i, j] = shear[k];
        m[k][k] = x[k];
        m[i][j] = m[j][i] = x[k + 3] / sqrt(S(2));
    }
    return m;
}
template <std::size_t N, std::size_t M>
Square<N> cholesky(Square<N> a, const char (&reason)[M]) {
    for (std::size_t i = 0; i < N; ++i)
        for (std::size_t j = 0; j <= i; ++j) {
            S value = a[i][j];
            for (std::size_t k = 0; k < j; ++k)
                value -= a[i][k] * a[j][k];
            check(value);
            if (i == j && value <= 0)
                throw Failure(Code::InvalidInput, reason);
            a[i][j] = i == j ? sqrt(value) : value / a[j][j];
        }
    return a;
}
void qualify(const Elasticity& a) {
    check(a);
    Elasticity scaled{};
    for (unsigned i = 0; i < 6; ++i) {
        if (a[i][i] <= 0)
            throw Failure(Code::InvalidInput, "pg.material.diagonal");
        for (unsigned j = 0; j <= i; ++j)
            scaled[i][j] = a[i][j] / sqrt(a[i][i]) / sqrt(a[j][j]);
        scaled[i][i] -= S("1e-12");
    }
    cholesky(scaled, "pg.material.scaled_spd");
}
Elasticity stiffness(const Orthotropic& x) {
    check(x.young);
    check(x.nu12_13_23);
    check(x.shear23_13_12);
    Elasticity h{};
    for (unsigned i = 0; i < 3; ++i) {
        if (x.young[i] <= 0 || x.shear23_13_12[i] <= 0)
            throw Failure(Code::InvalidInput, "pg.material.modulus");
        h[i][i] = 1 / x.young[i];
        h[i + 3][i + 3] = S(1) / (2 * x.shear23_13_12[i]);
    }
    h[0][1] = h[1][0] = -x.nu12_13_23[0] / x.young[0];
    h[0][2] = h[2][0] = -x.nu12_13_23[1] / x.young[0];
    h[1][2] = h[2][1] = -x.nu12_13_23[2] / x.young[1];
    qualify(h);
    const auto l = cholesky(h, "pg.material.compliance");
    Elasticity inverse{};
    for (unsigned j = 0; j < 6; ++j) {
        for (unsigned i = j; i < 6; ++i) {
            S xij = i == j ? 1 : 0;
            for (unsigned k = j; k < i; ++k)
                xij -= l[i][k] * inverse[k][j];
            inverse[i][j] = xij / l[i][i];
        }
    }
    Elasticity c{};
    for (unsigned i = 0; i < 6; ++i)
        for (unsigned j = 0; j <= i; ++j) {
            S value = 0;
            for (unsigned k = i; k < 6; ++k)
                value += inverse[k][i] * inverse[k][j];
            c[i][j] = c[j][i] = value;
        }
    return c;
}
Elasticity stiffness(const Layer& layer, S& error) {
    check(layer.density);
    check(layer.initial);
    if (layer.density <= 0)
        throw Failure(Code::InvalidInput, "pg.material.density");
    auto metric = tensor(layer.initial);
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            metric[i][j] = 2 * metric[i][j] + (i == j ? 1 : 0);
    cholesky(metric, "pg.material.natural_metric");
    Elasticity c{};
    if (const auto* iso = std::get_if<Isotropic>(&layer.law)) {
        const S e = iso->young, nu = iso->poisson;
        check(e);
        check(nu);
        if (e <= 0 || nu <= -1 || 2 * nu >= 1)
            throw Failure(Code::InvalidInput, "pg.material.isotropic");
        const S g = e / (2 * (1 + nu));
        c = stiffness({{e, e, e}, {nu, nu, nu}, {g, g, g}});
    } else if (const auto* ortho = std::get_if<Orthotropic>(&layer.law))
        c = stiffness(*ortho);
    else {
        const auto& law = std::get<Effective>(layer.law);
        if (law.source.empty())
            throw Failure(Code::InvalidInput, "pg.material.source");
        c = law.mandel;
        check(c);
        for (unsigned i = 0; i < 6; ++i) {
            if (c[i][i] <= 0)
                throw Failure(Code::InvalidInput, "pg.material.diagonal");
            for (unsigned j = 0; j < i; ++j) {
                error = std::max(error, abs(c[i][j] - c[j][i]) / sqrt(c[i][i]) / sqrt(c[j][j]));
                if (error > S("1e-12"))
                    throw Failure(Code::InvalidInput, "pg.material.asymmetry");
                c[i][j] = c[j][i] = c[i][j] / 2 + c[j][i] / 2;
            }
        }
    }
    qualify(c);
    return c;
}
S number(const PgRadical& r, const S& root) {
    const S x = r.a.convert_to<S>() + r.b.convert_to<S>() * root;
    check(x);
    return x;
}
Tensor axes(const Layer& layer, const PgGeometry& geo, const S& root) {
    if (const auto* a = std::get_if<Tensor>(&layer.axes)) {
        check(*a);
        const auto gram = product(*a, transpose(*a));
        for (unsigned i = 0; i < 3; ++i)
            for (unsigned j = 0; j < 3; ++j)
                if (abs(gram[i][j] - (i == j ? 1 : 0)) > S("1e-12"))
                    throw Failure(Code::InvalidInput, "pg.material.orthogonal");
        if (det(*a) <= 0)
            throw Failure(Code::InvalidInput, "pg.material.handedness");
        return *a;
    }
    Vec u{}, v{};
    for (unsigned i = 0; i < 3; ++i) {
        u[i] = number(geo.jacobian[i][0], root);
        v[i] = number(geo.jacobian[i][1], root);
    }
    const auto normal = unit(cross(u, v));
    const auto transverse = unit(cross(normal, std::get<Fibre>(layer.axes).direction));
    return transpose({cross(transverse, normal), transverse, normal});
}
Stress response(const Layer& layer, const Tensor& a, const Tensor& f, const Tensor& df) {
    Stress out{};
    out.layer = layer.id;
    out.deformation = f;
    out.determinant = det(f);
    check(out.determinant);
    if (out.determinant <= 0)
        throw Failure(Code::GeometryInvalid, "pg.material.orientation");
    const auto c = stiffness(layer, out.symmetry_error);
    const auto ft = transpose(f);
    auto green = product(ft, f);
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            green[i][j] = (green[i][j] - (i == j ? 1 : 0)) / 2;
    const auto at = transpose(a);
    out.elastic = components(rotate(at, green));
    const auto de = components(rotate(at, product(ft, df)));
    Mandel stress{}, ds{};
    for (unsigned i = 0; i < 6; ++i)
        out.elastic[i] -= layer.initial[i];
    for (unsigned i = 0; i < 6; ++i) {
        stress[i] = dot(c[i], out.elastic);
        ds[i] = dot(c[i], de);
    }
    out.energy = dot(out.elastic, stress) / 2;
    out.second_piola = rotate(a, tensor(stress));
    out.first_piola = product(f, out.second_piola);
    out.delta_piola = sum(product(df, out.second_piola), product(f, rotate(a, tensor(ds))));
    out.cauchy = product(out.first_piola, ft);
    for (auto& row : out.cauchy)
        for (auto& x : row)
            x /= out.determinant;
    check(out.energy);
    check(out.elastic);
    check(out.second_piola);
    check(out.first_piola);
    check(out.cauchy);
    check(out.delta_piola);
    return out;
}
} // namespace
numeric::Result<Action> evaluate(const PgSamples& samples, std::span<const Rational> weights,
                                 std::span<const Layer> layers, State state, Limits limits,
                                 const std::stop_token& stop) noexcept try {
    const auto n = samples.columns, points = samples.geometry.size();
    const auto tick = [&] {
        if (stop.stop_requested())
            throw Failure(Code::Cancelled, "pg.material.cancel");
        if (!limits.visits)
            throw Failure(Code::ResourceExceeded, "pg.material.work");
        --limits.visits;
    };
    tick();
    if (!n || n > 933 || !points || points != weights.size() || state.position.size() != n ||
        state.direction.size() != n || samples.shapes.size() / n != points ||
        samples.shapes.size() % n != 0)
        throw Failure(Code::InvalidInput, "pg.material.shape");
    const auto fixed = n * (3 * sizeof(Vec) + sizeof(Vec) + sizeof(S));
    if (fixed > limits.bytes || points > (limits.bytes - fixed) / sizeof(Stress))
        throw Failure(Code::ResourceExceeded, "pg.material.bytes");
    Action out{};
    out.force.resize(n);
    out.tangent.resize(n);
    out.mass.resize(n);
    out.stress.reserve(points);
    std::vector<Vec> gradients(n);
    std::vector<S> values(n);
    for (std::size_t i = 0; i < n; ++i) {
        tick();
        check(state.position[i]);
        check(state.direction[i]);
    }
    for (std::size_t p = 0; p < points; ++p) {
        tick();
        const auto& geo = samples.geometry[p];
        const Layer* layer = nullptr;
        for (const auto& item : layers) {
            tick();
            if (item.id == geo.triangle.layer) {
                if (layer)
                    throw Failure(Code::InvalidInput, "pg.material.duplicate_layer");
                layer = &item;
            }
        }
        if (!layer || weights[p] <= 0 || geo.g <= 0)
            throw Failure(Code::InvalidInput, "pg.material.reference");
        const S root = sqrt(geo.g.convert_to<S>());
        const S volume = weights[p].convert_to<S>() * number(geo.determinant, root);
        check(volume);
        if (volume <= 0)
            throw Failure(Code::GeometryInvalid, "pg.material.measure");
        Tensor f{}, df{};
        Vec velocity{};
        for (std::size_t i = 0; i < n; ++i) {
            tick();
            const auto& shape = samples.shapes[p * n + i];
            values[i] = number(shape.value, root);
            for (unsigned j = 0; j < 3; ++j)
                gradients[i][j] = number(shape.gradient[j], root);
            for (unsigned k = 0; k < 3; ++k) {
                velocity[k] += values[i] * state.direction[i][k];
                for (unsigned j = 0; j < 3; ++j) {
                    f[k][j] += state.position[i][k] * gradients[i][j];
                    df[k][j] += state.direction[i][k] * gradients[i][j];
                }
            }
        }
        auto s = response(*layer, axes(*layer, geo, root), f, df);
        out.energy += volume * s.energy;
        for (std::size_t i = 0; i < n; ++i) {
            tick();
            for (unsigned k = 0; k < 3; ++k) {
                out.force[i][k] += volume * dot(s.first_piola[k], gradients[i]);
                out.tangent[i][k] += volume * dot(s.delta_piola[k], gradients[i]);
                out.mass[i][k] += volume * layer->density * values[i] * velocity[k];
            }
        }
        out.stress.push_back(std::move(s));
    }
    check(out.energy);
    for (std::size_t i = 0; i < n; ++i) {
        check(out.force[i]);
        check(out.tangent[i]);
        check(out.mass[i]);
    }
    return out;
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg.material.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.material.arithmetic"));
}
} // namespace uvlas::structure::shell
