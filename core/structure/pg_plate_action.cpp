#include "structure/pg_plate_action.hpp"

#include "numeric/owned_array.hpp"
#include "structure/pg_plate_detail.hpp"
#include "structure/pg_positive.hpp"

#include <map>
#include <type_traits>
#include <utility>

namespace uvlas::structure::shell {
namespace {
using namespace chart_detail;
using namespace plate_detail;
using Z = PlateInteger;
template <class T>
using Polynomial = std::map<Exponent, T>;
template <class T>
using Field = std::array<std::array<Polynomial<T>, 3>, 3>;
struct Cell {
    Field<Q> f, h;
};
struct Moments {
    PgTriple p{}, dp{};
};
struct Response {
    std::array<std::map<Exponent, Moments>, 3> rows;
    Q energy{};
};
template <class T>
void inspect_value(const T& x, Work& work) {
    if constexpr (std::is_same_v<T, Q>)
        work.check(x);
    else
        stiffness_detail::inspect(x, work);
}
template <class T>
void add_term(Polynomial<T>& p, const Exponent& k, const std::type_identity_t<T>& v, Work& work) {
    work.charge();
    if (v == 0)
        return;
    auto it = p.find(k);
    if (it == p.end()) {
        storage<typename Polynomial<T>::value_type>(work, 1, 1);
        it = p.try_emplace(k).first;
    }
    it->second += v;
    inspect_value(it->second, work);
    if (it->second == 0)
        p.erase(it);
}
template <class T>
void axpy(Polynomial<T>& p, const Polynomial<T>& a, const std::type_identity_t<T>& scale,
          Work& work) {
    for (const auto& [k, v] : a)
        add_term(p, k, v * scale, work);
}
Exponent sum(const Exponent& a, const Exponent& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
template <class T>
void multiply(Polynomial<T>& p, const Polynomial<T>& a, const Polynomial<T>& b,
              const std::type_identity_t<T>& scale, Work& work) {
    if (scale == 0 || b.empty())
        return;
    for (const auto& [i, x] : a) {
        const T scaled = x * scale;
        for (const auto& [j, y] : b)
            add_term(p, sum(i, j), scaled * y, work);
    }
}
// Mean over [-1,1]^3, or over its u=+1 face.
Q mean(const Exponent& powers, bool face = false) {
    Q v = 1;
    for (unsigned j = face ? 1U : 0U; j < 3; ++j) {
        if (powers[j] % 2 != 0)
            return 0;
        v /= powers[j] + 1;
    }
    return v;
}
// A positive common multiplier for all nonzero monomial means. The
// product of four gradients has degrees at most (36,36,8) on this plate.
Z weight_scale() {
    Z odd = 1;
    for (unsigned n = 3; n <= 37; n += 2)
        odd = lcm(odd, Z(n));
    return odd * odd * 315;
}
template <class T>
T moment(const Polynomial<T>& p, const Exponent& e, const T& weights, Work& work) {
    T value = 0;
    for (const auto& [k, v] : p) {
        work.charge();
        const auto d = sum(k, e);
        if ((d[0] | d[1] | d[2]) & 1U)
            continue;
        if constexpr (std::is_same_v<T, Q>)
            value += v * mean(d);
        else {
            if (d[0] > 36 || d[1] > 36 || d[2] > 8)
                throw Code::InvalidInput;
            value += v * (weights / ((d[0] + 1) * (d[1] + 1) * (d[2] + 1)));
        }
    }
    inspect_value(value, work);
    return value;
}
template <class T>
void orientation(const Field<T>& f, unsigned& splits, Work& work) {
    Polynomial<T> det;
    for (unsigned i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        Polynomial<T> minor;
        multiply(minor, f[1][j], f[2][k], 1, work);
        multiply(minor, f[1][k], f[2][j], -1, work);
        multiply(det, f[0][i], minor, 1, work);
    }
    if constexpr (std::is_same_v<T, Q>)
        certify_det(det, splits, work);
    else
        certify_det(det, Q(0), splits, work);
}
template <class T>
void stvk(Response& out, const Field<T>& f, const Field<T>& h, const T& lambda, const T& mu,
          const T& identity, const T& half, const T& weights, const T& force_den,
          const T& energy_den, unsigned& splits, Work& work) {
    orientation(f, splits, work);
    Field<T> e, s, ds;
    Polynomial<T> tr, dtr;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = i; j < 3; ++j) {
            if (i == j)
                add_term(e[i][j], {}, -identity * half, work);
            for (unsigned k = 0; k < 3; ++k) {
                multiply(e[i][j], f[k][i], f[k][j], half, work);
                multiply(ds[i][j], f[k][i], h[k][j], 2 * half * mu, work);
                multiply(ds[i][j], h[k][i], f[k][j], 2 * half * mu, work);
                if (i == j)
                    multiply(dtr, f[k][i], h[k][j], 1, work);
            }
            if (i == j)
                axpy(tr, e[i][j], 1, work);
            axpy(s[i][j], e[i][j], 2 * mu, work);
        }
    for (unsigned i = 0; i < 3; ++i) {
        axpy(s[i][i], tr, lambda, work);
        axpy(ds[i][i], dtr, 2 * half * lambda, work);
    }
    // Contract F*S and H*S+F*dS against the requested gradient powers
    // directly. M(S, k+i) is shared by rows, columns and both actions.
    Field<T> stress_means, delta_means;
    auto cached = [&](Polynomial<T>& table, const Polynomial<T>& poly,
                      const Exponent& k) -> const T& {
        work.charge();
        const auto found = table.find(k);
        if (found != table.end())
            return found->second;
        storage<typename Polynomial<T>::value_type>(work, 1, 1);
        return table.try_emplace(k, moment(poly, k, weights, work)).first->second;
    };
    T energy = 0;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            if (i <= j)
                for (const auto& [k, x] : e[i][j])
                    energy += (i == j ? 1 : 2) * x * cached(stress_means[i][j], s[i][j], k);
            for (auto& [k, row] : out.rows[j]) {
                T p = 0, dp = 0;
                for (unsigned axis = 0; axis < 3; ++axis) {
                    const auto a = std::min(axis, j), b = std::max(axis, j);
                    for (const auto& [power, x] : f[i][axis]) {
                        const auto key = sum(k, power);
                        p += x * cached(stress_means[a][b], s[a][b], key);
                        dp += x * cached(delta_means[a][b], ds[a][b], key);
                    }
                    for (const auto& [power, x] : h[i][axis])
                        dp += x * cached(stress_means[a][b], s[a][b], sum(k, power));
                }
                inspect_value(p, work);
                inspect_value(dp, work);
                if constexpr (std::is_same_v<T, Q>) {
                    row.p[i] = std::move(p);
                    row.dp[i] = std::move(dp);
                } else {
                    row.p[i] = Q(p, force_den);
                    row.dp[i] = Q(dp, force_den);
                }
            }
        }
    inspect_value(energy, work);
    if constexpr (std::is_same_v<T, Q>)
        out.energy = energy / energy_den;
    else
        out.energy = Q(energy, energy_den);
    work.check(out.energy);
}
Field<Z> lift(const Field<Q>& x, const Z& d, Work& work) {
    Field<Z> result;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            for (const auto& [k, v] : x[i][j])
                add_term(result[i][j], k, numerator(v) * (d / denominator(v)), work);
    return result;
}
void integrate_cell(Response& out, const Cell& cell, const Q& lambda, const Q& mu, unsigned& splits,
                    Work& work) {
    auto rational = [&] {
        stvk(out, cell.f, cell.h, lambda, mu, Q(1), Q(1, 2), Q(1), Q(1), Q(2), splits, work);
    };
    // Leave sparse fields and denominators outside the integer envelope
    // on the direct rational path. No projection of F or H is used.
    Size terms = 0;
    for (const auto& row : cell.f)
        for (const auto& p : row)
            terms += p.size();
    if (terms < 16)
        return rational();
    // The fast weights cover products of four gradient powers up to
    // (9,9,2) each. Test rows include every power of F and its direction,
    // even when the corresponding coefficient cancels at this state.
    for (const auto& rows : out.rows)
        for (const auto& row : rows) {
            work.charge();
            const auto& k = row.first;
            if (k[0] > 9 || k[1] > 9 || k[2] > 2)
                return rational();
        }
    const Z material = lcm(denominator(lambda), denominator(mu));
    Z d = 1;
    Size extra = 0;
    for (const auto* field : {&cell.f, &cell.h})
        for (const auto& row : *field)
            for (const auto& p : row)
                for (const auto& [k, v] : p) {
                    work.charge();
                    d = lcm(d, denominator(v));
                    if (boost::multiprecision::msb(d) >= work.cap.integer_bits / 4)
                        return rational();
                    const Size n = boost::multiprecision::msb(abs(numerator(v)));
                    const Size b = boost::multiprecision::msb(denominator(v));
                    if (n > b)
                        extra = std::max(extra, n - b);
                }
    const Z l = numerator(lambda) * (material / denominator(lambda));
    const Z m = numerator(mu) * (material / denominator(mu));
    const Z weights = weight_scale();
    // Four factors bound the energy. Reserve 128 further bits for all
    // coefficient sums (at most 3000 terms per gradient, four products
    // and three Cartesian axes) and the powers of two in the denominators.
    const Size max_bits = 4 * (boost::multiprecision::msb(d) + extra + 2) +
                          boost::multiprecision::msb(material + abs(l) + m) +
                          boost::multiprecision::msb(weights) + 128;
    if (max_bits > work.cap.integer_bits)
        return rational();
    // F,H are multiplied by d. The integer Green strain is 2*d^2*E,
    // so S and dS carry 2*d^2*material, P and dP another factor d.
    const Z square = d * d;
    const Z force_den = 2 * square * d * material * weights;
    const Z energy_den = 4 * d * force_den;
    auto f = lift(cell.f, d, work);
    auto h = lift(cell.h, d, work);
    stvk(out, f, h, l, m, square, Z(1), weights, force_den, energy_den, splits, work);
}
} // namespace
namespace plate_detail {
Dimensions dimensions(const PlateTrial& trial, Work& work) {
    const auto& patch = trial.patch;
    const auto& g = trial.chart.equations().data();
    const auto& p = patch.partition.data();
    const auto& frame = patch.frame;
    const auto& b = patch.transform.basis();
    check(g, work);
    if (g.blocks.size() != 1 || g.original.empty())
        throw Code::Unsupported;
    const auto& block = g.blocks.front();
    if (block.physical != patch.physical || block.columns != b.basis.size() ||
        block.basis != identity({patch.transform, patch.partition, frame, {}, {}}, work))
        throw Code::StaleGeneration;
    const auto& graph = b.graph;
    if (p.mesh.layers.size() != 1 || p.mesh.thickness.empty() || graph.sweep != 0)
        throw Code::Unsupported;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j)
            if (frame.rotation[i][j] != (i == j ? 1 : 0))
                throw Code::Unsupported;
    const auto& h = p.mesh.thickness.front();
    for (const auto& x : p.mesh.thickness) {
        work.charge();
        if (x != h)
            throw Code::Unsupported;
    }
    for (const auto& [k, v] : graph.height)
        if ((k.first || k.second) && v != 0)
            throw Code::Unsupported;
    const auto count = 2 * graph.n;
    for (const auto& area : b.area) {
        work.charge();
        if (area != Q(1, count * count))
            throw Code::Unsupported;
    }
    const Q y = frame.length / count, x = y * graph.width;
    return {count, {x / 2, y / 2, h / 2}, x * y * h, y * h};
}
std::pair<Q, Q> lame(const Isotropic& iso, Work& work) {
    if (!isfinite(iso.young) || !isfinite(iso.poisson))
        throw Code::Nonfinite;
    if (iso.young <= 0 || iso.poisson <= -1 || iso.poisson >= Scalar(1) / 2)
        throw Code::InvalidInput;
    // Check the binary exponent before widening a finite scalar into a
    // rational. A huge, finite material value can exhaust the bit budget.
    for (const auto* value : {&iso.young, &iso.poisson}) {
        if (*value == 0)
            continue;
        int exponent = 0;
        (void)frexp(*value, &exponent);
        const auto magnitude = exponent < 0 ? -static_cast<std::int64_t>(exponent)
                                            : static_cast<std::int64_t>(exponent);
        if (static_cast<Size>(magnitude) > work.cap.integer_bits)
            throw Code::ResourceExceeded;
    }
    const Q young(iso.young), nu(iso.poisson);
    work.check(young);
    work.check(nu);
    const Q lambda = young * nu / ((1 + nu) * (1 - 2 * nu)), mu = young / (2 * (1 + nu));
    work.check(lambda);
    work.check(mu);
    return {lambda, mu};
}
} // namespace plate_detail
namespace {
void traction(PgTriple& out, const EndTraction& load, const Dimensions& d, Exponent k, const Q& v,
              Work& work) {
    add(out, load.constant, v * d.area * mean(k, true), work);
    ++k[2];
    add(out, load.slope, v * d.area * d.half[2] * mean(k, true), work);
}
void integrate(PlateAction& out, const PlateTrial& trial, const PlateLoad& load,
               const Dimensions& d, unsigned splits, Work& work) {
    const auto n = out.position.size();
    const auto& t = trial.patch.transform;
    const auto& iso = trial.material;
    for (const auto* traction_field :
         {&load.value.constant, &load.value.slope, &load.variation.constant, &load.variation.slope})
        for (const auto& value : *traction_field)
            work.check(value);
    const auto [lambda, mu] = lame(iso, work);
    storage<PgTriple>(work, 10 * n, 3);
    const auto count = d.cells * d.cells;
    storage<Cell>(work, count);
    storage<Response>(work, count, 1);
    PgValues q(n), v(n), f(n), df(n), applied(n), variation(n);
    transform(
        t,
        [&](unsigned i, unsigned j, const Q& x) {
            add(q[i], out.position[j], x, work);
            add(v[i], out.direction[j], x, work);
        },
        work);
    numeric::Array<Cell> cells(count);
    numeric::Array<Response> responses(count);
    visit(
        trial, d,
        [&](unsigned i, unsigned cell, unsigned j, const Exponent& k, const Q& g) {
            auto& powers = responses[cell].rows[j];
            if (!powers.contains(k)) {
                storage<std::pair<const Exponent, Moments>>(work, 1, 6);
                powers.try_emplace(k);
            }
            for (unsigned a = 0; a < 3; ++a) {
                add_term(cells[cell].f[a][j], k, q[i][a] * g, work);
                add_term(cells[cell].h[a][j], k, v[i][a] * g, work);
            }
        },
        [&](unsigned i, const Exponent& k, const Q& x) {
            traction(applied[i], load.value, d, k, x, work);
            traction(variation[i], load.variation, d, k, x, work);
        },
        work);
    for (unsigned c = 0; c < count; ++c) {
        integrate_cell(responses[c], cells[c], lambda, mu, splits, work);
        out.energy += d.volume * responses[c].energy;
        work.check(out.energy);
    }
    visit(
        trial, d,
        [&](unsigned i, unsigned cell, unsigned j, const Exponent& k, const Q& g) {
            const auto& r = responses[cell].rows[j].at(k);
            for (unsigned a = 0; a < 3; ++a) {
                f[i][a] += g * d.volume * r.p[a];
                df[i][a] += g * d.volume * r.dp[a];
                work.check(f[i][a]);
                work.check(df[i][a]);
            }
        },
        [](unsigned, const Exponent&, const Q&) {}, work);
    auto& r = out.residual;
    auto& dr = out.linearized;
    r.internal.resize(n);
    r.applied.resize(n);
    dr.internal.resize(n);
    dr.applied.resize(n);
    transform(
        t,
        [&](unsigned i, unsigned j, const Q& x) {
            add(r.internal[j], f[i], x, work);
            add(dr.internal[j], df[i], x, work);
            add(r.applied[j], applied[i], x, work);
            add(dr.applied[j], variation[i], x, work);
        },
        work);
}
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
void reduce(PlateResidual& r, const PgSparseChart& chart, PgTraceLimits limits, Work& work) {
    storage<PgTriple>(work, r.internal.size(), 3);
    auto balance = r.internal;
    for (std::size_t i = 0; i < balance.size(); ++i)
        add(balance[i], r.applied[i], -1, work);
    r.dual = take(chart.transpose({chart.data().id, balance}, limits, work.stop));
    const auto& g = chart.equations();
    r.support = take(g.transpose({g.data().id, r.dual.lambda}, limits, work.stop));
}
} // namespace
numeric::Result<PlateAction> plate_action(const PlateTrial& trial, PgChartInput position,
                                          PgChartInput direction, const PlateLoad& load,
                                          PlateLimits limits,
                                          const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.integration, stop};
        const auto d = dimensions(trial, work);
        PlateAction out;
        out.position = take(trial.chart.position(position, limits.chart, stop));
        out.direction = take(trial.chart.tangent(direction, limits.chart, stop));
        integrate(out, trial, load, d, limits.determinant_splits, work);
        reduce(out.residual, trial.chart, limits.chart, work);
        reduce(out.linearized, trial.chart, limits.chart, work);
        work.charge(0);
        return out;
    });
}
} // namespace uvlas::structure::shell
