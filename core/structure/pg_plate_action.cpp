#include "structure/pg_plate_action.hpp"

#include "structure/pg_chart_detail.hpp"

#include <map>
#include <utility>

namespace uvlas::structure::shell {
namespace {
using namespace chart_detail;
using Exponent = std::array<unsigned, 3>;
using Poly = std::map<Exponent, Q>;
using Field = std::array<std::array<Poly, 3>, 3>;
struct Cell {
    Field f, h;
};
struct Response {
    Field p, dp;
    Q energy{};
};
void accumulate(Poly& p, const Exponent& k, const Q& v, Work& work) {
    work.charge();
    if (v == 0)
        return;
    auto it = p.find(k);
    if (it == p.end()) {
        storage<Poly::value_type>(work, 1, 1);
        it = p.try_emplace(k).first;
    }
    it->second += v;
    work.check(it->second);
    if (it->second == 0)
        p.erase(it);
}
void axpy(Poly& p, const Poly& a, const Q& scale, Work& work) {
    for (const auto& [k, v] : a)
        accumulate(p, k, v * scale, work);
}
Exponent sum(const Exponent& a, const Exponent& b) {
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}
void multiply(Poly& p, const Poly& a, const Poly& b, const Q& scale, Work& work) {
    for (const auto& [i, x] : a)
        for (const auto& [j, y] : b)
            accumulate(p, sum(i, j), x * y * scale, work);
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
Q moment(const Poly& p, const Exponent& e, Work& work) {
    Q value = 0;
    for (const auto& [k, v] : p) {
        work.charge();
        value += v * mean(sum(k, e));
    }
    work.check(value);
    return value;
}
void orientation(const Field& f, Work& work) {
    Poly det;
    for (unsigned i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        Poly minor;
        multiply(minor, f[1][j], f[2][k], 1, work);
        multiply(minor, f[1][k], f[2][j], -1, work);
        multiply(det, f[0][i], minor, 1, work);
    }
    // A sufficient whole-cell bound. Never accept an inconclusive sign.
    Q middle = 0, radius = 0;
    for (const auto& [k, v] : det) {
        work.charge();
        if (k == Exponent{})
            middle = v;
        else
            radius += abs(v);
    }
    if (middle <= 0)
        throw Code::GeometryInvalid;
    if (middle <= radius)
        throw Code::PrecisionUnresolved;
}
Response stvk(const Cell& cell, const Q& lambda, const Q& mu, Work& work) {
    const auto& [f, h] = cell;
    orientation(f, work);
    Field e, s, ds;
    Poly tr, dtr;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            if (i == j)
                accumulate(e[i][j], {}, -Q(1, 2), work);
            for (unsigned k = 0; k < 3; ++k) {
                multiply(e[i][j], f[k][i], f[k][j], Q(1, 2), work);
                multiply(ds[i][j], f[k][i], h[k][j], mu, work);
                multiply(ds[i][j], h[k][i], f[k][j], mu, work);
                if (i == j)
                    multiply(dtr, f[k][i], h[k][j], 1, work);
            }
            if (i == j)
                axpy(tr, e[i][j], 1, work);
            axpy(s[i][j], e[i][j], 2 * mu, work);
        }
    for (unsigned i = 0; i < 3; ++i) {
        axpy(s[i][i], tr, lambda, work);
        axpy(ds[i][i], dtr, lambda, work);
    }
    Response out;
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned j = 0; j < 3; ++j) {
            for (const auto& [k, x] : e[i][j])
                out.energy += x * moment(s[i][j], k, work) / 2;
            for (unsigned k = 0; k < 3; ++k) {
                multiply(out.p[i][j], f[i][k], s[k][j], 1, work);
                multiply(out.dp[i][j], h[i][k], s[k][j], 1, work);
                multiply(out.dp[i][j], f[i][k], ds[k][j], 1, work);
            }
        }
    work.check(out.energy);
    return out;
}
struct Dimensions {
    unsigned cells;
    PgTriple half;
    Q volume, area;
};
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
template <class Apply>
void transform(const PgTransform& t, const Apply& apply, Work& work) {
    const auto units = t.units();
    const auto den = boost::multiprecision::cpp_int(1) << t.bits();
    for (unsigned j = 0; j < t.basis().basis.size(); ++j)
        for (unsigned i = 0; i <= j; ++i) {
            work.charge();
            const auto& u = units[j * (j + 1) / 2 + i];
            if (u != 0)
                apply(i, j, Q(boost::multiprecision::cpp_int(u), den));
        }
}
template <class Gradient, class Face>
void visit(const PlateTrial& trial, const Dimensions& d, const Gradient& gradient, const Face& face,
           Work& work) {
    const auto& b = trial.patch.transform.basis();
    const Q scale = d.half[2] / trial.patch.frame.length;
    const std::array<Q, 3> factor{1, scale, scale * scale / 2};
    for (unsigned i = 0; i < b.basis.size(); ++i) {
        for (const auto& term : b.basis[i]) {
            work.charge();
            const auto& r = b.rows.at(term.column);
            const Exponent k{r.power.first, r.power.second, static_cast<unsigned>(r.field)};
            const Q v = term.weight * factor.at(k[2]);
            if (r.s + 1 == d.cells)
                face(i, k, v);
            for (unsigned j = 0; j < 3; ++j)
                if (k[j] > 0) {
                    auto reduced = k;
                    --reduced[j];
                    const Q derivative = v * k[j] / d.half[j];
                    work.check(derivative);
                    gradient(i, r.s * d.cells + r.t, j, reduced, derivative);
                }
        }
    }
}
void traction(PgTriple& out, const EndTraction& load, const Dimensions& d, Exponent k, const Q& v,
              Work& work) {
    add(out, load.constant, v * d.area * mean(k, true), work);
    ++k[2];
    add(out, load.slope, v * d.area * d.half[2] * mean(k, true), work);
}
void integrate(PlateAction& out, const PlateTrial& trial, const PlateLoad& load,
               const Dimensions& d, Work& work) {
    const auto n = out.position.size();
    const auto& t = trial.patch.transform;
    const auto& iso = trial.material;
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
    for (const auto* traction_field :
         {&load.value.constant, &load.value.slope, &load.variation.constant, &load.variation.slope})
        for (const auto& value : *traction_field)
            work.check(value);
    const Q young(iso.young), nu(iso.poisson);
    work.check(young);
    work.check(nu);
    const Q lambda = young * nu / ((1 + nu) * (1 - 2 * nu)), mu = young / (2 * (1 + nu));
    work.check(lambda);
    work.check(mu);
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
    std::vector<Cell> cells(count);
    visit(
        trial, d,
        [&](unsigned i, unsigned cell, unsigned j, const Exponent& k, const Q& g) {
            for (unsigned a = 0; a < 3; ++a) {
                accumulate(cells[cell].f[a][j], k, q[i][a] * g, work);
                accumulate(cells[cell].h[a][j], k, v[i][a] * g, work);
            }
        },
        [&](unsigned i, const Exponent& k, const Q& x) {
            traction(applied[i], load.value, d, k, x, work);
            traction(variation[i], load.variation, d, k, x, work);
        },
        work);
    std::vector<Response> responses;
    responses.reserve(count);
    for (const auto& cell : cells) {
        responses.push_back(stvk(cell, lambda, mu, work));
        out.energy += d.volume * responses.back().energy;
        work.check(out.energy);
    }
    visit(
        trial, d,
        [&](unsigned i, unsigned cell, unsigned j, const Exponent& k, const Q& g) {
            const auto& r = responses[cell];
            for (unsigned a = 0; a < 3; ++a) {
                f[i][a] += g * d.volume * moment(r.p[a][j], k, work);
                df[i][a] += g * d.volume * moment(r.dp[a][j], k, work);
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
        integrate(out, trial, load, d, work);
        reduce(out.residual, trial.chart, limits.chart, work);
        reduce(out.linearized, trial.chart, limits.chart, work);
        work.charge(0);
        return out;
    });
}
} // namespace uvlas::structure::shell
