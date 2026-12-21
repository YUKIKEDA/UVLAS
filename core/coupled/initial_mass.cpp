#include "coupled/initial_mass.hpp"

#include "structure/pg_plate_detail.hpp"

#include <cmath>
#include <utility>

namespace uvlas::coupled::j1::initial {
namespace {
using namespace structure;
using namespace structure::shell;
using namespace structure::shell::plate_detail;
using Index = Eigen::Index;
using Z = boost::multiprecision::cpp_int;
using Row = std::vector<Q>;
Q t(const PgTransform& tr, std::size_t i, std::size_t j) {
    return Q(Z(tr.units()[j * (j + 1) / 2 + i]), Z(1) << tr.bits());
}
double number(const Q& x) {
    const double d = x.convert_to<double>();
    if (!std::isfinite(d) || (d == 0 && x != 0))
        throw Code::PrecisionUnresolved;
    return d;
}
void insert(Matrix& a, std::size_t i, std::size_t j, const Q& x) {
    const auto value = number(x);
    for (unsigned k = 0; k < 3; ++k)
        a(static_cast<Index>(3 * i + k), static_cast<Index>(3 * j + k)) = value;
}
Q entry(const PgRankData& rank, std::size_t i, std::size_t j, const std::array<Q, 3>& scale,
        Work& w) {
    Q sum = 0;
    for (const auto& a : rank.basis[i]) {
        const auto& x = rank.rows.at(a.column);
        for (const auto& b : rank.basis[j]) {
            w.charge();
            const auto& y = rank.rows.at(b.column);
            if (x.s != y.s || x.t != y.t)
                continue;
            const auto u = x.power.first + y.power.first, v = x.power.second + y.power.second;
            const auto r = static_cast<unsigned>(x.field), s = static_cast<unsigned>(y.field);
            if ((u | v | (r + s)) % 2 != 0)
                continue;
            sum +=
                a.weight * b.weight * scale.at(r) * scale.at(s) / (u + 1) / (v + 1) / (r + s + 1);
        }
    }
    w.check(sum);
    return sum;
}
// The candidate block must not amplify roundoff by solving directly
// with nearly parallel high-order trace rows. Orthogonalize only the
// independent patch rows in expanded precision, preserving their order
// and rank. Acceptance still uses the full original exact equations.
void condition_rows(Mass& out, const PgSparseChart& chart, std::size_t n, Work& w) {
    const auto& pivots = chart.data().pivots;
    storage<Scalar>(w, n * pivots.size());
    std::vector<Scalar> data(n * pivots.size());
    for (std::size_t i = 0; i < pivots.size(); ++i) {
        auto* row = data.data() + i * n;
        for (const auto& entry : chart.equations().data().entries(pivots[i].original))
            row[entry.column] = entry.weight.convert_to<Scalar>();
        for (unsigned pass = 0; pass < 2; ++pass)
            for (std::size_t j = 0; j < i; ++j) {
                const auto* prior = data.data() + j * n;
                Scalar dot = 0;
                for (std::size_t k = 0; k < n; ++k) {
                    w.charge();
                    dot += row[k] * prior[k];
                }
                for (std::size_t k = 0; k < n; ++k)
                    row[k] -= dot * prior[k];
            }
        Scalar norm = 0;
        for (std::size_t j = 0; j < n; ++j)
            norm += row[j] * row[j];
        if (!isfinite(norm) || norm <= 0)
            throw Code::PrecisionUnresolved;
        norm = sqrt(norm);
        for (std::size_t j = 0; j < n; ++j) {
            row[j] /= norm;
            const double value = row[j].convert_to<double>();
            for (unsigned k = 0; k < 3; ++k)
                out.constraint(static_cast<Index>(3 * i + k), static_cast<Index>(3 * j + k)) =
                    value;
        }
    }
}
// Recover C in the same basis as the unconditioned mass: C T = C_pg.
void constraints(Mass& out, const PlateTrial& p, std::size_t n, std::size_t order, Work& w) {
    const auto& chart = p.chart;
    const auto& tr = p.patch.transform;
    const auto& g = chart.equations().data();
    const auto& pivots = chart.data().pivots;
    for (std::size_t i = 0; i < pivots.size(); ++i) {
        const auto offset = (n + i) * order;
        for (const auto& a : g.entries(pivots[i].original)) {
            w.charge();

            out.kkt[offset + a.column] = a.weight;
        }
        for (std::size_t j = 0; j < n; ++j) {
            auto& x = out.kkt[offset + j];
            for (std::size_t k = 0; k < j; ++k) {
                w.charge();
                if (out.kkt[offset + k] != 0)
                    x -= out.kkt[offset + k] * t(tr, k, j);
            }
            x /= t(tr, j, j);
            w.check(x);
            out.kkt[j * order + n + i] = x;
        }
    }
}
void condition(Mass& out, const PgTransform& tr, std::size_t n, std::size_t order, Work& w) {
    storage<Q>(w, n * n, 1);
    Row mt(n * n);
    transform(
        tr,
        [&](unsigned i, unsigned j, const Q& value) {
            for (std::size_t r = 0; r < n; ++r) {
                w.charge();
                const auto& a = out.kkt[r * order + i];
                if (a != 0) {
                    mt[r * n + j] += a * value;
                    w.check(mt[r * n + j]);
                }
            }
        },
        w);
    for (std::size_t i = 0; i < n; ++i)
        for (std::size_t j = i; j < n; ++j) {
            Q x = 0;
            for (std::size_t k = 0; k <= i; ++k) {
                w.charge();
                if (mt[k * n + j] != 0)
                    x += t(tr, k, i) * mt[k * n + j];
            }
            w.check(x);
            insert(out.cartesian, i, j, x);
            insert(out.cartesian, j, i, x);
        }
}
void divide(PgTriple& x, const Q& d, Work& w) {
    if (d == 0)
        throw Code::FactorizationFailed;
    for (auto& a : x) {
        a /= d;
        w.check(a);
    }
}
// The scalar KKT has a positive definite leading mass and a negative
// definite Schur complement on the chart's independent support rows.
void solve(Row& a, PgValues& rhs, std::size_t n, Work& w) {
    const auto order = rhs.size();
    for (std::size_t j = 0; j < order; ++j) {
        const auto& pivot = a[j * order + j];
        if ((j < n && pivot <= 0) || (j >= n && pivot >= 0))
            throw Code::FactorizationFailed;
        for (auto i = j + 1; i < order; ++i) {
            w.charge();
            if (a[i * order + j] == 0)
                continue;
            const Q f = a[i * order + j] / pivot;
            add(rhs[i], rhs[j], -f, w);
            for (auto k = j + 1; k < order; ++k) {
                w.charge();
                const auto& coeff = a[j * order + k];
                if (coeff != 0) {
                    auto& x = a[i * order + k];
                    x -= f * coeff;
                    w.check(x);
                }
            }
        }
    }
    for (auto j = order; j-- > 0;) {
        for (auto k = j + 1; k < order; ++k) {
            w.charge();
            if (a[j * order + k] != 0)
                add(rhs[j], rhs[k], -a[j * order + k], w);
        }
        divide(rhs[j], a[j * order + j], w);
    }
}
} // namespace
numeric::Result<Mass> assemble_mass(const DynamicPlate& model, const StartupLimits& limits,
                                    PgTraceLimits cap, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{cap, stop};
        const auto& p = model.trial;
        const auto d = dimensions(p, w);
        const auto& tr = p.patch.transform;
        const auto& b = tr.basis();
        const auto n = b.basis.size(), r = p.chart.data().pivots.size(), order = n + r;
        if (limits.max_unknowns < 0 || std::cmp_greater(3 * order, limits.max_unknowns))
            throw Code::ResourceExceeded;
        w.check(model.density);
        if (model.density <= 0)
            throw Code::InvalidInput;
        storage<Q>(w, order * order, 1);
        storage<double>(w, 9 * order * n);
        Mass out{Matrix::Zero(static_cast<Index>(3 * n), static_cast<Index>(3 * n)),
                 Matrix::Zero(static_cast<Index>(3 * r), static_cast<Index>(3 * n)),
                 Row(order * order), p.chart.data().id, model.density};
        const Q z = d.half[2] / p.patch.frame.length;
        const std::array<Q, 3> scale{1, z, z * z / 2};
        for (std::size_t i = 0; i < n; ++i)
            for (std::size_t j = i; j < n; ++j) {
                const Q x = entry(b, i, j, scale, w) * model.density * d.volume;
                w.check(x);
                out.kkt[i * order + j] = x;
                out.kkt[j * order + i] = x;
            }
        constraints(out, p, n, order, w);
        condition_rows(out, p.chart, n, w);
        condition(out, tr, n, order, w);
        return out;
    });
}
numeric::Result<PgValues> equilibrate(const DynamicPlate& model, Mass&& mass, PgChartInput force,
                                      PgTraceLimits cap, const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work w{cap, stop};
        const auto& p = model.trial;
        const auto& tr = p.patch.transform;
        const auto n = tr.basis().basis.size(), order = n + p.chart.data().pivots.size();
        if (mass.id != p.chart.data().id || mass.density != model.density ||
            mass.kkt.size() != order * order)
            throw Code::StaleGeneration;
        validate(force, mass.id, n, w);
        storage<PgTriple>(w, order, 3);
        PgValues rhs(order);
        for (std::size_t j = 0; j < n; ++j) {
            rhs[j] = force.values[j];
            for (std::size_t k = 0; k < j; ++k) {
                w.charge();
                const auto c = t(tr, k, j);
                if (c != 0)
                    add(rhs[j], rhs[k], -c, w);
            }
            divide(rhs[j], t(tr, j, j), w);
        }
        auto kkt = std::move(mass.kkt);
        solve(kkt, rhs, n, w);
        rhs.resize(n);
        for (auto i = n; i-- > 0;) {
            for (auto j = i + 1; j < n; ++j) {
                w.charge();
                const auto c = t(tr, i, j);
                if (c != 0)
                    add(rhs[i], rhs[j], -c, w);
            }
            divide(rhs[i], t(tr, i, i), w);
        }
        return rhs;
    });
}
} // namespace uvlas::coupled::j1::initial
