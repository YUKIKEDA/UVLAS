#include "numeric/owned_array.hpp"
#include "structure/pg_stiffness_detail.hpp"

namespace uvlas::structure::shell {
namespace {
using namespace stiffness_detail;
struct Entry {
    unsigned row, column;
    Q value;
};
struct Table {
    numeric::Array<Entry> terms;
    numeric::Array<Gradient> rows;
    numeric::Array<unsigned> cell;
    Z common{1};
};
unsigned index(const Exponent& e, numeric::Array<Exponent>& list, Work& work) {
    work.charge(list.size());
    const auto it = std::ranges::find(list, e);
    if (it != list.end())
        return static_cast<unsigned>(it - list.begin());
    storage<Exponent>(work, 1);
    list.push_back(e);
    return static_cast<unsigned>(list.size() - 1);
}
Table coefficients(Data& d, const PlateTrial& trial, const Dimensions& dim, Work& work) {
    Table t;
    std::map<std::array<unsigned, 3>, unsigned> rows;
    visit(
        trial, dim,
        [&](unsigned i, unsigned cell, unsigned axis, const Exponent& e, const Q& x) {
            const auto power = index(e, d.powers, work);
            const std::array key{cell, axis, power};
            auto pos = rows.find(key);
            if (pos == rows.end()) {
                storage<Gradient>(work, 1, 3);
                storage<unsigned>(work, 1);
                pos = rows.emplace(key, static_cast<unsigned>(t.rows.size())).first;
                auto& row = t.rows.emplace_back();
                row.axis = axis;
                row.power = power;
                t.cell.push_back(cell);
            }
            storage<Entry>(work, 1, 1);
            t.terms.push_back({pos->second, i, x});
            t.common = lcm(t.common, denominator(x));
            inspect(t.common, work);
        },
        [](unsigned, const Exponent&, const Q&) {}, work);
    for (auto& term : t.terms) {
        term.value *= t.common;
        work.check(term.value);
    }
    return t;
}
void project(Data& d, Table& t, const PgTransform& transform, const PgValues& q, unsigned component,
             unsigned column, Work& work) {
    // A separate common integer denominator per chart column avoids a
    // rational normalization at every multiply in B' T J.
    Z den = 1;
    for (const auto& x : q) {
        den = lcm(den, denominator(x[component]));
        inspect(den, work);
    }
    storage<Z>(work, q.size() + t.rows.size(), 1);
    numeric::Array<Z> x(q.size()), g(t.rows.size());
    for (unsigned j = 0; j < q.size(); ++j) {
        const auto& r = q[j][component];
        if (r == 0)
            continue;
        const Z value = numerator(r) * (den / denominator(r));
        for (unsigned i = 0; i <= j; ++i) {
            work.charge();
            const auto& u = transform.units()[j * (j + 1) / 2 + i];
            if (u != 0)
                x[i] += Z(u) * value;
        }
    }
    for (const auto& term : t.terms) {
        work.charge();
        if (x[term.column] != 0)
            g[term.row] += numerator(term.value) * x[term.column];
    }
    den *= t.common;
    den <<= transform.bits();
    inspect(den, work);
    Z magnitude = 0;
    for (unsigned i = 0; i < g.size(); ++i) {
        auto& v = g[i];
        if (v == 0)
            continue;
        inspect(v, work);
        v = (v << d.bits) / den;
        inspect(v, work);
        if (column == d.n)
            t.rows[i].shift[component] = std::move(v);
        else if (v != 0) {
            magnitude += abs(v);
            storage<Weight>(work, 1, 1);
            t.rows[i].weights.push_back({column, std::move(v)});
        }
    }
    if (column != d.n)
        d.gradient_max = std::max(d.gradient_max, Q(magnitude, d.den));
}
void moments(Data& d, Work& work) {
    // Mean of a product of four monomials. Odd powers vanish. Keep
    // parity-sparse moment rows in integer units of 1/common.
    const auto m = d.powers.size();
    storage<unsigned>(work, m * m);
    d.sums.reserve(m * m);
    for (const auto& a : d.powers)
        for (const auto& b : d.powers)
            d.sums.push_back(index(plus(a, b), d.pairs, work));
    Z common = 1;
    for (unsigned axis = 0; axis < 3; ++axis) {
        unsigned degree = 0;
        for (const auto& e : d.pairs)
            degree = std::max(degree, 2 * e[axis]);
        Z den = 1;
        for (unsigned i = 1; i <= degree + 1; i += 2)
            den = lcm(den, Z(i));
        common *= den;
    }
    inspect(common, work);
    d.common = common;
    storage<numeric::Array<Weight>>(work, d.pairs.size());
    d.moments.resize(d.pairs.size());
    for (unsigned i = 0; i < d.pairs.size(); ++i) {
        for (unsigned j = 0; j < d.pairs.size(); ++j) {
            work.charge();
            const auto [x, y, z] = plus(d.pairs[i], d.pairs[j]);
            if (((x | y | z) & 1U) != 0U)
                continue;
            storage<Weight>(work, 1, 1);
            d.moments[i].push_back({j, common / ((x + 1) * (y + 1) * (z + 1))});
        }
    }
}
} // namespace
numeric::Result<PlateStiffness> PlateStiffness::prepare(const PlateTrial& trial, unsigned bits,
                                                        PlateLimits limits,
                                                        const std::stop_token& stop) noexcept {
    return build(trial, bits, limits, false, stop);
}
numeric::Result<PlateStiffness> PlateStiffness::original(const PlateTrial& trial, unsigned bits,
                                                         PlateLimits limits,
                                                         const std::stop_token& stop) noexcept {
    return build(trial, bits, limits, true, stop);
}
numeric::Result<PlateStiffness> PlateStiffness::build(const PlateTrial& trial, unsigned bits,
                                                      PlateLimits limits, bool original_rows,
                                                      const std::stop_token& stop) noexcept {
    return attempt([&] {
        Work work{limits.integration, stop};
        const auto dim = dimensions(trial, work);
        const auto [lambda, mu] = lame(trial.material, work);
        if (bits == 0 || bits > 1535 || bits >= work.cap.integer_bits)
            throw Code::ResourceExceeded;
        const auto& chart = trial.chart.data();
        storage<Data>(work, 1);
        auto owner = std::make_shared<Data>();
        auto& d = *owner;
        d.id = original_rows ? trial.chart.equations().data().id : chart.id;
        d.n = original_rows ? trial.chart.equations().data().columns
                            : static_cast<unsigned>(chart.free_columns.size());
        d.volume = dim.volume;
        d.bits = bits;
        d.determinant_splits = limits.determinant_splits;
        d.den = Z(1) << bits;
        d.material = lcm(denominator(lambda), denominator(mu));
        d.lambda = numerator(lambda) * (d.material / denominator(lambda));
        d.mu = numerator(mu) * (d.material / denominator(mu));
        inspect(d.lambda, work);
        inspect(d.mu, work);
        inspect(d.material, work);
        storage<Cell>(work, Size{dim.cells} * dim.cells);
        d.cells.resize(Size{dim.cells} * dim.cells);
        auto table = coefficients(d, trial, dim, work);
        storage<PgTriple>(work, d.n, 3);
        PgValues free(d.n);
        if (original_rows) {
            for (unsigned i = 0; i < d.n; ++i) {
                free[i][0] = 1;
                project(d, table, trial.patch.transform, free, 0, i, work);
                free[i][0] = 0;
            }
        } else {
            const auto shift = trial.chart.position({chart.id, free}, limits.chart, stop);
            if (!shift)
                throw shift.error();
            for (unsigned a = 0; a < 3; ++a)
                project(d, table, trial.patch.transform, *shift, a, d.n, work);
            for (unsigned i = 0; i < d.n; ++i) {
                free[i][0] = 1;
                const auto column = trial.chart.tangent({chart.id, free}, limits.chart, stop);
                if (!column)
                    throw column.error();
                project(d, table, trial.patch.transform, *column, 0, i, work);
                free[i][0] = 0;
            }
        }
        for (std::size_t i = 0; i < table.rows.size(); ++i)
            d.cells[table.cell[i]].push_back(std::move(table.rows[i]));
        moments(d, work);
        work.charge(0);
        return PlateStiffness(std::move(owner));
    });
}
} // namespace uvlas::structure::shell
