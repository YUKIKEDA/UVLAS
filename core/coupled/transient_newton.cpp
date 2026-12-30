#include "coupled/transient_newton.hpp"

#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"
#include "structure/pg_stiffness.hpp"

#include <Eigen/SparseLU>

#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::chart_detail;
using Vector = numeric::KrylovVector;
using Plane = std::span<const double>;
using Point = aero::detail::MaterialPosition;
using Rows = std::span<const aero::detail::TransportRow>;
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
Q words(numeric::WordPair p) {
    return Q(p.hi) + Q(p.lo);
}
struct State {
    transfer::Key key;
    PgValues r, v;
    std::vector<Point> x;
};
struct Problem {
    const TransientModel& m;
    const TransientSeed& seed;
    const TransientControls& c;
    const std::stop_token& stop;
    numeric::ExecutionBudget* execution;
    void check() const {
        if (execution)
            (void)take(execution->inspect(stop));
    }
    Q factor;
    PgValues zero;
    // Positions are free coordinates, whereas stored velocities are physical.
    void kinematics(State& y) const {
        const auto& columns = m.plate.trial.chart.data().free_columns;
        const auto& a = seed.parent->current().position;
        const auto& b = seed.parent->earlier().position;
        y.v.resize(columns.size());
        for (std::size_t i = 0; i < columns.size(); ++i) {
            for (unsigned k = 0; k < 3; ++k)
                y.v[i][k] = (3 * y.r[i][k] - 4 * a.at(i)[k] + b.at(i)[k]) / (2 * m.plate.step);
        }
    }
    TransientAction evaluate(const State& y, Plane high = {}, Plane low = {}) const {
        check();
        if ((!high.empty() && high.size() != 3 * (y.r.size() + y.x.size())) ||
            (!low.empty() && low.size() != high.size()))
            throw Code::InvalidInput;
        const auto id = seed.position.id;
        PgValues dr(y.r.size()), dv(y.r.size());
        std::vector<Point> dx;
        dx.reserve(y.x.size());
        std::size_t index = 0;
        auto component = [&]() {
            if (high.empty())
                return numeric::WordPair{};
            const auto i = index++;
            return numeric::WordPair{high[i], low.empty() ? 0. : low[i]};
        };
        for (std::size_t i = 0; i < dr.size(); ++i)
            for (unsigned k = 0; k < 3; ++k) {
                dr[i][k] = words(component());
                dv[i][k] = factor * dr[i][k];
            }
        for (const auto& p : y.x)
            dx.push_back({p.id, {component(), component(), component()}});
        const TransientInput value{seed.parent,
                                   y.key,
                                   seed.parent->current().time + m.plate.step,
                                   {{id, y.r}, {id, y.v}, seed.load},
                                   y.x,
                                   seed.wind,
                                   seed.origin};
        const TransientDirection direction{seed.parent, y.key, {{id, dr}, {id, dv}, {id, zero}},
                                           dx,          {},    {}};
        auto action = transient_action(m, value, direction, c.endpoint, stop);
        check();
        return take(std::move(action));
    }
};
struct System {
    std::vector<Q> residual, width;
    Vector scales;
    Q merit{};
    bool zero_balanced = true;
    void append(const Q& value, const Q& radius, double scale) {
        residual.push_back(value);
        width.push_back(radius);
        scales.push_back(scale);
        const Q bound = (abs(value) + radius) / Q(scale);
        merit = std::max(merit, bound);
    }
};
System collect(const TransientAction& a, const TransientControls& c, bool tangent) {
    System out;
    const auto& f = (tangent ? a.structure.derivative : a.structure.value).balance.dual.free_force;
    const auto& w = tangent ? a.derivative_width : a.reduced_width;
    // The Case sets a positive original-force width budget in N. It
    // supplies a search scale only, never an acceptance allowance.
    const auto force =
        c.force_tolerance == 0 ? c.endpoint.value.original.convert_to<double>() : c.force_tolerance;
    if (!std::isfinite(force) || force <= 0)
        throw Code::PrecisionUnresolved;
    for (std::size_t i = 0; i < f.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            out.append(f[i][k], w.at(i)[k], force);
            if (c.force_tolerance == 0)
                out.zero_balanced &= f[i][k] == 0 && w.at(i)[k] == 0;
        }
    const auto rows = a.candidate->wake()->rows();
    const auto& g = c.endpoint.flow.growth;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& row = rows[i];
        if (tangent && a.flow.transport.at(i).id != row.id)
            throw Code::StaleGeneration;
        const auto& components = tangent ? a.flow.transport[i].residual : row.residual;
        for (unsigned k = 0; k < 3; ++k) {
            const auto [value, radius] = grid::read(components[k]);
            const auto tolerance = g.tolerance(row.stencil, k);
            // Only the linear search needs a positive divisor. The original
            // interval must still pass WakeGrowth's componentwise zero gate.
            const auto cap = row.stencil == aero::detail::Stencil::Bdf2 ? g.history_tolerance
                                                                        : g.birth_tolerance;
            out.append(value, radius, tolerance > 0 ? tolerance : cap);
            if (tolerance == 0)
                out.zero_balanced &= value == 0 && radius == 0;
        }
    }
    return out;
}
struct Linear final : numeric::KrylovOperator {
    const Problem& p;
    const State& y;
    const System& base;
    Rows rows;
    using Sparse = Eigen::SparseMatrix<double, Eigen::ColMajor, numeric::Index>;
    Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>> factorization;
    // Fixed structural right preconditioner for this Newton point only.
    // M acts independently in the three Cartesian components. Apply three
    // distinct scalar columns per pass and retain all K couplings. The
    // physical residual always uses the original continuous moments.
    void factor() {
        const auto& plate = p.m.plate;
        const auto& chart = plate.trial.chart;
        const auto& limits = p.c.endpoint.plate;
        const auto id = chart.data().id;
        const auto stiffness =
            take(shell::PlateStiffness::prepare(plate.trial, 192, limits, p.stop));
        p.check();
        const auto matrix = take(stiffness.assemble({id, y.r}, limits.integration, p.stop));
        const numeric::Index n = matrix.order;
        if (n == 0 || matrix.order != y.r.size() * 3 ||
            matrix.order > limits.integration.bytes / sizeof(double) / matrix.order / 4)
            throw Code::ResourceExceeded;
        Sparse k(n, n);
        k.reserve(n * n);
        PgValues columns(y.r.size());
        for (std::size_t first = 0; first < y.r.size(); first += 3) {
            p.check();
            const auto end = std::min(y.r.size(), first + 3);
            for (auto j = first; j < end; ++j)
                columns[j][j - first] = 1;
            const auto field = take(chart.tangent({id, columns}, limits.chart, p.stop));
            const auto original = take(shell::plate_mass(plate.trial, plate.density, {id, field},
                                                         limits.integration, p.stop));
            const auto mass = take(chart.transpose({id, original}, limits.chart, p.stop));
            for (auto j = first; j < end; ++j) {
                columns[j][j - first] = 0;
                for (unsigned axis = 0; axis < 3; ++axis) {
                    const auto col = 3 * j + axis;
                    k.startVec(static_cast<numeric::Index>(col));
                    for (std::size_t i = 0; i < matrix.order; ++i) {
                        const auto hi = std::max(i, col), lo = std::min(i, col);
                        Q entry = matrix.tangent.at(hi * (hi + 1) / 2 + lo) * matrix.scale;
                        if (i % 3 == axis)
                            entry += p.factor * p.factor * mass.free_force.at(i / 3)[j - first];
                        const double value = entry.convert_to<double>();
                        if (!std::isfinite(value))
                            throw Code::PrecisionUnresolved;
                        if (value != 0)
                            k.insertBack(static_cast<numeric::Index>(i),
                                         static_cast<numeric::Index>(col)) = value;
                    }
                }
            }
        }
        k.finalize();
        p.check();
        factorization.compute(k);
        p.check();
        if (factorization.info() != Eigen::Success)
            throw Failure(Code::FactorizationFailed, "j1.dynamic.factor");
    }
    Linear(const Problem& problem, const State& state, const System& system, Rows r)
        : p(problem), y(state), base(system), rows(r) {
        factor();
    }
    numeric::Result<Vector> precondition(Plane x, const std::stop_token&) const override {
        Vector z(x.begin(), x.end());
        const Eigen::Map<const Eigen::VectorXd> rhs(x.data(),
                                                    static_cast<Eigen::Index>(3 * y.r.size()));
        const Eigen::VectorXd d = factorization.solve(rhs);
        if (factorization.info() != Eigen::Success || !d.allFinite())
            return std::unexpected(Failure(Code::LinearUnconverged, "j1.dynamic.solve"));
        std::copy_n(d.data(), 3 * y.r.size(), z.begin());
        const double h = (1 / p.factor).convert_to<double>();
        for (std::size_t i = 0; i < rows.size(); ++i)
            if (rows[i].stencil == aero::detail::Stencil::Bdf2)
                for (unsigned k = 0; k < 3; ++k)
                    z[3 * (y.r.size() + i) + k] *= h;
        return z;
    }
    numeric::Result<Vector> apply(Plane x, const std::stop_token&) const override {
        return attempt([&] {
            auto d = collect(p.evaluate(y, x), p.c, true);
            Vector z;
            for (const auto& v : d.residual)
                z.push_back(v.convert_to<double>());
            return z;
        });
    }
    numeric::Result<Vector> residual(Plane high, Plane low, const std::stop_token&) const override {
        return attempt([&] {
            p.check();
            System d;
            if (std::ranges::any_of(high, [](double v) { return v != 0; }) ||
                std::ranges::any_of(low, [](double v) { return v != 0; }))
                d = collect(p.evaluate(y, high, low), p.c, true);
            Vector z;
            for (std::size_t i = 0; i < base.residual.size(); ++i) {
                Q v = -base.residual[i], radius = base.width[i];
                if (!d.residual.empty()) {
                    v -= d.residual.at(i);
                    radius += d.width.at(i);
                }
                // Do not inject enclosure widths into the Arnoldi basis.
                // Reserve half of each linear tolerance for propagation and conversion.
                const Q bound = abs(v);
                double value = bound.convert_to<double>();
                if (!std::isfinite(value))
                    throw Code::PrecisionUnresolved;
                if (Q(value) < bound)
                    value = std::nextafter(value, std::numeric_limits<double>::infinity());
                if (2 * (radius + abs(Q(value) - bound)) >
                    Q(base.scales[i]) * Q(p.c.linear_fraction))
                    throw Failure(Code::PrecisionUnresolved, "j1.dynamic.width");
                z.push_back(v < 0 ? -value : value);
            }
            return z;
        });
    }
};
} // namespace
numeric::Result<TransientStep> solve_transient(const TransientModel& m, const TransientSeed& seed,
                                               const TransientControls& c,
                                               const std::stop_token& stop,
                                               numeric::ExecutionBudget* execution) noexcept {
    return attempt([&] {
        if (execution)
            (void)take(execution->inspect(stop));
        Work work{c.endpoint.plate.integration, stop};
        work.check(m.plate.step);
        const auto& g = c.endpoint.flow.growth;
        if (!std::isfinite(c.force_tolerance) || c.force_tolerance < 0)
            throw Code::InvalidInput;
        for (double t : {c.linear_fraction, g.birth_tolerance, g.history_tolerance})
            if (!std::isfinite(t) || t <= 0)
                throw Code::InvalidInput;
        if (!seed.parent || m.plate.step <= 0 || c.linear_fraction >= 1 || !c.iterations ||
            !c.line_trials)
            throw Code::InvalidInput;
        const auto& chart = m.plate.trial.chart;
        const auto n = chart.data().free_columns.size();
        const auto count = chart.equations().data().columns;
        if (seed.parent->current().id != chart.data().id ||
            seed.key.trial <= seed.parent->grid().key.trial)
            throw Code::StaleGeneration;
        validate(seed.position, chart.data().id, n, work);
        validate(seed.load, chart.data().id, count, work);
        if (seed.positions.size() > g.material_points ||
            n > std::numeric_limits<std::size_t>::max() / 3 ||
            seed.positions.size() > std::numeric_limits<std::size_t>::max() / 3 - n)
            throw Code::ResourceExceeded;
        storage<Point>(work, seed.positions.size());
        storage<PgTriple>(work, count, 3);
        storage<PgTriple>(work, n + seed.positions.size(), 3);
        const Problem p{m, seed, c, stop, execution, 3 / (2 * m.plate.step), PgValues(count)};
        State y{seed.key,
                {seed.position.values.begin(), seed.position.values.end()},
                {},
                {seed.positions.begin(), seed.positions.end()}};
        p.kinematics(y);
        auto a = p.evaluate(y);
        auto system = collect(a, c, false);
        auto key = y.key;
        std::vector<double> fractions;
        std::uint64_t products = 0;
        while (!system.zero_balanced || system.merit > 1 ||
               !a.candidate->wake()->transport_converged()) {
            if (fractions.size() >= c.iterations)
                throw Failure(Code::NonlinearUnconverged, "j1.iterations");
            if (execution) {
                const auto started = execution->begin_iteration(stop);
                if (!started)
                    throw started.error();
            }
            const auto rows = a.candidate->wake()->rows();
            y.x.clear();
            for (const auto& r : rows)
                y.x.push_back({r.id, r.position});
            const Linear op(p, y, system, rows);
            auto step =
                take(numeric::gmres(op, system.scales, c.linear_fraction / 2, c.linear, stop));
            products += step.actions;
            p.check();
            bool improved = false;
            double fraction = 1;
            for (unsigned trial = 0; trial < c.line_trials && fraction > 0;
                 ++trial, fraction *= .5) {
                p.check();
                work.charge();
                if (key.trial == std::numeric_limits<std::uint64_t>::max())
                    throw Code::ResourceExceeded;
                ++key.trial;
                State next = y;
                next.key = key;
                std::size_t index = 0;
                auto delta = [&]() -> Q {
                    const auto i = index++;
                    return Q(fraction) * (Q(step.value.at(i)) + Q(step.low.at(i)));
                };
                for (auto& r : next.r)
                    for (auto& v : r)
                        v += delta();
                p.kinematics(next);
                Q error{};
                for (auto& point : next.x)
                    for (auto& v : point.position)
                        v = grid::pack(words(v) + delta(), error,
                                       c.endpoint.mapping.conversion.metres);
                try {
                    auto candidate = p.evaluate(next);
                    auto updated = collect(candidate, c, false);
                    if (updated.merit < system.merit) {
                        fractions.push_back(fraction);
                        y = std::move(next);
                        a = std::move(candidate);
                        system = std::move(updated);
                        improved = true;
                        break;
                    }
                } catch (const Failure& f) {
                    if (f.code != Code::GeometryInvalid)
                        throw;
                }
            }
            p.check();
            if (!improved)
                throw Failure(Code::NonlinearUnconverged, "j1.line");
        }
        p.check();
        return TransientStep{std::move(a), std::move(y.r), std::move(y.v), std::move(fractions),
                             products};
    });
}
} // namespace uvlas::coupled::j1
