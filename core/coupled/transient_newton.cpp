#include "coupled/transient_newton.hpp"

#include "coupled/pg_grid.hpp"
#include "coupled/transient_history_detail.hpp"
#include "structure/pg_chart_detail.hpp"
#include "structure/pg_stiffness.hpp"

#include <Eigen/SparseLU>

#include <array>
#include <bit>
#include <cmath>
#include <limits>

namespace uvlas::coupled::j1 {
namespace step_detail {
using Sparse = Eigen::SparseMatrix<double, Eigen::ColMajor, numeric::Index>;
using Factorization = Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>>;
struct Equilibrium {
    TransientPoint point;
    std::shared_ptr<const Factorization> factor;
};
double search_residual(const structure::Rational& center, const structure::Rational& radius,
                       double scale, double linear_fraction) {
    using Q = structure::Rational;
    using numeric::Code;
    using numeric::Failure;
    const Q bound = abs(center);
    double value = bound.convert_to<double>();
    if (!std::isfinite(value))
        throw Code::PrecisionUnresolved;
    if (Q(value) < bound)
        value = std::nextafter(value, std::numeric_limits<double>::infinity());
    if (!std::isfinite(value))
        throw Code::PrecisionUnresolved;
    const Q budget = Q(scale) * Q(linear_fraction) / 2;
    if (radius > budget)
        throw Failure(Code::PrecisionUnresolved, "j1.dynamic.width");
    // Match the stopping comparison in gmres, including its division rounding.
    // Far from convergence a large RHS can lose more than the absolute
    // tolerance in conversion alone. Never use it as a converged residual.
    if (value / scale <= linear_fraction / 2 && radius + abs(Q(value) - bound) > budget)
        throw Failure(Code::PrecisionUnresolved, "j1.dynamic.width");
    return center < 0 ? -value : value;
}
} // namespace step_detail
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
    std::optional<aero::detail::FixedAge> window{};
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
    TransientAction evaluate(const State& y, TransientPoint& point, Plane high = {}, Plane low = {},
                             const step_detail::MappedHistory* history = nullptr) const {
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
                if (history)
                    dv[i][k] += (-4 * history->plate.parent.position.at(i)[k] +
                                 history->plate.earlier.position.at(i)[k]) /
                                (2 * m.plate.step);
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
        auto action = transient_action(
            m, value, direction, c.endpoint, stop,
            c.endpoint.projection && (!history || window) ? &point : nullptr, history, window);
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
// One GMRES call, one immutable endpoint and one history direction.
// Never publish trial corrections in the reusable fixed-age workspace.
struct EvaluatedCorrection {
    Vector high, low;
    std::optional<TransientAction> evaluated;
    bool matches(const numeric::Correction& result) const {
        const auto same = [](double x, double y) {
            return std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y);
        };
        return evaluated && std::ranges::equal(high, result.value, same) &&
               std::ranges::equal(low, result.low, same);
    }
};
struct Linear final : numeric::KrylovOperator {
    const Problem& p;
    const State& y;
    const System& base;
    Rows rows;
    TransientPoint& point;
    std::shared_ptr<const step_detail::Factorization> factorization;
    const step_detail::MappedHistory* history;
    EvaluatedCorrection* candidate;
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
        step_detail::Sparse k(n, n);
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
        auto prepared = std::make_shared<step_detail::Factorization>();
        prepared->compute(k);
        p.check();
        if (prepared->info() != Eigen::Success)
            throw Failure(Code::FactorizationFailed, "j1.dynamic.factor");
        factorization = std::move(prepared);
    }
    Linear(const Problem& problem, const State& state, const System& system, Rows r,
           TransientPoint& local, std::shared_ptr<const step_detail::Factorization> retained = {},
           const step_detail::MappedHistory* variation = nullptr,
           EvaluatedCorrection* last = nullptr)
        : p(problem),
          y(state),
          base(system),
          rows(r),
          point(local),
          factorization(std::move(retained)),
          history(variation),
          candidate(last) {
        if (!factorization)
            factor();
    }
    numeric::Result<Vector> precondition(Plane x, const std::stop_token&) const override {
        if (candidate)
            candidate->evaluated.reset();
        Vector z(x.begin(), x.end());
        const Eigen::Map<const Eigen::VectorXd> rhs(x.data(),
                                                    static_cast<Eigen::Index>(3 * y.r.size()));
        const Eigen::VectorXd d = factorization->solve(rhs);
        if (factorization->info() != Eigen::Success || !d.allFinite())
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
            auto d = collect(p.evaluate(y, point, x), p.c, true);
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
            if (candidate)
                candidate->evaluated.reset();
            if (std::ranges::any_of(high, [](double v) { return v != 0; }) ||
                std::ranges::any_of(low, [](double v) { return v != 0; })) {
                auto action = p.evaluate(y, point, high, low, history);
                d = collect(action, p.c, true);
                if (candidate) {
                    candidate->high.assign(high.begin(), high.end());
                    candidate->low.assign(low.begin(), low.end());
                    candidate->evaluated.emplace(std::move(action));
                }
            }
            Vector z;
            for (std::size_t i = 0; i < base.residual.size(); ++i) {
                Q v = -base.residual[i], radius = base.width[i];
                if (!d.residual.empty()) {
                    // The history term is already present in the combined
                    // original action. Only Newton corrections use F + J dx.
                    if (history) {
                        v = -d.residual.at(i);
                        radius = d.width.at(i);
                    } else {
                        v -= d.residual.at(i);
                        radius += d.width.at(i);
                    }
                }
                z.push_back(
                    step_detail::search_residual(v, radius, base.scales[i], p.c.linear_fraction));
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
        TransientPoint local;
        auto a = p.evaluate(y, local);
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
            const Linear op(p, y, system, rows, local);
            auto step =
                take(numeric::gmres(op, system.scales, c.linear_fraction / 2, c.linear, stop));
            local = {}; // Discard before evaluating any line-search trial.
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
                    TransientPoint candidate_point;
                    auto candidate = p.evaluate(next, candidate_point);
                    auto updated = collect(candidate, c, false);
                    if (updated.merit < system.merit) {
                        fractions.push_back(fraction);
                        local = std::move(candidate_point);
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

namespace {
namespace flow = aero::detail;
void validate_history(const StepVariation& d, const TransientModel& m, Work& work) {
    const auto& w = *d.owner->wake();
    auto check = [&](const auto& values, const auto& base, auto identify) {
        if (values.size() != base.size())
            throw Code::InvalidInput;
        for (std::size_t i = 0; i < base.size(); ++i) {
            work.charge();
            if (identify(values[i]) != identify(base[i]))
                throw Code::StaleGeneration;
        }
    };
    const auto face = [](const auto& t) { return t.face; };
    check(d.circulation, w.circulation(), face);
    check(d.prior, w.prior_circulation(), face);
    check(d.initial, d.owner->initial(), face);
    check(d.material, w.rows(), [](const auto& t) { return t.id; });
    const auto bands = w.bands();
    const auto te = w.geometry()->topology().trailing().size();
    if (te > bands.size())
        throw Code::InvalidInput;
    check(d.released, bands.first(bands.size() - te),
          [](const auto& t) { return std::pair{t.trailing, t.epoch}; });
    const auto& chart = m.plate.trial.chart;
    const auto& id = chart.data().id;
    for (const auto* state : {&d.current, &d.earlier}) {
        validate({state->id, state->position}, id, chart.data().free_columns.size(), work);
        validate({state->id, state->velocity}, id, chart.equations().data().columns, work);
    }
}
bool equal_position(const aero::Position& a, const aero::Position& b) {
    return std::ranges::equal(a, b, [](auto x, auto y) { return x.hi == y.hi && x.lo == y.lo; });
}
// At a fixed point every stored physical state must recur at equal age.
// Comparing residuals alone would also admit a converged travelling transient.
void verify_fixed_point(const TransientAction& a, Work& work) {
    const auto& parent = *a.parent;
    const auto& child = *a.candidate;
    const auto& w = *parent.wake();
    const auto& v = *child.wake();
    auto require = [](bool ok) {
        if (!ok)
            throw Failure(Code::NonlinearUnconverged, "j1.step.fixed_point");
    };
    for (const auto* state : {&parent.earlier(), &child.current()}) {
        require(state->position == parent.current().position);
        require(state->velocity == parent.current().velocity);
    }
    require(equal_position(w.wind(), v.wind()));
    auto same = [&](auto x, auto y, auto eq) {
        require(std::ranges::equal(x, y, [&](const auto& p, const auto& q) {
            work.charge();
            return eq(p, q);
        }));
    };
    auto gamma = [](const auto& x, const auto& y) {
        return x.face == y.face && words(x.gamma) == words(y.gamma);
    };
    same(w.circulation(), v.circulation(), gamma);
    same(w.prior_circulation(), v.prior_circulation(), gamma);
    same(w.bands(), v.bands(), [](const auto& x, const auto& y) {
        return x.trailing == y.trailing && x.epoch.value + 1 == y.epoch.value &&
               words(x.mu) == words(y.mu);
    });
    same(w.front(), v.front(), [](const auto& x, const auto& y) {
        return x.id.point == y.id.point && equal_position(x.position, y.position);
    });
    same(w.rows(), v.rows(), [](const auto& x, const auto& y) {
        return x.id.point == y.id.point && x.id.epoch.value + 1 == y.id.epoch.value &&
               equal_position(x.position, y.position) && equal_position(x.parent, y.parent) &&
               x.previous.has_value() == y.previous.has_value() &&
               (!x.previous || equal_position(*x.previous, *y.previous));
    });
}
// Shift the same material ID, never a neighbouring row. A new row's old
// position is the old attached TE displacement, not a fabricated age slot.
StepVariation shift(const StepVariation& d, const TransientAction& a, const numeric::Correction& z,
                    std::span<const flow::Motion> bound, Work& work) {
    const auto& wake = *a.candidate->wake();
    StepVariation next{};
    next.owner = a.candidate;
    next.current = a.structure.derivative.endpoint;
    next.earlier = d.current;
    next.prior = d.circulation;
    next.circulation.reserve(a.flow.rows.size());
    next.released.reserve(d.owner->wake()->bands().size());
    for (const auto& row : a.flow.rows)
        next.circulation.push_back({row.equation.face, row.equation.circulation});
    for (const auto& b : a.flow.bands)
        if (b.epoch != wake.material_epoch())
            next.released.push_back(b);
    std::size_t index = 3 * next.current.position.size();
    auto component = [&]() {
        const auto i = index++;
        return numeric::WordPair{z.value.at(i), z.low.at(i)};
    };
    // moving_wing numbers its bound grid consecutively in (chord, span) order.
    auto attached = [&](aero::PointId point) {
        if (point.value >= bound.size() || bound[point.value].point != point)
            throw Code::StaleGeneration;
        return bound[point.value].direction;
    };
    next.material.reserve(wake.rows().size());
    for (const auto& row : wake.rows()) {
        work.charge();
        const auto old = [&] {
            if (row.stencil == flow::Stencil::Birth)
                return attached(row.id.point);
            const auto offset = wake.shifted_window() ? wake.front().size() : 0;
            const auto& prior = d.material.at(offset + next.material.size());
            if (prior.id != row.id)
                throw Code::StaleGeneration;
            return prior.position;
        }();
        next.material.push_back({row.id, {component(), component(), component()}, old});
    }
    if (wake.shifted_window()) {
        if (next.material.size() != d.material.size() || next.released.size() != d.released.size())
            throw Code::StaleGeneration;
        next.owner = d.owner;
        next.current.time = d.current.time;
        next.earlier.time = d.earlier.time;
        for (std::size_t i = 0; i < next.material.size(); ++i)
            next.material[i].id = d.material[i].id;
        for (std::size_t i = 0; i < next.released.size(); ++i)
            next.released[i].epoch = d.released[i].epoch;
    }
    return next;
}
numeric::Result<StepLinearization>
apply_linearization(const TransientModel& m, const TransientInput& x, const StepVariation& d,
                    const TransientControls& c, const std::stop_token& stop,
                    numeric::ExecutionBudget* execution, std::optional<flow::FixedAge> window,
                    step_detail::Equilibrium* retained = nullptr) noexcept {
    return attempt([&] {
        Work work{c.endpoint.plate.integration, stop};
        work.charge();
        if (execution)
            (void)take(execution->inspect(stop));
        if (!x.parent || x.parent != d.owner || !x.parent->matches_model(m) ||
            x.key.trial <= x.parent->grid().key.trial)
            throw Code::StaleGeneration;
        if (!x.parent->wake()->transport_converged())
            throw Code::NonlinearUnconverged;
        work.check(m.plate.step);
        work.check(x.time);
        const auto& g = c.endpoint.flow.growth;
        if (!std::isfinite(c.force_tolerance) || c.force_tolerance < 0)
            throw Code::InvalidInput;
        for (double t : {c.linear_fraction, g.birth_tolerance, g.history_tolerance})
            if (!std::isfinite(t) || t <= 0)
                throw Code::InvalidInput;
        if (m.plate.step <= 0 || c.linear_fraction >= 1 ||
            x.time != x.parent->current().time + m.plate.step)
            throw Code::InvalidInput;
        const auto& trial = m.plate.trial;
        const auto& chart = trial.chart;
        const auto n = chart.data().free_columns.size(),
                   count = static_cast<std::size_t>(chart.equations().data().columns);
        if (x.positions.size() > g.material_points ||
            n > std::numeric_limits<std::size_t>::max() / 3 ||
            x.positions.size() > std::numeric_limits<std::size_t>::max() / 3 - n)
            throw Code::ResourceExceeded;
        const auto& id = chart.data().id;
        validate(x.structure.position, id, n, work);
        validate(x.structure.velocity, id, n, work);
        validate(x.structure.load, id, count, work);
        validate_history(d, m, work);
        if (window &&
            (!window->intervals || window->intervals != x.parent->wake()->material_epoch().value ||
             !equal_position(d.wind, {})))
            throw Code::InvalidInput;
        storage<PgTriple>(work, 6 * count + 3 * n, 3);
        storage<Point>(work, x.positions.size());
        storage<flow::PastMotion>(work, x.positions.size());
        storage<std::array<flow::CirculationVariation, 2>>(work, d.circulation.size());
        storage<flow::BandVariation>(work, x.parent->wake()->bands().size());
        const auto key = x.parent->grid().key;
        const auto& current = x.parent->current();
        const auto q = take(chart.position({id, current.position}, c.endpoint.plate.chart, stop));
        const auto dq = take(chart.tangent({id, d.current.position}, c.endpoint.plate.chart, stop));
        const auto old =
            take(moving_wing(trial.patch, x.parent->grid(), {key, q, current.velocity, {1}},
                             {key, dq, d.current.velocity, {1}}, c.endpoint.mapping, stop));
        storage<flow::Motion>(work, old.bound.size());
        std::vector<flow::Motion> mapped;
        mapped.reserve(old.bound.size());
        for (const auto& node : old.bound)
            mapped.push_back({node.point, node.location});
        const step_detail::MappedHistory history{
            {d.current, d.earlier},
            {mapped, d.material, d.released, d.circulation, d.prior, d.wind},
            d.initial};
        const auto& s = x.structure;
        const TransientSeed seed{x.parent,    x.key,  s.position, s.load,
                                 x.positions, x.wind, x.origin};
        const Problem problem{
            m, seed, c, stop, execution, 3 / (2 * m.plate.step), PgValues(count), window};
        State y{x.key,
                {s.position.values.begin(), s.position.values.end()},
                {},
                {x.positions.begin(), x.positions.end()}};
        problem.kinematics(y);
        if (!std::ranges::equal(y.v, s.velocity.values))
            throw Failure(Code::NonlinearUnconverged, "j1.step.kinematics");
        TransientPoint scratch;
        auto& local = retained ? retained->point : scratch;
        // Evaluating the source verifies all saved structural inputs before
        // consulting the factor. Only the history variation changes.
        const auto source = problem.evaluate(y, local, {}, {}, &history);
        const auto original = collect(source, c, false);
        if (!source.candidate->wake()->transport_converged() || !original.zero_balanced ||
            original.merit > 1)
            throw Failure(Code::NonlinearUnconverged, "j1.step.base");
        if (window)
            verify_fixed_point(source, work);
        const auto rows = source.candidate->wake()->rows();
        y.x.clear();
        for (const auto& row : rows)
            y.x.push_back({row.id, row.position});
        const auto rhs = collect(source, c, true);
        EvaluatedCorrection last;
        // Retain the action already evaluated for the original GMRES
        // residual, plus two words per unknown if the budget allows it.
        const bool reuse = retained && work.cap.actions - work.actions > rows.size() &&
                           rhs.scales.size() <= (work.cap.bytes - work.bytes) / sizeof(double) / 2;
        if (reuse)
            storage<double>(work, 2 * rhs.scales.size());
        const Linear op(problem, y, rhs, rows, local, retained ? retained->factor : nullptr,
                        &history, reuse ? &last : nullptr);
        const auto solution =
            take(numeric::gmres(op, rhs.scales, c.linear_fraction / 2, c.linear, stop));
        // A zero correction may have been certified from the source
        // without an action. Always preserve the original physical tests.
        problem.check();
        work.charge(0);
        auto action = last.matches(solution)
                          ? std::move(*last.evaluated)
                          : problem.evaluate(y, local, solution.value, solution.low, &history);
        const auto residual = collect(action, c, true);
        if (!residual.zero_balanced || residual.merit > Q(c.linear_fraction) ||
            std::ranges::any_of(action.structure.derivative.kinematic,
                                [](const auto& row) { return row != PgTriple{}; }))
            throw Failure(Code::LinearUnconverged, "j1.step.original");
        auto next = shift(d, action, solution, mapped, work);
        problem.check();
        if (retained && !retained->factor)
            retained->factor = op.factorization;
        return StepLinearization{std::move(next), std::move(action), old.direction_error,
                                 residual.merit, solution.actions};
    });
}
} // namespace
numeric::Result<StepLinearization>
apply_step_linearization(const TransientModel& m, const TransientInput& x, const StepVariation& d,
                         const TransientControls& c, const std::stop_token& stop,
                         numeric::ExecutionBudget* execution) noexcept {
    return apply_linearization(m, x, d, c, stop, execution, {});
}
numeric::Result<StepLinearization> apply_fixed_age_linearization(
    const TransientModel& m, const TransientInput& x, const StepVariation& d,
    aero::detail::FixedAge window, const TransientControls& c, const std::stop_token& stop,
    numeric::ExecutionBudget* execution, FixedAgeWorkspace* reuse) noexcept {
    if (!reuse || !c.endpoint.projection)
        return apply_linearization(m, x, d, c, stop, execution, window);
    if (reuse->busy_.test_and_set())
        return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "j1.step.busy"));
    struct Release {
        std::atomic_flag& busy;
        ~Release() {
            busy.clear();
        }
    } release{reuse->busy_};
    return attempt([&] {
        auto prepared = reuse->prepared_;
        if (!prepared)
            prepared = std::make_shared<step_detail::Equilibrium>();
        auto result =
            take(apply_linearization(m, x, d, c, stop, execution, window, prepared.get()));
        reuse->prepared_ = std::move(prepared);
        return result;
    });
}
} // namespace uvlas::coupled::j1
