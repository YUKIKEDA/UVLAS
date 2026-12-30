#include "coupled/static_newton.hpp"

#include "coupled/pg_grid.hpp"
#include "coupled/static_criteria.hpp"

#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <utility>
namespace uvlas::coupled::j1 {
namespace {
using namespace structure;
using namespace structure::shell;
using numeric::Code;
using numeric::Failure;
using V = numeric::KrylovVector;
using Input = std::span<const double>;
using Sparse = Eigen::SparseMatrix<double, Eigen::ColMajor, numeric::Index>;
using Q = Rational;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
double finite(double x) {
    if (!std::isfinite(x))
        throw Failure(Code::Nonfinite, "j1.newton.scalar");
    return x;
}
double as_double(const Q& x) {
    return finite(x.convert_to<double>());
}
auto& entry(auto& vector, std::size_t i) {
    return vector[i / 3][i % 3];
}
double norm(const Balance& b) {
    double result = 0;
    for (std::size_t i = 0; i < 3 * b.free_width.size(); ++i)
        result =
            std::max(result, as_double(abs(entry(b.dual.free_force, i)) + entry(b.free_width, i)));
    return result;
}
struct Transport {
    std::vector<AgePoint> points;
    AgeBalance age;
    std::optional<std::span<const AgePoint>> input() const {
        if (points.empty())
            return std::nullopt;
        return std::span<const AgePoint>(points);
    }
};
bool steady(const Transport& t, const TransportCriteria& scale) {
    return t.points.size() == t.age.residual.size() && detail::transport_balanced(t.age, scale);
}
class Linear final : public numeric::KrylovOperator {
    const PlateTrial& trial;
    const State& base;
    const Conditions& flow;
    const NewtonLimits& limits;
    numeric::ExecutionBudget* execution;
    PlateSystem system;
    const Transport& wake;
    const TransportCriteria& speeds;
    Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>> lu;
    std::size_t index(std::size_t i, std::size_t j) const {
        if (j < i)
            std::swap(i, j);
        return j * (j + 1) / 2 + i;
    }
    V action(Input x, Input low, bool residual, const std::stop_token& stop) const {
        if (execution)
            (void)take(execution->inspect(stop));
        if (x.size() != system.order + 3 * wake.points.size())
            throw Failure(Code::InvalidInput, "j1.newton.order");
        PgValues d(system.order / 3);
        Q magnitude{};
        for (std::size_t i = 0; i < system.order; ++i) {
            entry(d, i) = Q(finite(x[i])) + (low.empty() ? Q(0) : Q(finite(low[i])));
            magnitude += abs(entry(d, i));
        }
        auto change = wake.points;
        AgeBalance delta{};
        for (std::size_t i = system.order; i < x.size(); ++i) {
            const auto j = i - system.order;
            change[j / 3].current[j % 3] = {finite(x[i]), low.empty() ? 0 : finite(low[i])};
        }
        const auto air = take(detail::aerodynamic_action(
            trial, base.position, {trial.chart.data().id, d}, flow, limits.tangent, stop,
            wake.input(), change, change.empty() ? nullptr : &delta));
        // Every finite binary64 entry is dyadic. Share its largest
        // denominator so that the packed stiffness product stays exact
        // without a rational reduction for each scalar multiply.
        PlateInteger common = 1;
        for (std::size_t j = 0; j < system.order; ++j)
            common = std::max(common, denominator(entry(d, j)));
        std::vector<PlateInteger> scaled(system.order);
        for (std::size_t j = 0; j < system.order; ++j) {
            const auto& value = entry(d, j);
            scaled[j] = numerator(value) * (common / denominator(value));
        }
        const Q factor = system.scale / common;
        V y(x.size());
        for (std::size_t i = 0; i < system.order; ++i) {
            if (stop.stop_requested())
                throw Failure(Code::Cancelled, "j1.newton.action");
            PlateInteger sum = 0;
            for (std::size_t j = 0; j < system.order; ++j)
                sum += system.tangent[index(i, j)] * scaled[j];
            Q total = sum * factor + entry(air.dual.free_force, i);
            if (residual) {
                total = -entry(base.dual.free_force, i) - total;
                const Q uncertainty = entry(base.free_width, i) + entry(air.free_width, i) +
                                      system.tangent_error * magnitude;
                if (uncertainty > detail::allowance(base, i, limits) / 100)
                    throw Failure(Code::PrecisionUnresolved, "j1.newton.width");
            }
            y[i] = as_double(total);
        }
        for (std::size_t i = 0; i < 3 * change.size(); ++i) {
            Q value = entry(delta.residual, i);
            if (residual) {
                value = -entry(wake.age.residual, i) - value;
                if (entry(wake.age.width, i) + entry(delta.width, i) >
                    detail::transport_search_limit(speeds, i % 3, limits) / 100)
                    throw Failure(Code::PrecisionUnresolved, "j1.transport.width");
            }
            y[system.order + i] = as_double(value);
        }
        return y;
    }

public:
    Linear(const PlateTrial& plate, const State& state, const Conditions& a,
           const NewtonLimits& options, PlateSystem matrix, numeric::ExecutionBudget* budget,
           const Transport& tail, const TransportCriteria& scales)
        : trial(plate),
          base(state),
          flow(a),
          limits(options),
          execution(budget),
          system(std::move(matrix)),
          wake(tail),
          speeds(scales) {
        const numeric::Index n = system.order;
        Sparse k(n, n);
        k.reserve(n * n);
        for (unsigned j = 0; j < system.order; ++j) {
            k.startVec(j);
            for (unsigned i = 0; i < system.order; ++i) {
                const auto& z = system.tangent[index(i, j)];
                if (z != 0)
                    k.insertBack(i, j) = as_double(z * system.scale);
            }
        }
        k.finalize();
        lu.compute(k);
        if (lu.info() != Eigen::Success)
            throw Failure(Code::FactorizationFailed, "j1.newton.factor");
    }
    // Use one fixed nonsingular left scaling throughout a line search.
    // This is only the merit function. Acceptance of equilibrium always
    // uses unpreconditioned physical forces, including their radii.
    double merit(const Balance& state, const Transport& tail, const std::stop_token& stop) const {
        V r(system.order);
        for (std::size_t i = 0; i < r.size(); ++i)
            r[i] = as_double(entry(state.dual.free_force, i));
        for (const auto& row : tail.age.residual)
            for (const auto& e : row)
                r.push_back(as_double(e));
        const auto scaled = take(precondition(r, stop));
        double result = 0;
        for (double d : scaled)
            result = std::hypot(result, d);
        return finite(result);
    }
    numeric::Result<V> precondition(Input x, const std::stop_token&) const override {
        const Eigen::Map<const Eigen::VectorXd> rhs(x.data(),
                                                    static_cast<Eigen::Index>(system.order));
        const Eigen::VectorXd d = lu.solve(rhs);
        if (lu.info() != Eigen::Success || !d.allFinite())
            throw Failure(Code::LinearUnconverged, "j1.newton.solve");
        V out(d.data(), d.data() + d.size());
        // Invert the age stencil at fixed TE, excluding induced-velocity changes.
        const auto width = 3 * (std::size_t(flow.spanwise) + 1);
        const double h = as_double(flow.step);
        for (std::size_t i = system.order; i < x.size(); ++i) {
            const auto row = (i - system.order) / width;
            out.push_back(finite(row == 0 ? h * x[i]
                                          : (2 * h * x[i] + 4 * out[i - width] -
                                             (row > 1 ? out[i - 2 * width] : 0)) /
                                                3));
        }
        return out;
    }
    numeric::Result<V> apply(Input x, const std::stop_token& stop) const override {
        return action(x, {}, false, stop);
    }
    numeric::Result<V> residual(Input x, Input low, const std::stop_token& stop) const override {
        if (low.size() != x.size())
            throw Failure(Code::InvalidInput, "j1.newton.order");
        if (std::ranges::all_of(low, [](double a) { return a == 0; }) &&
            std::ranges::all_of(x, [](double a) { return a == 0; })) {
            V out(x.size());
            for (std::size_t i = 0; i < x.size(); ++i)
                out[i] = -as_double(i < system.order ? entry(base.dual.free_force, i)
                                                     : entry(wake.age.residual, i - system.order));
            return out;
        }
        return action(x, low, true, stop);
    }
};
numeric::Result<EquilibriumState> solve_impl(Transport& wake, const TransportCriteria& speeds,
                                             const PlateTrial& trial, PgChartInput seed,
                                             const Conditions& flow, const NewtonLimits& options,
                                             const std::stop_token& stop,
                                             numeric::ExecutionBudget* execution) noexcept try {
    const auto check = [&]() {
        if (execution)
            (void)take(execution->inspect(stop));
    };
    check();
    const auto& limits = options.tangent.value;
    for (double d : {options.force_scale, options.length_scale, options.force_relative,
                     options.correction_relative, options.observation_relative})
        if (!std::isfinite(d) || d <= 0)
            throw Failure(Code::InvalidInput, "j1.newton.scale");
    if (options.minimum_step < 0 || options.minimum_step > 1 || options.force_relative > 1e-10 ||
        options.correction_relative > 1e-11 || options.observation_relative > 1e-10 ||
        !options.iterations || options.iterations > 30 || !options.line_trials ||
        options.line_trials > 12)
        throw Failure(Code::InvalidInput, "j1.newton.policy");
    if (options.criteria) {
        const auto& c = *options.criteria;
        if (c.absolute < 0 || c.relative < 0 || c.correction < 0 || c.nonpenetration <= 0)
            throw Failure(Code::InvalidInput, "j1.newton.criteria");
        for (unsigned k = 0; k < 3; ++k)
            if (c.position[k] <= 0 || c.force[k] <= 0)
                throw Failure(Code::InvalidInput, "j1.newton.criteria");
    }
    if (!std::isfinite(limits.wing.velocity_scale) || limits.wing.velocity_scale <= 0)
        throw Failure(Code::InvalidInput, "j1.newton.velocity_scale");
    EquilibriumState out{};
    out.chart = trial.chart.data().id;
    out.material = trial.material;
    out.conditions = flow;
    out.nonpenetration_scale =
        options.criteria ? options.criteria->nonpenetration : Q(limits.wing.velocity_scale);
    const auto integration =
        take(PlateIntegration::prepare(trial, options.primary, options.independent, 256,
                                       limits.plate, options.certification, stop));
    const auto full = take(PlateStiffness::original(trial, 256, limits.plate, stop));
    auto test = [&](PgChartInput r, Transport& tail) {
        check();
        auto state = detail::projected_trial(trial, r, full, trial.chart.equations().data().id,
                                             flow, options, stop, tail.input());
        if (state && !tail.points.empty())
            tail.age = take(free_age_balance(state->wing, flow, options.tangent, stop));
        return state;
    };
    out.solution = take(test(seed, wake));
    check();
    out.free.assign(seed.values.begin(), seed.values.end());
    auto current = norm(out.solution);
    out.history.push_back({current, 0, 0, 0, 0});
    if (detail::balanced(out.solution, options) && steady(wake, speeds))
        return out;
    const auto& assembly = integration.stiffness();
    for (unsigned it = 0; it < options.iterations; ++it) {
        if (execution) {
            const auto started = execution->begin_iteration(stop);
            if (!started)
                throw started.error();
        }
        auto matrix = take(assembly.assemble({seed.id, out.free}, options.assembly, stop));
        Linear op(trial, out.solution, flow, options, std::move(matrix), execution, wake, speeds);
        auto scales = detail::scales(out.solution, options);
        for (std::size_t i = 0; i < 3 * wake.points.size(); ++i) {
            const Q bound = detail::transport_search_limit(speeds, i % 3, options);
            const Q scale = bound / Q(options.force_relative);
            double m = as_double(scale);
            if (Q(m) > scale)
                m = std::nextafter(m, 0.);
            if (m <= 0)
                throw Failure(Code::PrecisionUnresolved, "j1.transport.search");
            scales.push_back(m);
        }
        const auto step =
            take(numeric::gmres(op, scales, options.force_relative / 20, options.krylov, stop));
        const auto change =
            detail::correction(step, options, 3 * out.free.size(), speeds.wake_position);
        const double correction = as_double(change);
        const double initial_merit = op.merit(out.solution, wake, stop);
        double fraction = 1;
        bool accepted = false;
        for (unsigned line = 0; line < options.line_trials; ++line, fraction /= 2) {
            if (Q(fraction) < options.minimum_step)
                break;
            PgValues next = out.free;
            for (std::size_t i = 0; i < 3 * next.size(); ++i)
                entry(next, i) += Q(fraction) * (Q(step.value[i]) + Q(step.low[i]));
            Transport moved{wake.points, {}};
            Q peak{};
            for (std::size_t i = 3 * next.size(); i < step.value.size(); ++i) {
                const auto j = i - 3 * next.size();
                auto& x = moved.points[j / 3].current[j % 3];
                x = grid::pack(Q(x.hi) + Q(x.lo) +
                                   Q(fraction) * (Q(step.value[i]) + Q(step.low[i])),
                               peak, limits.conversion.metres);
            }
            auto candidate = test({seed.id, next}, moved);
            check();
            if (!candidate) {
                if (candidate.error().code == Code::GeometryInvalid)
                    continue;
                throw candidate.error();
            }
            const auto error = norm(*candidate);
            const auto movement = detail::observation(out.solution, *candidate, options);
            const auto observation = as_double(movement);
            const bool done = detail::balanced(*candidate, options) && steady(moved, speeds) &&
                              change <= Q(options.correction_relative) &&
                              (!options.criteria || change <= options.criteria->correction) &&
                              movement <= Q(options.observation_relative) && fraction == 1;
            if (!done && op.merit(*candidate, moved, stop) > (1 - 1e-4 * fraction) * initial_merit)
                continue;
            out.solution = std::move(*candidate);
            out.free = std::move(next);
            wake = std::move(moved);
            current = error;
            out.history.push_back(
                {error, correction * fraction, observation, fraction, step.actions});
            if (done)
                return out;
            accepted = true;
            break;
        }
        if (!accepted)
            throw Failure(Code::NonlinearUnconverged, "j1.newton.search");
    }
    throw Failure(Code::NonlinearUnconverged, "j1.newton.iterations");
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.newton.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.newton.arithmetic"));
}
} // namespace
numeric::Result<Equilibrium> solve(const PlateTrial& trial, PgChartInput seed,
                                   const Conditions& flow, const NewtonLimits& options,
                                   const std::stop_token& stop,
                                   numeric::ExecutionBudget* execution) noexcept {
    Transport wake{};
    auto branch = solve_impl(wake, {}, trial, seed, flow, options, stop, execution);
    if (!branch)
        return std::unexpected(branch.error());
    return Equilibrium{std::move(*branch)};
}
numeric::Result<FreeEquilibrium>
solve_free(const PlateTrial& trial, PgChartInput seed, const Conditions& flow,
           std::span<const AgePoint> points, const TransportCriteria& scale,
           const NewtonLimits& options, const std::stop_token& stop,
           numeric::ExecutionBudget* execution) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "j1.transport.stop");
    if (execution)
        (void)take(execution->inspect(stop));
    if (points.empty())
        throw Failure(Code::InvalidInput, "j1.transport.empty");
    for (unsigned k = 0; k < 3; ++k)
        if (scale.scale[k] <= 0 || scale.wake_position[k] <= 0 || scale.tolerance[k] < 0 ||
            scale.tolerance[k] * 10000000000LL > scale.scale[k])
            throw Failure(Code::InvalidInput, "j1.transport.scale");
    if (points.size() > options.tangent.value.bytes / sizeof(AgePoint))
        throw Failure(Code::ResourceExceeded, "j1.transport.points");
    Transport wake{};
    wake.points.assign(points.begin(), points.end());
    auto branch = take(solve_impl(wake, scale, trial, seed, flow, options, stop, execution));
    return FreeEquilibrium{std::move(branch), std::move(wake.points), std::move(wake.age)};
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.transport.points"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.transport.solve"));
}
} // namespace uvlas::coupled::j1
