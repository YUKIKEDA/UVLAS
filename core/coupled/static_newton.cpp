#include "coupled/static_newton.hpp"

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
class Linear final : public numeric::KrylovOperator {
    const PlateTrial& trial;
    const State& base;
    const Conditions& flow;
    const NewtonLimits& limits;
    numeric::ExecutionBudget* execution;
    PlateSystem system;
    Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>> lu;
    std::size_t index(std::size_t i, std::size_t j) const {
        if (j < i)
            std::swap(i, j);
        return j * (j + 1) / 2 + i;
    }
    V action(Input x, Input low, bool residual, const std::stop_token& stop) const {
        if (execution)
            (void)take(execution->inspect(stop));
        if (x.size() != system.order)
            throw Failure(Code::InvalidInput, "j1.newton.order");
        PgValues d(x.size() / 3);
        Q magnitude{};
        for (std::size_t i = 0; i < x.size(); ++i) {
            entry(d, i) = Q(finite(x[i])) + (low.empty() ? Q(0) : Q(finite(low[i])));
            magnitude += abs(entry(d, i));
        }
        const auto air = take(detail::aerodynamic_action(
            trial, base.position, {trial.chart.data().id, d}, flow, limits.tangent, stop));
        // Every finite binary64 entry is dyadic. Share its largest
        // denominator so that the packed stiffness product stays exact
        // without a rational reduction for each scalar multiply.
        PlateInteger common = 1;
        for (std::size_t j = 0; j < x.size(); ++j)
            common = std::max(common, denominator(entry(d, j)));
        std::vector<PlateInteger> scaled(x.size());
        for (std::size_t j = 0; j < x.size(); ++j) {
            const auto& value = entry(d, j);
            scaled[j] = numerator(value) * (common / denominator(value));
        }
        const Q factor = system.scale / common;
        V y(x.size());
        for (std::size_t i = 0; i < x.size(); ++i) {
            if (stop.stop_requested())
                throw Failure(Code::Cancelled, "j1.newton.action");
            PlateInteger sum = 0;
            for (std::size_t j = 0; j < x.size(); ++j)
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
        return y;
    }

public:
    Linear(const PlateTrial& plate, const State& state, const Conditions& a,
           const NewtonLimits& options, PlateSystem matrix, numeric::ExecutionBudget* budget)
        : trial(plate),
          base(state),
          flow(a),
          limits(options),
          execution(budget),
          system(std::move(matrix)) {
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
    double merit(const Balance& state, const std::stop_token& stop) const {
        V r(system.order);
        for (std::size_t i = 0; i < r.size(); ++i)
            r[i] = as_double(entry(state.dual.free_force, i));
        const auto scaled = take(precondition(r, stop));
        double result = 0;
        for (double d : scaled)
            result = std::hypot(result, d);
        return finite(result);
    }
    numeric::Result<V> precondition(Input x, const std::stop_token&) const override {
        const Eigen::Map<const Eigen::VectorXd> rhs(x.data(), static_cast<Eigen::Index>(x.size()));
        const Eigen::VectorXd d = lu.solve(rhs);
        if (lu.info() != Eigen::Success || !d.allFinite())
            throw Failure(Code::LinearUnconverged, "j1.newton.solve");
        return V(d.data(), d.data() + d.size());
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
                out[i] = -as_double(entry(base.dual.free_force, i));
            return out;
        }
        return action(x, low, true, stop);
    }
};
} // namespace
numeric::Result<Equilibrium> solve(const PlateTrial& trial, PgChartInput seed,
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
    Equilibrium out{};
    out.chart = trial.chart.data().id;
    out.material = trial.material;
    out.conditions = flow;
    out.nonpenetration_scale =
        options.criteria ? options.criteria->nonpenetration : Q(limits.wing.velocity_scale);
    const auto integration =
        take(PlateIntegration::prepare(trial, options.primary, options.independent, 256,
                                       limits.plate, options.certification, stop));
    const auto full = take(PlateStiffness::original(trial, 256, limits.plate, stop));
    auto test = [&](PgChartInput r) {
        check();
        return detail::projected_trial(trial, r, full, trial.chart.equations().data().id, flow,
                                       options, stop);
    };
    out.solution = take(test(seed));
    check();
    out.free.assign(seed.values.begin(), seed.values.end());
    auto current = norm(out.solution);
    out.history.push_back({current, 0, 0, 0, 0});
    if (detail::balanced(out.solution, options))
        return out;
    const auto& assembly = integration.stiffness();
    for (unsigned it = 0; it < options.iterations; ++it) {
        if (execution) {
            const auto started = execution->begin_iteration(stop);
            if (!started)
                throw started.error();
        }
        auto matrix = take(assembly.assemble({seed.id, out.free}, options.assembly, stop));
        Linear op(trial, out.solution, flow, options, std::move(matrix), execution);
        const auto scales = detail::scales(out.solution, options);
        const auto step =
            take(numeric::gmres(op, scales, options.force_relative / 20, options.krylov, stop));
        const auto change = detail::correction(step, options);
        const double correction = as_double(change);
        const double initial_merit = op.merit(out.solution, stop);
        double fraction = 1;
        bool accepted = false;
        for (unsigned line = 0; line < options.line_trials; ++line, fraction /= 2) {
            if (Q(fraction) < options.minimum_step)
                break;
            PgValues next = out.free;
            for (std::size_t i = 0; i < step.value.size(); ++i)
                entry(next, i) += Q(fraction) * (Q(step.value[i]) + Q(step.low[i]));
            auto candidate = test({seed.id, next});
            check();
            if (!candidate) {
                if (candidate.error().code == Code::GeometryInvalid)
                    continue;
                throw candidate.error();
            }
            const auto error = norm(*candidate);
            const auto movement = detail::observation(out.solution, *candidate, options);
            const auto observation = as_double(movement);
            const bool done = detail::balanced(*candidate, options) &&
                              change <= Q(options.correction_relative) &&
                              (!options.criteria || change <= options.criteria->correction) &&
                              movement <= Q(options.observation_relative) && fraction == 1;
            if (!done && op.merit(*candidate, stop) > (1 - 1e-4 * fraction) * initial_merit)
                continue;
            out.solution = std::move(*candidate);
            out.free = std::move(next);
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
} // namespace uvlas::coupled::j1
