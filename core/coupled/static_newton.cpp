#include "coupled/static_newton.hpp"

#include "coupled/arc_newton.hpp"
#include "coupled/pg_grid.hpp"
#include "coupled/static_criteria.hpp"

#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <limits>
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
struct Arc {
    const detail::ArcSettings& settings;
    std::vector<ArcSample> path;
    double norm;
    bool accepted(const Q& residual) const {
        return residual * residual <=
               settings.norm_squared * settings.tolerance * settings.tolerance;
    }
    double merit(const Q& residual) const {
        return finite(as_double(residual * settings.speed_scale) / norm);
    }
    aero::Position wind_delta(const Conditions& current, const Q& delta, const Q& width) const {
        aero::Position wind{};
        Q peak{};
        for (unsigned k = 0; k < 3; ++k) {
            const Q component = current.transport[k] * delta / path.back().speed;
            wind[k] = grid::pack(component, peak, width);
            if (component != 0 && wind[k].hi == 0 && wind[k].lo == 0)
                throw Failure(Code::PrecisionUnresolved, "j1.arc.wind");
        }
        return wind;
    }
};
class Linear final : public numeric::KrylovOperator {
    const PlateTrial& trial;
    const State& base;
    const Conditions& flow;
    const NewtonLimits& limits;
    numeric::ExecutionBudget* execution;
    PlateSystem system;
    const Transport& wake;
    const TransportCriteria& speeds;
    const Q* relative_increment;
    const Arc* arc;
    Q force_rhs(std::size_t i) const {
        if (relative_increment)
            return 2 * *relative_increment * entry(base.applied, i);
        return -entry(base.dual.free_force, i);
    }
    Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>> lu;
    std::size_t index(std::size_t i, std::size_t j) const {
        if (j < i)
            std::swap(i, j);
        return j * (j + 1) / 2 + i;
    }
    V action(Input x, Input low, bool residual, const std::stop_token& stop) const {
        if (execution)
            (void)take(execution->inspect(stop));
        const auto n = system.order + 3 * wake.points.size();
        if (x.size() != n + (arc ? 1 : 0))
            throw Failure(Code::InvalidInput, "j1.newton.order");
        PgValues d(system.order / 3);
        Q magnitude{};
        for (std::size_t i = 0; i < system.order; ++i) {
            entry(d, i) = Q(finite(x[i])) + (low.empty() ? Q(0) : Q(finite(low[i])));
            magnitude += abs(entry(d, i));
        }
        auto change = wake.points;
        AgeBalance delta{};
        for (std::size_t i = system.order; i < n; ++i) {
            const auto j = i - system.order;
            change[j / 3].current[j % 3] = {finite(x[i]), low.empty() ? 0 : finite(low[i])};
        }
        aero::Position wind{};
        V y(x.size());
        if (arc) {
            const Q speed = Q(finite(x[n])) + (low.empty() ? Q(0) : Q(finite(low[n])));
            wind = arc->wind_delta(flow, speed, limits.tangent.value.conversion.speed);
            const Q action_row = take(arc->settings.plane.action(
                x.first(n), low.empty() ? Input{} : low.first(n), speed, stop));
            y[n] = residual ? as_double(-arc->path.back().residual - action_row)
                            : as_double(action_row);
        }
        const auto air = take(detail::aerodynamic_action(
            trial, base.position, {trial.chart.data().id, d}, flow, limits.tangent, stop,
            wake.input(), change, change.empty() ? nullptr : &delta, wind));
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
        for (std::size_t i = 0; i < system.order; ++i) {
            if (stop.stop_requested())
                throw Failure(Code::Cancelled, "j1.newton.action");
            PlateInteger sum = 0;
            for (std::size_t j = 0; j < system.order; ++j)
                sum += system.tangent[index(i, j)] * scaled[j];
            Q total = sum * factor + entry(air.dual.free_force, i);
            if (residual) {
                total = force_rhs(i) - total;
                const Q radius = relative_increment
                                     ? Q(2 * *relative_increment * entry(base.free_width, i))
                                     : entry(base.free_width, i);
                const Q uncertainty =
                    radius + entry(air.free_width, i) + system.tangent_error * magnitude;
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
           const Transport& tail, const TransportCriteria& scales, const Q* relative = nullptr,
           const Arc* border = nullptr)
        : trial(plate),
          base(state),
          flow(a),
          limits(options),
          execution(budget),
          system(std::move(matrix)),
          wake(tail),
          speeds(scales),
          relative_increment(relative),
          arc(border) {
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
        for (std::size_t i = system.order; i < system.order + 3 * wake.points.size(); ++i) {
            const auto row = (i - system.order) / width;
            out.push_back(finite(row == 0 ? h * x[i]
                                          : (2 * h * x[i] + 4 * out[i - width] -
                                             (row > 1 ? out[i - 2 * width] : 0)) /
                                                3));
        }
        if (arc && x.size() == out.size() + 1)
            out.push_back(finite(x.back() * as_double(arc->settings.speed_scale) / arc->norm));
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
            if (arc)
                out.back() = -as_double(arc->path.back().residual);
            for (std::size_t i = 0; i < x.size() - (arc ? 1 : 0); ++i)
                out[i] = i < system.order ? as_double(force_rhs(i))
                                          : -as_double(entry(wake.age.residual, i - system.order));
            return out;
        }
        return action(x, low, true, stop);
    }
};
void validate_options(const NewtonLimits& options) {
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
}
void validate_transport(std::span<const AgePoint> points, const TransportCriteria& scale,
                        const NewtonLimits& options) {
    if (points.empty())
        throw Failure(Code::InvalidInput, "j1.transport.empty");
    for (unsigned k = 0; k < 3; ++k)
        if (scale.scale[k] <= 0 || scale.wake_position[k] <= 0 || scale.tolerance[k] < 0 ||
            scale.tolerance[k] * 10000000000LL > scale.scale[k])
            throw Failure(Code::InvalidInput, "j1.transport.scale");
    if (points.size() > options.tangent.value.bytes / sizeof(AgePoint))
        throw Failure(Code::ResourceExceeded, "j1.transport.points");
}
numeric::Correction solve_linear(const Linear& op, const State& base, const Transport& wake,
                                 const TransportCriteria& speeds, const NewtonLimits& options,
                                 const std::stop_token& stop, const Arc* arc = nullptr) {
    auto scales = detail::scales(base, options);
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
    if (arc) {
        const auto& bound = arc->settings.tolerance;
        const Q scale = Q(arc->norm) * (bound == 0 ? Q(options.correction_relative) : bound) /
                        Q(options.force_relative);
        auto value = as_double(scale);
        if (Q(value) > scale)
            value = std::nextafter(value, 0.);
        if (value <= 0)
            throw Failure(Code::PrecisionUnresolved, "j1.arc.scale");
        scales.push_back(value);
    }
    return take(numeric::gmres(op, scales, options.force_relative / 20, options.krylov, stop));
}
numeric::Result<EquilibriumState> solve_impl(Transport& wake, const TransportCriteria& speeds,
                                             const PlateTrial& trial, PgChartInput seed,
                                             const Conditions& flow, const NewtonLimits& options,
                                             const std::stop_token& stop,
                                             numeric::ExecutionBudget* execution,
                                             Arc* arc = nullptr) noexcept try {
    const auto check = [&]() {
        if (execution)
            (void)take(execution->inspect(stop));
    };
    check();
    const auto& limits = options.tangent.value;
    validate_options(options);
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
    auto test = [&](PgChartInput r, Transport& tail, const Conditions& current_flow) {
        check();
        auto state = detail::projected_trial(trial, r, full, trial.chart.equations().data().id,
                                             current_flow, options, stop, tail.input());
        if (state && !tail.points.empty())
            tail.age = take(free_age_balance(state->wing, current_flow, options.tangent, stop));
        return state;
    };
    out.solution = take(test(seed, wake, flow));
    if (arc)
        arc->path.push_back(
            {arc->settings.start,
             take(arc->settings.plane.offset(seed, wake.points, arc->settings.start, stop))});
    check();
    out.free.assign(seed.values.begin(), seed.values.end());
    auto current = norm(out.solution);
    out.history.push_back({current, 0, 0, 0, 0});
    if (detail::balanced(out.solution, options) && steady(wake, speeds) &&
        (!arc || arc->accepted(arc->path.back().residual)))
        return out;
    const auto& assembly = integration.stiffness();
    for (unsigned it = 0; it < options.iterations; ++it) {
        if (execution) {
            const auto started = execution->begin_iteration(stop);
            if (!started)
                throw started.error();
        }
        auto matrix = take(assembly.assemble({seed.id, out.free}, options.assembly, stop));
        Linear op(trial, out.solution, out.conditions, options, std::move(matrix), execution, wake,
                  speeds, nullptr, arc);
        auto step = solve_linear(op, out.solution, wake, speeds, options, stop, arc);
        Q delta{};
        if (arc) {
            delta = Q(step.value.back()) + Q(step.low.back());
            step.value.pop_back();
            step.low.pop_back();
            step.residual.pop_back();
        }
        auto change = detail::correction(step, options, 3 * out.free.size(), speeds.wake_position);
        if (arc)
            change = std::max(change, Q(abs(delta) / arc->settings.speed_scale));
        const double correction = as_double(change);
        double initial_merit = op.merit(out.solution, wake, stop);
        if (arc)
            initial_merit =
                finite(std::hypot(initial_merit, arc->merit(arc->path.back().residual)));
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
            ArcSample sample{};
            std::optional<Conditions> next_flow;
            if (arc) {
                sample.speed = arc->path.back().speed + Q(fraction) * delta;
                if (sample.speed <= 0 || sample.speed < arc->settings.minimum ||
                    sample.speed > arc->settings.maximum)
                    continue;
                sample.residual = take(
                    arc->settings.plane.offset({seed.id, next}, moved.points, sample.speed, stop));
                next_flow = flow;
                next_flow->wind = take(arc->settings.plane.wind(sample.speed));
                for (unsigned k = 0; k < 3; ++k)
                    next_flow->transport[k] = Q(next_flow->wind[k].hi) + Q(next_flow->wind[k].lo);
            }
            auto candidate = test({seed.id, next}, moved, next_flow ? *next_flow : flow);
            check();
            if (!candidate) {
                if (candidate.error().code == Code::GeometryInvalid)
                    continue;
                throw candidate.error();
            }
            const auto error = norm(*candidate);
            const auto movement = detail::observation(out.solution, *candidate, options);
            const auto observation = as_double(movement);
            const bool done = (!arc || arc->accepted(sample.residual)) &&
                              detail::balanced(*candidate, options) && steady(moved, speeds) &&
                              change <= Q(options.correction_relative) &&
                              (!options.criteria || change <= options.criteria->correction) &&
                              movement <= Q(options.observation_relative) && fraction == 1;
            if (!done) {
                double merit = op.merit(*candidate, moved, stop);
                if (arc)
                    merit = finite(std::hypot(merit, arc->merit(sample.residual)));
                if (merit > (1 - 1e-4 * fraction) * initial_merit)
                    continue;
            }
            if (arc) {
                arc->path.push_back(std::move(sample));
                out.conditions = std::move(*next_flow);
            }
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
    validate_transport(points, scale, options);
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
namespace {
void check_increment(const PlateTrial& trial, const FreeEquilibrium& parent,
                     const Conditions& target, const Q& relative, const NewtonLimits& options) {
    const auto& b = parent.branch;
    const auto& a = b.conditions;
    const auto& k = a.key;
    if (b.chart != trial.chart.data().id || b.material.young != trial.material.young ||
        b.material.poisson != trial.material.poisson || k != b.solution.key ||
        k.patch != trial.patch.physical || target.key.patch != k.patch ||
        target.key.model != k.model || target.key.basis != k.basis ||
        target.key.generation <= k.generation || b.history.empty())
        throw Failure(Code::StaleGeneration, "j1.predict.parent");
    auto exact = [](numeric::WordPair x) -> Q { return Q(finite(x.hi)) + Q(finite(x.lo)); };
    if (relative <= 0 || a.step != target.step || a.intervals != target.intervals ||
        a.chordwise != target.chordwise || a.spanwise != target.spanwise ||
        a.density != target.density || exact(a.core_radius) != exact(target.core_radius))
        throw Failure(Code::InvalidInput, "j1.predict.conditions");
    const auto bits = options.assembly.integer_bits;
    if (boost::multiprecision::msb(numerator(relative)) >= bits ||
        boost::multiprecision::msb(denominator(relative)) >= bits)
        throw Failure(Code::ResourceExceeded, "j1.predict.bits");
    // A packed high word plus a rounded residual has error of order
    // epsilon squared. A loose SI limit alone must never admit rotation.
    const Q eps(std::numeric_limits<double>::epsilon());
    bool changed = false;
    for (unsigned i = 0; i < 3; ++i) {
        const auto x = exact(a.wind[i]), y = exact(target.wind[i]);
        const Q mismatch = abs(y - (1 + relative) * x);
        if (x != a.transport[i] || y != target.transport[i] ||
            exact(a.origin[i]) != exact(target.origin[i]) ||
            mismatch > options.tangent.value.conversion.speed || mismatch > eps * eps * abs(y) ||
            (x != y && abs(y) <= abs(x)))
            throw Failure(Code::Unsupported, "j1.predict.direction");
        changed |= x != y;
    }
    if (!changed)
        throw Failure(Code::PrecisionUnresolved, "j1.predict.speed");
}
// At fixed absolute coordinates A Gamma = U b, so circulation and
// induced velocity scale as U. Edge forces scale as U^2 (force_rhs).
// Include both ends of the first trapezoid and only the new BDF2 row.
void differentiate_age(AgeBalance& age, const Conditions& a, const Q& relative, grid::Work& work) {
    const auto width = std::size_t(a.spanwise) + 1;
    for (std::size_t i = 0; i < age.residual.size(); ++i) {
        for (unsigned k = 0; k < 3; ++k) {
            work.tick();
            auto delta = [&](const PgValues& v) -> Q {
                if (i < width)
                    return relative * (v[i][k] + v[i + width][k]) / 2;
                return relative * v[i + width][k];
            };
            age.residual[i][k] = -delta(age.velocity);
            age.width[i][k] = delta(age.velocity_width);
        }
    }
}
} // namespace
numeric::Result<FreePrediction>
predict_free(const PlateTrial& trial, const FreeEquilibrium& parent, const Conditions& target,
             const Q& relative, const TransportCriteria& speeds, const NewtonLimits& options,
             const std::stop_token& stop, numeric::ExecutionBudget* execution) noexcept try {
    const auto& limits = options.tangent.value;
    grid::Work work{limits.actions, stop};
    work.tick();
    if (execution)
        (void)take(execution->inspect(stop));
    validate_options(options);
    validate_transport(parent.wake, speeds, options);
    check_increment(trial, parent, target, relative, options);
    const auto& b = parent.branch;
    const auto& a = b.conditions;
    const PgChartInput seed{b.chart, b.free};
    const auto integration =
        take(PlateIntegration::prepare(trial, options.primary, options.independent, 256,
                                       limits.plate, options.certification, stop));
    const auto full = take(PlateStiffness::original(trial, 256, limits.plate, stop));
    Transport wake{parent.wake, {}};
    const auto base =
        take(detail::projected_trial(trial, seed, full, trial.chart.equations().data().id, a,
                                     options, stop, wake.input(), true));
    wake.age = take(free_age_balance(base.wing, a, options.tangent, stop));
    if (base.position != b.solution.position ||
        base.dual.free_force != b.solution.dual.free_force ||
        wake.age.residual != parent.transport.residual || base.applied.size() != b.free.size())
        throw Failure(Code::StaleGeneration, "j1.predict.equilibrium");
    if (!detail::balanced(base, options) || !steady(wake, speeds))
        throw Failure(Code::NonlinearUnconverged, "j1.predict.equilibrium");
    differentiate_age(wake.age, a, relative, work);
    auto matrix = take(integration.stiffness().assemble(seed, options.assembly, stop));
    Linear op(trial, base, a, options, std::move(matrix), execution, wake, speeds, &relative);
    auto step = solve_linear(op, base, wake, speeds, options, stop);
    auto free = b.free;
    Q peak{};
    for (std::size_t i = 0; i < step.value.size(); ++i) {
        work.tick();
        const Q increment = Q(step.value[i]) + Q(step.low[i]);
        if (i < 3 * free.size())
            entry(free, i) += increment;
        else {
            const auto j = i - 3 * free.size();
            auto& x = wake.points[j / 3].current[j % 3];
            x = grid::pack(Q(x.hi) + Q(x.lo) + increment, peak, limits.conversion.metres);
        }
    }
    if (execution)
        (void)take(execution->inspect(stop));
    return FreePrediction{std::move(free), std::move(wake.points), std::move(step)};
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.predict.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.predict.arithmetic"));
}
numeric::Result<ArcResult>
detail::correct_arc(const PlateTrial& trial, PgChartInput seed, const Conditions& flow,
                    std::span<const AgePoint> points, const TransportCriteria& speeds,
                    const NewtonLimits& options, const ArcSettings& settings,
                    const std::stop_token& stop, numeric::ExecutionBudget* execution) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "j1.arc.stop");
    if (execution)
        (void)take(execution->inspect(stop));
    if (settings.minimum < 0 || settings.maximum <= settings.minimum || settings.start <= 0 ||
        settings.start < settings.minimum || settings.start > settings.maximum ||
        settings.norm_squared <= 0 || settings.speed_scale <= 0 || settings.tolerance < 0)
        throw Failure(Code::InvalidInput, "j1.arc.policy");
    validate_transport(points, speeds, options);
    double norm_value = std::sqrt(as_double(settings.norm_squared));
    if (Q(norm_value) * Q(norm_value) > settings.norm_squared)
        norm_value = std::nextafter(norm_value, 0.);
    if (norm_value <= 0 || Q(norm_value) * Q(norm_value) > settings.norm_squared)
        throw Failure(Code::PrecisionUnresolved, "j1.arc.norm");
    Arc arc{settings, {}, norm_value};
    Transport wake{};
    wake.points.assign(points.begin(), points.end());
    auto branch = take(solve_impl(wake, speeds, trial, seed, flow, options, stop, execution, &arc));
    if (execution)
        (void)take(execution->inspect(stop));
    return ArcResult{{std::move(branch), std::move(wake.points), std::move(wake.age)},
                     std::move(arc.path)};
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "j1.arc.storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "j1.arc.arithmetic"));
}
} // namespace uvlas::coupled::j1
