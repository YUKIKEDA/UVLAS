#include "structure/pg_equilibrium.hpp"

#include "numeric/owned_array.hpp"
#include "structure/pg_chart_detail.hpp"

#include <utility>
namespace uvlas::structure::shell {
namespace {
using namespace chart_detail;
void validate_problem(const PlateTrial& trial, const EndTraction& load, const PlateNewton& options,
                      Work& work) {
    work.charge();
    for (const auto* x :
         {&options.force_scale, &options.length_scale, &options.force_tolerance,
          &options.correction_tolerance, &options.reaction_tolerance, &options.minimum_step}) {
        work.check(*x);
        if (*x <= 0)
            throw Code::InvalidInput;
    }
    if (options.force_tolerance > Q(1, 10'000'000'000LL) ||
        options.correction_tolerance > Q(1, 100'000'000'000LL) ||
        options.reaction_tolerance > Q(1, 10'000'000'000LL) || options.minimum_step > 1 ||
        !options.iterations || options.iterations > 30 || !options.line_trials ||
        options.line_trials > 12)
        throw Code::InvalidInput;
    for (const auto& x : load.constant)
        work.check(x);
    const auto& g = trial.chart.equations().data();
    check(g, work);
    if (!isfinite(trial.material.poisson))
        throw Code::Nonfinite;
    if (g.original.empty() || g.blocks.size() != 1 || trial.material.poisson != 0 ||
        load.slope != PgTriple{} || load.constant[0] < 0 || load.constant[1] != 0 ||
        load.constant[2] != 0)
        throw Code::Unsupported;
    const auto& p = trial.patch.partition.data();
    if (p.mesh.thickness.empty())
        throw Code::InvalidInput;
    const Q half = p.mesh.thickness.front() / 2;
    const auto support = g.original.front().physical;
    for (const auto& row : g.original) {
        work.charge();
        const auto& depth = row.piece.left;
        if (row.right || row.physical != support)
            throw Code::Unsupported;
        if (depth.edge >= p.edges.size())
            throw Code::StaleGeneration;
        const auto& edge = p.edges[depth.edge];
        if (p.vertices[edge.first].s != 0 || p.vertices[edge.second].s != 0 ||
            depth.lower != std::array<Q, 2>{-half, -half} ||
            depth.upper != std::array<Q, 2>{half, half})
            throw Code::Unsupported;
    }
}
struct Branch {
    PgValues reference, direction, free_direction;
    numeric::Array<Q> translation;
    Q span;
};
template <class T>
T unwrap(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
Branch branch(const PlateTrial& trial, Work& work) {
    const auto& patch = trial.patch;
    const auto& t = patch.transform;
    const auto& b = t.basis();
    const auto n = b.basis.size();
    const auto& g = trial.chart.equations().data();
    if (n != g.columns || patch.physical != g.blocks.front().physical)
        throw Code::StaleGeneration;
    const auto& frame = patch.frame;
    Branch a;
    storage<PgTriple>(work, 3 * n, 3);
    storage<Q>(work, n, 1);
    work.check(frame.length);
    work.check(b.graph.width);
    work.check(b.graph.x0);
    for (const auto& x : frame.origin)
        work.check(x);
    a.span = frame.length * b.graph.width;
    work.check(a.span);
    a.reference.resize(n);
    a.direction.resize(n);
    a.translation.resize(n);
    for (const auto k : {0U, 1U, 2U, 27U, 28U, 29U, 30U}) {
        work.charge(n * n);
        const auto mode = unwrap(t.required(k));
        for (const auto& e : mode) {
            const auto j = e.column;
            if (k == 30) {
                a.translation[j] = e.weight;
                add(a.reference[j], frame.origin, e.weight, work);
                a.direction[j][0] -= e.weight * frame.length * b.graph.x0;
            } else {
                a.reference[j][k % 3] += frame.length * e.weight;
                if (k == 0)
                    a.direction[j][0] += frame.length * e.weight;
            }
        }
    }
    const auto& free = trial.chart.data().free_columns;
    a.free_direction.reserve(free.size());
    for (auto j : free)
        a.free_direction.push_back(a.direction[j]);
    return a;
}
Q dot(const PgValues& x, const PgValues& y, Work& work) {
    Q sum = 0;
    if (x.size() != y.size())
        throw Code::InvalidInput;
    for (std::size_t i = 0; i < x.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            sum += x[i][j] * y[i][j];
            work.check(sum);
        }
    return sum;
}
struct Trial {
    PlateAction action;
    PlateStep step;
};
Trial evaluate_trial(const PlateTrial& trial, const Branch& a, const Q& stretch,
                     const EndTraction& load, PlateLimits limits, Work& work) {
    const auto& chart = trial.chart.data();
    storage<PgTriple>(work, chart.free_columns.size(), 3);
    PgValues x;
    x.reserve(chart.free_columns.size());
    for (auto j : chart.free_columns) {
        auto& v = x.emplace_back(a.reference[j]);
        add(v, a.direction[j], stretch - 1, work);
    }
    auto action = unwrap(plate_action(trial, {chart.id, x}, {chart.id, a.free_direction},
                                      {load, {}}, limits, work.stop));
    // A shifted support or another trace may satisfy its own equations but
    // invalidate the uniform tensile branch. Inspect all original coordinates.
    if (action.direction != a.direction)
        throw Code::Unsupported;
    PlateStep step{};
    step.stretch = stretch;
    step.tip = a.span * (stretch - 1);
    const auto& r = action.residual;
    step.potential = action.energy - dot(action.position, r.applied, work);
    Q balance = 0;
    for (std::size_t j = 0; j < action.position.size(); ++j) {
        auto expected = a.reference[j];
        add(expected, a.direction[j], stretch - 1, work);
        if (action.position[j] != expected)
            throw Code::Unsupported;
        step.support_force += a.translation[j] * r.support[j][0];
        balance += a.translation[j] * r.applied[j][0];
        work.check(step.support_force);
        work.check(balance);
    }
    step.force_error = abs(balance + step.support_force);
    for (const auto& v : r.dual.free_force)
        for (const auto& w : v) {
            work.check(w);
            step.force_error = std::max(step.force_error, Q(abs(w)));
        }
    work.check(step.potential);
    work.check(step.force_error);
    return {std::move(action), std::move(step)};
}
struct Direction {
    Q change, slope, stiffness;
};
Q full_correction(const PlateEquilibrium& state, const PlateTrial& trial, const Branch& a,
                  const TensionRun& run, const PlateNewton& options, Work& work) {
    const auto& chart = trial.chart.data();
    if (run.integration.proof().chart != chart.id ||
        run.integration.proof().partition != trial.patch.partition.data().identity)
        throw Code::StaleGeneration;
    storage<PgTriple>(work, chart.free_columns.size(), 3);
    PgValues position;
    position.reserve(chart.free_columns.size());
    for (const auto i : chart.free_columns)
        position.push_back(state.action.position[i]);
    const auto system =
        unwrap(run.integration.stiffness().assemble({chart.id, position}, options.work, work.stop));
    const auto& g = state.action.residual.dual.free_force;
    const auto solved = unwrap(plate_correction(system, g, run.linear, options.work, work.stop));
    // The exact Newton field on this invariant branch is homogeneous.
    // Remove only arithmetic noise from the full solve. Verify both the
    // displacement change and the original physical residual after lifting.
    std::size_t anchor = 0;
    Q norm = 0;
    for (std::size_t i = 0; i < g.size(); ++i) {
        if (abs(a.free_direction[i][0]) > abs(a.free_direction[anchor][0]))
            anchor = i;
        for (const auto& x : g[i])
            norm = std::max(norm, Q(abs(x)));
    }
    if (g.empty() || a.free_direction[anchor][0] == 0)
        throw Code::InvalidInput;
    const Q change((solved.values[anchor][0] / a.free_direction[anchor][0]).convert_to<Scalar>());
    for (std::size_t i = 0; i < g.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            work.charge();
            if (abs(solved.values[i][k] - change * a.free_direction[i][k]) >
                options.length_scale * options.correction_tolerance)
                throw Code::PrecisionUnresolved;
            const Q r = abs(g[i][k] + change * state.action.linearized.dual.free_force[i][k]);
            if (r > run.linear.absolute + run.linear.relative * norm ||
                r > run.linear.backward * norm)
                throw Code::LinearUnconverged;
        }
    return change;
}
Direction correction(const PlateEquilibrium& state, const Branch& a, const PlateNewton& options,
                     Work& work, const PlateTrial& trial, const TensionRun* run) {
    const auto& g = state.action.residual.dual.free_force;
    const auto& kv = state.action.linearized.dual.free_force;
    const Q slope = dot(a.free_direction, g, work);
    const Q k = dot(a.free_direction, kv, work);
    // For F=diag(stretch,1,1), nu=0 and stretch>=1, S is positive
    // semidefinite. Zero material curvature requires sym(F^T grad u)=0:
    // F^T u is rigid, hence vanishes under a full-thickness fixed trace.
    // The public run factors all free equations. The isolated branch
    // test can also solve the scalar restriction for comparison.
    if (state.accepted.back().stretch < 1 || k <= 0)
        throw Code::FactorizationFailed;
    Q change;
    if (run)
        change = full_correction(state, trial, a, *run, options, work);
    else {
        const Scalar l = sqrt(k.convert_to<Scalar>());
        const Scalar y = -slope.convert_to<Scalar>() / l;
        const Scalar candidate = y / l;
        if (!isfinite(candidate))
            throw Code::Nonfinite;
        change = Q(candidate);
    }
    work.check(change);
    const Q tolerance = options.force_scale * options.force_tolerance;
    for (std::size_t i = 0; i < g.size(); ++i)
        for (unsigned j = 0; j < 3; ++j) {
            const Q residual = g[i][j] + change * kv[i][j];
            work.check(residual);
            if (abs(residual) > tolerance)
                throw Code::LinearUnconverged;
        }
    if (change != 0 && slope * change >= 0)
        throw Code::LinearUnconverged;
    if (change == 0 && slope != 0)
        throw Code::PrecisionUnresolved;
    return {change, slope, k};
}
bool converged(const PlateStep& x, const PlateNewton& o) {
    return x.force_error <= o.force_scale * o.force_tolerance &&
           x.correction <= o.length_scale * o.correction_tolerance &&
           x.reaction_change <= o.force_scale * o.reaction_tolerance;
}
Trial search(const PlateTrial& trial, const Branch& a, const PlateStep& parent, const Direction& d,
             const Q& base, const EndTraction& load, const PlateNewton& options, PlateLimits limits,
             Work& work) {
    // Along the verified uniform branch the potential is a quartic in
    // stretch. The third and fourth derivatives use the reference tangent.
    const Q slope = d.change * d.slope;
    const Q second = d.stiffness / 2, third = base * parent.stretch / 2, fourth = base / 8;
    Q alpha = 1;
    for (unsigned j = 0; j < options.line_trials && alpha >= options.minimum_step;
         ++j, alpha /= 2) {
        work.charge();
        const Q delta = alpha * d.change;
        const Q stretch = parent.stretch + delta;
        work.check(stretch);
        if (stretch < 1)
            continue;
        const Q potential = parent.potential +
                            delta * (d.slope + delta * (second + delta * (third + delta * fourth)));
        work.check(potential);
        if (potential > parent.potential + alpha * slope / 10000)
            continue;
        auto candidate = evaluate_trial(trial, a, stretch, load, limits, work);
        auto& step = candidate.step;
        if (step.potential != potential)
            throw Code::PrecisionUnresolved;
        step.correction = abs(delta * a.span);
        step.reaction_change = abs(step.support_force - parent.support_force);
        step.step = alpha;
        step.trials = j + 1;
        step.slope = slope;
        work.check(step.correction);
        work.check(step.reaction_change);
        work.check(step.slope);
        return candidate;
    }
    throw Failure(Code::NonlinearUnconverged, "pg.tension.line_search");
}
void solve(std::optional<PlateEquilibrium>& state, const PlateTrial& trial, const EndTraction& load,
           const PlateNewton& options, PlateLimits limits, const std::stop_token& stop,
           const TensionRun* run) {
    Work work{options.work, stop};
    validate_problem(trial, load, options, work);
    const auto a = branch(trial, work);
    storage<PlateStep>(work, options.iterations + 1, 9);
    numeric::Array<PlateStep> history;
    history.reserve(options.iterations + 1);
    auto seed = evaluate_trial(trial, a, 1, load, limits, work);
    history.push_back(std::move(seed.step));
    state.emplace(PlateEquilibrium{std::move(seed.action), std::move(history)});
    const auto base = dot(a.free_direction, state->action.linearized.dual.free_force, work);
    for (unsigned i = 0; i < options.iterations; ++i) {
        if (run) {
            auto budget = run->budget.begin_iteration(stop);
            if (!budget)
                throw budget.error();
        }
        const auto direction = correction(*state, a, options, work, trial, run);
        if (direction.change == 0 && converged(state->accepted.back(), options) &&
            (!run || unwrap(run->observations(state->action, state->action))))
            return;
        auto next =
            search(trial, a, state->accepted.back(), direction, base, load, options, limits, work);
        work.charge(0);
        const bool stable = !run || unwrap(run->observations(state->action, next.action));
        if (run)
            (void)unwrap(run->budget.inspect(stop));
        state->accepted.push_back(std::move(next.step));
        state->action = std::move(next.action);
        if (stable && converged(state->accepted.back(), options))
            return;
    }
    throw Failure(Code::NonlinearUnconverged, "pg.tension.iterations");
}
} // namespace
std::expected<PlateEquilibrium, PlateFailure>
solve_plate_tension(const PlateTrial& trial, const EndTraction& load, const PlateNewton& options,
                    PlateLimits limits, const std::stop_token& stop,
                    const TensionRun* run) noexcept {
    std::optional<PlateEquilibrium> state;
    try {
        solve(state, trial, load, options, limits, stop, run);
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (!state)
            throw Code::NonlinearUnconverged;
        return std::move(*state);
    } catch (const Failure& error) {
        return std::unexpected(PlateFailure{error, std::move(state)});
    } catch (Code code) {
        return std::unexpected(PlateFailure{Failure(code, "pg.tension"), std::move(state)});
    } catch (const std::bad_alloc&) {
        return std::unexpected(
            PlateFailure{Failure(Code::ResourceExceeded, "pg.tension.bytes"), std::move(state)});
    } catch (const std::length_error&) {
        return std::unexpected(
            PlateFailure{Failure(Code::ResourceExceeded, "pg.tension.size"), std::move(state)});
    } catch (...) {
        return std::unexpected(PlateFailure{
            Failure(Code::PrecisionUnresolved, "pg.tension.arithmetic"), std::move(state)});
    }
}
} // namespace uvlas::structure::shell
