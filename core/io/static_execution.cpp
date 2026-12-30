#include "io/static_execution.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <new>
#include <utility>

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}
StaticRun solve_plate(const StaticInput& input, coupled::transfer::Key key,
                      const Rational& age_step, const StaticRunLimits& limits,
                      numeric::ExecutionBudget& execution, const std::stop_token& stop) {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "static.start");
    const auto& plate = input.plate();
    const auto& policy = input.numerics();
    const auto source = input.catalog().identity();
    if (!source || source->digest != policy.source.digest ||
        source->source.value != policy.source.source.value ||
        policy.requirements.digest != plate.input().data().requirements.digest)
        throw Failure(Code::StaleGeneration, "static.source");
    (void)take(execution.inspect(stop));
    auto flow = take(plate.input().conditions(key, age_step, limits.wake_intervals));
    const auto options = take(apply_static_policy(policy, limits.solver));
    auto result =
        take(coupled::j1::solve(plate.trial(), plate.seed(), flow, options, stop, &execution));
    (void)take(execution.inspect(stop));
    const auto& state = result.solution;
    const StaticSolutionView view{state.key,           {plate.seed().id, result.free},
                                  state.position,      state.residual,
                                  state.applied_width, state.wing};
    auto rows =
        take(observe_static_plate(input.catalog(), plate, flow, view, limits.observations, stop));
    return StaticRun{std::move(flow.step), std::move(result), std::move(rows),
                     take(execution.inspect(stop))};
}
template <class T, class Operation>
numeric::Result<T> execute(const StaticInput& input, const StaticRunLimits& limits,
                           const std::stop_token& stop, Operation op) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "static.start");
    auto execution = take(numeric::ExecutionBudget::start(
        input.validated_at(), input.numerics().execution, {}, limits.host_nanoseconds));
    return op(execution);
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "static.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "static.arithmetic"));
}
} // namespace
numeric::Result<StaticRun> run_static_plate(const StaticInput& input, coupled::transfer::Key key,
                                            const Rational& age_step, const StaticRunLimits& limits,
                                            const std::stop_token& stop) noexcept {
    return execute<StaticRun>(input, limits, stop, [&](auto& execution) {
        return solve_plate(input, key, age_step, limits, execution, stop);
    });
}
namespace {
template <class T, class Finish>
numeric::Result<T> with_initial(const PrescribedInput& source, coupled::transfer::Key key,
                                const StaticRunLimits& limits,
                                const coupled::j1::InitialLimits& initial_limits,
                                const std::stop_token& stop, Finish finish) noexcept {
    const auto& input = source.equilibrium();
    const auto& perturbation = source.perturbation();
    const auto& age_step = source.interval().step;
    return execute<T>(input, limits, stop, [&](auto& execution) {
        if (limits.wake_intervals == 0 || age_step <= 0)
            throw Failure(Code::InvalidInput, "initial.age");
        const auto hi = age_step.convert_to<double>();
        if (!std::isfinite(hi))
            throw Failure(Code::PrecisionUnresolved, "initial.age");
        const auto lo = (age_step - Rational(hi)).convert_to<double>();
        if (!std::isfinite(lo) || Rational(hi) + Rational(lo) != age_step)
            throw Failure(Code::PrecisionUnresolved, "initial.age");
        auto steady = solve_plate(input, key, age_step, limits, execution, stop);
        const auto& a = steady.equilibrium.conditions;
        auto next = a.key;
        if (next.trial == std::numeric_limits<std::uint64_t>::max())
            throw Failure(Code::ResourceExceeded, "initial.trial");
        ++next.trial;
        const auto& plate = input.plate();
        const coupled::j1::TransientModel model{
            {plate.trial(), plate.input().data().density, age_step},
            {next, a.chordwise, a.spanwise},
            {{next.model},
             next.generation,
             {hi, lo},
             a.core_radius,
             aero::detail::Transport::Prescribed},
            a.density};
        // Coupled static input admits no applied structural loads.
        const structure::PgValues load(plate.reference().size());
        const auto options = take(apply_static_policy(input.numerics(), limits.solver));
        auto initial = take(coupled::j1::initialize_material(
            model, steady.equilibrium, perturbation.fields, perturbation.points,
            {plate.seed().id, load}, {}, options.tangent.value, initial_limits, stop));
        return finish(
            PrescribedStart{std::move(steady), std::move(initial), take(execution.inspect(stop))},
            model, load, execution);
    });
}
} // namespace
numeric::Result<PrescribedStart> start_prescribed_plate(
    const PrescribedInput& source, coupled::transfer::Key key, const StaticRunLimits& limits,
    const coupled::j1::InitialLimits& initial_limits, const std::stop_token& stop) noexcept {
    return with_initial<PrescribedStart>(
        source, key, limits, initial_limits, stop,
        [](PrescribedStart start, const auto&, const auto&, auto&) { return start; });
}
numeric::Result<PrescribedRun> run_prescribed_plate(
    const PrescribedInput& source, coupled::transfer::Key key, const StaticRunLimits& limits,
    const coupled::j1::InitialLimits& initial_limits, const coupled::j1::AdvanceLimits& advance,
    const std::stop_token& stop, PrescribedRecorder* recorder) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "interval.start");
    const auto& interval = source.interval();
    const auto& input = source.equilibrium();
    const auto capacity = input.plate().input().data().wake_capacity;
    const Rational count = interval.end / interval.step;
    if (count > interval.maximum_steps)
        throw Failure(Code::ResourceExceeded, "interval.steps");
    if (limits.wake_intervals > capacity || count > capacity - limits.wake_intervals)
        throw Failure(Code::ResourceExceeded, "interval.wake_rows");
    const auto steps = count.convert_to<std::uint64_t>();
    return with_initial<PrescribedRun>(
        source, key, limits, initial_limits, stop,
        [&](PrescribedStart start, const auto& model, const auto& load, auto& clock) {
            auto controls = advance;
            auto& solve = controls.solve;
            const auto& policy = input.numerics();
            solve.iterations = std::min({solve.iterations, policy.maximum_iterations, 30U});
            solve.line_trials = std::min({solve.line_trials, policy.maximum_line_searches, 12U});
            Rational fraction = 1;
            for (unsigned j = 1; j < solve.line_trials; ++j) {
                fraction /= 2;
                if (fraction < policy.minimum_step) {
                    solve.line_trials = j;
                    break;
                }
            }
            const auto& a = start.steady.equilibrium.conditions;
            coupled::j1::AdvanceInput x{
                start.initial.parent, {input.plate().seed().id, load}, a.wind, a.origin};
            if (recorder) {
                auto status = recorder->begin(model, start);
                if (!status)
                    throw status.error();
            }
            std::optional<coupled::j1::AcceptedStep> last;
            for (std::uint64_t n = 0; n < steps; ++n) {
                auto next = coupled::j1::advance_transient(model, x, controls, stop, &clock);
                if (!next) {
                    auto failure = next.error();
                    failure.accepted = numeric::AcceptedId{n};
                    throw failure;
                }
                last.emplace(std::move(*next));
                x.parent = last->recovered.candidate;
                if (!x.parent || x.parent->current().time != interval.step * (n + 1) ||
                    x.parent->wake()->epoch().value != n + 1 ||
                    x.parent->wake()->material_epoch().value != limits.wake_intervals + n + 1)
                    throw Failure(Code::StaleGeneration, "interval.epoch");
                if (recorder) {
                    auto status = recorder->accept(model, *last, take(clock.inspect(stop)));
                    if (!status) {
                        auto failure = status.error();
                        failure.accepted = numeric::AcceptedId{n + 1};
                        throw failure;
                    }
                }
            }
            return PrescribedRun{std::move(start), std::move(last.value()),
                                 take(clock.inspect(stop))};
        });
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "interval.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "interval.arithmetic"));
}
} // namespace uvlas::io
