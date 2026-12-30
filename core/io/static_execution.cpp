#include "io/static_execution.hpp"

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
numeric::Result<PrescribedStart> start_prescribed_plate(
    const PrescribedInput& source, coupled::transfer::Key key, const StaticRunLimits& limits,
    const coupled::j1::InitialLimits& initial_limits, const std::stop_token& stop) noexcept {
    const auto& input = source.equilibrium();
    const auto& perturbation = source.perturbation();
    const auto& age_step = source.interval().step;
    return execute<PrescribedStart>(input, limits, stop, [&](auto& execution) {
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
        return PrescribedStart{std::move(steady), std::move(initial),
                               take(execution.inspect(stop))};
    });
}
} // namespace uvlas::io
