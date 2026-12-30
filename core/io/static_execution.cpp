#include "io/static_execution.hpp"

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
} // namespace
numeric::Result<StaticRun> run_static_plate(const StaticInput& input, coupled::transfer::Key key,
                                            const Rational& age_step, const StaticRunLimits& limits,
                                            const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Failure(Code::Cancelled, "static.start");
    const auto& plate = input.plate();
    const auto& policy = input.numerics();
    const auto source = input.catalog().identity();
    if (!source || source->digest != policy.source.digest ||
        source->source.value != policy.source.source.value ||
        policy.requirements.digest != plate.input().data().requirements.digest)
        throw Failure(Code::StaleGeneration, "static.source");
    auto execution = take(numeric::ExecutionBudget::start(input.validated_at(), policy.execution,
                                                          {}, limits.host_nanoseconds));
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
} catch (const Failure& f) {
    return std::unexpected(f);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "static.allocation"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "static.arithmetic"));
}
} // namespace uvlas::io
