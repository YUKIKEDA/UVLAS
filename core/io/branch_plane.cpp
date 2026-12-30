#include "io/branch_plane.hpp"

#include "coupled/pg_grid.hpp"

namespace uvlas::io {
namespace {
using numeric::Code;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
} // namespace
numeric::Result<BranchAction> linearize_branch(const BranchPlane& plane, const BranchPoint& point,
                                               coupled::transfer::Key key,
                                               const BranchDirection& direction, ExactLimits each,
                                               const coupled::j1::TangentLimits& limits,
                                               const std::stop_token& stop) noexcept try {
    namespace j1 = coupled::j1;
    const auto& plate = point.input.plate();
    const auto& fields = plate.input().data();
    auto metric = take(BranchMetric::prepare(point.input, each, stop));
    const auto& tangent = plane.tangent;
    auto norm = take(metric.product(tangent, tangent, stop));
    if (norm <= 0 || fields.speed <= 0)
        throw Failure(Code::InvalidInput, "flutter.plane_direction");
    auto residual = take(metric.offset(tangent, point, plane.prediction, stop));
    auto row = take(metric.product(tangent, direction, stop));
    const auto& window = *fields.window;
    const auto flow = take(plate.input().conditions(key, window.step, window.intervals));
    j1::grid::Work work{limits.value.actions, stop};
    const auto n = point.free.values.size();
    const auto m = point.wake.size();
    if (n > limits.value.bytes / sizeof(structure::PgTriple) ||
        m > (limits.value.bytes - n * sizeof(structure::PgTriple)) / sizeof(j1::AgePoint))
        throw Failure(Code::ResourceExceeded, "flutter.plane_storage");
    structure::PgValues dq(n);
    std::vector<j1::AgePoint> dx(point.wake.begin(), point.wake.end());
    for (std::size_t i = 0; i < metric.order(); ++i) {
        work.tick();
        const auto hi = direction.high[i], lo = direction.low[i];
        if (i < 3 * n)
            dq[i / 3][i % 3] = Rational(hi) + Rational(lo);
        else
            dx[i / 3 - n].current[i % 3] = {hi, lo};
    }
    Rational peak{};
    aero::Position wind{};
    for (unsigned k = 0; k < 3; ++k) {
        work.tick();
        const Rational change = fields.wind[k] * direction.speed / fields.speed;
        wind[k] = j1::grid::pack(change, peak, limits.value.conversion.speed);
        if (change != 0 && wind[k].hi == 0 && wind[k].lo == 0)
            throw Failure(Code::PrecisionUnresolved, "flutter.plane_wind");
    }
    auto response = take(j1::linearize_free(
        plate.trial(), point.free, {{point.free.id, dq}, aero::detail::EliminateCirculation{}},
        flow, point.wake, dx, limits, stop, wind));
    auto transport = take(j1::free_age_balance(response.coupled.value.wing, flow, limits, stop));
    return BranchAction{std::move(response), std::move(transport), std::move(residual),
                        std::move(row),      std::move(norm),      std::move(peak)};
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.plane_storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.plane_arithmetic"));
}
} // namespace uvlas::io
