#include "io/branch_corrector.hpp"

#include "io/speed_detail.hpp"
#include "io/static_policy.hpp"

namespace uvlas::io {
namespace {
namespace j1 = coupled::j1;
using numeric::Code;
using numeric::Failure;
template <class T, class F>
numeric::Result<T> checked(F&& f) noexcept try {
    return f();
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.correct_storage"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.correct_arithmetic"));
}
template <class T>
T take(numeric::Result<T> r) {
    if (!r)
        throw r.error();
    return std::move(*r);
}
class Equation final : public j1::detail::ArcEquation {
    const BranchPlane& plane_;
    const BranchMetric& metric_;
    ExactLimits limits_;
    std::vector<double> zero_;

public:
    Equation(const BranchPlane& plane, const BranchMetric& metric, ExactLimits each)
        : plane_(plane), metric_(metric), limits_(each), zero_(metric.order()) {}
    numeric::Result<aero::Position> wind(const Rational& speed) const noexcept override {
        return checked<aero::Position>([&] {
            const auto& input = plane_.prediction.input;
            return speed_detail::wind(input.plate().input().data(), input.catalog(), speed,
                                      limits_);
        });
    }
    numeric::Result<Rational> offset(structure::PgChartInput free,
                                     std::span<const j1::AgePoint> wake, const Rational& speed,
                                     const std::stop_token& stop) const noexcept override {
        return metric_.offset(plane_.tangent, {plane_.prediction.input, free, wake},
                              plane_.prediction, stop, &speed);
    }
    numeric::Result<Rational> action(std::span<const double> high, std::span<const double> low,
                                     const Rational& speed,
                                     const std::stop_token& stop) const noexcept override {
        return checked<Rational>([&] {
            if (low.empty())
                low = zero_;
            return metric_.product(plane_.tangent, {high, low, speed}, stop);
        });
    }
};
} // namespace
numeric::Result<j1::ArcResult> correct_branch(const BranchPlane& plane, coupled::transfer::Key key,
                                              const BranchCorrection& bounds,
                                              const j1::NewtonLimits& limits,
                                              const std::stop_token& stop,
                                              numeric::ExecutionBudget* execution) noexcept {
    return checked<j1::ArcResult>([&] {
        const auto& p = plane.prediction;
        const auto& input = p.input;
        const auto& data = input.plate().input().data();
        auto metric = take(BranchMetric::prepare(input, bounds.each, stop));
        auto valid = metric.check_domain(input, bounds.lower, bounds.upper, stop);
        if (!valid)
            throw valid.error();
        if (metric.order() > limits.tangent.value.bytes / sizeof(double))
            throw Failure(Code::ResourceExceeded, "flutter.correct_storage");
        const auto& window = *data.window;
        const auto flow =
            take(input.plate().input().conditions(key, window.step, window.intervals));
        const auto options = take(apply_static_policy(input.numerics(), limits));
        const auto speeds = take(transport_criteria(input.numerics()));
        const auto norm = take(metric.product(plane.tangent, plane.tangent, stop));
        const Equation equation(plane, metric, bounds.each);
        const j1::detail::ArcSettings settings{equation,        data.speed,           bounds.lower,
                                               bounds.upper,    metric.speed_scale(), norm,
                                               bounds.tolerance};
        return j1::detail::correct_arc(input.plate().trial(), p.free, flow, p.wake, speeds, options,
                                       settings, stop, execution);
    });
}
} // namespace uvlas::io
