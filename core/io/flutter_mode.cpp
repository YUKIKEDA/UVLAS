#include "io/flutter_mode.hpp"

#include "structure/pg_chart_detail.hpp"
#include "structure/pg_dynamics.hpp"

#include <algorithm>
#include <cmath>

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
template <class T, class F>
numeric::Result<T> checked(F&& f) noexcept try {
    return f();
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.mode"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.mode"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.mode"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.mode"));
}
} // namespace
FlutterMode::FlutterMode(const PlateFields& data, structure::PgTraceId id,
                         numeric::EigenStamp stamp)
    : source_(data.source.digest),
      requirements_(data.requirements.digest),
      chart_(id),
      stamp_(stamp),
      speed_(data.speed),
      step_(data.window->step),
      branch_(data.branch) {}
numeric::Result<FlutterMode> FlutterMode::prepare(const CaseHistory& point,
                                                  const numeric::PairCheck& pair,
                                                  numeric::EigenStamp expected,
                                                  structure::PgTraceLimits cap,
                                                  const std::stop_token& stop) noexcept {
    return checked<FlutterMode>([&] {
        (void)take(point.execution(stop));
        const auto key = point.endpoint_key();
        if (pair.stamp != expected || expected.model != key.model ||
            expected.generation != key.generation || expected.trial != key.trial)
            throw Code::StaleGeneration;
        const auto& plate = point.input().plate();
        const auto& data = plate.input().data();
        const auto trial = plate.trial();
        const auto& chart = trial.chart;
        const auto& id = chart.data().id;
        const auto n = chart.data().free_columns.size();
        if (!data.window || pair.side != numeric::PairSide::Right ||
            pair.vector.size() != point.order() || n > point.order() / 3)
            throw Code::InvalidInput;
        using namespace structure::chart_detail;
        Work work{cap, stop};
        storage<structure::PgTriple>(work, n, 3);
        for (unsigned i = 0; i < 4; ++i)
            storage<structure::PgTriple>(work, chart.equations().data().columns, 3);
        FlutterMode result(data, id, expected);
        // The leading frame starts with current free positions, in SI.
        // The affine reference belongs to the equilibrium, not its variation.
        structure::PgValues free(n);
        auto recover = [&](auto member, structure::PgValues& field, structure::PgValues& inertia) {
            std::size_t index = 0;
            for (auto& triple : free)
                for (auto& x : triple) {
                    const auto word = pair.vector[index++].*member;
                    if (!std::isfinite(word.hi) || !std::isfinite(word.lo))
                        throw Code::Nonfinite;
                    x = Rational(word.hi) + Rational(word.lo);
                    work.check(x);
                }
            field = take(chart.tangent({id, free}, cap, stop));
            inertia =
                take(structure::shell::plate_mass(trial, data.density, {id, field}, cap, stop));
        };
        recover(&numeric::Multiplier::real, result.real_, result.mass_real_);
        recover(&numeric::Multiplier::imag, result.imag_, result.mass_imag_);
        (void)take(point.execution(stop));
        return result;
    });
}
numeric::Result<std::vector<numeric::RootGroup>>
FlutterMode::match(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
                   const FlutterSearch& search, numeric::SearchLimits limits, std::uint64_t bits,
                   const std::stop_token& stop) noexcept {
    return checked<std::vector<numeric::RootGroup>>([&] {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (previous.empty() || previous.size() != current.size())
            throw Code::EigenCoverageUnresolved;
        if (previous.size() > limits.roots || previous.size() > limits.actions / previous.size())
            throw Code::ResourceExceeded;
        const auto& a = previous.front();
        const auto& b = current.front();
        if (a.speed_ == b.speed_ || a.stamp_ == b.stamp_ || a.source_ != search.source.digest ||
            a.requirements_ != search.requirements.digest || a.step_ != search.step ||
            std::ranges::find(search.covered_branches, a.branch_) == search.covered_branches.end())
            throw Code::StaleGeneration;
        auto fields = [&](std::span<const FlutterMode> modes) {
            std::vector<numeric::MassField> result;
            result.reserve(modes.size());
            for (const auto& m : modes) {
                if (stop.stop_requested())
                    throw Code::Cancelled;
                if (m.stamp_ != modes.front().stamp_ || m.speed_ != modes.front().speed_ ||
                    m.source_ != a.source_ || m.requirements_ != a.requirements_ ||
                    m.step_ != a.step_ || m.branch_ != a.branch_ || m.chart_ != a.chart_ ||
                    m.stamp_.model != a.stamp_.model || m.stamp_.layout != a.stamp_.layout)
                    throw Code::StaleGeneration;
                result.push_back(m.field());
            }
            return result;
        };
        const auto left = fields(previous), right = fields(current);
        return take(numeric::mass_mac_groups(left, right, search.mac_minimum, limits, bits, stop));
    });
}
} // namespace uvlas::io
