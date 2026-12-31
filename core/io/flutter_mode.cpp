#include "io/flutter_mode.hpp"

#include "io/flutter_normal.hpp"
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
numeric::Result<void> check_modal_normals(const StaticNumerics& policy, numeric::Multiplier z,
                                          std::size_t faces,
                                          std::span<const coupled::j1::ModalNormal> rows,
                                          structure::PgTraceLimits cap,
                                          const std::stop_token& stop) noexcept {
    return checked<void>([&]() -> numeric::Result<void> {
        structure::chart_detail::Work work{cap, stop};
        work.charge();
        if (!policy.scales.aero || policy.scales.aero->aero_residual <= 0 || !faces ||
            rows.size() != faces)
            throw Code::InvalidInput;
        if (faces > cap.rows)
            throw Code::ResourceExceeded;
        auto square = [&](const Rational& value) -> Rational {
            work.check(value);
            Rational y = value * value;
            work.check(y);
            return y;
        };
        auto part = [&](numeric::WordPair value) {
            if (!std::isfinite(value.hi) || !std::isfinite(value.lo))
                throw Code::Nonfinite;
            return square(Rational(value.hi) + Rational(value.lo));
        };
        const Rational norm2 = part(z.real) + part(z.imag);
        work.check(norm2);
        if (!norm2)
            throw Code::InvalidInput;
        const Rational bound = square(policy.scales.aero->aero_residual / 100000000000LL);
        const Rational prior = norm2 * bound;
        work.check(prior);
        for (std::size_t i = 0; i < faces; ++i) {
            work.charge();
            const auto& row = rows[i];
            if (row.face.value != i)
                throw Code::StaleGeneration;
            auto check = [&](const auto& frame, const Rational& limit, bool earlier) {
                Rational lower{}, upper{};
                for (const auto& x : frame) {
                    if (x.local < 0 || x.mapping < 0)
                        throw Code::InvalidInput;
                    work.check(x.center);
                    work.check(x.local);
                    work.check(x.mapping);
                    const Rational width = x.local + x.mapping;
                    const Rational mag = abs(x.center);
                    if (mag > width)
                        lower += square(mag - width);
                    upper += square(mag + width);
                }
                work.check(lower);
                work.check(upper);
                if (upper > limit) {
                    const auto reason =
                        lower > limit ? Code::EigenCoverageUnresolved : Code::PrecisionUnresolved;
                    auto f = earlier ? Failure(reason, "flutter.normal.previous")
                                     : Failure(reason, "flutter.normal.current");
                    f.id = numeric::PhysicalId{row.face.value};
                    throw f;
                }
            };
            check(row.current, bound, false);
            // A complex rotation preserves the norm. Avoid dividing a
            // component enclosure by a nearly zero complex multiplier.
            check(row.scaled_previous, prior, true);
        }
        return {};
    });
}
FlutterMode::FlutterMode(const PlateFields& data, structure::PgTraceId id,
                         numeric::EigenStamp stamp)
    : source_(data.source.digest),
      requirements_(data.requirements.digest),
      chart_(id),
      stamp_(stamp),
      speed_(data.speed),
      step_(data.window->step),
      branch_(data.branch) {}
numeric::Result<std::vector<coupled::j1::ModalNormal>>
FlutterMode::normal_rows(const CaseHistory& point, const numeric::PairCheck& pair,
                         numeric::EigenStamp expected, structure::PgTraceLimits cap,
                         const std::stop_token& stop) noexcept {
    return checked<std::vector<coupled::j1::ModalNormal>>([&] {
        (void)take(point.execution_budget().inspect(stop));
        const auto key = point.endpoint_key();
        if (pair.stamp != expected || expected.model != key.model ||
            expected.generation != key.generation || expected.trial != key.trial)
            throw Code::StaleGeneration;
        if (pair.side != numeric::PairSide::Right || pair.vector.size() != point.order())
            throw Code::InvalidInput;
        using namespace structure::chart_detail;
        Work work{cap, stop};
        storage<numeric::WordPair>(work, point.order());
        const auto n = point.endpoint().parent->wake()->circulation().size();
        for (int i = 0; i < 6; ++i) {
            storage<aero::detail::WingRowVariation>(work, n);
            storage<Rational>(work, n, 1);
        }
        std::vector<numeric::WordPair> input(point.order());
        auto evaluate = [&](auto member) {
            (void)take(point.execution_budget().inspect(stop));
            for (std::size_t i = 0; i < input.size(); ++i) {
                work.charge();
                input[i] = pair.vector[i].*member;
            }
            return take(coupled::j1::history_normals(point.model(), point.endpoint().parent, input,
                                                     point.limits(), stop));
        };
        const auto real = evaluate(&numeric::Multiplier::real);
        const auto imaginary = evaluate(&numeric::Multiplier::imag);
        auto rows = take(coupled::j1::combine_normals(real, imaginary, pair.eigenvalue, cap, stop));
        (void)take(point.execution_budget().inspect(stop));
        return rows;
    });
}
numeric::Result<FlutterMode> FlutterMode::prepare(const CaseHistory& point,
                                                  const numeric::PairCheck& pair,
                                                  numeric::EigenStamp expected,
                                                  structure::PgTraceLimits cap,
                                                  const std::stop_token& stop) noexcept {
    return prepare(
        Frame{point.input(), point.execution_budget(), point.endpoint_key(), point.order()}, pair,
        expected, cap, stop);
}
numeric::Result<FlutterMode> FlutterMode::prepare(const Frame& point,
                                                  const numeric::PairCheck& pair,
                                                  numeric::EigenStamp expected,
                                                  structure::PgTraceLimits cap,
                                                  const std::stop_token& stop) noexcept {
    return checked<FlutterMode>([&] {
        (void)take(point.budget.inspect(stop));
        const auto key = point.key;
        if (pair.stamp != expected || expected.model != key.model ||
            expected.generation != key.generation || expected.trial != key.trial)
            throw Code::StaleGeneration;
        const auto& plate = point.input.plate();
        const auto& data = plate.input().data();
        const auto trial = plate.trial();
        const auto& chart = trial.chart;
        const auto& id = chart.data().id;
        const auto n = chart.data().free_columns.size();
        if (!data.window || pair.side != numeric::PairSide::Right ||
            pair.vector.size() != point.order || n > point.order / 12)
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
        // Position and velocity in both BDF frames use the same linear
        // PG constraints. tangent() checks every original row, including
        // dependent rows. Only the current displacement is retained.
        auto lift = [&](auto member, std::size_t block) {
            std::size_t index = block * 3 * n;
            for (auto& triple : free)
                for (auto& x : triple) {
                    const auto word = pair.vector[index++].*member;
                    if (!std::isfinite(word.hi) || !std::isfinite(word.lo))
                        throw Code::Nonfinite;
                    x = Rational(word.hi) + Rational(word.lo);
                    work.check(x);
                }
            return take(chart.tangent({id, free}, cap, stop));
        };
        auto recover = [&](auto member, structure::PgValues& field, structure::PgValues& inertia) {
            for (std::size_t block = 1; block < 4; ++block) {
                (void)take(point.budget.inspect(stop));
                (void)lift(member, block);
            }
            field = lift(member, 0);
            inertia =
                take(structure::shell::plate_mass(trial, data.density, {id, field}, cap, stop));
        };
        recover(&numeric::Multiplier::real, result.real_, result.mass_real_);
        recover(&numeric::Multiplier::imag, result.imag_, result.mass_imag_);
        (void)take(point.budget.inspect(stop));
        return result;
    });
}
std::pair<FlutterMode::Fields, FlutterMode::Fields>
FlutterMode::comparison(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
                        const FlutterSearch& search, numeric::SearchLimits limits,
                        const std::stop_token& stop, const numeric::RootGroup* group) {
    if (stop.stop_requested())
        throw Code::Cancelled;
    const auto count = group ? group->reference.size() : previous.size();
    if (!count || count != (group ? group->observed.size() : current.size()))
        throw Code::EigenCoverageUnresolved;
    if (count > limits.roots || count > limits.actions / count)
        throw Code::ResourceExceeded;
    auto validate = [&](std::span<const std::size_t> indices, std::size_t size) {
        for (std::size_t i = 0; i < count; ++i) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            if (indices[i] >= size || std::ranges::contains(indices.first(i), indices[i]))
                throw Code::InvalidInput;
        }
    };
    if (group) {
        validate(group->reference, previous.size());
        validate(group->observed, current.size());
    }
    const auto& a = previous[group ? group->reference.front() : 0];
    const auto& b = current[group ? group->observed.front() : 0];
    if (a.speed_ == b.speed_ || a.stamp_ == b.stamp_ || a.source_ != search.source.digest ||
        a.requirements_ != search.requirements.digest || a.step_ != search.step ||
        std::ranges::find(search.covered_branches, a.branch_) == search.covered_branches.end())
        throw Code::StaleGeneration;
    auto fields = [&](std::span<const FlutterMode> modes, const FlutterMode& base,
                      const std::vector<std::size_t>* indices) {
        std::vector<numeric::MassField> result;
        result.reserve(count);
        for (std::size_t i = 0; i < count; ++i) {
            const auto& m = modes[indices ? indices->at(i) : i];
            if (stop.stop_requested())
                throw Code::Cancelled;
            if (m.stamp_ != base.stamp_ || m.speed_ != base.speed_ || m.source_ != a.source_ ||
                m.requirements_ != a.requirements_ || m.step_ != a.step_ ||
                m.branch_ != a.branch_ || m.chart_ != a.chart_ ||
                m.stamp_.model != a.stamp_.model || m.stamp_.layout != a.stamp_.layout)
                throw Code::StaleGeneration;
            result.push_back(m.field());
        }
        return result;
    };
    return {fields(previous, a, group ? &group->reference : nullptr),
            fields(current, b, group ? &group->observed : nullptr)};
}
numeric::Result<std::vector<numeric::RootGroup>>
FlutterMode::match(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
                   const FlutterSearch& search, numeric::SearchLimits limits, std::uint64_t bits,
                   const std::stop_token& stop) noexcept {
    return checked<std::vector<numeric::RootGroup>>([&] {
        const auto [left, right] = comparison(previous, current, search, limits, stop);
        return take(numeric::mass_mac_groups(left, right, search.mac_minimum, limits, bits, stop));
    });
}
numeric::Result<numeric::AngleDecision>
FlutterMode::subspace(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
                      const FlutterSearch& search, numeric::SubspaceLimits limits,
                      const std::stop_token& stop) noexcept {
    return compare_subspace(previous, current, nullptr, search, limits, stop);
}
numeric::Result<numeric::AngleDecision>
FlutterMode::subspace(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
                      const numeric::RootGroup& group, const FlutterSearch& search,
                      numeric::SubspaceLimits limits, const std::stop_token& stop) noexcept {
    return compare_subspace(previous, current, &group, search, limits, stop);
}
numeric::Result<numeric::AngleDecision>
FlutterMode::compare_subspace(std::span<const FlutterMode> previous,
                              std::span<const FlutterMode> current, const numeric::RootGroup* group,
                              const FlutterSearch& search, numeric::SubspaceLimits limits,
                              const std::stop_token& stop) noexcept {
    return checked<numeric::AngleDecision>([&] {
        const auto [left, right] =
            comparison(previous, current, search, limits.search, stop, group);
        const auto& recipe = search.subspace_angle_maximum.original;
        if (recipe.dimension() != Dimension{0, 0, 0, 1})
            throw Code::InvalidInput;
        const auto unit = recipe.units().angle == Angle::degree ? numeric::AngularUnit::Degrees
                                                                : numeric::AngularUnit::Radians;
        return take(
            numeric::subspace_angle(left, right, {search.angle_coefficient, unit}, limits, stop));
    });
}
} // namespace uvlas::io
