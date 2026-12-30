#include "io/branch_metric.hpp"

#include "io/external_detail.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace uvlas::io {
namespace {
using namespace external_detail;
using numeric::Failure;
template <class T, class F>
numeric::Result<T> checked(F&& action) noexcept try {
    return action();
} catch (const Failure& failure) {
    return std::unexpected(failure);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.metric"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.metric"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "flutter.metric"));
}
struct Work {
    ExactLimits limits;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(limits.work > 0);
        --limits.work;
    }
};
struct Reader {
    const PlateFields& data;
    const StaticScales& scales;
    ExactLimits each;
    Work work;
    Rational value(NodeView item, Dimension units, bool allow_zero = false) {
        const auto& list = data.quantities;
        auto it = std::lower_bound(list.begin(), list.end(), item.ordinal(),
                                   [&](const auto& entry, auto i) {
                                       work.tick();
                                       return entry.field < i;
                                   });
        if (it == list.end() || it->field != item.ordinal() || it->original.dimension() != units)
            throw Code::StaleGeneration;
        auto x = it->original.materialize(each);
        if (!x)
            throw x.error();
        check(*x > 0 || (allow_zero && *x == 0));
        return std::move(*x);
    }
    Rational read(NodeView root) {
        const auto branches = field(field(root, "analysis"), "branches");
        const auto selected = find(branches);
        const auto policy = field(selected, "continuation");
        supported(tag(policy) == "sweep");
        const auto arc = field(policy, "arclength");
        check(tag(arc, "orientation") == "previous_tangent");
        const auto list = field(arc, "state_scales");
        constexpr Dimension length{1, 0, 0, 0}, velocity{1, 0, -1, 0}, strength{2, 0, -1, 0};
        struct Expected {
            Text name;
            Dimension dimension;
            std::span<const Rational> values;
            bool shell;
            bool seen{};
        };
        const auto& aero = *scales.aero;
        std::array<Expected, 5> expected{
            {{"shell_position", length, scales.shell_position, true},
             {"wake_position", length, aero.wake_position, false},
             {"structural_velocity", velocity, *scales.structural_velocity, true},
             {"circulation", strength, {&aero.circulation, 1}, false},
             {"wake_strength", strength, {&aero.wake_strength, 1}, false}}};
        for (auto entry = list.first(); entry; entry = entry->next()) {
            work.tick();
            supported(tag(*entry) == "uniform_components");
            auto item = std::ranges::find(expected, tag(*entry, "field"), &Expected::name);
            supported(item != expected.end());
            check(!item->seen);
            item->seen = true;
            auto targets = field(*entry, "targets");
            if (targets.size()) {
                check(item->shell && targets.size() == 1);
                const auto target = at(targets, 0);
                check(tag(target) == "shell" && identifier(target, "id") == data.shell);
            }
            auto values = field(*entry, "values");
            check(values.size() == item->values.size());
            std::size_t k{};
            for (auto v = values.first(); v; v = v->next()) {
                if (value(*v, item->dimension) != item->values[k++])
                    throw Failure(Code::InvalidInput, "flutter.metric_scale");
            }
        }
        // Every independent coordinate must be covered. If a dependent
        // field is declared, check it too, but never add a second weight.
        check(expected[0].seen && expected[1].seen);
        return value(field(arc, "speed_scale"), velocity);
    }
    NodeView find(NodeView branches) {
        for (auto b = branches.first(); b; b = b->next()) {
            work.tick();
            if (identifier(*b, "id") == data.branch)
                return *b;
        }
        throw Code::StaleGeneration;
    }
};
void bound(const Rational& x, U bits) {
    admit((!x || boost::multiprecision::msb(abs(numerator(x))) < bits) &&
          boost::multiprecision::msb(denominator(x)) < bits);
}
Rational component(const BranchDirection& d, std::size_t i) {
    if (!std::isfinite(d.high[i]) || !std::isfinite(d.low[i]))
        throw Code::Nonfinite;
    return Rational(d.high[i]) + Rational(d.low[i]);
}
} // namespace
BranchMetric::BranchMetric(const PlateFields& fields, const StaticScales& scales, Rational speed,
                           std::size_t shell, std::size_t order, ExactLimits limits)
    : shell_(scales.shell_position),
      wake_(scales.aero->wake_position),
      speed_(std::move(speed)),
      shell_entries_(shell),
      order_(order),
      limits_(limits),
      source_(fields.source.digest),
      requirements_(fields.requirements.digest),
      branch_(fields.branch) {}
numeric::Result<BranchMetric> BranchMetric::prepare(const StaticInput& input, ExactLimits limits,
                                                    const std::stop_token& stop) noexcept {
    return checked<BranchMetric>([&] {
        const auto& data = input.plate().input().data();
        const auto& scales = input.numerics().scales;
        Reader reader{data, scales, limits, {limits, stop}};
        reader.work.tick();
        supported(data.window && data.free_transport && scales.aero && scales.structural_velocity);
        auto speed = reader.read(ExternalAccess::root(input.catalog()));
        constexpr auto max = std::numeric_limits<std::size_t>::max() / 3;
        const auto shell = input.plate().seed().values.size();
        const auto width = std::size_t(data.spanwise) + 1;
        check(data.window->intervals > 0);
        admit(shell <= max && data.window->intervals <= (max - shell) / width);
        return BranchMetric(data, scales, std::move(speed), 3 * shell,
                            3 * (shell + width * data.window->intervals), limits);
    });
}
numeric::Result<void> BranchMetric::check_domain(const StaticInput& input, const Rational& lower,
                                                 const Rational& upper,
                                                 const std::stop_token& stop) const noexcept {
    return checked<void>([&]() -> numeric::Result<void> {
        const auto& data = input.plate().input().data();
        Reader reader{data, input.numerics().scales, limits_, {limits_, stop}};
        reader.work.tick();
        if (data.branch != branch_ || data.source.digest != source_ ||
            data.requirements.digest != requirements_)
            throw Code::StaleGeneration;
        bound(lower, limits_.bits);
        bound(upper, limits_.bits);
        check(lower >= 0 && lower < upper && data.speed >= lower && data.speed <= upper);
        const auto analysis = field(ExternalAccess::root(input.catalog()), "analysis");
        const auto branch = reader.find(field(analysis, "branches"));
        const auto arc = field(field(branch, "continuation"), "arclength");
        supported(std::get<bool>(field(arc, "enable_at_limit").value()));
        // The Newton trust interval must lie in one connected component
        // of the original search. Never step over a gap in a single solve.
        const auto intervals = field(analysis, "intervals");
        constexpr Dimension speed{1, 0, -1, 0};
        Rational covered = lower;
        while (covered < upper) {
            const auto before = covered;
            for (auto range = intervals.first(); range; range = range->next()) {
                reader.work.tick();
                if (reader.value(field(*range, "lower"), speed, true) <= covered)
                    covered = std::max(covered, reader.value(field(*range, "upper"), speed));
            }
            if (covered == before)
                throw Failure(Code::InvalidInput, "flutter.arc_domain");
        }
        return {};
    });
}
template <class Component>
Rational BranchMetric::project(const BranchDirection& a, const Rational& speed, Component value,
                               const std::stop_token& stop) const {
    Work work{limits_, stop};
    work.tick();
    check(a.high.size() == order_ && a.low.size() == order_);
    // Leave room for the two divisions, product and final addition.
    admit(limits_.bits > 1);
    const auto bits = limits_.bits - 1;
    auto term = [&](const Rational& x, const Rational& y, const Rational& scale) -> Rational {
        bound(x, bits / 8);
        bound(y, bits / 8);
        bound(scale, bits / 8);
        return (x / scale) * (y / scale);
    };
    Rational sum = term(a.speed, speed, speed_);
    for (std::size_t i = 0; i < order_; ++i) {
        work.tick();
        const auto& scale = (i < shell_entries_ ? shell_ : wake_)[i % 3];
        sum += term(component(a, i), value(i), scale);
        bound(sum, bits / 2);
    }
    return sum;
}
numeric::Result<Rational> BranchMetric::product(const BranchDirection& a, const BranchDirection& b,
                                                const std::stop_token& stop) const noexcept {
    return checked<Rational>([&] {
        check(b.high.size() == order_ && b.low.size() == order_);
        return project(a, b.speed, [&](std::size_t i) { return component(b, i); }, stop);
    });
}
numeric::Result<Rational> BranchMetric::offset(const BranchDirection& a, const BranchPoint& point,
                                               const BranchPoint& prediction,
                                               const std::stop_token& stop,
                                               const Rational* trial_speed) const noexcept {
    return checked<Rational>([&] {
        const auto& fields = point.input.plate().input().data();
        const auto& base = prediction.input.plate().input().data();
        if (fields.source.digest != source_ || fields.requirements.digest != requirements_ ||
            fields.branch != branch_ || fields.source.digest != base.source.digest ||
            fields.requirements.digest != base.requirements.digest ||
            fields.branch != base.branch || point.free.id != prediction.free.id)
            throw Code::StaleGeneration;
        for (auto* p : {&point, &prediction}) {
            check(p->free.values.size() == shell_entries_ / 3 &&
                  p->wake.size() == (order_ - shell_entries_) / 3);
            if (p->free.id != p->input.plate().seed().id)
                throw Code::StaleGeneration;
        }
        auto coordinate = [&](const BranchPoint& p, std::size_t i) -> Rational {
            if (i < shell_entries_) {
                const auto& x = p.free.values[i / 3][i % 3];
                bound(x, limits_.bits / 2);
                return x;
            }
            const auto j = (i - shell_entries_) / 3;
            if (point.wake[j].id != prediction.wake[j].id)
                throw Code::StaleGeneration;
            const auto x = p.wake[j].current[i % 3];
            if (!std::isfinite(x.hi) || !std::isfinite(x.lo))
                throw Code::Nonfinite;
            return Rational(x.hi) + Rational(x.lo);
        };
        return project(
            a, (trial_speed ? *trial_speed : fields.speed) - base.speed,
            [&](std::size_t i) -> Rational {
                return coordinate(point, i) - coordinate(prediction, i);
            },
            stop);
    });
}
} // namespace uvlas::io
