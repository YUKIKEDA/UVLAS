#include "coupled/scaled_history.hpp"

#include "coupled/pg_grid.hpp"
#include "structure/pg_chart_detail.hpp"

#include <cmath>

namespace uvlas::coupled::j1 {
numeric::Result<ScaledHistoryProduct>
apply_scaled_history(const TransientModel& m, const TransientInput& x,
                     aero::detail::FixedAge window, std::span<const numeric::WordPair> z,
                     const HistoryScaling& scales, const TransientControls& c,
                     const std::stop_token& stop, numeric::ExecutionBudget* execution,
                     FixedAgeWorkspace* reusable) noexcept {
    using namespace structure::chart_detail;
    return attempt([&] {
        Work work{scales.workspace, stop};
        work.charge();
        const auto count = history_dimension(m, x.parent);
        if (!count)
            throw count.error();
        auto positive = [](double a) { return std::isfinite(a) && a > 0; };
        if (*count != z.size() || z.size() != scales.diagonal.size() ||
            !positive(scales.multiplier))
            throw Code::InvalidInput;
        for (const auto* gap : {&scales.input_gap, &scales.physical_gap, &scales.output_gap}) {
            work.check(*gap);
            if (*gap < 0)
                throw Code::InvalidInput;
        }
        using Word = numeric::WordPair;
        storage<Word>(work, z.size());
        storage<Q>(work, 12, 1);
        auto exact = [&](Word v) -> Q {
            if (!std::isfinite(v.hi) || !std::isfinite(v.lo))
                throw Code::Nonfinite;
            Q value = Q(v.hi) + Q(v.lo);
            work.check(value);
            return value;
        };
        std::vector<Word> buffer(z.size());
        Q in{}, out{};
        for (std::size_t i = 0; i < z.size(); ++i) {
            const double d = scales.diagonal[i];
            if (!positive(d))
                throw Code::InvalidInput;
            const Q native = exact(z[i]) * Q(d);
            work.check(native);
            // Bound the input gap in the original dimensionless coordinates.
            Q gap{};
            buffer[i] = grid::pack(native, gap, scales.input_gap * Q(d));
            gap /= Q(d);
            work.check(gap);
            in = std::max(in, gap);
        }
        auto physical = apply_history_vector(m, x, window, buffer, scales.physical_gap, c, stop,
                                             execution, reusable);
        if (!physical)
            throw physical.error();
        for (std::size_t i = 0; i < z.size(); ++i) {
            const Q value =
                exact(physical->values.at(i)) / (Q(scales.diagonal[i]) * Q(scales.multiplier));
            work.check(value);
            buffer[i] = grid::pack(value, out, scales.output_gap);
            work.check(out);
        }
        work.charge();
        return ScaledHistoryProduct{std::move(buffer), in, out, std::move(*physical)};
    });
}
} // namespace uvlas::coupled::j1
