#include "coupled/ritz_history.hpp"

#include "structure/pg_chart_detail.hpp"

#include <cmath>

namespace uvlas::coupled::j1 {
numeric::Result<void> RitzHistory::apply(std::span<const double> input, std::span<double> output,
                                         const std::stop_token& stop) const noexcept {
    using namespace structure::chart_detail;
    const auto projected = attempt([&] {
        const auto& x = view_.endpoint;
        auto check = [&] {
            if (stop.stop_requested())
                throw Code::Cancelled;
            if (stamp() != frozen_ || x.key.model != frozen_.model ||
                x.key.generation != frozen_.generation || x.key.trial != frozen_.trial)
                throw Failure(Code::StaleGeneration, "j1.ritz.stamp");
            if (view_.execution) {
                const auto budget = view_.execution->inspect(stop);
                if (!budget)
                    throw budget.error();
            }
        };
        check();
        if (!std::isfinite(limit_) || limit_ < 0 || input.size() != order() ||
            output.size() != order())
            throw Code::InvalidInput;
        Work work{view_.scales.workspace, stop};
        storage<numeric::WordPair>(work, order());
        storage<Q>(work, 4, 1);
        std::vector<numeric::WordPair> direction(order());
        for (std::size_t i = 0; i < order(); ++i) {
            work.charge();
            if (!std::isfinite(input[i]))
                throw Code::Nonfinite;
            direction[i] = {input[i], 0};
        }
        auto scales = view_.scales;
        scales.workspace.bytes -= work.bytes;
        const auto product = apply_scaled_history(view_.model, x, view_.window, direction, scales,
                                                  view_.controls, stop, view_.execution,
                                                  view_.workspace ? view_.workspace : &reusable_);
        if (!product)
            throw product.error();
        // Only the candidate-generating projection is binary64. Check
        // the actual rounded value before publishing any output component.
        for (std::size_t i = 0; i < order(); ++i) {
            const auto z = product->values.at(i);
            const double rounded = z.hi + z.lo;
            if (!std::isfinite(rounded))
                throw Code::PrecisionUnresolved;
            const Q gap = abs(Q(rounded) - Q(z.hi) - Q(z.lo)) + product->output_gap;
            work.check(gap);
            if (gap > Q(limit_))
                throw Failure(Code::PrecisionUnresolved, "j1.ritz.projection");
            direction[i].hi = rounded;
        }
        check();
        return direction;
    });
    if (!projected)
        return std::unexpected(projected.error());
    for (std::size_t i = 0; i < output.size(); ++i)
        output[i] = (*projected)[i].hi;
    return {};
}
} // namespace uvlas::coupled::j1
