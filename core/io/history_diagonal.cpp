#include "io/case_history.hpp"
#include "io/external_detail.hpp"
#include "io/physical_projection.hpp"

#include <algorithm>
#include <limits>
#include <new>
#include <stdexcept>

namespace uvlas::io {
namespace {
using namespace schema_detail;
using numeric::Failure;
struct ScaleComponents {
    NodeView declarations;
    const std::vector<ConvertedQuantity>& values;
    ExactLimits each;
    std::array<double, 3> read(Text name, std::span<const Rational> expected) const {
        for (auto item = declarations.first(); item; item = item->next()) {
            if (tag(*item, "field") != name)
                continue;
            if (tag(*item) != "uniform_components")
                throw Code::Unsupported;
            const auto entries = field(*item, "values");
            check(entries.size() == expected.size() && expected.size() <= 3);
            std::array<double, 3> projected{};
            std::size_t k = 0;
            for (auto entry = entries.first(); entry; entry = entry->next()) {
                const auto it = std::ranges::lower_bound(values, entry->ordinal(), {},
                                                         &ConvertedQuantity::field);
                if (it == values.end() || it->field != entry->ordinal())
                    throw Code::StaleGeneration;
                projected[k] = projection_detail::binary64(*it, each, false, &expected[k]);
                check(projected[k] > 0);
                ++k;
            }
            return projected;
        }
        throw Failure(Code::InvalidInput, "history.missing_scale");
    }
};
struct Layout {
    std::size_t columns, bound, particles, released, order;
};
template <class Dimensions>
numeric::Result<std::vector<double>>
project(const StaticInput& input, const numeric::ExecutionBudget& budget, ExactLimits each,
        std::uint64_t bytes, const std::stop_token& stop, const Dimensions& dimensions) noexcept
    try {
    auto inspect = [&]() {
        if (const auto clock = budget.inspect(stop); !clock)
            throw clock.error();
    };
    inspect();
    const auto layout = dimensions();
    admit(layout.order <= bytes / sizeof(double));
    const auto& scales = input.numerics().scales;
    if (!scales.structural_velocity || !scales.aero)
        throw Failure(Code::InvalidInput, "history.missing_scale");
    const auto root = ExternalAccess::root(input.catalog());
    const ScaleComponents table{field(field(root, "numerics"), "scales"),
                                input.plate().input().data().quantities, each};
    const auto position = table.read("shell_position", scales.shell_position);
    const auto velocity = table.read("structural_velocity", *scales.structural_velocity);
    const auto gamma = table.read("circulation", {&scales.aero->circulation, 1})[0];
    const auto wake = table.read("wake_position", scales.aero->wake_position);
    const auto mu = table.read("wake_strength", {&scales.aero->wake_strength, 1})[0];
    std::vector<double> result;
    result.reserve(layout.order);
    const auto repeat = [&](std::size_t count, std::span<const double> block) {
        if (count > (layout.order - result.size()) / block.size())
            throw Code::StaleGeneration;
        for (std::size_t i = 0; i < count; ++i) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            result.insert(result.end(), block.begin(), block.end());
        }
    };

    for (unsigned frame = 0; frame < 2; ++frame) {
        repeat(layout.columns, position);
        repeat(layout.columns, velocity);
    }
    repeat(layout.bound, {&gamma, 1});
    repeat(layout.bound, {&gamma, 1});
    // Each material ID owns a current and previous position. The attached
    // trailing-edge strength is a bound trace, never an independent column.
    const std::array row{wake[0], wake[1], wake[2], wake[0], wake[1], wake[2]};
    repeat(layout.particles, row);
    repeat(layout.released, {&mu, 1});
    if (result.size() != layout.order)
        throw Code::StaleGeneration;
    inspect();
    return result;
} catch (const Failure& e) {
    return std::unexpected(e);
} catch (Code code) {
    return std::unexpected(Failure(code, "history.diagonal"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "history.diagonal"));
} catch (const std::length_error&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "history.diagonal"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "history.diagonal"));
}
} // namespace
numeric::Result<std::vector<double>>
CaseHistory::history_diagonal(ExactLimits each, std::uint64_t bytes,
                              const std::stop_token& stop) const noexcept {
    return project(input(), clock_, each, bytes, stop, [&] {
        const auto n = coupled::j1::history_dimension(model_, endpoint_.parent);
        if (!n)
            throw n.error();
        if (*n != order_)
            throw Code::StaleGeneration;
        const auto& w = *endpoint_.parent->wake();
        return Layout{model_.plate.trial.chart.data().free_columns.size(), w.circulation().size(),
                      w.rows().size(),
                      w.bands().size() - w.geometry()->topology().trailing().size(), order_};
    });
}
numeric::Result<std::vector<double>> history_diagonal(const StaticInput& input,
                                                      const numeric::ExecutionBudget& budget,
                                                      ExactLimits each, std::uint64_t bytes,
                                                      const std::stop_token& stop) noexcept {
    return project(input, budget, each, bytes, stop, [&] {
        const auto window = budget.window();
        const auto& limit = input.numerics().execution;
        const auto& used = window.cumulative;
        if (input.validated_at() != window.origin ||
            window.available_nanoseconds > limit.nanoseconds ||
            used.limit.iterations - used.spent.iterations > limit.iterations)
            throw Failure(Code::StaleGeneration, "history.budget");
        const auto& data = input.plate().input().data();
        if (!data.window || !data.free_transport || !data.window->intervals || !data.chordwise ||
            !data.spanwise)
            throw Code::InvalidInput;
        const std::size_t length = data.window->intervals, width = data.spanwise;
        const auto columns = input.plate().trial().chart.data().free_columns.size();
        // A rectangular sheet has one more vertex than span panels per
        // released row. The attached strength is never a free coordinate.
        constexpr auto max = std::numeric_limits<std::size_t>::max();
        auto multiply = [](std::size_t a, std::size_t b) {
            if (b && a > std::numeric_limits<std::size_t>::max() / b)
                throw Code::ResourceExceeded;
            return a * b;
        };
        if (width == max)
            throw Code::ResourceExceeded;
        Layout out{columns, multiply(data.chordwise, width), multiply(length, width + 1),
                   multiply(length, width), 0};
        for (auto block : {multiply(columns, 12), multiply(out.bound, 2),
                           multiply(out.particles, 6), out.released}) {
            if (block > max - out.order)
                throw Code::ResourceExceeded;
            out.order += block;
        }
        return out;
    });
}
} // namespace uvlas::io
