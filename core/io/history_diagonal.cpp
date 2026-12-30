#include "io/case_history.hpp"
#include "io/external_detail.hpp"
#include "io/physical_projection.hpp"

#include <algorithm>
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
} // namespace
numeric::Result<std::vector<double>>
CaseHistory::history_diagonal(ExactLimits each, std::uint64_t bytes,
                              const std::stop_token& stop) const noexcept try {
    auto inspect = [&]() {
        if (const auto clock = execution(stop); !clock)
            throw clock.error();
    };
    inspect();
    const auto n = coupled::j1::history_dimension(model_, endpoint_.parent);
    if (!n)
        throw n.error();
    if (*n != order_)
        throw Code::StaleGeneration;
    admit(order_ <= bytes / sizeof(double));
    const auto& scales = input().numerics().scales;
    if (!scales.structural_velocity || !scales.aero)
        throw Failure(Code::InvalidInput, "history.missing_scale");
    const auto root = ExternalAccess::root(input().catalog());
    const ScaleComponents table{field(field(root, "numerics"), "scales"),
                                input().plate().input().data().quantities, each};
    const auto position = table.read("shell_position", scales.shell_position);
    const auto velocity = table.read("structural_velocity", *scales.structural_velocity);
    const auto gamma = table.read("circulation", {&scales.aero->circulation, 1})[0];
    const auto wake = table.read("wake_position", scales.aero->wake_position);
    const auto mu = table.read("wake_strength", {&scales.aero->wake_strength, 1})[0];
    std::vector<double> result;
    result.reserve(order_);
    const auto repeat = [&](std::size_t count, std::span<const double> block) {
        if (count > (order_ - result.size()) / block.size())
            throw Code::StaleGeneration;
        for (std::size_t i = 0; i < count; ++i) {
            if (stop.stop_requested())
                throw Code::Cancelled;
            result.insert(result.end(), block.begin(), block.end());
        }
    };
    const auto columns = model_.plate.trial.chart.data().free_columns.size();
    for (unsigned frame = 0; frame < 2; ++frame) {
        repeat(columns, position);
        repeat(columns, velocity);
    }
    const auto& w = *endpoint_.parent->wake();
    repeat(w.circulation().size(), {&gamma, 1});
    repeat(w.prior_circulation().size(), {&gamma, 1});
    // Each material ID owns a current and previous position. The attached
    // trailing-edge strength is a bound trace, never an independent column.
    const std::array row{wake[0], wake[1], wake[2], wake[0], wake[1], wake[2]};
    repeat(w.rows().size(), row);
    repeat(w.bands().size() - w.geometry()->topology().trailing().size(), {&mu, 1});
    if (result.size() != order_)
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
} // namespace uvlas::io
