#include "io/static_numerics.hpp"

#include "io/external_detail.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::io {
namespace {
using namespace external_detail;
using structure::PgTriple;
struct Parameters {
    const PlateFields& plate;
    ExactLimits each;
    U actions;
    DocumentBudget& budget;
    std::stop_token stop;
    std::optional<std::int64_t>& node;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(actions > 0);
        --actions;
    }
    NodeView here(NodeView v) {
        tick();
        node = v.ordinal();
        return v;
    }
    void charge(U n) {
        admit(budget.charged <= budget.capacity && n <= budget.capacity - budget.charged);
        budget.charged += n;
    }
    Rational value(NodeView v, bool positive) {
        here(v);
        const auto& values = plate.quantities;
        const auto it = std::lower_bound(values.begin(), values.end(), v.ordinal(),
                                         [&](const auto& a, auto id) {
                                             tick();
                                             return a.field < id;
                                         });
        if (it == values.end() || it->field != v.ordinal())
            throw Code::StaleGeneration;
        charge(2 * (each.bits / 8 + 1));
        auto q = it->original.materialize(each);
        if (!q)
            throw q.error();
        check(positive ? *q > 0 : *q >= 0);
        return std::move(*q);
    }
    unsigned count(NodeView v, Text name, bool positive = true) {
        const auto n = integer(here(field(v, name)));
        check(n >= (positive ? 1 : 0));
        admit(static_cast<U>(n) <= std::numeric_limits<unsigned>::max());
        return static_cast<unsigned>(n);
    }
    PgTriple triple(NodeView list) {
        check(here(list).size() == 3);
        return {value(at(list, 0), true), value(at(list, 1), true), value(at(list, 2), true)};
    }
    Rational scalar(NodeView list) {
        check(here(list).size() == 1);
        return value(at(list, 0), true);
    }
    StaticScales scales(NodeView list) {
        // Preserve x/y/z independently even for a uniform declaration. Only
        // the physical layout policy is applicable without a prepared layout.
        constexpr std::array<Text, 9> names{
            "shell_position",     "force_balance", "circulation",
            "wake_strength",      "aero_residual", "wake_position",
            "transport_residual", "mixed_blocks",  "structural_velocity"};
        std::array<std::optional<NodeView>, names.size()> sets{};
        for (auto entry = list.first(); entry; entry = entry->next()) {
            auto name = tag(here(*entry), "field");
            auto it = std::ranges::find(names, name);
            supported(it != names.end());
            auto& slot = sets[static_cast<Size>(it - names.begin())];
            check(!slot);
            if (name == "mixed_blocks") {
                check(tag(*entry) == "physical_layout_policy");
                slot = field(*entry, "constraint");
                continue;
            }
            supported(tag(*entry) == "uniform_components");
            auto targets = field(*entry, "targets");
            if (targets.size() != 0) {
                check((name == "shell_position" || name == "force_balance" ||
                       name == "structural_velocity") &&
                      targets.size() == 1);
                auto t = here(at(targets, 0));
                check(tag(t) == "shell" && identifier(t, "id") == plate.shell);
            }
            slot = field(*entry, "values");
        }
        here(list);
        const auto required = [](const std::optional<NodeView>& v) {
            if (!v)
                throw Code::InvalidInput;
            return *v;
        };
        auto c = here(required(sets[7]));
        check(tag(c) == "physical");
        auto position = field(c, "position");
        check(tag(position) == "values" && tag(field(c, "orientation")) == "none");
        StaticScales result{triple(required(sets[0])),
                            triple(required(sets[1])),
                            {},
                            scalar(required(sets[2])),
                            scalar(required(sets[3])),
                            scalar(required(sets[4])),
                            triple(required(sets[5])),
                            triple(required(sets[6])),
                            triple(field(position, "values")),
                            triple(field(c, "reaction_force")),
                            triple(field(c, "reaction_moment")),
                            value(field(c, "multiplier_work_scale"), true)};
        if (sets[8])
            result.structural_velocity = triple(required(sets[8]));
        return result;
    }
    numeric::ExecutionLimit execution(NodeView resources) {
        const auto wall = value(field(resources, "maximum_wall_seconds"), true);
        const auto total = integer(here(field(resources, "maximum_total_iterations")));
        check(total >= 0);
        const boost::multiprecision::cpp_int nanos =
            numerator(wall) * 1000000000 / denominator(wall);
        admit(nanos <= std::numeric_limits<U>::max());
        return {nanos.convert_to<U>(), static_cast<U>(total)};
    }
    StaticNumerics run(const FieldCatalog& catalog) {
        tick();
        const auto id = catalog.identity();
        const auto& src = plate.source;
        if (!id || id->source.value != src.source.value || id->digest != src.digest ||
            id->bytes != src.bytes || id->envelope != src.envelope || plate.quantities.empty())
            throw Code::StaleGeneration;
        charge(sizeof(StaticNumerics));
        auto n = here(field(ExternalAccess::root(catalog), "numerics"));
        auto q = here(field(field(n, "quadrature"), "structure"));
        check(tag(q) == "active");
        const structure::shell::PlateRuleSpec primary{count(q, "surface_degree"),
                                                      count(q, "thickness_points")};
        const auto degree = count(q, "independent_surface_degree");
        check(degree > primary.surface_degree);
        const auto depth = count(q, "independent_thickness_points");
        check(depth > primary.thickness_points);
        auto policy = here(field(n, "newton"));
        auto minimum = value(field(policy, "minimum_step"), true);
        check(minimum <= 1);
        return {src,
                plate.requirements,
                primary,
                {degree, depth},
                count(q, "maximum_subdivisions", false),
                value(field(q, "absolute"), false),
                value(field(q, "relative"), false),
                count(policy, "maximum_iterations"),
                count(policy, "maximum_line_searches"),
                value(field(policy, "absolute"), false),
                value(field(policy, "relative"), false),
                value(field(policy, "correction"), false),
                std::move(minimum),
                scales(field(n, "scales")),
                execution(field(ExternalAccess::root(catalog), "resources"))};
    }
};
} // namespace
numeric::Result<StaticNumerics>
read_static_numerics(const FieldCatalog& catalog, const StaticPlate& plate, ExactLimits each,
                     U actions, DocumentBudget& budget, std::stop_token stop,
                     std::optional<std::int64_t>& node) noexcept try {
    node.reset();
    auto out = Parameters{plate.data(), each, actions, budget, std::move(stop), node}.run(catalog);
    node.reset();
    return out;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "plate.numerics"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "plate.numerics"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "plate.numerics"));
}
} // namespace uvlas::io
