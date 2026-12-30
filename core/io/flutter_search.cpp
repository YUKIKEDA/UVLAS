#include "io/flutter_search.hpp"

#include "io/external_detail.hpp"
#include "io/si_read.hpp"

#include <new>

namespace uvlas::io {
namespace {
using namespace external_detail;
using numeric::Failure;
template <class T>
T take(numeric::Result<T> item) {
    if (!item)
        throw item.error();
    return std::move(*item);
}
U count(NodeView node, Text key) {
    const auto n = field(node, key);
    const auto v = n.value();
    if (const auto* p = std::get_if<U>(&v))
        return *p;
    const auto x = integer(n);
    check(x >= 0);
    return static_cast<U>(x);
}
struct Reader {
    const FieldCatalog& catalog;
    const SiRows& rows;
    QuantityLimits each;
    U actions;
    DocumentBudget& budget;
    const std::stop_token& stop;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(actions > 0);
        --actions;
    }
    void charge(U n, U size) {
        admit(budget.charged <= budget.capacity && n <= (budget.capacity - budget.charged) / size);
        budget.charged += n * size;
    }
    ConvertedQuantity convert(NodeView parent, Text key) {
        tick();
        return take(catalog.convert(rows, field(parent, key), each, stop));
    }
    Rational value(NodeView parent, Text key) {
        charge(2, each.exact.bits / 8 + 1);
        const auto q = convert(parent, key);
        auto result = take(q.original.materialize(each.exact));
        check(result >= 0);
        return result;
    }
    std::vector<U> refs(NodeView parent, Text key) {
        const auto list = field(parent, key);
        check(list.size() > 0);
        charge(list.size(), sizeof(U));
        std::vector<U> ids;
        ids.reserve(list.size());
        for (auto n = list.first(); n; n = n->next()) {
            tick();
            ids.push_back(take(read_id(*n)));
        }
        return ids;
    }
    std::vector<FlutterBranch> branches(NodeView analysis) {
        const auto list = field(analysis, "branches");
        check(list.size() > 0);
        charge(list.size(), sizeof(FlutterBranch));
        std::vector<FlutterBranch> result;
        result.reserve(list.size());
        for (auto branch = list.first(); branch; branch = branch->next()) {
            tick();
            const auto id = take(read_id(field(*branch, "id")));
            const auto policy = field(*branch, "continuation");
            if (tag(policy) == "fixed") {
                result.push_back({id, {}});
                continue;
            }
            check(tag(policy) == "sweep");
            const auto arc = field(policy, "arclength");
            FlutterContinuation sweep{value(policy, "minimum_increment"),
                                      value(policy, "initial_increment"),
                                      value(policy, "maximum_increment"),
                                      value(arc, "speed_scale"),
                                      count(policy, "maximum_points"),
                                      count(policy, "maximum_retries"),
                                      std::get<bool>(field(arc, "enable_at_limit").value())};
            if (!sweep.minimum || sweep.minimum > sweep.initial || sweep.initial > sweep.maximum ||
                !sweep.speed_scale)
                throw Failure(Code::InvalidInput, "flutter.continuation");
            result.push_back({id, std::move(sweep)});
        }
        return result;
    }
    FlutterSearch read(InputDocument::Identity source, InputDocument::Identity request) {
        const auto root = ExternalAccess::root(catalog);
        const auto analysis = field(root, "analysis");
        check(tag(analysis) == "flutter" && tag(analysis, "physics") == "coupled");
        const auto search = field(analysis, "search"), coverage = field(search, "coverage");
        const auto eigen = field(field(root, "numerics"), "eigen");
        if (tag(eigen) == "none")
            throw Failure(Code::InvalidInput, "flutter.eigen");
        if (!std::get<bool>(field(coverage, "require_physical").value()) ||
            !std::get<bool>(field(field(eigen, "requirements"), "physical_coverage").value()))
            throw Failure(Code::InvalidInput, "flutter.coverage");
        check(tag(search, "queue") == "lowest_interval_first");
        auto h = value(analysis, "step");
        if (!h)
            throw Failure(Code::InvalidInput, "flutter.step");
        std::vector<FlutterInterval> intervals;
        const auto list = field(analysis, "intervals");
        check(list.size() > 0);
        charge(list.size(), sizeof(FlutterInterval));
        intervals.reserve(list.size());
        for (auto n = list.first(); n; n = n->next()) {
            auto lower = value(*n, "lower"), upper = value(*n, "upper");
            if (lower >= upper)
                throw Failure(Code::InvalidInput, "flutter.interval");
            intervals.push_back({std::move(lower), std::move(upper)});
        }
        const auto association = field(search, "mode_association");
        auto mac = value(association, "mac_minimum");
        if (mac > 1)
            throw Failure(Code::InvalidInput, "flutter.mac");
        // Conversion checks the actual SI enclosure including pi. For the
        // exact threshold, retain the coefficient in its original angular unit.
        // Four retained SI recipes, each with numerator and divisor.
        charge(8, 1);
        charge(each.token.bytes, 8);
        auto angle = convert(association, "subspace_angle_maximum");
        auto units = angle.original.units();
        units.angle = Angle::radian;
        const auto coefficient =
            read_detail::read_value(field(association, "subspace_angle_maximum"), units,
                                    angle.original.dimension(), each.token);
        charge(2, each.exact.bits / 8 + 1);
        auto limit = take(coefficient.materialize(each.exact));
        check(limit >= 0);
        tick();
        return {source,
                request,
                std::move(h),
                std::move(intervals),
                branches(analysis),
                value(search, "speed_absolute"),
                value(search, "speed_relative"),
                value(search, "growth_budget"),
                count(search, "maximum_points"),
                count(search, "maximum_retries"),
                std::move(mac),
                value(association, "eigenvalue_absolute"),
                value(association, "eigenvalue_relative"),
                std::move(angle),
                refs(association, "physical_observations"),
                refs(coverage, "branches"),
                refs(coverage, "mode_observations"),
                std::move(limit)};
    }
};
} // namespace
numeric::Result<FlutterSearch> read_flutter_search(const FieldCatalog& catalog,
                                                   const InputDocument& request,
                                                   const StaticPlateLimits& limits,
                                                   DocumentBudget& budget,
                                                   const std::stop_token& stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    const auto source = catalog.identity(), si = request.identity();
    check(source && si);
    std::optional<SiMapIssue> issue;
    auto rows = take(catalog.match(request, limits.match, budget, stop, issue));
    Reader reader{catalog, rows, limits.each, limits.actions, budget, stop};
    return reader.read(*source, *si);
} catch (const Failure& error) {
    return std::unexpected(error);
} catch (Code code) {
    return std::unexpected(Failure(code, "flutter.search"));
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "flutter.search"));
} catch (...) {
    return std::unexpected(Failure(Code::InvalidInput, "flutter.search"));
}
} // namespace uvlas::io
