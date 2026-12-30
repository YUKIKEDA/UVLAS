#include "io/initial_shell.hpp"

#include "io/external_detail.hpp"
#include "io/si_indexed.hpp"

#include <algorithm>
#include <limits>
namespace uvlas::io {
namespace {
using namespace external_detail;
using namespace structure;
struct Reader {
    const FieldCatalog& catalog;
    const SiRows& rows;
    InitialShellLimits limits;
    DocumentBudget& budget;
    std::optional<std::int64_t>& node;
    const std::stop_token& stop;
    U terms, scalars;
    void tick() {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(limits.actions > 0);
        --limits.actions;
    }
    NodeView here(NodeView v) {
        tick();
        node = v.ordinal();
        return v;
    }
    template <class T>
    void reserve(std::vector<T>& out, Size n) {
        admit(n <= out.max_size() && budget.charged <= budget.capacity &&
              n <= (budget.capacity - budget.charged) / sizeof(T));
        out.reserve(n);
        budget.charged += n * sizeof(T);
    }
    unsigned index(NodeView list, Size i) {
        const auto x = integer(here(at(list, i)));
        check(x >= 0 && static_cast<U>(x) <= std::numeric_limits<unsigned>::max());
        return static_cast<unsigned>(x);
    }
    Rational value(NodeView v, Dimension dim) {
        here(v);
        const auto targets = catalog.quantities();
        const auto it = std::lower_bound(targets.begin(), targets.end(), v.ordinal(),
                                         [&](const auto& target, auto ordinal) {
                                             tick();
                                             return target.field.ordinal() < ordinal;
                                         });
        check(it != targets.end() && it->field == v && it->dimension == dim);
        const auto i = static_cast<Size>(it - targets.begin());
        check(i < rows.rows().size() && rows.rows()[i].dimension == dim &&
              rows.rows()[i].pointer == it->pointer);
        const auto converted = read_detail::convert_at(ExternalAccess::document(catalog), rows, v,
                                                       i, limits.quantity, stop);
        if (!converted)
            throw converted.error();
        auto exact = converted->original.materialize(limits.quantity.exact);
        if (!exact)
            throw exact.error();
        return std::move(*exact);
    }
    PgPolynomialField polynomial(NodeView v, Dimension dim) {
        PgPolynomialField result;
        auto read = [&](Text name, auto& out) {
            const auto list = here(array(field(v, name), "terms"));
            admit(list.size() <= terms && list.size() <= scalars / 3);
            terms -= list.size();
            scalars -= 3 * list.size();
            reserve(out, list.size());
            for (auto term = list.first(); term; term = term->next()) {
                const auto powers = here(array(*term, "powers"));
                const auto xyz = array(*term, "value");
                check(powers.size() == 2 && xyz.size() == 3);
                PgVectorTerm entry{{index(powers, 0), index(powers, 1)}, {}};
                for (Size i = 0; i < 3; ++i)
                    entry.value[i] = value(at(xyz, i), dim);
                out.push_back(std::move(entry));
            }
        };
        read("r", result.r);
        read("p", result.p);
        read("c", result.c);
        return result;
    }
    PgInitialField full(NodeView v, Dimension dim) {
        const auto kind = tag(here(v));
        if (kind == "global_polynomial")
            return polynomial(v, dim);
        check(kind == "half_cells");
        const auto list = here(array(v, "cells"));
        admit(list.size() <= limits.coefficients.rows);
        std::vector<PgCellField> cells;
        reserve(cells, list.size());
        for (auto item = list.first(); item; item = item->next()) {
            const auto xy = here(array(*item, "cell"));
            check(xy.size() == 2);
            cells.push_back({index(xy, 0), index(xy, 1), polynomial(*item, dim)});
        }
        return cells;
    }
    PgPointSide side(NodeView point, Text name) {
        const auto token = tag(point, name);
        if (token == "lower")
            return PgPointSide::Lower;
        if (token == "upper")
            return PgPointSide::Upper;
        check(token == "interior");
        return PgPointSide::Interior;
    }
    PgTriple triple(NodeView list, Dimension dim) {
        check(list.size() == 3);
        admit(scalars >= 3);
        scalars -= 3;
        return {value(at(list, 0), dim), value(at(list, 1), dim), value(at(list, 2), dim)};
    }
    std::vector<PgInitialPoint> points(NodeView change) {
        std::vector<PgInitialPoint> result;
        const auto displacements = here(array(change, "displacements"));
        const auto velocities = here(array(change, "velocities"));
        const auto max = limits.coefficients.rows;
        admit(displacements.size() <= max && velocities.size() <= max - displacements.size());
        reserve(result, displacements.size() + velocities.size());
        auto read = [&](NodeView list, PgInitialQuantity quantity, Dimension dim) {
            for (auto item = list.first(); item; item = item->next()) {
                const auto point = here(field(*item, "point"));
                const auto target = here(field(point, "target"));
                supported(tag(target) == "shell");
                result.push_back({identifier(target, "id"), quantity, side(point, "side_s"),
                                  side(point, "side_t"), triple(array(point, "coordinates"), {}),
                                  triple(array(*item, "value"), dim),
                                  triple(array(*item, "tolerance"), dim)});
            }
        };
        read(displacements, PgInitialQuantity::Displacement, dimension("L"));
        read(velocities, PgInitialQuantity::Velocity, dimension("L/T"));
        return result;
    }
    InitialShellInput run(std::span<const PgGlobalPatch> patches) {
        tick();
        const auto root = ExternalAccess::root(catalog);
        const auto input = field(field(root, "resources"), "input");
        auto quota = [&](Text name) {
            const auto n = integer(here(field(input, name)));
            check(n >= 0);
            return static_cast<U>(n);
        };
        terms = std::min(quota("maximum_polynomial_terms"), limits.coefficients.nonzeros);
        scalars = quota("maximum_scalars");
        const auto a = catalog.identity(), b = rows.source();
        if (!a || !b || a->source.value != b->source.value || a->bytes != b->bytes ||
            a->digest != b->digest || catalog.quantities().size() != rows.rows().size())
            throw Code::StaleGeneration;
        const auto initial = here(field(root, "initial"));
        supported(tag(initial) == "equilibrium");
        const auto change = here(field(initial, "perturbation"));
        supported(tag(change) == "physical");
        supported(array(change, "beams").size() == 0 && array(change, "rigids").size() == 0);
        const auto shells = here(array(change, "shells"));
        check(shells.size() == patches.size());
        struct Entry {
            U id;
            NodeView source;
            bool used;
        };
        std::vector<Entry> index_by_id;
        reserve(index_by_id, shells.size());
        for (auto item = shells.first(); item; item = item->next())
            index_by_id.push_back({identifier(here(*item), "shell"), *item, false});
        auto less = [&](U x, U y) {
            tick();
            return x < y;
        };
        std::ranges::sort(index_by_id, less, &Entry::id);
        std::vector<PgPatchIncrement> result;
        reserve(result, patches.size());
        for (const auto& patch : patches) {
            const auto entry =
                std::ranges::lower_bound(index_by_id, patch.physical, less, &Entry::id);
            check(entry != index_by_id.end() && entry->id == patch.physical && !entry->used);
            entry->used = true;
            const auto selected = here(entry->source);
            auto d = full(field(selected, "displacement"), dimension("L"));
            auto v = full(field(selected, "velocity"), dimension("L/T"));
            here(selected);
            const auto n = patch.transform.basis().selected.size();
            admit(budget.charged <= budget.capacity &&
                  n <= (budget.capacity - budget.charged) / 2 / sizeof(PgTriple));
            budget.charged += 2 * n * sizeof(PgTriple);
            auto item = initial_increment(patch, d, v, limits.coefficients, stop);
            if (!item)
                throw item.error();
            result.push_back(std::move(*item));
        }
        auto checks = points(change);
        node.reset();
        return {std::move(result), std::move(checks)};
    }
};
} // namespace
numeric::Result<InitialShellInput>
read_initial_shells(const FieldCatalog& catalog, const SiRows& rows,
                    std::span<const structure::PgGlobalPatch> patches, InitialShellLimits limits,
                    DocumentBudget& budget, std::optional<std::int64_t>& node,
                    const std::stop_token& stop) noexcept try {
    node.reset();
    return Reader{catalog, rows, limits, budget, node, stop, 0, 0}.run(patches);
} catch (const numeric::Failure& e) {
    return std::unexpected(e);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "initial.shell"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "initial.shell"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "initial.shell"));
}
} // namespace uvlas::io
