#include "io/static_plate.hpp"

#include "io/external_detail.hpp"
#include "io/si_indexed.hpp"
#include "io/traction_plate.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace uvlas::io::plate_detail {
using namespace external_detail;
using structure::PgPoint;
using structure::PgTriple;
template <class T>
T take(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
class Reader {
    const FieldCatalog& catalog_;
    StaticPlateLimits limits_;
    DocumentBudget& budget_;
    std::stop_token stop_;
    StaticPlateIssue& issue_;
    StaticPlate result_;
    PlateFields& out_ = result_.fields_;
    void step(U cost = 1) {
        if (stop_.stop_requested())
            throw Code::Cancelled;
        admit(limits_.actions >= cost);
        limits_.actions -= cost;
    }
    void charge(U n, U width) {
        admit(budget_.charged <= budget_.capacity &&
              n <= (budget_.capacity - budget_.charged) / width);
        budget_.charged += n * width;
    }
    NodeView here(NodeView node) {
        step();
        issue_.node = node.ordinal();
        return node;
    }
    NodeView only(NodeView node, Text key) {
        auto list = here(field(node, key));
        supported(list.size() == 1);
        return here(*list.first());
    }
    void empty(NodeView node, Text key) {
        supported(here(field(node, key)).size() == 0);
    }
    void expect(NodeView node, Text kind) {
        supported(tag(here(node)) == kind);
    }
    void link(NodeView node, Text key, U expected) {
        check(identifier(here(node), key) == expected);
    }
    const ConvertedQuantity& get(NodeView node) {
        here(node);
        auto& values = out_.quantities;
        auto it = std::lower_bound(values.begin(), values.end(), node.ordinal(),
                                   [&](auto& entry, auto index) {
                                       step();
                                       return entry.field < index;
                                   });
        check(it != values.end() && it->field == node.ordinal());
        return *it;
    }
    Rational exact(NodeView node) {
        return take(get(node).original.materialize(limits_.each.exact));
    }
    Rational value(NodeView node, Text key) {
        return exact(field(node, key));
    }
    U index(NodeView node) {
        auto i = integer(here(node));
        check(i >= 0);
        return static_cast<U>(i);
    }
    PgTriple triple(NodeView list) {
        check(list.size() == 3);
        return {exact(at(list, 0)), exact(at(list, 1)), exact(at(list, 2))};
    }
    PgPoint point(NodeView list) {
        return {exact(at(list, 0)), exact(at(list, 1))};
    }
    void zeroes(NodeView list) {
        for (auto it = list.first(); it; it = it->next())
            supported(exact(*it) == 0);
    }
    NodeView constant(NodeView node, Text key) {
        auto series = field(node, key);
        expect(series, "constant");
        return field(series, "value");
    }
    void frame(NodeView node, bool fixed, bool allow_rotation = false) {
        auto origin = triple(field(node, "origin"));
        if (fixed)
            supported(origin == PgTriple{});
        else
            out_.frame.origin = origin;
        auto matrix = field(node, "rotation");
        for (Size i = 0; i < 3; ++i) {
            auto row = triple(at(matrix, i));
            if (!allow_rotation)
                for (Size j = 0; j < 3; ++j)
                    supported(row[j] == (i == j ? 1 : 0));
            if (!fixed)
                out_.frame.rotation[i] = row;
        }
    }
    void rectangle(NodeView node, bool allow_rotation) {
        expect(node, "pg");
        out_.geometry = identifier(node, "id");
        auto n = index(field(node, "n"));
        check(n == 1 || n == 2 || n == 4);
        out_.graph = {static_cast<unsigned>(n),
                      value(node, "x0"),
                      value(node, "width"),
                      value(node, "skew"),
                      {}};
        check(out_.graph.width > 0);
        supported(out_.graph.sweep == 0);
        empty(node, "coefficients");
        empty(node, "continuity");
        for (auto d = field(node, "degree").first(); d; d = d->next())
            supported(index(*d) == 0);
        frame(field(node, "frame"), false, allow_rotation);
        if (allow_rotation) {
            const auto& r = out_.frame.rotation;
            for (Size i = 0; i < 3; ++i) {
                Rational norm = 0;
                for (auto& v : r[i])
                    norm += v * v;
                if (norm != 1)
                    throw Code::GeometryInvalid;
                const auto j = (i + 1) % 3, k = (i + 2) % 3;
                if (r[0][j] * r[1][k] - r[0][k] * r[1][j] != r[2][i])
                    throw Code::GeometryInvalid;
            }
        }
        out_.frame.length = value(node, "reference_length");
        check(out_.frame.length > 0);
        auto domain = field(node, "domain");
        auto h = field(node, "thickness");
        auto vertices = field(h, "vertices"), values = field(h, "values"),
             triangles = field(h, "triangles");
        supported(domain.size() == 4 && vertices.size() == 4 && values.size() == 4 &&
                  triangles.size() == 2);
        const std::array<PgPoint, 4> unit{{{0, 0}, {1, 0}, {1, 1}, {0, 1}}};
        auto& mesh = out_.mesh;
        for (Size i = 0; i < 4; ++i) {
            out_.domain[i] = point(at(domain, i));
            supported(out_.domain[i] == unit[i]);
            mesh.nodes.push_back(point(at(vertices, i)));
            supported(mesh.nodes.back() == unit[i]);
            mesh.thickness.push_back(exact(at(values, i)));
            check(mesh.thickness.back() > 0);
            supported(mesh.thickness.back() == mesh.thickness.front());
        }
        for (auto tri = triangles.first(); tri; tri = tri->next()) {
            std::array<Size, 3> ids{};
            for (Size j = 0; j < 3; ++j)
                ids[j] = index(at(*tri, j));
            mesh.triangles.push_back(ids);
        }
        supported(mesh.triangles[0] == std::array<Size, 3>{0, 1, 2} &&
                  mesh.triangles[1] == std::array<Size, 3>{0, 2, 3});
        auto boundaries = field(node, "boundaries");
        supported(boundaries.size() == 4);
        unsigned mask = 0;
        for (auto b = boundaries.first(); b; b = b->next()) {
            auto name = tag(*b, "name");
            check(!name.empty() && !name.contains(char{}));
            auto line = field(*b, "vertices");
            supported(line.size() == 2);
            auto a = point(at(line, 0)), z = point(at(line, 1));
            unsigned side = 0;
            for (unsigned i = 0; i < 4; ++i) {
                auto& x = unit[i];
                auto& y = unit[(i + 1) % 4];
                if ((x == a && y == z) || (z == x && a == y))
                    side = 1U << i;
                if (i < mesh.boundaries.size())
                    check(mesh.boundaries[i].name != name);
            }
            check(side != 0 && !(mask & side));
            mask |= side;
            charge(name.size(), 1);
            mesh.boundaries.push_back({std::string(name), a, z});
        }
    }
    void edge(U boundary, bool spanwise, int coordinate) {
        check(boundary < out_.mesh.boundaries.size());
        auto& b = out_.mesh.boundaries[boundary];
        for (auto* p : {&b.start, &b.end})
            supported((spanwise ? p->t : p->s) == coordinate);
    }
    void solid(NodeView model, bool loaded = false) {
        for (auto key : {"beams", "masses", "joints"})
            empty(model, key);
        if (!loaded)
            rectangle(only(model, "geometry"), false);
        else {
            auto rows = array(model, "geometry", 1);
            supported(rows.size() <= 2);
            std::optional<NodeView> pg;
            for (auto row = rows.first(); row; row = row->next()) {
                if (tag(*row) == "pg") {
                    check(!pg);
                    pg = *row;
                } else if (tag(*row) == "gmsh") {
                    auto ref = field(*row, "reference");
                    expect(ref, "fit");
                    check(index(field(ref, "degree")) <= 4 && value(ref, "distance_budget") > 0 &&
                          value(ref, "normal_budget") > 0 &&
                          field(ref, "conversion_observations").size() > 0);
                } else {
                    expect(*row, "nastran");
                    supported(tag(*row, "mode") == "structural-extraction" &&
                              tag(*row, "dialect") == "msc-2022.1");
                }
            }
            check(pg.has_value());
            rectangle(*pg, true);
        }
        auto shell = only(model, "shells");
        out_.shell = identifier(shell, "id");
        link(shell, "geometry", out_.geometry);
        if (!loaded)
            empty(shell, "loads");
        auto layer = only(shell, "layers");
        out_.layer = identifier(layer, "id");
        auto interval = field(layer, "interval");
        check(exact(at(interval, 0)) == -1 && exact(at(interval, 1)) == 1);
        out_.mesh.layers.push_back({out_.layer, -1, 1});
        zeroes(constant(layer, "initial_green"));
        for (auto row = field(layer, "viscosity").first(); row; row = row->next())
            zeroes(*row);
        auto axis = field(layer, "axis");
        expect(axis, "projected");
        auto direction = triple(constant(axis, "direction"));
        const auto& r = out_.frame.rotation;
        check(direction[0] * r[0][0] + direction[1] * r[1][0] + direction[2] * r[2][0] != 0 ||
              direction[0] * r[0][1] + direction[1] * r[1][1] + direction[2] * r[2][1] != 0);
        zeroes(constant(axis, "angle"));
        auto mat = only(model, "materials");
        expect(mat, "isotropic");
        out_.material = identifier(mat, "id");
        link(layer, "material", out_.material);
        out_.young = value(mat, "young");
        out_.poisson = value(mat, "poisson");
        out_.density = value(mat, "density");
        check(out_.young > 0 && out_.density > 0 && out_.poisson > -1 && 2 * out_.poisson < 1);
        auto isotropic = [&](Text key, const Rational& physical) {
            auto scalar = physical.convert_to<structure::shell::Scalar>();
            if (!isfinite(scalar))
                throw Code::PrecisionUnresolved;
            certify(field(mat, key), physical, Rational(scalar));
            return scalar;
        };
        out_.law = {isotropic("young", out_.young), isotropic("poisson", out_.poisson)};
        if (out_.law.young <= 0 || out_.law.poisson <= -1 ||
            out_.law.poisson >= structure::shell::Scalar(1) / 2)
            throw Code::PrecisionUnresolved;
        auto support = only(model, "supports");
        expect(support, "trace_constraint");
        out_.support = identifier(support, "id");
        auto region = field(support, "region");
        expect(region, "edge");
        auto target = field(region, "target");
        expect(target, "shell");
        link(target, "id", out_.shell);
        link(region, "geometry", out_.geometry);
        supported(tag(region, "side") == "interior");
        out_.root_boundary = index(field(region, "boundary"));
        edge(out_.root_boundary, false, 0);
        unsigned mask = 0;
        for (auto c = field(support, "components").first(); c; c = c->next()) {
            auto i = index(*c);
            check(i < 3 && !(mask & (1U << i)));
            mask |= 1U << i;
        }
        supported(mask == 7);
        auto motion = field(support, "motion");
        frame(field(motion, "origin"), true);
        zeroes(constant(motion, "translation"));
        zeroes(constant(motion, "rotation_vector"));
        empty(motion, "events");
    }
    unsigned grid(NodeView axis) {
        check(axis.size() >= 2 && axis.size() - 1 <= UINT_MAX);
        const auto count = static_cast<unsigned>(axis.size() - 1);
        U i = 0;
        for (auto x = axis.first(); x; x = x->next()) {
            supported(exact(*x) == Rational(i, count));
            ++i;
        }
        return count;
    }
    void surface(NodeView surface) {
        out_.surface = identifier(surface, "id");
        link(surface, "geometry", out_.geometry);
        supported(tag(surface, "orientation") == "positive" && !surface.find("edge_pairing"));
        empty(surface, "sharing");
        edge(index(field(surface, "leading")), true, 1);
        edge(index(field(surface, "trailing")), true, 0);
        out_.chordwise = grid(field(surface, "chord"));
        out_.spanwise = grid(field(surface, "span"));
        auto attachment = field(surface, "attachment");
        expect(attachment, "structural");
        link(attachment, "host", out_.shell);
        auto piece = only(field(attachment, "material_map"), "pieces");
        link(piece, "layer", out_.layer);
        supported(tag(piece, "side") == "interior");
        auto cells = [&](Text key, unsigned count) {
            auto range = field(piece, key);
            check(index(at(range, 0)) == 0 && index(at(range, 1)) == count);
        };
        cells("chord_cells", out_.chordwise);
        cells("span_cells", out_.spanwise);
        // J1 locates all points at (s,t,zeta)=(eta,1-xi,0), including
        // collocation points. Check the entire polynomial, not its corners.
        std::array<PgTriple, 3> wanted{{{0, 1, 0}, {0, -1, 0}, {1, 0, 0}}};
        unsigned mask = 0;
        for (auto t = field(piece, "terms").first(); t; t = t->next()) {
            auto powers = field(*t, "powers");
            auto i = index(at(powers, 0)), j = index(at(powers, 1));
            supported(i <= 1 && j <= 1 && i + j <= 1);
            auto k = i + 2 * j;
            check(!(mask & (1U << k)));
            mask |= 1U << k;
            supported(triple(field(*t, "coefficient")) == wanted[k]);
        }
        check(mask == 7);
    }
    void certify(NodeView node, const Rational& x, const Rational& represented) {
        const auto& v = get(node);
        auto d = v.original.dimension();
        auto materialize = [&](const SiRecipe& r) {
            return take(r.materialize(limits_.each.exact));
        };
        auto ok = check_si_error(
            d, x, x, abs(x - represented),
            {d, materialize(v.scale), materialize(v.absolute), materialize(v.relative)},
            limits_.each.exact.bits);
        if (!ok)
            throw ok.error();
    }
    numeric::WordPair project(NodeView node, const Rational& x, bool pair = true) {
        auto hi = x.convert_to<double>();
        if (!std::isfinite(hi))
            throw Code::PrecisionUnresolved;
        Rational remainder = x - Rational(hi);
        double lo = pair ? remainder.convert_to<double>() : 0.;
        if (!std::isfinite(lo))
            throw Code::PrecisionUnresolved;
        certify(node, x, Rational(hi) + Rational(lo));
        return {hi, lo};
    }
    NodeView select_branch(NodeView analysis, std::optional<U> selected) {
        if (!selected)
            return field(analysis, "branch");
        for (auto branch = field(analysis, "branches").first(); branch; branch = branch->next()) {
            if (identifier(here(*branch), "id") == *selected)
                return *branch;
        }
        throw numeric::Failure(Code::InvalidInput, "flutter.branch");
    }
    void closed_window(NodeView analysis, NodeView retention) {
        expect(retention, "closed_window");
        auto h = value(analysis, "step"), duration = value(retention, "duration"),
             distance = value(retention, "distance"), error = value(retention, "error_budget");
        check(h > 0 && duration > 0 && distance > 0 && error > 0);
        const Rational n = duration / h;
        if (denominator(n) != 1)
            throw numeric::Failure(Code::Unsupported, "flutter.fractional_window");
        admit(n <= std::numeric_limits<unsigned>::max());
        out_.window.emplace(FlutterWindow{std::move(h), std::move(duration), std::move(distance),
                                          std::move(error), n.convert_to<unsigned>()});
    }
    void flow(NodeView root, InitialInterval* transient, std::optional<U> selected) {
        auto analysis = field(root, "analysis");
        check(!transient || !selected);
        expect(analysis, selected ? "flutter" : transient ? "transient" : "static");
        supported(tag(analysis, "physics") == "coupled" && !root.find("restart"));
        if (!transient)
            check(!root.find("initial"));
        empty(analysis, "loads");
        auto branch = select_branch(analysis, selected);
        out_.branch = identifier(branch, "id");
        expect(field(branch, "seed"), "reference");
        if (!selected)
            expect(field(branch, "continuation"), "fixed");
        if (transient) {
            const auto initial = field(root, "initial");
            expect(initial, "equilibrium");
            link(initial, "branch", out_.branch);
            const auto kind = tag(field(initial, "perturbation"));
            supported(kind == "physical" || kind == "none");
            transient->physical = kind == "physical";
            const auto interval = only(analysis, "intervals");
            supported(tag(interval, "restart") == "initial" && value(interval, "start") == 0);
            transient->end = value(interval, "end");
            transient->step = value(interval, "step");
            check(transient->step > 0 && transient->end > 0);
            const Rational steps = transient->end / transient->step;
            check(denominator(steps) == 1);
            transient->maximum_steps = index(field(field(root, "resources"), "maximum_steps"));
        } else if (!selected) {
            auto speed = field(analysis, "speed");
            expect(speed, "value");
            out_.speed = value(speed, "value");
            check(out_.speed >= 0);
        }
        auto wake = field(analysis, "wake");
        expect(wake, "active");
        if (selected)
            closed_window(analysis, field(wake, "retention"));
        else
            expect(field(wake, "retention"), "all");
        auto convection = field(wake, "convection");
        out_.free_transport = tag(here(convection)) == "free";
        if (out_.free_transport) {
            check(!convection.find("velocity"));
        } else {
            expect(convection, "prescribed");
            out_.transport = triple(constant(convection, "velocity"));
            check(out_.transport != PgTriple{});
        }
        out_.core_radius = value(wake, "core_radius");
        check(out_.core_radius > 0);
        result_.core_ = project(field(wake, "core_radius"), out_.core_radius);
        if (result_.core_.hi <= 0)
            throw Code::PrecisionUnresolved;
        auto capacity = field(field(root, "numerics"), "wake_rows");
        expect(capacity, "limited");
        out_.wake_capacity = index(field(capacity, "maximum_rows"));
        check(out_.wake_capacity > 0);
        if (out_.window)
            admit(out_.window->intervals <= out_.wake_capacity);
        auto flow = field(root, "flow");
        expect(flow, "known");
        empty(flow, "events");
        expect(field(flow, "gust"), "none");
        out_.fluid_density = value(flow, "density");
        check(out_.fluid_density > 0);
        result_.density_ = project(field(flow, "density"), out_.fluid_density, false).hi;
        if (result_.density_ <= 0)
            throw Code::PrecisionUnresolved;
        auto ref = field(flow, "reference");
        out_.reference_density = value(ref, "density");
        out_.reference_speed = value(ref, "speed");
        out_.area = value(ref, "area");
        out_.chord = value(ref, "chord");
        out_.span = value(ref, "span");
        check(out_.reference_density > 0 && out_.reference_speed >= 0 && out_.area > 0 &&
              out_.chord > 0 && out_.span > 0);
        auto wind = constant(flow, "uniform"), origin = field(ref, "moment_origin");
        out_.wind = triple(wind);
        // Free transport uses the uniform wind only for the reference
        // mesh and the Newton seed. The current wake uses full induction.
        if (out_.free_transport) {
            supported(out_.wind != PgTriple{});
            out_.transport = out_.wind;
        }
        out_.moment_origin = triple(origin);
        for (Size i = 0; i < 3; ++i) {
            result_.wind_[i] = project(at(wind, i), out_.wind[i]);
            result_.origin_[i] = project(at(origin, i), out_.moment_origin[i]);
        }
    }

public:
    Reader(const FieldCatalog& parent, StaticPlateLimits limits, DocumentBudget& budget,
           std::stop_token cancel, StaticPlateIssue& issue)
        : catalog_(parent), limits_(limits), budget_(budget), stop_(cancel), issue_(issue) {}
    void convert(const InputDocument& request) {
        step();
        auto rows =
            take(catalog_.match(request, limits_.match, budget_, stop_, issue_.requirements));
        out_.source = *catalog_.identity();
        out_.requirements = *request.identity();
        auto n = catalog_.quantities().size();
        charge(n, sizeof(ConvertedQuantity));
        out_.quantities.reserve(n);
        // Logical storage charges. Boost arithmetic is separately limited
        // by the exact bit/work caps and the field count.
        charge(4, sizeof(PgPoint) + sizeof(Rational) + sizeof(structure::PgNamedSegment));
        charge(2, sizeof(std::array<Size, 3>));
        charge(1, sizeof(structure::PgLayer));
        for (auto& target : catalog_.quantities()) {
            here(target.field);
            step();
            check(out_.quantities.empty() || out_.quantities.back().field < target.field.ordinal());
            auto q = take(read_detail::convert_at(schema_detail::ExternalAccess::document(catalog_),
                                                  rows, target.field, out_.quantities.size(),
                                                  limits_.each, stop_));
            for (auto* recipe : {&q.original, &q.scale, &q.absolute, &q.relative}) {
                charge(recipe->source().size(), 1);
                charge(recipe->divisor().size(), 1);
            }
            out_.quantities.push_back(std::move(q));
        }
    }
    TractionPlate traction(const CheckedCase& source, const InputDocument& request,
                           const PlatePreparationLimits& basis, ExternalLimits external) {
        convert(request);
        auto root = ExternalAccess::root(catalog_);
        auto model = field(root, "model");
        auto analysis = field(root, "analysis");
        expect(analysis, "static");
        supported(tag(analysis, "physics") == "structural" && !root.find("restart") &&
                  !root.find("initial"));
        empty(analysis, "loads");
        empty(model, "aero_surfaces");
        expect(field(root, "flow"), "none");
        expect(field(analysis, "speed"), "none");
        expect(field(analysis, "wake"), "none");
        auto branch = field(analysis, "branch");
        out_.branch = identifier(branch, "id");
        expect(field(branch, "seed"), "reference");
        expect(field(branch, "continuation"), "fixed");
        solid(model, true);
        auto load = only(only(model, "shells"), "loads");
        expect(load, "traction");
        supported(tag(load, "area") == "reference" && tag(load, "frame") == "world");
        auto region = field(load, "region");
        expect(region, "edge");
        auto target = field(region, "target");
        expect(target, "shell");
        link(target, "id", out_.shell);
        link(region, "geometry", out_.geometry);
        supported(tag(region, "side") == "interior");
        auto boundary = index(field(region, "boundary"));
        edge(boundary, false, 1);
        auto id = identifier(load, "id");
        auto pressure = triple(constant(load, "spatial"));
        auto factor = constant(load, "multiplier");
        check(factor.size() == 1);
        auto multiplier = exact(at(factor, 0));
        auto valid = check_surface(source, out_, external, budget_, stop_);
        if (!valid)
            throw valid.error();
        auto world = out_.frame;
        structure::shell::EndTraction local{};
        for (Size i = 0; i < 3; ++i) {
            out_.frame.origin[i] = 0;
            for (Size j = 0; j < 3; ++j) {
                local.constant[i] += world.rotation[j][i] * pressure[j] * multiplier;
                out_.frame.rotation[j][i] = i == j ? 1 : 0;
            }
        }
        step();
        return {take(prepare_static_plate(std::move(result_), basis, stop_)), std::move(world),
                std::move(local), id, boundary};
    }
    StaticPlate run(const InputDocument& request, InitialInterval* transient,
                    std::optional<U> selected) {
        convert(request);
        auto root = schema_detail::ExternalAccess::root(catalog_);
        auto model = field(root, "model");
        solid(model);
        surface(only(model, "aero_surfaces"));
        flow(root, transient, selected);
        step();
        return std::move(result_);
    }
};
} // namespace uvlas::io::plate_detail
namespace uvlas::io {
numeric::Result<TractionPlate>
prepare_traction_plate(const CheckedCase& source, const InputDocument& request,
                       StaticPlateLimits limits, const PlatePreparationLimits& basis,
                       ExternalLimits external, DocumentBudget& budget, std::stop_token stop,
                       std::optional<StaticPlateIssue>& issue) noexcept try {
    auto result =
        plate_detail::Reader(source.input().catalog(), limits, budget, stop, issue.emplace())
            .traction(source, request, basis, external);
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "plate.traction"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "plate.traction"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "plate.traction"));
}
numeric::Result<StaticPlate>
read_static_plate(const FieldCatalog& catalog, const InputDocument& request,
                  StaticPlateLimits limits, DocumentBudget& budget, std::stop_token stop,
                  std::optional<StaticPlateIssue>& issue, InitialInterval* transient,
                  std::optional<std::uint64_t> selected) noexcept try {
    InitialInterval interval{};
    auto value = plate_detail::Reader(catalog, limits, budget, stop, issue.emplace())
                     .run(request, transient ? &interval : nullptr, selected);
    if (transient)
        *transient = std::move(interval);
    issue.reset();
    return value;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "plate.input"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "plate.input"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "plate.input"));
}
numeric::Result<coupled::j1::Conditions> StaticPlate::conditions(coupled::transfer::Key key,
                                                                 const Rational& age_step,
                                                                 unsigned intervals) const noexcept
    try {
    if (fields_.quantities.empty() || key.patch != fields_.shell)
        return std::unexpected(
            numeric::Failure(numeric::Code::StaleGeneration, "plate.conditions"));
    if (!fields_.chordwise || !fields_.spanwise)
        return std::unexpected(numeric::Failure(numeric::Code::Unsupported, "plate.flow"));
    if (!intervals || age_step <= 0)
        return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "plate.step"));
    if (intervals > fields_.wake_capacity)
        return std::unexpected(
            numeric::Failure(numeric::Code::ResourceExceeded, "plate.wake_rows"));
    return coupled::j1::Conditions{
        key,   fields_.chordwise, fields_.spanwise, age_step, fields_.transport, wind_, origin_,
        core_, density_,          intervals};
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "plate.conditions"));
}
} // namespace uvlas::io
