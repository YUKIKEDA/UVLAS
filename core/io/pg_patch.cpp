#include "io/pg_patch.hpp"

#include "io/external_detail.hpp"
#include "io/si_indexed.hpp"

#include <algorithm>
#include <limits>
#include <utility>

namespace uvlas::io {
namespace {
using namespace external_detail;
using namespace structure;
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
struct Local {
    const FieldCatalog& catalog;
    const SiRows& rows;
    PgPatchLimits limits;
    DocumentBudget& budget;
    std::stop_token stop;
    PgPatchIssue& issue;
    void step(U n = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(limits.actions >= n);
        limits.actions -= n;
    }
    NodeView here(NodeView x) {
        step();
        issue.node = x.ordinal();
        return x;
    }
    template <class T>
    void charge(U count) {
        admit(budget.charged <= budget.capacity &&
              count <= (budget.capacity - budget.charged) / sizeof(T));
        budget.charged += count * sizeof(T);
    }
    template <class T>
    void reserve(std::vector<T>& values, NodeView list) {
        charge<T>(list.size());
        admit(list.size() <= values.max_size());
        values.reserve(list.size());
    }
    NodeView find(NodeView list, U id) {
        for (auto p = list.first(); p; p = p->next())
            if (identifier(here(*p), "id") == id)
                return *p;
        throw Code::InvalidInput;
    }
    Rational value(NodeView x) {
        here(x);
        // Catalog targets follow source ordinals; SI rows follow targets
        // even when the request is supplied in an unrelated order.
        const auto targets = catalog.quantities();
        const auto found = std::lower_bound(targets.begin(), targets.end(), x.ordinal(),
                                            [&](const auto& target, auto ordinal) {
                                                step();
                                                return target.field.ordinal() < ordinal;
                                            });
        check(found != targets.end() && found->field == x);
        const auto index = static_cast<Size>(found - targets.begin());
        check(index < rows.rows().size() && found->dimension == rows.rows()[index].dimension &&
              found->pointer == rows.rows()[index].pointer);
        auto converted = take(read_detail::convert_at(ExternalAccess::document(catalog), rows, x,
                                                      index, limits.quantity, stop));
        return take(converted.original.materialize(limits.quantity.exact));
    }
    PgPoint point(NodeView x) {
        return {value(at(x, 0)), value(at(x, 1))};
    }
    PgTriple triple(NodeView x) {
        return {value(at(x, 0)), value(at(x, 1)), value(at(x, 2))};
    }
    PgFrame frame(NodeView pg) {
        auto f = field(pg, "frame");
        PgFrame out{};
        out.length = value(field(pg, "reference_length"));
        check(out.length > 0);
        out.origin = triple(field(f, "origin"));
        auto& q = out.rotation;
        for (Size i = 0; i < 3; ++i)
            q[i] = triple(at(field(f, "rotation"), i));
        for (Size i = 0; i < 3; ++i) {
            Rational norm = 0;
            for (const auto& x : q[i])
                norm += x * x;
            const Size j = (i + 1) % 3, k = (i + 2) % 3;
            if (norm != 1 || q[0][j] * q[1][k] - q[0][k] * q[1][j] != q[2][i])
                throw Code::GeometryInvalid;
        }
        return out;
    }
    unsigned degree(NodeView x) {
        auto d = integer(here(x));
        check(d >= 0 && d <= 4);
        return static_cast<unsigned>(d);
    }
    Power pair(NodeView x) {
        return {degree(at(x, 0)), degree(at(x, 1))};
    }
    PgGraph graph(NodeView pg) {
        auto n = integer(here(field(pg, "n")));
        check(n == 1 || n == 2 || n == 4);
        PgGraph g{static_cast<unsigned>(n),
                  value(field(pg, "x0")),
                  value(field(pg, "width")),
                  value(field(pg, "skew")),
                  {}};
        check(g.width > 0);
        const auto declared = pair(field(pg, "degree"));
        auto terms = field(pg, "coefficients");
        check(terms.size() <= 15);
        charge<Coefficients::value_type>(terms.size());
        for (auto t = terms.first(); t; t = t->next()) {
            const auto p = pair(field(*t, "powers"));
            check(p.first <= declared.first && p.second <= declared.second &&
                  p.first + p.second <= 4);
            check(g.height.emplace(p, value(field(*t, "coefficient"))).second);
        }
        // Zero terms are legal and still participate in duplicate detection.
        std::erase_if(g.height, [](const auto& item) { return item.second == 0; });
        return g;
    }
    std::vector<PgPoint> points(NodeView list) {
        std::vector<PgPoint> out;
        reserve(out, list);
        for (auto vertex = list.first(); vertex; vertex = vertex->next())
            out.push_back(point(*vertex));
        return out;
    }
    PgMesh mesh(NodeView pg, NodeView shell) {
        PgMesh m;
        auto h = field(pg, "thickness"), values = field(h, "values"),
             triangles = field(h, "triangles");
        m.nodes = points(field(h, "vertices"));
        reserve(m.thickness, values);
        for (auto v = values.first(); v; v = v->next()) {
            m.thickness.push_back(value(*v));
            check(m.thickness.back() > 0);
        }
        reserve(m.triangles, triangles);
        for (auto t = triangles.first(); t; t = t->next()) {
            std::array<Size, 3> vertices{};
            for (Size i = 0; i < 3; ++i) {
                const auto index = take(read_index(here(at(*t, i))));
                check(index >= 0 && static_cast<U>(index) < m.nodes.size());
                vertices[i] = static_cast<Size>(index);
            }
            m.triangles.push_back(vertices);
        }
        const auto boundaries = field(pg, "boundaries");
        reserve(m.boundaries, boundaries);
        for (auto b = boundaries.first(); b; b = b->next()) {
            const auto name = tag(here(*b), "name");
            check(!name.empty() && !name.contains(char{}));
            const auto line = field(*b, "vertices");
            supported(line.size() == 2);
            for (const auto& previous : m.boundaries) {
                step();
                check(previous.name != name);
            }
            charge<char>(name.size());
            m.boundaries.push_back({std::string(name), point(at(line, 0)), point(at(line, 1))});
        }
        const auto layers = field(shell, "layers");
        reserve(m.layers, layers);
        for (auto l = layers.first(); l; l = l->next()) {
            auto interval = field(*l, "interval");
            m.layers.push_back(
                {identifier(here(*l), "id"), value(at(interval, 0)), value(at(interval, 1))});
        }
        return m;
    }
    structure::shell::WingTile tile(U id, PgTileBinding* binding = nullptr) {
        auto model = field(ExternalAccess::root(catalog), "model");
        const auto shell = find(field(model, "shells"), id);
        const auto pg = find(field(model, "geometry"), identifier(shell, "geometry"));
        supported(tag(pg) == "pg");
        auto physical = frame(pg);
        auto g = graph(pg);
        const auto domain = points(field(pg, "domain"));
        auto m = mesh(pg, shell);
        supported(domain.size() == 4 && domain == m.nodes && m.thickness.size() == 4 &&
                  domain[0] == PgPoint{0, 0} && domain[1] == PgPoint{1, 0} && domain[2].t == 1 &&
                  domain[2].s > 0 && domain[2].s <= 1 && domain[3] == PgPoint{0, 1} &&
                  m.triangles.size() == 2 && m.triangles[0] == std::array<Size, 3>{0, 1, 2} &&
                  m.triangles[1] == std::array<Size, 3>{0, 2, 3});
        for (const auto& t : m.thickness)
            supported(t == m.thickness.front());
        Rational density{}, lower = -1;
        const auto layers = field(shell, "layers");
        Size index = 0;
        for (auto l = layers.first(); l; l = l->next(), ++index) {
            const auto& layer = m.layers[index];
            check(layer.lower == lower && layer.upper > lower && layer.upper <= 1);
            lower = layer.upper;
            const auto material = find(field(model, "materials"), identifier(*l, "material"));
            const auto rho = value(field(material, "density"));
            check(rho > 0);
            if (index == 0)
                density = rho;
            supported(density == rho);
        }
        check(lower == 1);
        if (binding)
            *binding = {id, identifier(pg, "id"), std::move(m.layers)};
        return {std::move(physical), std::move(g), domain[2].s, m.thickness.front(),
                std::move(density)};
    }
    PgCaseSkins skins(std::span<const PgSkinLayout> groups, InputDocument::Identity request) {
        check(!groups.empty());
        const auto shells = field(field(ExternalAccess::root(catalog), "model"), "shells");
        Size total = 0;
        for (const auto& group : groups) {
            step();
            check(group.rows > 0 && group.columns > 0 &&
                  static_cast<U>(group.rows) * group.columns == group.shells.size() &&
                  group.shells.size() <= shells.size() - total);
            total += group.shells.size();
        }
        charge<U>(total);
        std::vector<U> ids;
        ids.reserve(total);
        for (const auto& group : groups)
            for (const auto id : group.shells) {
                step();
                ids.push_back(id);
            }
        std::sort(ids.begin(), ids.end(), [&](U a, U b) {
            step();
            return a < b;
        });
        for (Size i = 1; i < ids.size(); ++i) {
            step();
            check(ids[i] != ids[i - 1]);
        }
        PgCaseSkins result{*catalog.identity(), request, {}};
        charge<PgCaseSkin>(groups.size());
        charge<structure::shell::WingTile>(total);
        charge<PgTileBinding>(total);
        result.skins.reserve(groups.size());
        for (const auto& group : groups) {
            PgCaseSkin skin{group.rows, group.columns, {}, {}};
            skin.tiles.reserve(group.shells.size());
            skin.bindings.reserve(group.shells.size());
            for (const auto id : group.shells) {
                auto& binding = skin.bindings.emplace_back();
                skin.tiles.push_back(tile(id, &binding));
            }
            result.skins.push_back(std::move(skin));
        }
        step();
        return result;
    }
    using S = structure::shell::Scalar;
    using Pose = std::array<PgTriple, 4>;
    Pose pose(NodeView node) {
        Pose out{};
        out[0] = triple(field(node, "origin"));
        for (Size i = 0; i < 3; ++i)
            out[i + 1] = triple(at(field(node, "rotation"), i));
        return out;
    }
    beam::Frame beam_node(const Pose& p) {
        // The swept spar chart stays away from zero and pi. Verify
        // every component after conversion to a unit quaternion.
        const auto& x = p[1];
        const auto& y = p[2];
        const auto& z = p[3];
        beam::Point axis{S(z[1] - y[2]), S(x[2] - z[0]), S(y[0] - x[1])};
        const S norm = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
        check(norm > 0);
        const S factor = atan2(norm, S(x[0] + y[1] + z[2] - 1)) / norm;
        for (auto& a : axis)
            a *= factor;
        auto rotation = take(beam::Rotation::exponential(axis));
        const auto& q = rotation.quaternion();
        for (unsigned i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            const auto& r = p[i + 1];
            check(abs(S(r[i]) - 1 + 2 * (q[j + 1] * q[j + 1] + q[k + 1] * q[k + 1])) < S("1e-42"));
            check(abs(S(r[j]) - 2 * (q[i + 1] * q[j + 1] - q[0] * q[k + 1])) < S("1e-42"));
            check(abs(S(r[k]) - 2 * (q[i + 1] * q[k + 1] + q[0] * q[j + 1])) < S("1e-42"));
        }
        return {{S(p[0][0]), S(p[0][1]), S(p[0][2])}, rotation};
    }
    using RectangleValues = std::array<Rational, 8>;
    RectangleValues rectangle(NodeView node) {
        supported(tag(node) == "rectangle" && tag(node, "warping") == "free");
        const auto sides = field(node, "sides"), areas = field(node, "effective_shear");
        return {value(at(sides, 0)),           value(at(sides, 1)),
                value(field(node, "density")), value(field(node, "young")),
                value(field(node, "poisson")), value(at(areas, 0)),
                value(at(areas, 1)),           value(field(node, "torsion"))};
    }
    PgCaseSpar spar(std::span<const PgSkinLayout> groups, const PgSparLayout& layout,
                    InputDocument::Identity request) {
        using namespace structure::shell;
        const auto model = field(ExternalAccess::root(catalog), "model");
        const auto beams = field(model, "beams"), joints = field(model, "joints");
        const auto ids = layout.beams;
        check(layout.skin < groups.size() && !ids.empty() &&
              ids.size() == groups[layout.skin].rows);
        supported(beams.size() == ids.size() && joints.size() == ids.size() - 1);
        std::vector<U> welds;
        reserve(welds, joints);
        welds.resize(joints.size());
        std::vector<bool> seen;
        charge<bool>(joints.size());
        seen.resize(joints.size());
        for (auto joint = joints.first(); joint; joint = joint->next()) {
            supported(tag(here(*joint)) == "weld");
            const auto first = field(*joint, "first"), second = field(*joint, "second");
            supported(tag(first) == "beam" && tag(second) == "beam");
            auto left = identifier(first, "id"), right = identifier(second, "id");
            const auto a = tag(*joint, "first_end"), b = tag(*joint, "second_end");
            check(a != b);
            if (a == "start")
                std::swap(left, right);
            const auto it = std::find_if(ids.begin(), ids.end(), [&](U id) {
                step();
                return id == left;
            });
            check(it != ids.end() && it + 1 != ids.end() && it[1] == right);
            const auto index = static_cast<Size>(it - ids.begin());
            check(!seen[index]);
            seen[index] = true;
            welds[index] = identifier(*joint, "id");
            const auto relative = pose(field(*joint, "relative"));
            supported(relative == Pose{{{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}}});
        }
        std::vector<SparReference> refs;
        reserve(refs, beams);
        Pose prior{};
        RectangleValues section{};
        for (const auto id : ids) {
            const auto node = find(beams, id);
            const auto coordinate = field(node, "coordinate"), frames = field(node, "nodes");
            supported(tag(coordinate) == "arclength" && field(node, "loads").size() == 0);
            const auto first = pose(at(frames, 0)), last = pose(at(frames, 1));
            // Exact SI equality, before any projection of the axes.
            if (!refs.empty())
                check(first == prior);
            prior = last;
            const auto values = rectangle(field(node, "section"));
            if (refs.empty())
                section = values;
            else
                supported(values == section);
            supported(value(field(node, "residual_energy")) == 0);
            for (Size k = 0; k < 6; ++k) {
                supported(value(at(field(node, "initial_strain"), k)) == 0);
                const auto row = at(field(node, "viscosity"), k);
                for (Size j = 0; j < 6; ++j)
                    supported(value(at(row, j)) == 0);
            }
            refs.push_back(
                {{beam_node(first), beam_node(last)}, S(value(field(coordinate, "length")))});
        }
        const auto& r = section;
        beam::Rectangle rect{S(r[0]), S(r[1]), S(r[2]), S(r[3]),
                             S(r[4]), S(r[5]), S(r[6]), "FD-04 rectangle"};
        auto law = take(beam::rectangular_section(rect));
        const S torsion = law.stiffness[3][3] * 2 * (1 + rect.poisson) / rect.young;
        check(abs(S(r[7]) - torsion) < torsion * S("1e-42"));
        law.stiffness[3][3] = S(r[7]) * rect.young / (2 * (1 + rect.poisson));
        auto data = skins(groups, request);
        const auto grid = data.skins[layout.skin].grid(layout.coordinate_tolerance);
        auto mesh = take(
            PgSparMesh::make(layout.profile, grid, layout.front, layout.density, law, stop, refs));
        step();
        charge<U>(ids.size());
        return {std::move(data), std::move(mesh), std::move(rect),
                std::vector<U>(ids.begin(), ids.end()), std::move(welds)};
    }
    PgCaseWeb web(std::span<const PgSkinLayout> groups, const PgSparLayout& front,
                  const PgWebLayout& layout, InputDocument::Identity request) {
        using namespace structure::shell;
        const auto ids = layout.members;
        check(!ids.empty() && ids.size() - 1 == layout.ribs.size());
        charge<PgWebMass>(ids.size());
        for (Size i = 0; i < ids.size(); ++i) {
            step();
            for (Size j = 0; j < i; ++j) {
                step();
                check(ids[i] != ids[j]);
            }
        }
        const auto model = field(ExternalAccess::root(catalog), "model");
        const auto material = find(field(model, "materials"), layout.material);
        supported(tag(material) == "isotropic");
        const auto young = value(field(material, "young")),
                   poisson = value(field(material, "poisson")),
                   rho = value(field(material, "density"));
        check(young > 0 && poisson > -1 && 2 * poisson < 1 && rho > 0);
        check(!front.beams.empty());
        const auto ref =
            rectangle(field(find(field(model, "beams"), front.beams.front()), "section"));
        check(young == ref[3] && poisson == ref[4] && rho == ref[2]);
        auto assembly = spar(groups, front, request);
        const WingBox box{layout.fraction, layout.thickness, layout.depth,
                          S(rho),          layout.ribs,      front.front};
        const auto grid = assembly.skins.skins[front.skin].grid(front.coordinate_tolerance);
        const auto moments = take(pg_tiled_wing_mass(front.profile, grid, box, stop));
        std::vector<PgWebMass> members;
        members.reserve(ids.size());
        members.push_back({ids.front(), moments.web, std::nullopt});
        for (Size i = 0; i < moments.ribs.size(); ++i) {
            step();
            members.push_back({ids[i + 1], moments.ribs[i], layout.ribs[i]});
        }
        return {std::move(assembly),
                layout.material,
                {S(young), S(poisson)},
                S(rho),
                {box.web_fraction, box.thickness, box.depth},
                moments.root_split,
                std::move(members)};
    }
    PgCasePatch prepare(U id, InputDocument::Identity request) {
        auto model = field(ExternalAccess::root(catalog), "model");
        const auto shell = find(field(model, "shells"), id);
        const auto geometry = identifier(shell, "geometry");
        const auto pg = find(field(model, "geometry"), geometry);
        supported(tag(pg) == "pg");
        auto physical = frame(pg);
        auto g = graph(pg);
        auto domain = points(field(pg, "domain"));
        auto material = mesh(pg, shell);
        auto rank = [&] {
            auto d = take(PgDictionary::make(g, limits.dictionary, stop));
            return take(PgRank::make(d, domain, limits.rank, stop));
        }();
        auto partition = take(PgPartition::make(rank, material, limits.partition, stop));
        step();
        return {*catalog.identity(), request, id, geometry, std::move(physical), std::move(rank),
                std::move(partition)};
    }
};
} // namespace
numeric::Result<PgCasePatch> prepare_pg_patch(const FieldCatalog& catalog,
                                              const InputDocument& requirements, U shell,
                                              PgPatchLimits limits, DocumentBudget& budget,
                                              std::stop_token stop,
                                              std::optional<PgPatchIssue>& issue) noexcept try {
    auto& report = issue.emplace();
    auto rows = take(catalog.match(requirements, limits.match, budget, stop, report.requirements));
    auto result =
        Local{catalog, rows, limits, budget, stop, report}.prepare(shell, *requirements.identity());
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "pg.case"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "pg.case"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "pg.case"});
}
numeric::Result<structure::shell::WingTile>
read_wing_tile(const FieldCatalog& catalog, const InputDocument& requirements, U shell,
               PgPatchLimits limits, DocumentBudget& budget, std::stop_token stop,
               std::optional<PgPatchIssue>& issue) noexcept try {
    auto& report = issue.emplace();
    auto rows = take(catalog.match(requirements, limits.match, budget, stop, report.requirements));
    auto result = Local{catalog, rows, limits, budget, stop, report}.tile(shell);
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "pg.tile"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "pg.tile"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "pg.tile"});
}
numeric::Result<PgCaseSkins>
read_wing_skins(const FieldCatalog& catalog, const InputDocument& requirements,
                std::span<const PgSkinLayout> groups, PgPatchLimits limits, DocumentBudget& budget,
                std::stop_token stop, std::optional<PgPatchIssue>& issue) noexcept try {
    auto& report = issue.emplace();
    auto rows = take(catalog.match(requirements, limits.match, budget, stop, report.requirements));
    auto result =
        Local{catalog, rows, limits, budget, stop, report}.skins(groups, *requirements.identity());
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "pg.skins"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "pg.skins"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "pg.skins"});
}
numeric::Result<PgCaseSpar> read_wing_spar(const FieldCatalog& catalog,
                                           const InputDocument& requirements,
                                           std::span<const PgSkinLayout> groups,
                                           const PgSparLayout& layout, PgPatchLimits limits,
                                           DocumentBudget& budget, std::stop_token stop,
                                           std::optional<PgPatchIssue>& issue) noexcept try {
    auto& report = issue.emplace();
    auto rows = take(catalog.match(requirements, limits.match, budget, stop, report.requirements));
    auto result = Local{catalog, rows, limits, budget, stop, report}.spar(groups, layout,
                                                                          *requirements.identity());
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "pg.spar.case"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "pg.spar.case"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "pg.spar.case"});
}
numeric::Result<PgCaseWeb>
read_wing_web(const FieldCatalog& catalog, const InputDocument& requirements,
              std::span<const PgSkinLayout> groups, const PgSparLayout& layout,
              const PgWebLayout& web, PgPatchLimits limits, DocumentBudget& budget,
              std::stop_token stop, std::optional<PgPatchIssue>& issue) noexcept try {
    auto& report = issue.emplace();
    auto rows = take(catalog.match(requirements, limits.match, budget, stop, report.requirements));
    auto result = Local{catalog, rows, limits, budget, stop, report}.web(groups, layout, web,
                                                                         *requirements.identity());
    issue.reset();
    return result;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "pg.web.case"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "pg.web.case"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "pg.web.case"});
}
} // namespace uvlas::io
