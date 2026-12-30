#include "io/external_detail.hpp"
#include "io/gmsh_si.hpp"
#include "io/nastran_material.hpp"
#include "io/nastran_si.hpp"
#include "io/traction_plate.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io::plate_detail {
namespace {
using namespace external_detail;
using structure::PgPoint;
using structure::PgTriple;
template <class T>
T checked(numeric::Result<T> result) {
    if (!result)
        throw result.error();
    return std::move(*result);
}
void geometry(bool valid) {
    if (!valid)
        throw Code::GeometryInvalid;
}
struct Vertex {
    PgPoint chart;
    U grid;
};
struct Edge {
    Size a, b;
    bool paired;
};
// The accepted PG graph is affine in s,t and has uniform thickness.
// Composing with an affine triangle or a bilinear quadrilateral gives
// exactly the original shape functions. Equality at their interpolation
// nodes therefore proves equality over the entire surface, including edges.
class Cover {
    const PlateFields& plate_;
    Check& test_;
    numeric::Array<Vertex> vertices_;
    numeric::Array<Edge> edges_;
    Rational twice_area_{};
    Size vertex(NodeView pair, U grid, const PgTriple& metres) {
        const PgPoint p{test_.number(at(pair, 0), {}, {}, true),
                        test_.number(at(pair, 1), {}, {}, true)};
        geometry(p.s >= 0 && p.s <= 1 && p.t >= 0 && p.t <= 1);
        const auto& frame = plate_.frame;
        const Rational x = plate_.graph.x0 + plate_.graph.width * p.s;
        for (Size i = 0; i < 3; ++i) {
            test_.step();
            const auto& r = frame.rotation[i];
            geometry(metres[i] == frame.origin[i] + frame.length * (r[0] * x + r[1] * p.t));
        }
        for (Size i = 0; i < vertices_.size(); ++i) {
            test_.step();
            const auto& old = vertices_[i];
            if (old.grid == grid || old.chart == p) {
                geometry(old.grid == grid && old.chart == p);
                return i;
            }
        }
        vertices_.push_back({p, grid});
        return vertices_.size() - 1;
    }
    void edge(Size a, Size b) {
        for (auto& e : edges_) {
            test_.step();
            geometry(e.a != a || e.b != b);
            if (e.a == b && e.b == a) {
                geometry(!e.paired);
                e.paired = true;
                return;
            }
        }
        edges_.push_back({a, b, false});
    }

public:
    Cover(const PlateFields& plate, Check& test, Size faces) : plate_(plate), test_(test) {
        admit(faces <= vertices_.max_size() / 4 && faces <= edges_.max_size() / 4);
        test_.charge(4 * faces, sizeof(Vertex) + sizeof(Edge));
        vertices_.reserve(4 * faces);
        edges_.reserve(4 * faces);
    }
    void add(NodeView chart, std::span<const U> grid, std::span<const PgTriple> metres) {
        test_.step();
        const auto n = grid.size();
        const auto points = array(chart, "vertices");
        check((n == 3 || n == 4) && points.size() == n && metres.size() == n);
        std::array<Size, 4> ids{};
        for (Size i = 0; i < n; ++i)
            ids[i] = vertex(at(points, i), grid[i], metres[i]);
        const bool reversed = tag(chart, "orientation") == "reversed";
        // The bilinear chart Jacobian is affine. Its sign at every corner
        // certifies regularity on the entire square, without triangulation.
        for (Size i = 0; i < n; ++i) {
            const auto& a = vertices_[ids[i]].chart;
            const auto& b = vertices_[ids[(i + 1) % n]].chart;
            const auto& c = vertices_[ids[(i + 2) % n]].chart;
            Rational det = (b.s - a.s) * (c.t - a.t) - (b.t - a.t) * (c.s - a.s);
            geometry(reversed ? det < 0 : det > 0);
            supported(!reversed);
            twice_area_ += a.s * b.t - a.t * b.s;
            if (twice_area_ != 0)
                admit(boost::multiprecision::msb(abs(numerator(twice_area_))) <
                      test_.limits.exact.bits);
            admit(boost::multiprecision::msb(denominator(twice_area_)) < test_.limits.exact.bits);
            edge(ids[i], ids[(i + 1) % n]);
        }
    }
    void finish() {
        // Each internal edge cancels with exactly one opposite edge on
        // the same source nodes. The remaining oriented boundary lies on
        // the square. Its winding is constant inside; total area fixes it
        // to one. Positive Jacobians then exclude holes and overlap.
        for (const auto& e : edges_) {
            test_.step();
            const auto& p = vertices_[e.a].chart;
            const auto& q = vertices_[e.b].chart;
            const bool boundary =
                (p.s == q.s && (p.s == 0 || p.s == 1)) || (p.t == q.t && (p.t == 0 || p.t == 1));
            geometry(boundary != e.paired);
        }
        geometry(twice_area_ == 2);
    }
};
NodeView face_chart(Check& test, NodeView doc, bool gmsh, U element, U shell) {
    for (auto row = array(doc, "shells").first(); row; row = row->next()) {
        test.step();
        check(identifier(*row, "shell") == shell);
        if (!gmsh) {
            if (identifier(*row, "element") == element)
                return field(*row, "chart");
        } else {
            for (auto face = array(*row, "faces").first(); face; face = face->next()) {
                test.step();
                if (identifier(*face, "element") == element)
                    return field(*face, "chart");
            }
        }
    }
    throw Code::InvalidInput;
}
} // namespace
numeric::Result<void> check_surface(const CheckedCase& source, const PlateFields& plate,
                                    ExternalLimits limits, DocumentBudget& budget,
                                    std::stop_token stop) noexcept try {
    if (stop.stop_requested())
        throw Code::Cancelled;
    const auto root = ExternalAccess::root(source.input().catalog());
    const auto count = source.meshes().size() + source.decks().size();
    supported(count <= 1 && array(field(root, "model"), "geometry").size() == count + 1);
    if (!count)
        return {};
    const bool gmsh = !source.meshes().empty();
    const auto id =
        gmsh ? source.meshes()[0].selection.sidecar() : source.decks()[0].origin().sidecar;
    ExternalIssue issue;
    Check test{root, id.source, limits, budget, stop, issue};
    const CheckedJson* side = nullptr;
    for (const auto& doc : source.documents()) {
        test.step();
        if (doc.document().identity()->source.value == id.source.value)
            side = &doc;
    }
    check(side);
    const auto table = *side->document().root();
    test.external = &side->document();
    supported(array(table, "supports").size() == 0 && array(table, "joints").size() == 0);
    if (gmsh) {
        const auto& entry = source.meshes()[0];
        auto maps = checked(gmsh_si(entry.mesh, entry.selection, *side, limits, budget, stop));
        Cover cover(plate, test, maps.faces().size());
        for (const auto& face : maps.faces()) {
            const auto& e = face.source.element;
            check(face.source.pg == plate.geometry && face.source.shell == plate.shell);
            auto chart = face_chart(test, table, true, e.tag, plate.shell);
            cover.add(chart, std::span(e.nodes).first(e.count),
                      std::span(face.metres).first(e.count));
        }
        cover.finish();
    } else {
        const auto& deck = source.decks()[0];
        auto maps = checked(nastran_coordinates(deck, *side, limits, budget, stop));
        Cover cover(plate, test, maps.faces().size());
        for (const auto& face : maps.faces()) {
            check(face.binding.target == plate.shell);
            auto chart = face_chart(test, table, false, face.element, plate.shell);
            std::array<U, 4> nodes{};
            std::array<PgTriple, 4> metres{};
            for (Size i = 0; i < face.count; ++i) {
                const auto& v = maps.grids()[face.indices[i]];
                nodes[i] = v.grid;
                metres[i] = v.metres;
            }
            cover.add(chart, std::span(nodes).first(face.count),
                      std::span(metres).first(face.count));
        }
        cover.finish();
        const IsotropicLayerSi layer{plate.shell,   plate.material, plate.young,
                                     plate.poisson, plate.density,  plate.mesh.thickness};
        auto materials = checked(nastran_material(deck, *side, layer, limits, budget, stop));
        check(materials.size() == maps.faces().size());
    }
    return {};
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "plate.surface"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "plate.surface"));
} catch (...) {
    return std::unexpected(numeric::Failure(numeric::Code::InvalidInput, "plate.surface"));
}
} // namespace uvlas::io::plate_detail
