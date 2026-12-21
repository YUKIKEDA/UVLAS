#include "io/external_detail.hpp"
#include "io/gmsh_detail.hpp"

namespace uvlas::io::gmsh_detail {
namespace {
using external_detail::identifier;
using schema_detail::field;
using schema_detail::integer;
using schema_detail::tag;
using Use = GroupMember::Use;
EntityTag group(NodeView v) {
    return {static_cast<int>(integer(field(v, "dimension"))),
            static_cast<int>(integer(field(v, "tag")))};
}
bool same(const InputDocument::Identity& a, const InputDocument::Identity& b) {
    return a.source.value == b.source.value && a.digest == b.digest && a.bytes == b.bytes &&
           a.envelope == b.envelope;
}
} // namespace
class Bind : public Plan {
    MeshIssue& issue_;
    const GmshMesh& mesh_;
    NodeView root_, side_;
    MeshSelection result_;
    NodeView target(NodeView list, U key) {
        for (auto item = list.first(); item; item = item->next()) {
            step();
            if (identifier(*item, "id") == key)
                return *item;
        }
        throw Code::InvalidInput;
    }
    bool contains(EntityTag key, const MeshElement& element) {
        step();
        if (element.owner.dimension != key.dimension)
            return false;
        auto entity = find(mesh_.entities(), element.owner, [](auto& v) { return v.key; });
        for (int id : entity->physical) {
            step();
            if (id == key.tag)
                return true;
        }
        return false;
    }
    bool touches(const MeshElement& part) {
        for (auto& mapped : result_.faces_) {
            step();
            auto& face = mapped.element;
            if (part.count >= 3) {
                if (part.tag == face.tag)
                    return true;
                continue;
            }
            for (Size i = 0; i < face.count; ++i) {
                auto a = face.nodes[i], b = face.nodes[(i + 1) % face.count];
                if (part.count == 1 && part.nodes[0] == a)
                    return true;
                if (part.count == 2 && ((part.nodes[0] == a && part.nodes[1] == b) ||
                                        (part.nodes[0] == b && part.nodes[1] == a)))
                    return true;
            }
        }
        return false;
    }
    void faces(NodeView rows, NodeView shells) {
        auto& out = result_.faces_;
        Size count = 0;
        for (auto row = rows.first(); row; row = row->next()) {
            step();
            auto n = field(*row, "faces").size();
            valid(n <= mesh_.elements().size() - count);
            count += n;
        }
        valid(count > 0);
        reserve(out, count);
        out.reserve(count);
        for (auto row = rows.first(); row; row = row->next()) {
            issue_.node = row->ordinal();
            const auto physical = group(field(*row, "physical"));
            const auto id = identifier(*row, "shell");
            auto pg = identifier(target(shells, id), "geometry");
            for (auto face = field(*row, "faces").first(); face; face = face->next()) {
                issue_.node = face->ordinal();
                auto element = find(mesh_.elements(), identifier(*face, "element"),
                                    [](auto& v) { return v.tag; });
                valid(contains(physical, *element));
                auto chart = field(*face, "chart");
                valid(field(chart, "vertices").size() == element->count);
                out.push_back({*element, physical, id, pg, chart.ordinal(),
                               tag(chart, "orientation") == "reversed"});
            }
        }
        std::sort(out.begin(), out.end(), [&](const auto& a, const auto& b) {
            step();
            return a.element.tag < b.element.tag;
        });
        for (Size i = 1; i < out.size(); ++i) {
            step();
            valid(out[i - 1].element.tag != out[i].element.tag);
        }
        // More than one row can split the same group. Check the union, never
        // substitute PhysicalNames for the actual entity membership.
        for (auto row = rows.first(); row; row = row->next()) {
            issue_.node = row->ordinal();
            auto key = group(field(*row, "physical"));
            for (auto& element : mesh_.elements()) {
                if (contains(key, element)) {
                    auto covered = find(out, element.tag, [](auto& m) { return m.element.tag; });
                    valid(covered->group == key);
                }
            }
        }
    }
    Size groups(bool emit) {
        Size total = 0;
        auto expand = [&](NodeView node, Use use, U target_id) {
            issue_.node = node.ordinal();
            auto key = group(node);
            bool found = false;
            for (auto& element : mesh_.elements()) {
                if (!contains(key, element))
                    continue;
                found = true;
                if (!emit)
                    valid(touches(element));
                else
                    result_.members_.push_back({use, key, target_id, element.tag});
                admit(total < SIZE_MAX);
                ++total;
            }
            valid(found);
        };
        for (auto row = field(side_, "supports").first(); row; row = row->next()) {
            expand(field(*row, "physical"), Use::Support, identifier(*row, "support"));
        }
        for (auto row = field(side_, "joints").first(); row; row = row->next()) {
            auto id = identifier(*row, "joint");
            expand(field(*row, "first"), Use::FirstJoint, id);
            expand(field(*row, "second"), Use::SecondJoint, id);
        }
        return total;
    }

public:
    Bind(const FieldCatalog& parent, const GmshMesh& mesh, const CheckedJson& sidecar, U work,
         DocumentBudget& budget, std::stop_token stop, MeshIssue& issue)
        : Plan(budget, work, stop),
          issue_(issue),
          mesh_(mesh),
          root_(schema_detail::ExternalAccess::root(parent)),
          side_(*sidecar.document().root()),
          result_(mesh.origin(), *sidecar.document().identity()) {}
    MeshSelection run() {
        auto model = field(root_, "model");
        auto geometry = target(field(model, "geometry"), identifier(side_, "geometry"));
        valid(tag(geometry) == "gmsh" &&
              external_detail::source_id(field(geometry, "mesh")) == mesh_.origin().source.value &&
              external_detail::source_id(field(geometry, "sidecar")) ==
                  result_.sidecar_.source.value);
        faces(field(side_, "shells"), field(model, "shells"));
        auto n = groups(false);
        reserve(result_.members_, n);
        result_.members_.reserve(n);
        valid(groups(true) == n);
        step(0);
        return std::move(result_);
    }
};
} // namespace uvlas::io::gmsh_detail
namespace uvlas::io {
numeric::Result<MeshSelection> match_gmsh(const FieldCatalog& parent, const GmshMesh& mesh,
                                          const CheckedJson& sidecar, std::uint64_t work,
                                          DocumentBudget& budget, std::stop_token stop,
                                          std::optional<MeshIssue>& issue) noexcept {
    using namespace gmsh_detail;
    return guarded<MeshSelection>(mesh.origin().source, issue, [&](MeshIssue& error) {
        auto owner = parent.identity();
        if (!owner || !same(*owner, mesh.origin().parent) || !same(*owner, sidecar.parent()))
            throw Code::StaleGeneration;
        auto id = sidecar.document().identity();
        valid(id && id->envelope == Envelope::GmshSidecar && !mesh.bytes().empty());
        error.source = id->source;
        return Bind(parent, mesh, sidecar, work, budget, stop, error).run();
    });
}
} // namespace uvlas::io
