#include "io/checked_case.hpp"

#include "io/external_detail.hpp"
#include "io/input_quotas.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
namespace {
using namespace external_detail;
template <class T>
T take(numeric::Result<T> item) {
    if (!item)
        throw item.error();
    return std::move(*item);
}
template <class T>
void reserve(numeric::Array<T>& target, std::size_t n, DocumentBudget& budget) {
    admit(budget.charged <= budget.capacity && n <= target.max_size() &&
          n <= (budget.capacity - budget.charged) / sizeof(T));
    budget.charged += n * sizeof(T);
    target.reserve(n);
}
} // namespace
numeric::Result<CheckedCase> CheckedCase::check(LoadedCase&& source, CheckedLimits limits,
                                                DocumentBudget& budget,
                                                const std::stop_token& stop) noexcept try {
    const auto step = [&] {
        if (stop.stop_requested())
            throw Code::Cancelled;
        admit(limits.work > 0);
        --limits.work;
    };
    step();
    CheckedCase out(std::move(source));
    const auto* files = out.source_.references();
    if (!files) {
        out.acquisition_bytes_ = numeric::ArrayBudget::used();
        return out;
    }
    const auto& parent = out.input().catalog();
    const auto root = ExternalAccess::root(parent);
    limits.json.input = apply_quotas(ExternalAccess::document(parent), limits.json.input);
    std::size_t documents = 0, meshes = 0, decks = 0;
    for (const auto& src : files->sources()) {
        step();
        if (src.role == "gmsh-sidecar")
            ++meshes;
        else if (src.role == "nastran-sidecar")
            ++decks;
        else if (src.role == "gmsh-msh4.1-ascii" || src.role == "nastran-deck")
            continue;
        else
            supported(src.role == "observation-reference");
        ++documents;
    }
    reserve(out.json_, documents, budget);
    reserve(out.meshes_, meshes, budget);
    reserve(out.decks_, decks, budget);
    // Each sidecar must name exactly one Case geometry. Resolve the data source
    // from that geometry, never from the order of file declarations.
    for (const auto& src : files->sources()) {
        step();
        if (src.role == "gmsh-msh4.1-ascii" || src.role == "nastran-deck")
            continue;
        std::optional<ExternalIssue> error;
        auto& side = out.json_.emplace_back(
            take(check_external_json(parent, *files, src.id, limits.json, budget, stop, error)));
        if (src.role == "observation-reference")
            continue;
        const bool gmsh = src.role == "gmsh-sidecar";
        const auto owner = identifier(*side.document().root(), "geometry");
        auto geometries = array(field(root, "model"), "geometry");
        auto g = geometries.first();
        while (g) {
            step();
            if (identifier(*g, "id") == owner)
                break;
            g = g->next();
        }
        schema_detail::check(g.has_value() && tag(*g) == (gmsh ? "gmsh" : "nastran") &&
                             source_id(field(*g, "sidecar")) == src.id.value);
        const SourceId id{source_id(field(*g, gmsh ? "mesh" : "deck"))};
        if (gmsh) {
            std::optional<MeshIssue> issue;
            auto mesh = take(read_gmsh(parent, *files, id, limits.mesh, budget, stop, issue));
            auto selection =
                take(match_gmsh(parent, mesh, side, limits.mesh.work, budget, stop, issue));
            out.meshes_.push_back({std::move(mesh), std::move(selection)});
        } else {
            std::optional<DeckIssue> issue;
            out.decks_.push_back(
                take(read_nastran(parent, *files, id, side, limits.deck, budget, stop, issue)));
        }
    }
    step();
    out.acquisition_bytes_ = numeric::ArrayBudget::used();
    return out;
} catch (const numeric::Failure& f) {
    return std::unexpected(f);
} catch (Code code) {
    return std::unexpected(numeric::Failure{code, "case.references"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{Code::ResourceExceeded, "case.references"});
} catch (...) {
    return std::unexpected(numeric::Failure{Code::InvalidInput, "case.references"});
}
} // namespace uvlas::io
