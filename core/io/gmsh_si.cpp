#include "io/gmsh_si.hpp"

#include "io/mesh_detail.hpp"
#include "io/schema_detail.hpp"

namespace uvlas::io {
namespace {
using namespace mesh_detail;
bool same(const InputDocument::Identity& a, const InputDocument::Identity& b) {
    return a.source.value == b.source.value && a.digest == b.digest && a.bytes == b.bytes &&
           a.envelope == b.envelope;
}
Units side_units(NodeView root) {
    constexpr Text names[] = {"m", "mm", "cm", "km", "in", "ft"};
    auto it = std::find(std::begin(names), std::end(names), schema_detail::tag(root, "length"));
    valid(it != std::end(names));
    Units units{};
    units.length = static_cast<Length>(it - std::begin(names));
    return units;
}

// MSH also permits an initial '+', leading zeros and a missing integer or
// fractional part. Canonicalize syntax only, never the value via a double.
std::string decimal(Text token) {
    std::string result;
    if (token.starts_with('-'))
        result.push_back('-');
    if (token.starts_with('-') || token.starts_with('+'))
        token.remove_prefix(1);
    const auto e = token.find_first_of("Ee");
    auto mantissa = token.substr(0, e);
    while (mantissa.starts_with('0'))
        mantissa.remove_prefix(1);
    if (mantissa.empty() || mantissa.starts_with('.'))
        result.push_back('0');
    if (mantissa.ends_with('.'))
        mantissa.remove_suffix(1);
    result.append(mantissa);
    if (e != Text::npos)
        result.append(token.substr(e));
    return result;
}
Rational coordinate(Text token, Units units, const ExternalLimits& limits, Plan& plan,
                    DocumentBudget& budget) {
    plan.step(token.size());
    admit(token.size() <= limits.token.bytes);
    // Removing leading zeros must not bypass the input digit limit.
    auto mantissa = token.substr(0, token.find_first_of("eE"));
    const auto digits = std::count_if(mantissa.begin(), mantissa.end(),
                                      [](char ch) { return ch >= '0' && ch <= '9'; });
    admit(static_cast<U>(digits) <= limits.token.digits);
    // Two spellings, one optional leading zero and the exact SI fraction.
    auto charge = [&](U count) {
        admit(budget.charged <= budget.capacity && count <= (budget.capacity - budget.charged) / 2);
        budget.charged += count * 2;
    };
    admit(token.size() <= UINT64_MAX - 2);
    charge(token.size() + 2);
    charge(limits.exact.bits / 8 + 1);
    auto spelling = decimal(token);
    auto recipe = SiRecipe::make(DecimalLiteral{spelling}, units, {1, 0, 0, 0}, limits.token);
    if (!recipe)
        throw recipe.error().code;
    auto value = recipe->materialize(limits.exact);
    if (!value)
        throw value.error().code;
    return std::move(*value);
}
} // namespace
numeric::Result<GmshSi> gmsh_si(const GmshMesh& mesh, const MeshSelection& selection,
                                const CheckedJson& sidecar, ExternalLimits limits,
                                DocumentBudget& budget, std::stop_token stop) noexcept try {
    using namespace mesh_detail;
    Plan plan(budget, limits.work, std::move(stop));
    auto owner = mesh.origin();
    auto selected = selection.mesh();
    auto id = sidecar.document().identity();
    auto root = sidecar.document().root();
    if (!id || !root || mesh.bytes().empty() || selection.faces().empty() ||
        !same(owner.parent, selected.parent) || !same(owner.parent, sidecar.parent()) ||
        owner.source.value != selected.source.value || owner.digest != selected.digest ||
        owner.declaration != selected.declaration || !same(*id, selection.sidecar()))
        throw Code::StaleGeneration;
    auto units = side_units(*root);
    GmshSi result(owner, *id);
    plan.reserve(result.faces_, selection.faces().size());
    result.faces_.reserve(selection.faces().size());
    for (const auto& face : selection.faces()) {
        plan.step();
        auto& out = result.faces_.emplace_back();
        out.source = face;
        valid(face.element.count == 3 || face.element.count == 4);
        for (Size i = 0; i < face.element.count; ++i) {
            auto node = plan.find(mesh.nodes(), face.element.nodes[i],
                                  [](const MeshNode& n) { return n.tag; });
            for (Size k = 0; k < 3; ++k)
                out.metres[i][k] = coordinate(node->position[k], units, limits, plan, budget);
        }
    }
    plan.step(0);
    return result;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure{code, "PrepareModel"});
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure{numeric::Code::ResourceExceeded, "PrepareModel"});
} catch (...) {
    return std::unexpected(numeric::Failure{numeric::Code::InvalidInput, "PrepareModel"});
}
} // namespace uvlas::io
