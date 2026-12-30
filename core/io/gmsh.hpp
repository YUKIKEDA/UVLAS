#pragma once
#include "io/external_json.hpp"
#include "numeric/owned_array.hpp"

#include <compare>

namespace uvlas::io {
struct EntityTag {
    int dimension, tag;
    auto operator<=>(const EntityTag&) const = default;
};
struct PhysicalName {
    EntityTag key;
    std::string_view name;
};
struct MeshEntity {
    EntityTag key;
    std::array<std::string_view, 6> bounds{};
    std::span<const int> physical{}, boundary{};
};
struct MeshNode {
    std::uint64_t tag;
    EntityTag owner;
    std::array<std::string_view, 3> position{}, parameters{};
};
struct MeshElement {
    std::uint64_t tag;
    EntityTag owner;
    int type;
    std::size_t count;
    std::array<std::uint64_t, 4> nodes{};
};
struct MeshLimits {
    std::uint64_t bytes, names, entities, memberships, nodes, elements, work;
};
struct MeshIssue {
    SourceId source{};
    std::optional<std::size_t> byte;
    std::optional<std::int64_t> node;
};
struct MeshOrigin {
    InputDocument::Identity parent;
    SourceId source;
    SourceDigest digest;
    std::int64_t declaration;
};
namespace gmsh_detail {
class Parser;
class Bind;
} // namespace gmsh_detail
/// A mesh retains the exact tokens, never a conversion of the coordinates.
class GmshMesh {
public:
    GmshMesh(GmshMesh&&) noexcept = default;
    GmshMesh& operator=(GmshMesh&&) noexcept = default;
    [[nodiscard]] MeshOrigin origin() const noexcept {
        return origin_;
    }
    [[nodiscard]] int producer_size() const noexcept {
        return width_;
    }
    [[nodiscard]] bool has_entities() const noexcept {
        return defined_;
    }
    [[nodiscard]] std::span<const std::byte> bytes() const& noexcept {
        return raw_;
    }
    std::span<const std::byte> bytes() const&& = delete;
    [[nodiscard]] std::span<const PhysicalName> names() const& noexcept {
        return names_;
    }
    std::span<const PhysicalName> names() const&& = delete;
    [[nodiscard]] std::span<const MeshEntity> entities() const& noexcept {
        return entities_;
    }
    std::span<const MeshEntity> entities() const&& = delete;
    [[nodiscard]] std::span<const MeshNode> nodes() const& noexcept {
        return nodes_;
    }
    std::span<const MeshNode> nodes() const&& = delete;
    [[nodiscard]] std::span<const MeshElement> elements() const& noexcept {
        return elements_;
    }
    std::span<const MeshElement> elements() const&& = delete;

private:
    friend class gmsh_detail::Parser;
    explicit GmshMesh(MeshOrigin origin) : origin_(origin) {}
    MeshOrigin origin_;
    int width_{};
    bool defined_{};
    numeric::Array<std::byte> raw_;
    numeric::Array<PhysicalName> names_;
    numeric::Array<MeshEntity> entities_;
    numeric::Array<int> memberships_;
    numeric::Array<MeshNode> nodes_;
    numeric::Array<MeshElement> elements_;
};
[[nodiscard]] numeric::Result<GmshMesh> read_gmsh(const FieldCatalog&, const RootSnapshots&,
                                                  SourceId, MeshLimits, DocumentBudget&,
                                                  std::stop_token,
                                                  std::optional<MeshIssue>&) noexcept;

struct MappedFace {
    MeshElement element;
    EntityTag group;
    std::uint64_t shell, pg;
    std::int64_t chart_node;
    bool reversed;
};
struct GroupMember {
    enum class Use { Support, FirstJoint, SecondJoint };
    Use use;
    EntityTag group;
    std::uint64_t target, element;
};
// Source topology and selections only. No PG geometry or FE equivalence claim.
class MeshSelection {
public:
    MeshSelection(MeshSelection&&) noexcept = default;
    MeshSelection& operator=(MeshSelection&&) noexcept = default;
    [[nodiscard]] std::span<const MappedFace> faces() const& noexcept {
        return faces_;
    }
    std::span<const MappedFace> faces() const&& = delete;
    [[nodiscard]] std::span<const GroupMember> members() const& noexcept {
        return members_;
    }
    std::span<const GroupMember> members() const&& = delete;
    [[nodiscard]] MeshOrigin mesh() const noexcept {
        return mesh_;
    }
    [[nodiscard]] InputDocument::Identity sidecar() const noexcept {
        return sidecar_;
    }

private:
    friend class gmsh_detail::Bind;
    MeshSelection(MeshOrigin mesh, InputDocument::Identity sidecar)
        : mesh_(mesh), sidecar_(sidecar) {}
    MeshOrigin mesh_;
    InputDocument::Identity sidecar_;
    numeric::Array<MappedFace> faces_;
    numeric::Array<GroupMember> members_;
};
[[nodiscard]] numeric::Result<MeshSelection> match_gmsh(const FieldCatalog&, const GmshMesh&,
                                                        const CheckedJson&, std::uint64_t work,
                                                        DocumentBudget&, std::stop_token,
                                                        std::optional<MeshIssue>&) noexcept;
} // namespace uvlas::io
