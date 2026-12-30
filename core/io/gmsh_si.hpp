#pragma once
#include "io/gmsh.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
struct GmshSiFace {
    MappedFace source;
    // Original element order, including when the PG chart is reversed.
    // Only the first source.element.count entries are vertices.
    std::array<std::array<Rational, 3>, 4> metres;
};

/// Exact discrete positions. This does not certify the continuous reference surface.
class GmshSi {
public:
    GmshSi(GmshSi&&) noexcept = default;
    GmshSi& operator=(GmshSi&&) noexcept = default;
    [[nodiscard]] MeshOrigin mesh() const noexcept {
        return mesh_;
    }
    [[nodiscard]] InputDocument::Identity sidecar() const noexcept {
        return sidecar_;
    }
    [[nodiscard]] std::span<const GmshSiFace> faces() const& noexcept {
        return faces_;
    }
    [[nodiscard]] std::span<const GmshSiFace> faces() const&& = delete;

private:
    friend numeric::Result<GmshSi> gmsh_si(const GmshMesh&, const MeshSelection&,
                                           const CheckedJson&, ExternalLimits, DocumentBudget&,
                                           std::stop_token) noexcept;
    GmshSi(MeshOrigin mesh, InputDocument::Identity sidecar) : mesh_(mesh), sidecar_(sidecar) {}
    MeshOrigin mesh_;
    InputDocument::Identity sidecar_;
    numeric::Array<GmshSiFace> faces_;
};
[[nodiscard]] numeric::Result<GmshSi> gmsh_si(const GmshMesh&, const MeshSelection&,
                                              const CheckedJson&, ExternalLimits, DocumentBudget&,
                                              std::stop_token) noexcept;
} // namespace uvlas::io
