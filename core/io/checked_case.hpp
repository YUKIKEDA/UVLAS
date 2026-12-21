#pragma once
#include "io/gmsh.hpp"
#include "io/nastran.hpp"

namespace uvlas::io {
struct CheckedLimits {
    ExternalLimits json;
    MeshLimits mesh;
    DeckLimit deck;
    std::uint64_t work;
};
struct MappedMesh {
    GmshMesh mesh;
    MeshSelection selection;
};
/// Format and ownership checks only. Physical conversion is a separate operation.
class CheckedCase {
public:
    CheckedCase(CheckedCase&&) noexcept = default;
    CheckedCase& operator=(CheckedCase&&) noexcept = default;
    [[nodiscard]] static numeric::Result<CheckedCase>
    check(LoadedCase&&, CheckedLimits, DocumentBudget&, const std::stop_token& = {}) noexcept;
    [[nodiscard]] const ReferenceInput& input() const& noexcept {
        return source_.input();
    }
    const ReferenceInput& input() const&& = delete;
    [[nodiscard]] std::span<const CheckedJson> documents() const& noexcept {
        return json_;
    }
    std::span<const CheckedJson> documents() const&& = delete;
    [[nodiscard]] std::span<const MappedMesh> meshes() const& noexcept {
        return meshes_;
    }
    std::span<const MappedMesh> meshes() const&& = delete;
    [[nodiscard]] std::span<const DeckSelection> decks() const& noexcept {
        return decks_;
    }
    std::span<const DeckSelection> decks() const&& = delete;

private:
    explicit CheckedCase(LoadedCase&& source) noexcept : source_(std::move(source)) {}
    LoadedCase source_;
    std::vector<CheckedJson> json_;
    std::vector<MappedMesh> meshes_;
    std::vector<DeckSelection> decks_;
};
} // namespace uvlas::io
