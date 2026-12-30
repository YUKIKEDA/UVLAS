#pragma once
#include "io/nastran.hpp"
#include "numeric/owned_array.hpp"

namespace uvlas::io {
using DeckPoint = std::array<Rational, 3>;
struct DeckFrame {
    DeckPoint origin;
    std::array<DeckPoint, 3> axes; // unit x, y, z as basic Cartesian vectors
};
struct GridSi {
    std::uint64_t grid;
    DeckPoint metres;
    std::uint64_t component_frame; // CD, never used as CP
};
struct FrameSi {
    std::uint64_t id;
    DeckFrame frame;
};
struct DeckFaceSi {
    DeckBinding binding;
    std::uint64_t element;
    std::size_t count;
    std::array<std::size_t, 4> indices; // original connectivity into grids()
};
class DeckCoordinates {
public:
    [[nodiscard]] std::span<const GridSi> grids() const& noexcept {
        return grids_;
    }
    std::span<const GridSi> grids() const&& = delete;
    [[nodiscard]] std::span<const FrameSi> frames() const& noexcept {
        return frames_;
    }
    std::span<const FrameSi> frames() const&& = delete;
    [[nodiscard]] std::span<const DeckFaceSi> faces() const& noexcept {
        return faces_;
    }
    std::span<const DeckFaceSi> faces() const&& = delete;
    [[nodiscard]] DeckOrigin origin() const noexcept {
        return origin_;
    }
    DeckCoordinates(DeckCoordinates&&) noexcept = default;
    DeckCoordinates& operator=(DeckCoordinates&&) noexcept = default;

private:
    explicit DeckCoordinates(DeckOrigin id) : origin_(id) {}
    DeckOrigin origin_;
    numeric::Array<GridSi> grids_;
    numeric::Array<FrameSi> frames_;
    numeric::Array<DeckFaceSi> faces_;
    friend numeric::Result<DeckCoordinates> nastran_coordinates(const DeckSelection&,
                                                                const CheckedJson&, ExternalLimits,
                                                                DocumentBudget&,
                                                                std::stop_token) noexcept;
};
// Exact Cartesian path. No rounded normalization, no inference from the Case's
// length unit. Other coordinate systems require separate position/vector maps.
[[nodiscard]] numeric::Result<DeckCoordinates> nastran_coordinates(const DeckSelection&,
                                                                   const CheckedJson&,
                                                                   ExternalLimits, DocumentBudget&,
                                                                   std::stop_token = {}) noexcept;
} // namespace uvlas::io
