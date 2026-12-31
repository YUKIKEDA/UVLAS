#pragma once
#include "aero/scatter.hpp"

#include <memory>

namespace uvlas::aero::detail {
// Use only fixed stations, material vertices and physical edge midpoints. The owner publishes the
// completed table with the primal state after the tangent succeeds.
class FixedScatterTerms {
    struct Entry {
        P1Result result;
        std::array<bool, 3> mask;
        bool constant;
        std::uint32_t ordinal;
    };
    std::unique_ptr<Entry[]> rows_;
    std::size_t size_{}, used_{}, tail_{};
    bool stations_{};
    void allocate(std::size_t count) noexcept;

public:
    FixedScatterTerms() = default;
    FixedScatterTerms(const FixedScatterTerms&) = delete;
    FixedScatterTerms& operator=(const FixedScatterTerms&) = delete;
    [[nodiscard]] static constexpr std::size_t entry_bytes() noexcept {
        return sizeof(Entry);
    }
    // Give the complete transport pass priority over edge loads and then stations. The optional
    // storage fits within the existing result allowance even with the current local result live,
    // bounded by its owner or by one kernel workspace. If even the vertices
    // do not fit, keep as many terms as possible, preferring Gauss pairs.
    void prepare(P1Cost, std::size_t facets, std::size_t vertices, std::size_t midpoints = 0,
                 std::size_t stations = 0, std::optional<std::uint64_t> owner_bytes = {}) noexcept;
    [[nodiscard]] std::size_t bytes() const noexcept {
        return size_ * sizeof(Entry);
    }
    // One stationary sheet, no simultaneous second table from this
    // result allowance. Leave one local evaluation live while filling it.
    void prepare_static(P1Cost, std::uint64_t owner_bytes) noexcept;
    class Cursor {
        const FixedScatterTerms* read_{};
        FixedScatterTerms* write_{};
        std::size_t index_{}, near_{};
        std::uint32_t ordinal_{};
        const P1Result* find(const P1Query&, const P1Accuracy&, std::array<bool, 3>, bool,
                             const QueryCounts*);

    public:
        Cursor() = default;
        // The implicit RHS may read retained station terms but never appends to it.
        [[nodiscard]] Cursor read_only() const {
            return read_ ? *this : Cursor{};
        }
        explicit Cursor(const FixedScatterTerms& saved) : read_(&saved) {}
        explicit Cursor(FixedScatterTerms& pending) : write_(&pending) {}
        [[nodiscard]] numeric::Result<ScatterResult> scatter(const ScatterInput&, ScatterAccuracy,
                                                             std::stop_token) noexcept;
    };
};
// Populate on the first static column. Later columns can only read.
struct StaticReplay {
    FixedScatterTerms& terms;
    std::optional<std::uint64_t> populate_bytes;
};
} // namespace uvlas::aero::detail
