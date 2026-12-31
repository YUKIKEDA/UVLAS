#pragma once
#include "aero/scatter.hpp"

#include <memory>

namespace uvlas::aero::detail {
// Only fixed material vertices are eligible. The owner publishes the
// completed table with the primal state after the tangent succeeds.
class VertexTerms {
    struct Entry {
        P1Result result;
        std::array<bool, 3> mask;
        bool constant;
    };
    std::unique_ptr<Entry[]> rows_;
    std::size_t size_{}, used_{};

public:
    VertexTerms() = default;
    VertexTerms(const VertexTerms&) = delete;
    VertexTerms& operator=(const VertexTerms&) = delete;
    // Keep one complete transport pass or none. The optional storage
    // fits within the existing result allowance even with the current
    // local result live, and never grows beyond one kernel workspace.
    void prepare(P1Cost, std::size_t facets, std::size_t vertices) noexcept;
    class Cursor {
        const VertexTerms* read_{};
        VertexTerms* write_{};
        std::size_t index_{};
        const P1Result* find(const P1Query&, const P1Accuracy&, std::array<bool, 3>, bool);

    public:
        Cursor() = default;
        explicit Cursor(const VertexTerms& saved) : read_(&saved) {}
        explicit Cursor(VertexTerms& pending) : write_(&pending) {}
        [[nodiscard]] numeric::Result<ScatterResult> scatter(const ScatterInput&, ScatterAccuracy,
                                                             std::stop_token) noexcept;
    };
};
} // namespace uvlas::aero::detail
