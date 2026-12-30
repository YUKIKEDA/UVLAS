#pragma once
#include "io/case_history.hpp"

namespace uvlas::io {
// A callback borrows one independent fixed-reference equilibrium at a time.
// The exact SI key is not the coefficient normalization in FlowReference.
// A visited point is not a certificate of branch or mode continuity.
class HistoryVisitor {
public:
    virtual ~HistoryVisitor() = default;
    [[nodiscard]] virtual numeric::Result<void> visit(const Rational& speed,
                                                      const structure::PgTriple&, CaseHistory&,
                                                      const std::stop_token&) noexcept = 0;
};
struct SpeedGrid {
    std::span<const Rational> metres_per_second;
    std::uint64_t maximum_points;
};
// All input spans and policies must stay alive and unchanged across calls
// to visit. No callback may retain a reference to a point past its visit.
// Supply strictly increasing positive SI keys. Reserve consecutive transfer
// generations from first.generation. Stop on the first failed point or visitor.
[[nodiscard]] numeric::Result<numeric::ExecutionRecord>
run_case_speeds(std::span<const std::byte> source, std::span<const std::byte> si,
                const StaticInputLimits&, SpeedGrid, coupled::transfer::Key first,
                const StaticRunLimits&, const coupled::j1::TransientControls&, HistoryVisitor&,
                const std::stop_token& = {}) noexcept;
} // namespace uvlas::io
