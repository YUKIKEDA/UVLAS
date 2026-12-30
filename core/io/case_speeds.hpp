#pragma once
#include "io/case_history.hpp"

#include <optional>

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
// One initial direction and scaling policy across a fixed-layout grid.
// Operating point identities are taken from the prepared endpoint.
struct SpeedExtraction {
    const coupled::j1::HistoryScaling& scales;
    double projection_limit;
    std::uint64_t layout, scale_id, precision, transform, backend;
    std::size_t nev, ncv;
    std::uint64_t iterations;
    double tolerance;
    std::span<const double> initial;
    numeric::ArnoldiLimits limits;
};
class CandidateVisitor {
public:
    virtual ~CandidateVisitor() = default;
    // May consume the owned batch. The speed and operating point are borrowed.
    [[nodiscard]] virtual numeric::Result<void> accept(const Rational&, CaseHistory&,
                                                       numeric::ArnoldiCandidates&&,
                                                       const std::stop_token&) noexcept = 0;
};
class ExtractAtSpeed final : public HistoryVisitor {
    // Copy scalar limits. Scales and input spans must outlive the sweep.
    const SpeedExtraction policy_;
    numeric::ActionQuota& quota_;
    CandidateVisitor& sink_;
    std::optional<numeric::ArnoldiFailure> failure_;

public:
    ExtractAtSpeed(const SpeedExtraction& policy, numeric::ActionQuota& quota,
                   CandidateVisitor& sink) noexcept
        : policy_(policy), quota_(quota), sink_(sink) {}
    [[nodiscard]] const auto& failure() const noexcept {
        return failure_;
    }
    [[nodiscard]] numeric::Result<void> visit(const Rational&, const structure::PgTriple&,
                                              CaseHistory&,
                                              const std::stop_token&) noexcept override;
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
