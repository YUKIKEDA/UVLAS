#pragma once
#include "coupled/history_comparison.hpp"
#include "io/case_history.hpp"
#include "io/flutter_arnoldi.hpp"
#include "numeric/multiplier_rates.hpp"

namespace uvlas::io {
namespace flutter_detail {
// Per-table payload; two live arrays must fit after candidate and comparison storage.
[[nodiscard]] std::uint64_t replay_allowance(std::size_t history, std::size_t order,
                                             std::size_t panels, std::size_t material,
                                             std::size_t facets,
                                             const numeric::ArnoldiLimits&) noexcept;
} // namespace flutter_detail
// Fixed for the lifetime of one prepared equilibrium. The caller supplies
// revision IDs and arithmetic work limits, never replacement Case settings.
struct ExtractionWork {
    numeric::EigenStamp stamp;
    structure::PgTraceLimits workspace;
    Rational input_gap, physical_gap, output_gap;
    double projection_limit;
};
// Phase of the NEXT endpoint for the real and imaginary input directions.
// No division by the multiplier and no pairing with the parent displacement.
struct EndpointLoads {
    coupled::j1::EndpointLoad real, imag;
};
struct CheckedMode {
    numeric::PairCheck pair;
    numeric::MultiplierRates rates;
    EndpointLoads endpoint_loads;
};
class FlutterExtraction final {
    CaseHistory::Owner point_;
    FlutterArnoldi policy_;
    std::vector<double> diagonal_;
    ExtractionWork work_;
    numeric::ActionQuota quota_;
    std::optional<coupled::j1::HistoryComparison> comparison_;
    std::atomic_flag busy_{};
    std::uint64_t attempts_{};
    FlutterExtraction(CaseHistory::Owner, FlutterArnoldi&&, std::vector<double>&&,
                      const ExtractionWork&);

public:
    using Owner = std::unique_ptr<FlutterExtraction>;
    [[nodiscard]] static numeric::Result<Owner> prepare(CaseHistory::Owner, FlutterAdmission,
                                                        const ExtractionWork&,
                                                        const std::stop_token& = {}) noexcept;
    [[nodiscard]] const CaseHistory& history() const& noexcept {
        return *point_;
    }
    const CaseHistory& history() const&& = delete;
    [[nodiscard]] const FlutterArnoldi& policy() const& noexcept {
        return policy_;
    }
    [[nodiscard]] std::span<const double> diagonal() const& noexcept {
        return diagonal_;
    }
    [[nodiscard]] std::uint64_t attempts() const noexcept {
        return attempts_;
    }
    [[nodiscard]] numeric::ActionQuota forward() const noexcept {
        return quota_;
    }
    // The original physical operator shares the search's forward quota.
    [[nodiscard]] numeric::Result<CheckedMode>
    check_right(const numeric::ArnoldiCandidates&, std::size_t index, std::uint64_t scope,
                const std::stop_token& = {},
                std::optional<numeric::ResidualCheck>* = nullptr) noexcept;
    // Candidate generation alone never discharges the physical requirements.
    [[nodiscard]] std::expected<numeric::ArnoldiCandidates, numeric::ArnoldiFailure>
    extract(const std::stop_token& = {}) noexcept;
};
} // namespace uvlas::io
