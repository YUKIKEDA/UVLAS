#pragma once

#include "coupled/ritz_history.hpp"
#include "io/static_execution.hpp"

#include <memory>

namespace uvlas::io {
// Single operating point of the unperturbed free-transport Case.
// The PG trial and endpoint contain borrowed views. Keep both their
// owners and the reusable equilibrium at stable addresses.
class CaseHistory final {
    std::unique_ptr<const StaticInput> source_;
    coupled::j1::TransientModel model_;
    coupled::j1::TransientControls controls_;
    structure::PgValues velocity_, load_;
    std::vector<aero::detail::MaterialPosition> positions_;
    coupled::j1::TransientInput endpoint_;
    numeric::ExecutionBudget clock_;
    coupled::j1::FixedAgeWorkspace workspace_;
    std::size_t order_;
    CaseHistory(std::unique_ptr<const StaticInput>, coupled::j1::TransientModel,
                coupled::j1::TransientControls, coupled::j1::TransientParent::Owner,
                const coupled::j1::Conditions&, numeric::ExecutionBudget&&, std::size_t);

    static numeric::Result<std::unique_ptr<CaseHistory>>
    prepare_equilibrium(StaticInput&&, const Rational* transient_step, coupled::transfer::Key,
                        const StaticRunLimits&, const coupled::j1::TransientControls&,
                        const std::stop_token&) noexcept;

public:
    using Owner = std::unique_ptr<CaseHistory>;
    // Consumes the prepared Case. The supplied interval fixes h, while
    // wake_intervals sets the physical window length independently of
    // the row capacity. No Taylor start or trajectory is fabricated.
    [[nodiscard]] static numeric::Result<Owner> prepare(PrescribedInput&&, coupled::transfer::Key,
                                                        const StaticRunLimits&,
                                                        const coupled::j1::TransientControls&,
                                                        const std::stop_token& = {}) noexcept;
    // A native flutter Case fixes both h and the physical time window.
    // The requested strip count must agree with that window exactly.
    [[nodiscard]] static numeric::Result<Owner>
    prepare_flutter(StaticInput&&, coupled::transfer::Key, const StaticRunLimits&,
                    const coupled::j1::TransientControls&, const std::stop_token& = {}) noexcept;
    [[nodiscard]] const StaticInput& input() const& noexcept {
        return *source_;
    }
    const StaticInput& input() const&& = delete;
    [[nodiscard]] const coupled::j1::TransientModel& model() const& noexcept {
        return model_;
    }
    const coupled::j1::TransientModel& model() const&& = delete;
    [[nodiscard]] const coupled::j1::TransientInput& endpoint() const& noexcept {
        return endpoint_;
    }
    const coupled::j1::TransientInput& endpoint() const&& = delete;
    [[nodiscard]] const coupled::j1::TransientLimits& limits() const& noexcept {
        return controls_.endpoint;
    }
    const coupled::j1::TransientLimits& limits() const&& = delete;
    [[nodiscard]] std::size_t order() const noexcept {
        return order_;
    }
    [[nodiscard]] numeric::Result<numeric::ExecutionRecord>
    execution(const std::stop_token& stop = {}) const noexcept {
        return clock_.inspect(stop);
    }
    [[nodiscard]] coupled::transfer::Key endpoint_key() const noexcept {
        return endpoint_.key;
    }
    // The caller identifies layout, scaling and algorithm revisions. Use
    // endpoint_key() for the frozen operating point. Candidates only.
    [[nodiscard]] std::expected<numeric::ArnoldiCandidates, numeric::ArnoldiFailure>
    extract(const coupled::j1::HistoryScaling&, double projection_limit,
            const numeric::ArnoldiRequest&, numeric::ArnoldiLimits, numeric::ActionQuota&,
            const std::stop_token& = {}) noexcept;
    // D in D^-1 P D, in the same order as apply_history_vector.
    [[nodiscard]] numeric::Result<std::vector<double>>
    history_diagonal(ExactLimits each, std::uint64_t bytes,
                     const std::stop_token& = {}) const noexcept;
    // Same native SI ordering and two-word conversion bound as apply_history_vector.
    [[nodiscard]] numeric::Result<coupled::j1::HistoryProduct>
    apply(std::span<const numeric::WordPair>, const Rational&,
          const std::stop_token& = {}) noexcept;
};
} // namespace uvlas::io
