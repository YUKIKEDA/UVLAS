#pragma once

#include "coupled/ritz_history.hpp"
#include "io/branch_corrector.hpp"
#include "io/checkpoint_chunk.hpp"
#include "io/static_execution.hpp"
#include "numeric/branch_rank.hpp"

#include <memory>

namespace uvlas::io {
// Native rectangular fixed-age layout from a prepared flutter input.
// No equilibrium solve or saved diagonal is required.
[[nodiscard]] numeric::Result<std::vector<double>>
history_diagonal(const StaticInput&, const numeric::ExecutionBudget&, ExactLimits,
                 std::uint64_t bytes, const std::stop_token& = {}) noexcept;

// Single operating point of the unperturbed free-transport Case.
// The PG trial and endpoint contain borrowed views. Keep both their
// owners and the reusable equilibrium at stable addresses.
class CaseHistory final {
public:
    // Owned equilibrium survives transfer of the history to the eigensolver.
    // It is a continuation anchor, not proof of branch uniqueness.
    struct Tangent {
        numeric::KrylovVector high, low;
        Rational speed;
        std::optional<Rational> previous_product;
        // Interior Newton seed, never the requested speed or endpoint.
        std::optional<coupled::j1::ArcResult> arc;
    };
    struct Regularity {
        numeric::BranchRank rank;
        std::uint64_t comparison_bytes, comparison_actions;
    };
    class Anchor final {
        friend class CaseHistory;
        SourceDigest source_, requirements_;
        std::uint64_t branch_, remaining_;
        numeric::ExecutionBudget::Clock::time_point start_;
        Rational speed_;
        coupled::j1::FreeEquilibrium equilibrium_;
        std::optional<Tangent> tangent_;
        std::optional<Regularity> regularity_;
        Anchor(const StaticInput&, numeric::ExecutionRecord, coupled::j1::FreeEquilibrium&&,
               std::optional<Tangent>&&, std::optional<Regularity>&&);

    public:
        [[nodiscard]] bool matches(const SourceDigest& source, const SourceDigest& requirements,
                                   std::uint64_t branch,
                                   numeric::ExecutionBudget::Clock::time_point start,
                                   std::uint64_t remaining) const noexcept {
            return source_ == source && requirements_ == requirements && branch_ == branch &&
                   start_ == start && remaining <= remaining_;
        }
        const std::optional<Regularity>& regularity() const& noexcept {
            return regularity_;
        }
        const std::optional<Regularity>& regularity() const&& = delete;
        const std::optional<Tangent>& tangent() const& noexcept {
            return tangent_;
        }
        const std::optional<Tangent>& tangent() const&& = delete;
        const Rational& speed() const& noexcept {
            return speed_;
        }
        const Rational& speed() const&& = delete;
        const coupled::j1::FreeEquilibrium& equilibrium() const& noexcept {
            return equilibrium_;
        }
        const coupled::j1::FreeEquilibrium& equilibrium() const&& = delete;
    };
    using Parent = std::shared_ptr<const Anchor>;

private:
    static Regularity verify_point(const StaticInput&, const coupled::j1::FreeEquilibrium&,
                                   const coupled::j1::NewtonLimits&, numeric::ComparisonLimits,
                                   const std::stop_token&, const numeric::ExecutionBudget&);
    friend class FlutterExtraction;
    Parent anchor_;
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
                        const std::stop_token&, const Anchor* = nullptr,
                        const BranchCorrection* = nullptr, Parent restored = {}) noexcept;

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
    [[nodiscard]] const numeric::ExecutionBudget& execution_budget() const& noexcept {
        return clock_;
    }
    const numeric::ExecutionBudget& execution_budget() const&& = delete;
    [[nodiscard]] coupled::transfer::Key endpoint_key() const noexcept {
        return endpoint_.key;
    }
    [[nodiscard]] Parent anchor() const noexcept {
        return anchor_;
    }
    // Accepted requested-speed equilibrium only. The caller first validates
    // model fingerprints, the queue trial and the remaining execution budget.
    // Use the same revalidation start for restoration and subsequent points.
    // Prepare the input with the cumulative all-branch iteration count.
    // The caller owns elapsed time across processes and supplies the remaining
    // deadline from that start through StaticRunLimits::host_nanoseconds.
    // Interior arclength seeds are not needed to continue the branch.
    // Branch records keep the latest parent. A full search archive
    // retains distinct original residuals for every accepted trial.
    enum class AnchorSlot { Branch, Trial };
    [[nodiscard]] static numeric::Result<CheckpointChunk>
    save_anchor(const Anchor&, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                const std::stop_token& = {}, AnchorSlot = AnchorSlot::Branch) noexcept;
    [[nodiscard]] static numeric::Result<Parent>
    restore_anchor(const StaticInput&, coupled::transfer::Key, const StaticRunLimits&,
                   const CheckpointChunk&, structure::PgTraceLimits, std::uint64_t chunk_bytes,
                   const std::stop_token& = {}, AnchorSlot = AnchorSlot::Branch) noexcept;
    // Use a verified equilibrium from this trial without running the
    // corrector. The returned history permits read-only modal checks.
    [[nodiscard]] static numeric::Result<std::unique_ptr<const CaseHistory>>
    replay_flutter(StaticInput&&, coupled::transfer::Key, const StaticRunLimits&,
                   const coupled::j1::TransientControls&, Parent,
                   const std::stop_token& = {}) noexcept;
    // Deferred check at the same fixed requested speed after candidate
    // extraction. Supply the raw host solver limits; the Case policy is
    // applied here. Does not mutate the equilibrium or the anchor.
    [[nodiscard]] numeric::Result<Regularity>
    verify_regularity(const coupled::j1::NewtonLimits&, numeric::ComparisonLimits,
                      const std::stop_token& = {}) const noexcept;
    // An explicit arclength plane provides an optional intermediate seed.
    // The requested speed always receives its own fixed-speed correction.
    [[nodiscard]] static numeric::Result<Owner>
    continue_flutter(StaticInput&&, coupled::transfer::Key, const StaticRunLimits&,
                     const coupled::j1::TransientControls&, const Anchor&,
                     const std::stop_token& = {}, const BranchCorrection* = nullptr) noexcept;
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
    apply(std::span<const numeric::WordPair>, const Rational&, const std::stop_token& = {},
          const coupled::j1::HistoryVerification* = nullptr) noexcept;
};
} // namespace uvlas::io
