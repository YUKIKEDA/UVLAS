#pragma once
#include "coupled/history_vector.hpp"
#include "io/case_history.hpp"
#include "io/flutter_search.hpp"
#include "numeric/subspace_angle.hpp"

#include <utility>

namespace uvlas::io {
// Owned current Cartesian PG displacement and its consistent mass action.
// The equilibrium and the checked pair can be released after preparation.
class FlutterMode final {
    SourceDigest source_, requirements_;
    structure::PgTraceId chart_;
    numeric::EigenStamp stamp_;
    Rational speed_, step_;
    std::uint64_t branch_;
    structure::PgValues real_, imag_, mass_real_, mass_imag_;
    FlutterMode(const PlateFields&, structure::PgTraceId, numeric::EigenStamp);

    friend class FlutterTrack;
    friend struct RefinementAccess;
    struct Frame {
        const StaticInput& input;
        const numeric::ExecutionBudget& budget;
        coupled::transfer::Key key;
        std::size_t order;
    };
    [[nodiscard]] static numeric::Result<FlutterMode>
    prepare(const Frame&, const numeric::PairCheck&, numeric::EigenStamp, structure::PgTraceLimits,
            const std::stop_token&) noexcept;

    using Fields = std::vector<numeric::MassField>;
    static std::pair<Fields, Fields> comparison(std::span<const FlutterMode>,
                                                std::span<const FlutterMode>, const FlutterSearch&,
                                                numeric::SearchLimits, const std::stop_token&,
                                                const numeric::RootGroup* = nullptr);
    static numeric::Result<numeric::AngleDecision>
    compare_subspace(std::span<const FlutterMode>, std::span<const FlutterMode>,
                     const numeric::RootGroup*, const FlutterSearch&, numeric::SubspaceLimits,
                     const std::stop_token&) noexcept;

public:
    // Limits apply separately to retained storage, each chart and mass call.
    [[nodiscard]] static numeric::Result<FlutterMode>
    prepare(const CaseHistory&, const numeric::PairCheck&, numeric::EigenStamp expected,
            structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
    // Local and PG mapping widths for the supplied physical candidate.
    // This does not classify a root or certify spectral coverage.
    [[nodiscard]] static numeric::Result<std::vector<coupled::j1::ModalNormal>>
    normal_rows(const CaseHistory&, const numeric::PairCheck&, numeric::EigenStamp expected,
                structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
    [[nodiscard]] numeric::MassField field() const& noexcept {
        return {real_, imag_, mass_real_, mass_imag_};
    }
    numeric::MassField field() const&& = delete;
    // Displacement MAC only, for different speeds of a single Case branch.
    [[nodiscard]] static numeric::Result<std::vector<numeric::RootGroup>>
    match(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
          const FlutterSearch&, numeric::SearchLimits, std::uint64_t bits,
          const std::stop_token& = {}) noexcept;
    // Independent test on two mode clusters; no unique pairing required.
    [[nodiscard]] static numeric::Result<numeric::AngleDecision>
    subspace(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
             const FlutterSearch&, numeric::SubspaceLimits, const std::stop_token& = {}) noexcept;
    [[nodiscard]] static numeric::Result<numeric::AngleDecision>
    subspace(std::span<const FlutterMode> previous, std::span<const FlutterMode> current,
             const numeric::RootGroup&, const FlutterSearch&, numeric::SubspaceLimits,
             const std::stop_token& = {}) noexcept;
    FlutterMode(FlutterMode&&) noexcept = default;
    FlutterMode& operator=(FlutterMode&&) noexcept = default;
};
} // namespace uvlas::io
