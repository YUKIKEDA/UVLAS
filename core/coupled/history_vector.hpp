#pragma once
#include "coupled/transient_newton.hpp"
#include "numeric/verified_comparison.hpp"

#include <optional>

namespace uvlas::coupled::j1 {
// Native SI coordinates, without modal normalization. Current then earlier
// (free position, free velocity), current then prior bound circulation,
// (position, previous position) per material ID, then released strengths.
// The attached trace and constrained columns are dependent coordinates.
// Endpoint derivative in world coordinates, not the phase of the
// input state. Each packed local radius has its own power-of-two scale;
// mapping and solve additions below are already in SI (N, then N m).
struct EndpointLoad {
    transfer::Key key;
    aero::Position origin;
    std::array<aero::detail::P1Enclosure, 6> local;
    std::array<double, 6> mapping, solve;
};
struct HistoryProduct {
    std::vector<numeric::WordPair> values;
    structure::Rational conversion;
    StepLinearization step;
    // Absolute row errors in the physical units of values, relative to
    // the supplied physical two-word input. Missing means unresolved,
    // even when the computed component happens to be zero.
    std::vector<std::optional<double>> component_error;
    std::optional<EndpointLoad> endpoint_load{};
    [[nodiscard]] numeric::Result<void> require_complete() const noexcept;
};
// Physical equations at the final combined tangent, before the returned
// step is packed. The transport residual is a distance for a birth and
// a speed for a surviving BDF2 point.
enum class HistoryEquation { BalanceN, KinematicSpeed, NormalSpeed, BirthDistance, Bdf2Speed };
struct HistoryResidual {
    std::size_t output; // zero-based slot of the corresponding physical unknown
    HistoryEquation equation;
    structure::Rational center, radius;
};
// Local evaluation widths at the packed aerodynamic inputs. These do
// not include the effect of changing the map or solving the coupled system.
[[nodiscard]] numeric::Result<std::vector<HistoryResidual>>
history_residuals(const TransientModel&, const StepLinearization&, structure::PgTraceLimits,
                  const std::stop_token& = {}) noexcept;
[[nodiscard]] numeric::Result<std::size_t>
history_dimension(const TransientModel&, const TransientParent::Owner&) noexcept;
// For a nonzero fixed-age mode, the preceding normal residual times
// the multiplier is z * surviving + retired. The latter is the oldest
// age slot, not the preceding position of the youngest material point.
// The local widths exclude the effects of PG input mapping errors.
struct NormalContribution {
    aero::detail::NormalTangent tangent;
    std::vector<structure::Rational> mapping;
};
struct HistoryNormals {
    NormalContribution current, surviving, retired;
};
[[nodiscard]] numeric::Result<HistoryNormals> history_normals(const TransientModel&,
                                                              const TransientParent::Owner&,
                                                              std::span<const numeric::WordPair>,
                                                              const TransientLimits&,
                                                              const std::stop_token& = {}) noexcept;
struct NormalInterval {
    structure::Rational center, local, mapping;
};
struct ModalNormal {
    aero::FaceId face;
    // Real then imaginary part. Keep the previous row multiplied by z
    // to avoid division by a potentially small multiplier.
    std::array<NormalInterval, 2> current, scaled_previous;
};
[[nodiscard]] numeric::Result<std::vector<ModalNormal>>
combine_normals(const HistoryNormals&, const HistoryNormals&, numeric::Multiplier,
                structure::PgTraceLimits, const std::stop_token& = {}) noexcept;
class HistoryComparison;
struct HistoryVerification {
    HistoryComparison& comparison;
    numeric::EigenStamp live;
    numeric::ComparisonLimits limits;
};
[[nodiscard]] numeric::Result<HistoryProduct>
apply_history_vector(const TransientModel&, const TransientInput&, aero::detail::FixedAge,
                     std::span<const numeric::WordPair>,
                     const structure::Rational& conversion_limit, const TransientControls&,
                     const std::stop_token& = {}, numeric::ExecutionBudget* = nullptr,
                     FixedAgeWorkspace* = nullptr, const HistoryVerification* = nullptr) noexcept;
} // namespace uvlas::coupled::j1
