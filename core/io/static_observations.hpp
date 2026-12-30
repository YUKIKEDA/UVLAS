#pragma once
#include "io/prepare_static_plate.hpp"

namespace uvlas::coupled::j1 {
struct MaterialStart;
struct AcceptedStep;
struct TransientAction;
struct RecoveredEndpoint;
} // namespace uvlas::coupled::j1
namespace uvlas::io {
class PrescribedInput;
// Borrowed fields of a single committed J1 state. The caller owns the
// convergence decision. Evaluation never advances or re-solves a trial.
struct StaticSolutionView {
    coupled::transfer::Key key;
    structure::PgChartInput free;
    std::span<const structure::PgTriple> position, residual, applied_width;
    const aero::detail::WingSolution& wing;
};
struct ObservationLimits {
    structure::PgTraceLimits chart;
    structure::PgReferenceLimits samples;
    ExactLimits exact;
    std::uint64_t rows, bytes, actions;
};
enum class StaticQuantity { Position, Displacement, Reaction, Force, Moment, ForceCoefficient };
enum class ObservationSide { Left, Right, Both };
enum class DepthSide { None, Interior, Lower, Upper };
enum class ValueStatus { Computed, ZeroDynamicPressure };
struct ObservedComponent {
    Rational center, radius;
};
struct StaticObservation {
    std::uint64_t id, owner;
    StaticQuantity quantity;
    ObservationSide side;
    DepthSide depth_side;
    Rational time;
    structure::PgTriple location; // material coordinates for point, world origin [m] otherwise
    ValueStatus status;
    // FD-09 world basis, SI. The radius propagates discrete algebraic
    // input widths only. No convergence or comparison error is included.
    std::vector<ObservedComponent> components;
};
struct StaticObservations {
    InputDocument::Identity source, requirements;
    coupled::transfer::Key key;
    std::vector<StaticObservation> rows;
};
[[nodiscard]] numeric::Result<StaticObservations>
observe_static_plate(const FieldCatalog&, const PreparedStaticPlate&,
                     const coupled::j1::Conditions& expected, StaticSolutionView,
                     const ObservationLimits&, const std::stop_token& stop = {}) noexcept;
// Return the requested instantaneous SI fields at the accepted physical
// time, including the right limit at t=0. An endpoint restored from a
// checkpoint carries the same action and recovered physical support.
[[nodiscard]] numeric::Result<StaticObservations>
observe_prescribed_plate(const PrescribedInput&, const coupled::j1::MaterialStart&,
                         const ObservationLimits&, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<StaticObservations>
observe_prescribed_plate(const PrescribedInput&, const coupled::j1::AcceptedStep&,
                         const ObservationLimits&, const std::stop_token& stop = {}) noexcept;
[[nodiscard]] numeric::Result<StaticObservations>
observe_prescribed_plate(const PrescribedInput&, const coupled::j1::TransientAction&,
                         const coupled::j1::RecoveredEndpoint&, const ObservationLimits&,
                         const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::io
