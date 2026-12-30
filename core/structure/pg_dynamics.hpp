#pragma once
#include "structure/pg_plate_action.hpp"

#include <memory>

namespace uvlas::structure::shell {
// Same full rectangle and homogeneous layer as PlateTrial. Fixed affine
// chart, no damping. Density and step stay fixed in the state tangent.
struct DynamicPlate {
    PlateTrial trial;
    Rational density, step;
};
struct PlateEndpoint {
    PgChartInput position, velocity; // free r, u
    PgChartInput load;               // assembled Cartesian force (including any H D_h Gamma)
};
enum class PlateOrigin { Physical, Taylor };
struct PlateHistory {
    PgTraceId id;
    Rational time;
    PgValues position, velocity; // free r, physical v
    PlateOrigin origin;
};
struct PlateStencil {
    const PlateHistory& parent;
    const PlateHistory& earlier;
};
struct DynamicBalance {
    PgValues acceleration, inertia, original; // M a + f_int - load, before reduction
    PgDual dual;
    PgValues support; // C^T dual.lambda; KKT multiplier is -dual.lambda
};
struct PlateStart {
    PlateHistory initial, auxiliary;
    PgValues position;
    DynamicBalance balance;
};
struct DynamicAction {
    PlateHistory endpoint;
    PgValues position, kinematic;
    DynamicBalance balance;
};
struct DynamicPair {
    DynamicAction value, derivative;
    Rational internal_width{},
        derivative_width{}; // per original Cartesian row, before chart transpose
};
// SH-D03. Consistent Cartesian action without projecting onto a support.
[[nodiscard]] numeric::Result<PgValues> plate_mass(const PlateTrial&, const Rational& density,
                                                   PgChartInput field, PgTraceLimits,
                                                   const std::stop_token& stop = {}) noexcept;
// J1-D03. Verify a candidate physical acceleration against the supplied
// initial total load exactly, before making the Taylor auxiliary values.
// The separate added-mass solve must supply the same load and acceleration.
[[nodiscard]] numeric::Result<PlateStart> plate_start(const DynamicPlate&, const Rational& time,
                                                      PlateEndpoint, PgChartInput acceleration,
                                                      PlateLimits,
                                                      const std::stop_token& stop = {}) noexcept;
// One projected linearization, filled only by a successful BDF2 call.
// Immutable after binding. A different base state must use a new owner.
class Bdf2Point final {
    struct Data;
    std::shared_ptr<const Data> state_;
    friend numeric::Result<DynamicPair>
    plate_bdf2(const DynamicPlate&, const Rational&, PlateEndpoint, PlateEndpoint, PlateStencil,
               std::optional<PlateStencil>, PlateLimits, const std::stop_token&,
               std::optional<PgTraceLimits>, Bdf2Point*) noexcept;

public:
    Bdf2Point() = default;
    Bdf2Point(Bdf2Point&&) noexcept = default;
    Bdf2Point& operator=(Bdf2Point&&) noexcept = default;
    bool bound() const noexcept {
        return static_cast<bool>(state_);
    }
};
// J1-D01/02. Trial residuals only. Optional history variations are taken at
// the same two instants. Absent variations mean an immutable Newton parent.
// The returned acceleration is D_h v, not a recovered output acceleration.
[[nodiscard]] numeric::Result<DynamicPair>
plate_bdf2(const DynamicPlate&, const Rational& time, PlateEndpoint, PlateEndpoint direction,
           PlateStencil, std::optional<PlateStencil> history_direction, PlateLimits,
           const std::stop_token& stop = {}, std::optional<PgTraceLimits> projection = {},
           Bdf2Point* point = nullptr) noexcept;
} // namespace uvlas::structure::shell
