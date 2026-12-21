#pragma once
#include "structure/pg_chart.hpp"
#include "structure/pg_material.hpp"

namespace uvlas::structure::shell {
// One flat axis-aligned patch, full rectangular domain, one homogeneous
// layer, zero initial strain. Traction at s=1 is constant + z*slope (SI).
struct EndTraction {
    PgTriple constant{}, slope{};
};
struct PlateLoad {
    EndTraction value, variation;
};
struct PlateResidual {
    PgValues internal, applied;
    PgDual dual;      // of internal - applied; KKT multiplier has the opposite sign
    PgValues support; // C^T lambda_dual in original coordinates
};
struct PlateAction {
    PgValues position, direction;
    Rational energy;
    PlateResidual residual, linearized;
};
struct PlateTrial {
    const PgSparseChart& chart;
    PgGlobalPatch patch;
    Isotropic material;
};
struct PlateLimits {
    PgTraceLimits chart;           // per chart/transpose call
    PgTraceLimits integration;     // polynomial actions, storage and coefficient widths
    unsigned determinant_splits{}; // total bisections per action or matrix assembly
};
// Continuous monomial moments for the original StVK equations, evaluated
// at the supplied free state. No Newton acceptance or finite-rule claim.
[[nodiscard]] numeric::Result<PlateAction> plate_action(const PlateTrial&, PgChartInput position,
                                                        PgChartInput direction, const PlateLoad&,
                                                        PlateLimits,
                                                        const std::stop_token& stop = {}) noexcept;
} // namespace uvlas::structure::shell
