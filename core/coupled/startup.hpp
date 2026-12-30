#pragma once

#include "numeric/failure.hpp"

#include <Eigen/Core>

#include <stop_token>
#include <variant>
#include <vector>

namespace uvlas::coupled {
// J1-D03 local block on an already evaluated physical snapshot. All arrays
// in SI. Initial compatibility residuals are not repaired by this solve.
using Matrix = Eigen::MatrixXd;
using Vector = Eigen::VectorXd;
struct StartupBlock {
    Matrix mass, noncirculatory, constraint, velocity_derivative, bound;
    Vector applied;        // Q_ext + Q_c - k_I - f_int - f_damp
    Vector direct;         // R_q v + R_t excluding independent wake coordinates
    Vector constraint_rhs; // -v^T c_qq v - 2 c_qt v - c_tt
    Vector circulation, nonpenetration, position_error, velocity_error;
};
struct Scales {
    Vector force, flow_rate, acceleration, flow, length, velocity;
};
struct Prescribed {
    Vector velocity;
};
struct Free {
    Vector known_and_induced;
};
using Transport = std::variant<Prescribed, Free>;
struct EmptyWake {};
struct TrailingTrace {
    Eigen::Index panel;
    int sign;
};
struct AgeWindow {
    // Row zero is attached; its Xdot is already in direct, its strength
    // derivative is captured by front * trace = W_front T.
    Vector ages;
    Matrix position, strength;                       // one column per age, including zero
    Matrix position_derivative, strength_derivative; // free rows, stacked by age
    Matrix front;
    std::vector<TrailingTrace> trace;
    double max_step_ratio;
};
struct BirthSample {
    Eigen::Vector3d separation, weighted_edge, structural_velocity, normal;
    TrailingTrace trace;
    double radius;
    Eigen::Index target;
};
struct GrowingWake {
    // All previous positions including the detaching line; frozen mu.
    Matrix position_derivative;
    std::vector<BirthSample> boundary;
};
using InitialWake = std::variant<EmptyWake, AgeWindow, GrowingWake>;
// Transport velocity packs free age rows, or every old material position
// followed by a fluid velocity triplet per boundary quadrature sample.
enum class Source { Empty, Age, Material };
enum class Policy { Prescribed, Free };
struct StartupSolution {
    Source source;
    Policy policy;
    Vector acceleration, circulation_rate, reaction;
    Matrix rate_operator;
    Vector known_rate;
    Vector scaled_force_error, scaled_flow_rate_error, scaled_acceleration_error;
};
struct StartupLimits {
    numeric::Index max_unknowns, max_transport_entries;
};
[[nodiscard]] numeric::Result<StartupSolution> solve_startup(const StartupBlock&, const Scales&,
                                                             const InitialWake&, const Transport&,
                                                             StartupLimits,
                                                             std::stop_token = {}) noexcept;
// The PG assembler forms A_eff (age) or A_bb (material) and the known rate by scattering W-P1
// columns directly. Do not apply the transport derivative a second time.
namespace j1::initial {
[[nodiscard]] numeric::Result<StartupSolution> solve_retained_block(Source, Policy,
                                                                    const StartupBlock&,
                                                                    const Scales&, StartupLimits,
                                                                    std::stop_token) noexcept;
}
} // namespace uvlas::coupled
