#pragma once

#include "wake.hpp"

#include <limits>
#include <memory>
#include <optional>
#include <stdexcept>

namespace uvlas {

class IterationLimit : public std::runtime_error {
public:
    using std::runtime_error::runtime_error;
};
struct TransientLimits {
    int iterations;
    double force, flow, displacement; // N, m/s, m
    double acceleration, flow_rate;   // m/s^2, for the initial consistency solve
};

struct Drive {
    std::size_t id;
    Eigen::Vector3d position, velocity, acceleration; // prescribed clamp translation in world axes
    Eigen::Vector3d wind;
    Points gust, external; // m/s at grid points, N at structural coordinates
    double next_discontinuity = std::numeric_limits<double>::infinity(); // absolute s
};

struct InitialWing {
    Plate plate;
    int nx, ny; // aerodynamic panels
    Drive drive;
    Points displacement, velocity; // structural values relative to the translating support
    Points inflow_rate;            // time derivative of wind + gust along the grid, m/s^2
    std::vector<WakeStrip> strips{};
};

struct DynamicWing {
    Points displacement, velocity, acceleration; // relative to the translating support
    Eigen::VectorXd circulation_rate;
    Points aerodynamic; // grid forces before structural transfer
    double residual;    // N, free structural equations
    Eigen::Vector3d support_velocity = Eigen::Vector3d::Zero();
    bool operator==(const DynamicWing&) const = default;
};

// A nonzero initial bound circulation or a supplied wake requires the
// instantaneous prescribed convection for the one-sided derivative.
class Transient {
public:
    static Transient start(double time, double density, std::span<const InitialWing> wings,
                           const TransientLimits& limits,
                           std::optional<Eigen::Vector3d> convection = std::nullopt);
    // Right limit at the accepted event time. Preserve geometry and wake,
    // solve momentum balance across the jump, and restart with trapezoidal integration.
    [[nodiscard]] Transient restart(double time, std::span<const Drive> right,
                                    std::span<const Points> inflow_rates,
                                    const Eigen::Vector3d& convection,
                                    const TransientLimits& limits, double impulse_tolerance) const;
    [[nodiscard]] Transient trial(double time, std::span<const Drive> drives,
                                  const Eigen::Vector3d& convection, const TransientLimits& limits,
                                  std::optional<double> retention = std::nullopt) const;
    [[nodiscard]] Transient trial_free(double time, std::span<const Drive> drives,
                                       const FreeWake& model, const TransientLimits& limits) const;
    const PrescribedWake& wake() const {
        return wake_;
    }
    std::span<const DynamicWing> wings() const {
        return wings_;
    }
    int iterations() const {
        return iterations_;
    }

private:
    [[nodiscard]] Transient trial_impl(double time, std::span<const Drive> drives,
                                       const Eigen::Vector3d& convection,
                                       const TransientLimits& limits, const FreeWake* free_wake,
                                       std::optional<double> retention) const;
    struct Model;
    struct Previous {
        Points displacement, velocity;
        Eigen::VectorXd circulation;
    };
    Transient(std::shared_ptr<const Model> model, PrescribedWake wake,
              std::vector<DynamicWing> wings, int iterations);
    std::shared_ptr<const Model> model_;
    PrescribedWake wake_;
    std::vector<DynamicWing> wings_;
    int iterations_;
    double previous_step_{};
    double next_discontinuity_ = std::numeric_limits<double>::infinity();
    std::vector<Previous> previous_;
};
} // namespace uvlas
