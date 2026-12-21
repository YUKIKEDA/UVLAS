#pragma once

#include "wake.hpp"

#include <memory>
#include <optional>

namespace uvlas {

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
};

struct InitialWing {
    Plate plate;
    int nx, ny; // aerodynamic panels
    Drive drive;
    Points displacement, velocity; // structural values relative to the translating support
    Points inflow_rate;            // time derivative of wind + gust along the grid, m/s^2
};

struct DynamicWing {
    Points displacement, velocity, acceleration; // relative to the translating support
    Eigen::VectorXd circulation_rate;
    Points aerodynamic; // grid forces before structural transfer
    double residual;    // N, free structural equations
    bool operator==(const DynamicWing&) const = default;
};

// Zero initial circulation and no detached wake. A trial always starts from
// this accepted state, including its previous time level, and owns its result.
class Transient {
public:
    static Transient start(double time, double density, std::span<const InitialWing> wings,
                           const TransientLimits& limits);
    // Optional retention in seconds. A converged trial returns a new state
    // containing only the strips needed for the next step.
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
    std::vector<Previous> previous_;
};
} // namespace uvlas
