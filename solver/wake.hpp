#pragma once

#include "aero.hpp"

#include <functional>

namespace uvlas {

struct WakeStrip;

struct MovingWing {
    std::size_t id;
    AeroGrid grid;
    Eigen::Vector3d wind;
    const Points& gust;                          // m/s, one row per grid point
    const Points& surface_velocity;              // same layout as gust
    std::span<const WakeStrip> initial_strips{}; // initialization only, newest first
};

struct WakeStrip {
    double release_time;         // s, end of the step that created the strip
    Points downstream;           // ny + 1 points, indexed in material span order
    Eigen::VectorXd circulation; // ny values from the last accepted bound solution
    bool operator==(const WakeStrip&) const = default;
};

struct WingHistory {
    std::size_t id;
    Points grid, relative_flow; // current positions and U + gust - surface velocity
    Points trailing;
    Eigen::VectorXd bound;
    std::vector<WakeStrip> strips; // newest first
    double residual;               // maximum absolute normal velocity, m/s
    std::array<Eigen::Vector3d, 4> ring(std::size_t strip, int j) const;
    bool operator==(const WingHistory&) const = default;
};

// Background velocity at world position and time, excluding bound and wake
// induction. The callback must be deterministic across rejected trials.
struct FreeWake {
    double core_radius; // m, Rosenhead-Moore kernel for wake transport only
    double retention;   // s, measured from release_time
    std::function<Eigen::Vector3d(double, const Eigen::Vector3d&)> background;
};

// A prescribed velocity is constant over one step.
// The caller commits the returned value only after accepting the entire coupled step.
class PrescribedWake {
public:
    PrescribedWake(double time, std::span<const MovingWing> wings);
    [[nodiscard]] PrescribedWake trial(double time, std::span<const MovingWing> wings,
                                       const Eigen::Vector3d& convection) const;
    // The predictor and corrector use all strips. Commit after evaluating
    // loads, once the coupled step succeeds. The parent is never mutated.
    [[nodiscard]] PrescribedWake trial_free(double time, std::span<const MovingWing> wings,
                                            const FreeWake& model) const;
    [[nodiscard]] PrescribedWake commit(double retention) &&;
    // Rates in m^2/s^2, one vector per wing in bound panel order.
    // Returns N at the current grid points. Transfer to the shell with H^T.
    [[nodiscard]] std::vector<Points>
    loads(double density, std::span<const Eigen::VectorXd> circulation_rates) const;
    double time() const {
        return time_;
    }
    std::span<const WingHistory> wings() const {
        return wings_;
    }
    bool operator==(const PrescribedWake&) const = default;

private:
    PrescribedWake(double time, std::span<const MovingWing> wings, const PrescribedWake* parent,
                   const Eigen::Vector3d& shift,
                   std::span<const std::vector<Points>> positions = {});
    double time_;
    std::vector<WingHistory> wings_;
};
} // namespace uvlas
