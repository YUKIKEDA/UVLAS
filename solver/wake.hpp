#pragma once

#include "aero.hpp"

namespace uvlas {

struct MovingWing {
    std::size_t id;
    AeroGrid grid;
    const Points& relative_flow; // U + gust - surface velocity, m/s at each panel center
};

struct WakeStrip {
    double release_time;         // s, end of the step that created the strip
    Points downstream;           // ny + 1 points, indexed in material span order
    Eigen::VectorXd circulation; // ny values from the last accepted bound solution
    bool operator==(const WakeStrip&) const = default;
};

struct WingHistory {
    std::size_t id;
    Points trailing;
    Eigen::VectorXd bound;
    std::vector<WakeStrip> strips; // newest first
    double residual;               // maximum absolute normal velocity, m/s
    std::array<Eigen::Vector3d, 4> ring(std::size_t strip, int j) const;
    bool operator==(const WingHistory&) const = default;
};

// Initially no detached wake. A prescribed velocity is constant over one step.
// The caller commits the returned value only after accepting the entire coupled step.
class PrescribedWake {
public:
    PrescribedWake(double time, std::span<const MovingWing> wings);
    [[nodiscard]] PrescribedWake trial(double time, std::span<const MovingWing> wings,
                                       const Eigen::Vector3d& convection) const;
    double time() const {
        return time_;
    }
    std::span<const WingHistory> wings() const {
        return wings_;
    }
    bool operator==(const PrescribedWake&) const = default;

private:
    PrescribedWake(double time, std::span<const MovingWing> wings, const PrescribedWake* parent,
                   const Eigen::Vector3d& shift);
    double time_;
    std::vector<WingHistory> wings_;
};
} // namespace uvlas
