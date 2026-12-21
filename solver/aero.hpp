#pragma once

#include "types.hpp"

#include <array>
#include <span>
#include <vector>

namespace uvlas {

struct AirLoads {
    Points forces;               // N, in input grid order
    Eigen::VectorXd circulation; // m^2/s, panel i*ny+j
    double residual;             // largest normal velocity defect, m/s
};

struct AeroGrid {
    const Points& points;
    int nx, ny;
};

enum class EdgeVelocity { Prescribed, IncludeInduction };

// Finite straight filament, per unit circulation. Exclude self before evaluating.
Eigen::Vector3d segment_velocity(const Eigen::Vector3d& first, const Eigen::Vector3d& last,
                                 const Eigen::Vector3d& target);

// Velocity per unit circulation. Vertices run counterclockwise about the positive normal.
Eigen::Vector3d ring_velocity(const std::array<Eigen::Vector3d, 4>& ring,
                              const Eigen::Vector3d& target);

// Each surface has (2*nx+1)*(2*ny+1) samples. Even/even are corners,
// odd/odd are collocation points. Straight wakes extend in the positive x direction.
std::vector<AirLoads> aerodynamic(std::span<const AeroGrid> surfaces, const Eigen::Vector3d& wind,
                                  double density, double wake_length, EdgeVelocity mode);

AirLoads aerodynamic(const Points& grid, int nx, int ny, const Eigen::Vector3d& wind,
                     double density, double wake_length);
} // namespace uvlas
