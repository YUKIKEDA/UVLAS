#pragma once

#include "wake.hpp"

namespace uvlas {
// Known part of the differentiated normal boundary condition, excluding
// inflow/surface acceleration and the unknown bound circulation rate.
std::vector<Points> initial_flow(std::span<const MovingWing> views, const PrescribedWake& wake,
                                 const Eigen::Vector3d& convection);
} // namespace uvlas
