#pragma once

#include "joints.hpp"

namespace uvlas::joints {
// Straight chord between two sections, local x along the reference chord.
// Stiffness maps material strains (extension, shear y,z, twist, bends y,z)
// to the ordered resultants (N, N m). May include constitutive coupling.
struct Beam {
    Member reference;
    Matrix stiffness;
};
struct Response {
    Six strains, resultants;
    double energy;
    Eigen::Vector<double, 12> internal;
    Eigen::Matrix<double, 12, 12> tangent;
};
// Averaged section directors and logarithmic relative rotation. Relative rotations must
// stay below pi/2 per segment. Refine the mesh for large curvature.
[[nodiscard]] Response beam_response(const Beam&, const Member& current);

struct Prescribed {
    EndPoint point;
    Frame target;
};
struct Support {
    EndPoint point;
    Frame target;
    Matrix stiffness, damping;
    Six relative_velocity; // instantaneous spatial velocity wrt the base
};
struct Limits {
    double force, moment, length, angle;
    int iterations;
};
struct Equilibrium {
    std::vector<Member> current;
    std::vector<Six> prescribed, supports, welds;
    Six residual;
    int iterations;
};
// Instantaneous nonlinear force balance with supplied velocities. Reactions
// act on the structure. Weld actions act on the left at the common mount.
[[nodiscard]] Equilibrium equilibrate(std::span<const Beam>, std::span<const Weld>,
                                      std::span<const Prescribed>, std::span<const Support>,
                                      std::span<const Load>, Limits);
} // namespace uvlas::joints
