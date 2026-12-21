#pragma once

#include <Eigen/Geometry>

#include <cstddef>
#include <span>
#include <vector>

namespace uvlas::joints {
using Vec = Eigen::Vector3d;
using Mat = Eigen::Matrix3d;
// Spatial translation then spatial rotation, or force then moment. SI.
using Six = Eigen::Vector<double, 6>;
using Matrix = Eigen::Matrix<double, 6, 6>;
struct Frame {
    Vec position;
    Mat axes;
};
[[nodiscard]] Frame advance(const Frame&, const Six& increment);

// Pointwise geometrically exact beam strains, derivatives per reference metre.
// The last three entries use axial(R^T dR/ds), in material coordinates.
struct Gradient {
    Mat axes;
    Vec center_derivative;
    Mat axes_derivative;
};
[[nodiscard]] Six strain(const Gradient& reference, const Gradient& current);

enum class End { Start, Finish };
struct EndPoint {
    std::size_t member;
    End end;
};
struct Member {
    Frame start, finish;
};
struct Mount {
    EndPoint point;
    Vec offset; // in the local section frame
};
struct Weld {
    Mount left, right;
};

// Residual = point gap and half the sum of cross products of corresponding
// rotated reference axes. Local branch: relative rotation strictly below pi/2.
// Tangent is the Hessian of multiplier.dot(g) in a spatial exponential chart.
struct Constraint {
    Six gap;
    Eigen::Matrix<double, 6, 12> jacobian;
    Eigen::Matrix<double, 12, 12> tangent;
};
[[nodiscard]] Constraint weld(std::span<const Member> reference, std::span<const Member> current,
                              const Weld&, const Six& multiplier, double position_tolerance);

// At one station the shell rows are r, d, b (metres). The shared reference
// line is p(t)=origin+t*axis, t in [-length/2,length/2]. start and finish
// are signed through-thickness coordinates at its ends. Rows integrate the
// trace against 1, eta and (3*eta^2-1)/2, eta=2*t/length. Apply the same
// map to both shells, subtract and use its transpose to return multipliers.
struct Interval {
    double start, finish;
};
[[nodiscard]] Mat trace_map(Interval, double length);

// One shell material point tied to a beam section. Columns are r,d,b,
// beam translation and spatial rotation. Three non-collinear ties can
// transfer all moment components; one tie imposes no orientation by itself.
struct Tie {
    Vec gap;
    Eigen::Matrix<double, 3, 15> jacobian;
    Mat rotational_tangent; // only nonzero multiplier Hessian block
};
[[nodiscard]] Tie attach(const Mat& shell, double zeta, const Frame& beam, const Vec& offset,
                         const Vec& multiplier);
struct Body {
    double mass;
    Vec center;
    Mat inertia; // about center of mass, both in local coordinates
};
struct Inertia {
    Matrix mass;
    Six required; // M*a plus centripetal and gyroscopic terms
};
[[nodiscard]] Inertia inertia(const Frame&, const Body&, const Vec& angular_velocity,
                              const Six& acceleration);

// Applied wrench in spatial components about the attachment point.
// Subtract inertial wrenches before equilibrium recovery.
struct Load {
    Mount mount;
    Six wrench;
};
[[nodiscard]] Six pull_back(const Frame&, const Vec& offset, const Six& wrench);

// Statically determinate tree with one fully fixed support. Given equilibrated
// current geometry, recover root reaction and actions exerted by the right
// member on the left at each weld (all moments about the named mount).
struct Balance {
    Six support;
    std::vector<Six> welds;
};
[[nodiscard]] Balance recover(std::span<const Member>, std::span<const Weld>, Mount fixed,
                              std::span<const Load>, double position_tolerance);

// Wrench exerted by the negative side on the positive side about origin.
// Include all external, inertial and constraint loads on the body being cut.
// Loads lying on the plane within tolerance require an explicit side choice
// by the caller (move the cut to one side).
[[nodiscard]] Six section(std::span<const Member>, std::span<const Load>, const Vec& origin,
                          const Vec& normal, double position_tolerance);
} // namespace uvlas::joints
