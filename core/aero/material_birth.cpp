#include "aero/material_birth.hpp"

#include "aero/p1_vector.hpp"

#include <cmath>
#include <new>

namespace uvlas::aero::detail {
namespace {
using namespace p1vector;
// Signed coordinate u along the TE, measured from the target's
// orthogonal projection. Primitives of u^j / (h^2+u^2)^(5/2), j=0..3.
using Moments = std::array<Interval, 4>;
Moments primitives(const Interval& u, const Interval& h2, std::stop_token stop) {
    const auto u2 = u * u, d = h2 + u2;
    const auto f = Interval(1) / (Interval(3) * d * p1::square_root(d, stop));
    const auto a = (Interval(3) * h2 + Interval(2) * u2) * f;
    return {u * a / (h2 * h2), -f, u * u2 * f / h2, -(Interval(2) * h2 + Interval(3) * u2) * f};
}
V relative(const FrontNode& node, const Motion& structure) {
    require(node.id.point == structure.point, Code::StaleGeneration);
    const auto& v = node.velocity;
    return V{recover(v[0]), recover(v[1]), recover(v[2])} - vector(structure.direction);
}
V edge_integral(const V& p, const V& a, const V& b, const V& va, const V& vb, const Interval& eps2,
                std::stop_token stop) {
    const auto dx = b - a;
    const auto length = p1::square_root(dot(dx, dx), stop);
    require(length.low.m > 0, Code::PrecisionUnresolved);
    const auto inv = Interval(1) / length;
    const auto tangent = dx * inv;
    const auto start = dot(a - p, tangent);
    // R = offset - u*tangent. The linear area rate q0+u*q1 is
    // perpendicular to the tangent, so R.q(u) = offset.q(u).
    const auto offset = (p - a) + tangent * start;
    const auto h2 = dot(offset, offset) + eps2;
    require(h2.low.m > 0, Code::PrecisionUnresolved);
    const auto q1 = cross(vb - va, tangent) * inv;
    const auto q0 = cross(va, tangent) - q1 * start;
    const auto low = primitives(start, h2, stop);
    auto j = primitives(start + length, h2, stop);
    for (std::size_t k = 0; k < j.size(); ++k)
        j[k] = j[k] - low[k];
    const auto value = q0 * j[0] + q1 * j[1];
    const auto first = q0 * j[1] + q1 * j[2];
    const auto second = q0 * j[2] + q1 * j[3];
    return second + value * (h2 - Interval(3) * eps2) -
           (offset * dot(offset, value) - tangent * dot(offset, first)) * Interval(3);
}
} // namespace
numeric::Result<TransportVector> material_birth_rate(const WakeGrowth& parent, Position target,
                                                     std::span<const Motion> motion,
                                                     BirthLimits limits,
                                                     std::stop_token stop) noexcept try {
    using namespace p1vector;
    p1::check(stop);
    require(parent.transport_converged(), Code::NonlinearUnconverged);
    const auto edges = parent.geometry()->topology().trailing();
    const auto front = parent.front();
    require(edges.size() <= limits.edges, Code::ResourceExceeded);
    require(front.size() == motion.size() && std::isfinite(limits.acceleration_width) &&
            limits.acceleration_width >= 0);
    require(parent.bands().size() >= edges.size(), Code::StaleGeneration);
    const auto trace = parent.bands().last(edges.size());
    const auto p = vector(target);
    const auto radius = scalar(parent.model().radius);
    V sum{};
    for (std::size_t i = 0; i < edges.size(); ++i) {
        p1::check(stop);
        const auto& te = edges[i];
        require(te.wake_source.id == trace[i].trailing && parent.material_epoch() == trace[i].epoch,
                Code::StaleGeneration);
        const auto a = static_cast<std::size_t>(te.owners[0]);
        const auto b = static_cast<std::size_t>(te.owners[1]);
        require(a < front.size() && b < front.size(), Code::StaleGeneration);
        const auto flux = edge_integral(p, vector(front[a].position), vector(front[b].position),
                                        relative(front[a], motion[a]),
                                        relative(front[b], motion[b]), radius * radius, stop);
        sum = sum + flux * scalar(trace[i].mu);
    }
    const auto factor = Interval(1) / (Interval(4) * p1::pi(stop));
    TransportVector out{};
    for (std::size_t i = 0; i < 3; ++i)
        out[i] = p1::enclose(sum[i] * factor, Interval(1), P1Precision::TwoWord,
                             limits.acceleration_width);
    return out;
} catch (numeric::Code code) {
    return std::unexpected(numeric::Failure(code, "wake.material_birth"));
} catch (const std::bad_alloc&) {
    return std::unexpected(
        numeric::Failure(numeric::Code::ResourceExceeded, "wake.material_birth"));
} catch (...) {
    return std::unexpected(
        numeric::Failure(numeric::Code::PrecisionUnresolved, "wake.material_birth"));
}
} // namespace uvlas::aero::detail
