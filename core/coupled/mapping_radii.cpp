#include "coupled/mapping_radii.hpp"

#include <algorithm>
#include <limits>
#include <stdexcept>

namespace uvlas::coupled::j1::mapping {
namespace {
using namespace numeric;
using Q = Scalar;
using Z = boost::multiprecision::cpp_int;
struct Work {
    Limits cap;
    const std::stop_token& stop;
    const ExecutionBudget* clock;
    std::uint64_t used{};
    void charge(std::uint64_t amount = 1) {
        if (stop.stop_requested())
            throw Code::Cancelled;
        if (clock) {
            auto result = clock->inspect(stop);
            if (!result)
                throw result.error();
        }
        if (amount > cap.actions - used)
            throw Code::ResourceExceeded;
        used += amount;
    }
    void scalar(const Q& x) const {
        if (boost::multiprecision::msb(denominator(x)) >= cap.input_bits ||
            (x != 0 && boost::multiprecision::msb(abs(numerator(x))) >= cap.input_bits))
            throw Code::ResourceExceeded;
    }
    void norm(const Q& x) const {
        scalar(x);
        if (x < 0)
            throw Code::InvalidInput;
    }
    void check(const Field& f) const {
        for (const auto& x : f.value)
            scalar(x);
        norm(f.direction);
        norm(f.gap);
        norm(f.direction_gap);
    }
};
Q up(const Q& x) {
    const Z scale = Z(1) << 192;
    const Z den = denominator(x);
    return Q((numerator(x) * scale + den - 1) / den, scale);
}
Q magnitude(const Vector& x) {
    return up(abs(x[0]) + abs(x[1]) + abs(x[2]));
}
Vector minus(const Vector& x, const Vector& y) {
    return {x[0] - y[0], x[1] - y[1], x[2] - y[2]};
}
Q peak(const Vector& x) {
    return std::max({Q(abs(x[0])), Q(abs(x[1])), Q(abs(x[2]))});
}
Q cross(const Vector& a, const Vector& b) {
    return peak({a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]});
}
// Norms of the value, physical derivative, packing derivative and
// mixed derivative along the whole segment between both maps.
struct Envelope {
    Q value{}, h{}, d{}, mixed{};
    Envelope operator+(const Envelope& y) const {
        return {value + y.value, h + y.h, d + y.d, mixed + y.mixed};
    }
    Envelope operator*(const Envelope& y) const {
        return {value * y.value, h * y.value + value * y.h, d * y.value + value * y.d,
                mixed * y.value + h * y.d + d * y.h + value * y.mixed};
    }
    Envelope compose(const Q& v, const Q& first, const Q& second) const {
        return {v, first * h, first * d, first * mixed + second * h * d};
    }
};
Envelope mapped(const Field& f) {
    Q d = up(f.gap), m = up(f.direction_gap);
    return {magnitude(f.value) + d, up(f.direction) + m, d, m};
}
Q dot(const Vector& x, const Vector& y) {
    return x[0] * y[0] + x[1] * y[1] + x[2] * y[2];
}
// Closest point on a nondegenerate closed triangle. An interior plane
// projection minimizes distance; otherwise the minimum lies on its edges.
Q distance_squared(const Vector& target, const Vector& a, const Vector& b, const Vector& c,
                   Work& work) {
    work.charge();
    const auto u = minus(b, a), v = minus(c, a), r = minus(target, a);
    const Q aa = dot(u, u), bb = dot(v, v), ab = dot(u, v), s = dot(u, r), t = dot(v, r);
    const Q den = aa * bb - ab * ab, h = s * bb - t * ab, k = t * aa - s * ab;
    if (h >= 0 && k >= 0 && h + k <= den)
        return dot(r, r) - (h * s + k * t) / den;
    auto edge = [&](const Vector& start, const Vector& end) -> Q {
        work.charge();
        const auto d = minus(target, start), z = minus(end, start);
        const Q projection = dot(d, z), length = dot(z, z);
        // The next directed edge includes this edge's end vertex.
        if (projection <= 0 || projection >= length)
            return dot(d, d);
        return dot(d, d) - projection * projection / length;
    };
    return std::min({edge(a, b), edge(b, c), edge(c, a)});
}
void geometry(const Input& in, Work& work) {
    const auto p = in.stations.size(), n = in.surface_velocity.size(), count = in.points.size();
    constexpr auto max = std::numeric_limits<std::size_t>::max();
    if (p > work.cap.panels || p > (max - 2) / 2 || count > max - p)
        throw Code::ResourceExceeded;
    if (!p || n != 2 * (p + 1) || count <= n || (count - n) % (p + 1) ||
        in.edges.size() != 2 * p + 1)
        throw Code::InvalidInput;
    const auto rows = (count - n) / (p + 1);
    if (rows + 1 > max / (2 * p))
        throw Code::ResourceExceeded;
    if (in.facets.size() != (rows + 1) * 2 * p)
        throw Code::InvalidInput;
    work.norm(in.radius);
    work.norm(in.density);
    if (!in.radius || !in.density)
        throw Code::InvalidInput;
    work.norm(in.strength);
    work.norm(in.direction_strength);
    work.norm(in.direction_rate);
    work.norm(in.wind_gap);
    work.norm(in.wind_direction);
    work.norm(in.wind_direction_gap);
    if (in.stationary && in.trailing_only)
        throw Code::InvalidInput;
    for (const auto& x : in.wind)
        work.scalar(x);
    Q gap{}, diameter{};
    for (const auto& x : in.points) {
        work.charge();
        work.check(x);
        gap = std::max(gap, up(x.gap));
    }
    for (const auto& x : in.surface_velocity) {
        work.charge();
        work.check(x);
    }
    for (const auto& s : in.stations) {
        work.charge();
        work.check(s.position);
        work.check(s.velocity);
        work.check(s.chord);
        work.check(s.span);
        gap = std::max(gap, up(s.position.gap));
    }
    auto location = [&](std::size_t i) -> const Vector& {
        return i < count ? in.points[i].value : in.stations[i - count].position.value;
    };
    for (std::size_t i = 0; i < count + p; ++i)
        for (std::size_t j = 0; j < i; ++j) {
            work.charge();
            diameter = std::max(diameter, magnitude(minus(location(i), location(j))));
        }
    diameter += 2 * gap;
    for (std::size_t j = 0; j < in.edges.size(); ++j) {
        const auto [a, b] = in.edges[j];
        for (const auto& [c, d] : in.edges.first(j)) {
            work.charge();
            if ((a == c && b == d) || (a == d && b == c))
                throw Code::InvalidInput;
        }
        work.charge();
        if (a >= n || b >= n || a == b)
            throw Code::InvalidInput;
    }
    std::size_t bound{};
    for (std::size_t j = 0; j < in.facets.size(); ++j) {
        const auto& face = in.facets[j];
        work.charge();
        const auto [a, b, c] = face.ids;
        if (std::max({a, b, c}) >= (face.bound ? n : count))
            throw Code::InvalidInput;
        if (!face.bound && std::max({a, b, c}) < n)
            throw Code::InvalidInput;
        for (const auto& other : in.facets.first(j)) {
            work.charge();
            if (std::is_permutation(face.ids.begin(), face.ids.end(), other.ids.begin()))
                throw Code::InvalidInput;
        }
        bound += face.bound ? 1U : 0U;
        const auto u = minus(location(b), location(a)), v = minus(location(c), location(a));
        const Q length = std::max({peak(u), peak(v), peak(minus(u, v))}) - 2 * gap;
        if (cross(u, v) <= 2 * gap * (magnitude(u) + magnitude(v) + 2 * gap))
            throw Code::GeometryInvalid;
        // The P1 area bound cannot cover a change of the far rule.
        // Static equilibrium and its derivative use ConstantWakeColumn:
        // only the contour kernel is evaluated, at every distance.
        if (!in.stationary && !face.bound && diameter >= 4 * length) {
            const auto w = minus(u, v);
            const Q limit = 16 * std::max({dot(u, u), dot(v, v), dot(w, w)});
            const Q margin2 = 100 * gap * gap;
            auto certify = [&](const Vector& target) {
                for (auto id : face.ids) {
                    work.charge();
                    const auto d = minus(target, location(id));
                    if (dot(d, d) + 20 * gap * magnitude(d) + margin2 < limit)
                        return;
                }
                // Distance can change by 2g, four times the longest edge
                // by 8g. Compare |sqrt(q) - sqrt(limit)| > 10g exactly.
                const Q q = distance_squared(target, location(a), location(b), location(c), work);
                const Q delta = abs(q - limit) - margin2;
                if (delta <= 0 || delta * delta <= 4 * margin2 * std::min(q, limit))
                    throw Failure(Code::PrecisionUnresolved, "mapping.far");
            };
            for (std::size_t i = p + 1; i < (in.trailing_only ? n : count + p); ++i)
                certify(location(i));
            // Far endpoints do not certify a far midpoint.
            if (!in.trailing_only)
                for (const auto& [left, right] : in.edges) {
                    Vector midpoint{};
                    for (std::size_t k = 0; k < 3; ++k)
                        midpoint[k] = (location(left)[k] + location(right)[k]) / 2;
                    certify(midpoint);
                }
        }
    }
    if (bound != 2 * p)
        throw Code::InvalidInput;
}
Radii evaluate(const Input& in, Work& work) {
    work.charge();
    geometry(in, work);
    const auto p = in.stations.size(), n = in.surface_velocity.size();
    const Envelope strength{in.strength, in.direction_strength},
        wind{magnitude(in.wind) + in.wind_gap, in.wind_direction + in.wind_direction_gap,
             in.wind_gap, in.wind_direction_gap},
        rho{in.density}, half{Q(1, 2)};
    const Q inv = 1 / in.radius, cube = inv * inv * inv;
    std::vector<Envelope> points, areas;
    points.reserve(in.points.size());
    areas.reserve(in.facets.size());
    for (const auto& x : in.points) {
        work.charge();
        points.push_back(mapped(x));
    }
    for (const auto& f : in.facets) {
        work.charge();
        const auto [i, j, k] = f.ids;
        areas.push_back((points[i] + points[j]) * (points[i] + points[k]));
    }
    auto field = [&](const Envelope& target) {
        Envelope result;
        for (std::size_t j = 0; j < in.facets.size(); ++j) {
            work.charge();
            // Convex interpolation on a triangle and integral weight
            // 1/(8*pi) < 1/24. Derivative norms of the area kernel.
            Envelope source;
            for (auto id : in.facets[j].ids) {
                const auto& x = points[id];
                source.h = std::max(source.h, x.h);
                source.d = std::max(source.d, x.d);
                source.mixed = std::max(source.mixed, x.mixed);
            }
            const auto kernel =
                (target + source).compose(5 * cube, 33 * cube * inv, 288 * cube * inv * inv);
            result = result + strength * areas[j] * kernel * Envelope{Q(1, 24)};
        }
        return result;
    };
    Radii out;
    if (in.trailing_only || in.stationary) {
        out.trailing_speed.reserve(p + 1);
        for (std::size_t i = p + 1; i < n; ++i)
            out.trailing_speed.push_back(field(points[i]).mixed);
    }
    if (in.trailing_only) {
        work.charge(0);
        out.actions = work.used;
        return out;
    }
    out.vertex_force.resize(n);
    out.normal_speed.reserve(p);
    out.material_speed.reserve(in.points.size() - n);
    for (const auto& s : in.stations) {
        const auto area = mapped(s.chord) * mapped(s.span);
        if (cross(s.chord.value, s.span.value) - area.d < Q(1, 2))
            throw Failure(Code::PrecisionUnresolved, "mapping.normal");
        const auto normal = area.compose(1, 2, 24);
        out.normal_speed.push_back(
            (normal * (wind + field(mapped(s.position)) + mapped(s.velocity))).mixed);
    }
    for (const auto& [i, j] : in.edges) {
        const auto edge = points[i] + points[j];
        const auto relative =
            wind + field(edge * half) +
            (mapped(in.surface_velocity[i]) + mapped(in.surface_velocity[j])) * half;
        // Up to two traces per edge, half the load per endpoint.
        const auto share = rho * strength * relative * edge * (p == 1 ? half : Envelope{1});
        out.vertex_force[i] += share.mixed;
        out.vertex_force[j] += share.mixed;
        // The edge midpoint is the mean of its endpoints. Differentiate
        // the moment arm as well as the load along the packing segment.
        out.moment += (edge * share).mixed;
    }
    for (std::size_t j = 0; j < in.facets.size(); ++j) {
        work.charge();
        if (in.facets[j].bound) {
            const auto share = rho * areas[j] * Envelope{0, in.direction_rate} * Envelope{Q(1, 6)};
            for (auto id : in.facets[j].ids) {
                out.vertex_force[id] += share.mixed;
                out.moment += (points[id] * share).mixed;
            }
        }
    }
    for (std::size_t i = n; i < points.size(); ++i)
        out.material_speed.push_back(field(points[i]).mixed);
    work.charge(0);
    out.actions = work.used;
    return out;
}
} // namespace
numeric::Result<Radii> propagate(const Input& in, Limits limits, const std::stop_token& stop,
                                 const numeric::ExecutionBudget* clock) noexcept {
    try {
        Work work{limits, stop, clock};
        return evaluate(in, work);
    } catch (const numeric::Failure& f) {
        return std::unexpected(f);
    } catch (numeric::Code code) {
        return std::unexpected(numeric::Failure(code, "mapping.radii"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(
            numeric::Failure(numeric::Code::ResourceExceeded, "mapping.storage"));
    } catch (const std::length_error&) {
        return std::unexpected(numeric::Failure(numeric::Code::ResourceExceeded, "mapping.size"));
    } catch (...) {
        return std::unexpected(
            numeric::Failure(numeric::Code::PrecisionUnresolved, "mapping.arithmetic"));
    }
}
} // namespace uvlas::coupled::j1::mapping
