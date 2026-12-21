#include "aero/facet_intersection.hpp"

#include "aero/exact.hpp"

#include <algorithm>
#include <cstddef>
#include <utility>

namespace uvlas::aero::detail {
namespace {
// 3176 bits per coordinate difference. The largest predicate is a degree
// seven comparison of homogeneous cut coordinates (<22242 signed bits).
using Int = boost::multiprecision::number<boost::multiprecision::cpp_int_backend<
    32768, 32768, boost::multiprecision::signed_magnitude, boost::multiprecision::checked, void>>;
using Vec = std::array<Int, 3>;
using Tri = std::array<Vec, 3>;
using Axis = std::size_t;
constexpr Axis next(Axis i) {
    return (i + 1) % 3;
}

Tri coordinates(const Corners& points) {
    Tri result;
    for (Axis i = 0; i < 3; ++i)
        for (Axis j = 0; j < 3; ++j)
            result[i][j] = exact((*points[i])[j]);
    return result;
}
Vec operator-(const Vec& a, const Vec& b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
Vec operator*(const Int& k, const Vec& a) {
    return {k * a[0], k * a[1], k * a[2]};
}
Int determinant(const Vec& a, const Vec& b, Axis axis) {
    const auto i = next(axis), j = next(i);
    return a[i] * b[j] - a[j] * b[i];
}
Vec cross(const Vec& a, const Vec& b) {
    return {determinant(a, b, 0), determinant(a, b, 1), determinant(a, b, 2)};
}
Int dot(const Vec& a, const Vec& b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
Vec normal(const Tri& x) {
    return cross(x[1] - x[0], x[2] - x[0]);
}
Axis dominant(const Vec& v) {
    Axis best = 0;
    for (Axis i = 1; i < 3; ++i)
        if (abs(v[i]) > abs(v[best]))
            best = i;
    return best;
}

struct Homogeneous {
    Vec numerator;
    Int denominator;
};
bool less(const Homogeneous& a, const Homogeneous& b, Axis k) {
    return a.numerator[k] * b.denominator < b.numerator[k] * a.denominator;
}

// The intersection of two triangles is convex. If distinct common vertices
// have no common edge ID, even the segment between them is forbidden.
struct Permission {
    Shared kind = Shared::None;
    Axis index = 0;

    Permission(const Facet& a, const Facet& b) {
        for (Axis i = 0; i < 3; ++i)
            for (const auto& other : b.geometry)
                if (a.geometry[i].id == other.id) {
                    kind = kind == Shared::None ? Shared::Edge : Shared::MultipleEdges;
                    index = i;
                }
        if (kind != Shared::None)
            return;
        for (Axis i = 0; i < 3; ++i)
            for (auto id : b.vertices)
                if (a.vertices[i] == id) {
                    kind = kind == Shared::None ? Shared::Vertex : Shared::MultipleVertices;
                    index = i;
                }
    }
    bool contains(const Tri& a, const Homogeneous& point) const {
        if (kind != Shared::Vertex && kind != Shared::Edge)
            return false;
        const auto& start = a[index];
        const Vec offset = point.numerator - point.denominator * start;
        if (kind == Shared::Vertex)
            return offset == Vec{};
        const Vec edge = a[next(index)] - start;
        if (cross(offset, edge) != Vec{})
            return false;
        const auto k = dominant(edge);
        const Int end = point.denominator * edge[k];
        return end < 0 ? (end <= offset[k] && offset[k] <= 0)
                       : (0 <= offset[k] && offset[k] <= end);
    }
};

bool inside(const Tri& a, const Vec& p, Axis axis) {
    bool positive = false, negative = false;
    for (Axis i = 0; i < 3; ++i) {
        const Int d = determinant(a[next(i)] - a[i], p - a[i], axis);
        positive |= d > 0;
        negative |= d < 0;
    }
    return !(positive && negative);
}

// Test generators of the convex intersection directly. A repeated vertex
// satisfies the same containment predicate, so no candidate storage is needed.
bool coplanar(const Tri& a, const Tri& b, Axis axis, const Permission& allowed) {
    for (Axis i = 0; i < 3; ++i) {
        if (inside(a, b[i], axis) && !allowed.contains(a, {b[i], 1}))
            return false;
        if (inside(b, a[i], axis) && !allowed.contains(a, {a[i], 1}))
            return false;
    }
    for (Axis i = 0; i < 3; ++i) {
        const Vec u = a[next(i)] - a[i];
        for (Axis j = 0; j < 3; ++j) {
            const Vec v = b[next(j)] - b[j], gap = b[j] - a[i];
            Int d = determinant(u, v, axis);
            if (d == 0)
                continue; // collinear overlap endpoints were included above
            Int t = determinant(gap, v, axis), s = determinant(gap, u, axis);
            if (d < 0) {
                d = -d;
                t = -t;
                s = -s;
            }
            if (t < 0 || t > d || s < 0 || s > d)
                continue;
            if (!allowed.contains(a, {d * a[i] - (-t) * u, d}))
                return false;
        }
    }
    return true;
}

struct Interval {
    std::array<Homogeneous, 2> points;
    Axis count = 0;
    const Homogeneous& low() const {
        return points[0];
    }
    const Homogeneous& high() const {
        return points[count - 1];
    }
};

Interval cut(const Tri& a, const Vec& plane, const Vec& n, Axis axis) {
    const Vec h{dot(a[0] - plane, n), dot(a[1] - plane, n), dot(a[2] - plane, n)};
    Interval result;
    for (Axis i = 0; i < 3; ++i) {
        const auto j = next(i);
        if (h[i] == 0)
            result.points.at(result.count++) = {a[i], 1};
        else if ((h[i] > 0 && h[j] < 0) || (h[i] < 0 && h[j] > 0)) {
            const auto positive = h[i] > 0 ? i : j, negative = h[i] > 0 ? j : i;
            result.points.at(result.count++) = {
                h[positive] * a[negative] - h[negative] * a[positive], h[positive] - h[negative]};
        }
    }
    if (result.count == 2 && less(result.high(), result.low(), axis))
        std::swap(result.points[0], result.points[1]);
    return result;
}

bool acceptable(const Tri& a, const Tri& b, const Permission& allowed) {
    const Vec na = normal(a), nb = normal(b), line = cross(na, nb);
    if (line == Vec{})
        return dot(b[0] - a[0], na) != 0 || coplanar(a, b, dominant(na), allowed);
    const Axis axis = dominant(line);
    const auto x = cut(a, b[0], nb, axis);
    if (!x.count)
        return true;
    const auto y = cut(b, a[0], na, axis);
    if (!y.count)
        return true;
    const auto& lo = less(x.low(), y.low(), axis) ? y.low() : x.low();
    const auto& hi = less(x.high(), y.high(), axis) ? x.high() : y.high();
    return less(hi, lo, axis) || (allowed.contains(a, lo) && allowed.contains(a, hi));
}
} // namespace

Hit locate_average(const Corners& x, const Position& a, const Position& b) {
    const Tri t = coordinates(x);
    const auto n = normal(t);
    Vec p;
    for (Axis k = 0; k < 3; ++k)
        p[k] = (exact(a[k]) + exact(b[k])) / 2;
    if (dot(n, p - t[0]) != 0)
        return Hit::None;
    const auto k = dominant(n);
    Hit kind = Hit::Interior;
    constexpr std::array edges{Hit::Edge0, Hit::Edge1, Hit::Edge2};
    for (Axis i = 0; i < 3; ++i) {
        const auto side = determinant(t[next(i)] - t[i], p - t[i], k);
        if (side == 0)
            kind = kind == Hit::Interior ? edges[i] : Hit::Vertex;
        else if ((side < 0) != (n[k] < 0))
            return Hit::None;
    }
    return kind;
}
bool degenerate(const Corners& x) {
    return normal(coordinates(x)) == Vec{};
}
PairResult check_pair(const Facet& a, const Corners& x, const Facet& b, const Corners& y) {
    const Permission allowed(a, b);
    return {allowed.kind, acceptable(coordinates(x), coordinates(y), allowed)};
}
} // namespace uvlas::aero::detail
