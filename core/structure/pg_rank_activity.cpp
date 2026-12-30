#include "numeric/owned_array.hpp"
#include "structure/pg_rank_detail.hpp"

#include <algorithm>
#include <set>
#include <utility>

namespace uvlas::structure::rank_detail {
namespace {
using Q = Rational;
using Z = numeric::ExactInteger;
using Point = PgPoint;
using Polygon = numeric::Array<Point>;
using Line = std::array<Z, 3>;

Line line(const Point& p, const Point& q) {
    const std::array<Q, 3> coefficients{p.t - q.t, q.s - p.s, p.s * q.t - q.s * p.t};
    Z common = 1;
    for (const auto& x : coefficients)
        common = lcm(common, denominator(x));
    Line out;
    Z divisor = 0;
    for (unsigned i = 0; i < 3; ++i) {
        out[i] = numerator(coefficients[i]) * (common / denominator(coefficients[i]));
        divisor = gcd(divisor, out[i]);
    }
    if (divisor == 0)
        throw Code::GeometryInvalid;
    if (out[0] < 0 || (out[0] == 0 && out[1] < 0))
        divisor = -divisor;
    for (auto& x : out)
        x /= divisor;
    return out;
}
Q cross(const Point& a, const Point& b, const Point& p) {
    return (b.s - a.s) * (p.t - a.t) - (b.t - a.t) * (p.s - a.s);
}
bool between(const Point& a, const Point& b, const Point& p) {
    return (p.s - a.s) * (p.s - b.s) <= 0 && (p.t - a.t) * (p.t - b.t) <= 0;
}
bool touches(const Point& a, const Point& b, const Point& c, const Point& d) {
    const auto u = cross(a, b, c), v = cross(a, b, d), w = cross(c, d, a), x = cross(c, d, b);
    return (u * v < 0 && w * x < 0) || (u == 0 && between(a, b, c)) ||
           (v == 0 && between(a, b, d)) || (w == 0 && between(c, d, a)) ||
           (x == 0 && between(c, d, b));
}
std::set<Line> validate(const Polygon& d, Work& work) {
    std::set<Line> lines;
    for (const auto& p : d) {
        if (p.s < 0 || p.s > 1 || p.t < 0 || p.t > 1)
            throw Code::InvalidInput;
    }
    const auto n = d.size();
    for (std::size_t i = 0; i < n; ++i) {
        work.charge(n);
        const auto& a = d[i];
        const auto& b = d[(i + 1) % n];
        const auto& c = d[(i + 2) % n];
        if (a == b || (cross(a, b, c) == 0 && !between(a, c, b)))
            throw Code::GeometryInvalid;
        for (auto j = i + 2; j < n; ++j) {
            if (i == 0 && j + 1 == n)
                continue;
            if (touches(a, b, d[j], d[(j + 1) % n]))
                throw Code::GeometryInvalid;
        }
        lines.insert(line(a, b));
        lines.insert(line({a.s, 0}, {a.s, 1}));
        lines.insert(line({0, a.t}, {1, a.t}));
    }
    return lines;
}
Q area(const Polygon& d) {
    Q sum = 0;
    for (std::size_t i = 2; i < d.size(); ++i)
        sum += cross(d[0], d[i - 1], d[i]);
    return sum / 2;
}
bool inside(const Polygon& d, const Polygon& piece) {
    for (std::size_t i = 2; i < piece.size(); ++i) {
        const auto& a = piece[i - 2];
        const auto& b = piece[i - 1];
        const auto& c = piece[i];
        if (cross(a, b, c) == 0)
            continue;
        const Point p{(a.s + b.s + c.s) / 3, (a.t + b.t + c.t) / 3};
        std::int64_t winding = 0;
        for (std::size_t j = 0; j < d.size(); ++j) {
            const auto& v = d[j];
            const auto& w = d[(j + 1) % d.size()];
            const Q side = cross(v, w, p);
            if (side == 0 && between(v, w, p))
                throw Code::GeometryInvalid;
            if (v.t <= p.t && p.t < w.t && side > 0)
                ++winding;
            if (w.t <= p.t && p.t < v.t && side < 0)
                --winding;
        }
        return winding != 0;
    }
    throw Code::GeometryInvalid;
}
void cut(numeric::Array<Polygon>& pieces, const Line& l, Work& work, std::uint64_t& count) {
    const auto n = pieces.size();
    for (std::size_t k = 0; k < n; ++k) {
        auto& src = pieces[k];
        work.charge(src.size());
        numeric::Array<Q> sign;
        sign.reserve(src.size());
        bool positive = false, negative = false;
        for (const auto& p : src) {
            sign.push_back(l[0] * p.s + l[1] * p.t + l[2]);
            positive = positive || sign.back() > 0;
            negative = negative || sign.back() < 0;
        }
        if (!positive || !negative)
            continue;
        if (count >= work.limits.pieces)
            throw Code::ResourceExceeded;
        ++count;
        Polygon left, right;
        for (std::size_t i = 0; i < src.size(); ++i) {
            const auto j = (i + 1) % src.size();
            const auto& p = src[i];
            const auto& q = src[j];
            if (sign[i] >= 0)
                left.push_back(p);
            if (sign[i] <= 0)
                right.push_back(p);
            if (sign[i] * sign[j] < 0) {
                const Q t = sign[i] / (sign[i] - sign[j]);
                Point at{p.s + t * (q.s - p.s), p.t + t * (q.t - p.t)};
                left.push_back(at);
                right.push_back(std::move(at));
            }
        }
        src = std::move(left);
        pieces.push_back(std::move(right));
    }
}
} // namespace
void partition(PgRankData& data, std::span<const PgPoint> polygon, Work& work) {
    if (polygon.size() < 3)
        throw Code::GeometryInvalid;
    const auto side = 2 * data.graph.n;
    std::uint64_t count = std::uint64_t{side} * side;
    if (polygon.size() > work.limits.vertices || count > work.limits.pieces)
        throw Code::ResourceExceeded;
    data.domain.assign(polygon.begin(), polygon.end());
    const auto lines = validate(data.domain, work);
    Q total = 0;
    // Start from the half-cell arrangement. Each remaining cut splits
    // convex faces only, so disconnected intersections are counted separately.
    for (unsigned s = 0; s < side; ++s)
        for (unsigned t = 0; t < side; ++t) {
            const Q a(s, side), b(s + 1, side), c(t, side), d(t + 1, side);
            numeric::Array<Polygon> pieces{{{a, c}, {b, c}, {b, d}, {a, d}}};
            for (const auto& l : lines)
                cut(pieces, l, work, count);
            Q sum = 0;
            for (const auto& piece : pieces) {
                work.charge(piece.size() + polygon.size());
                if (inside(data.domain, piece))
                    sum += area(piece);
            }
            if (sum < 0 || sum > Q(1, side * side))
                throw Code::GeometryInvalid;
            data.area.push_back(sum);
            total += sum;
        }
    if (total == 0 || total != abs(area(data.domain)))
        throw Code::GeometryInvalid;
}
} // namespace uvlas::structure::rank_detail
