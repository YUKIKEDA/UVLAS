#include "structure/pg_wing_mass.hpp"

#include <boost/math/quadrature/gauss.hpp>

namespace uvlas::structure::shell {
namespace {
using S = Scalar;
using boost::multiprecision::abs;
using boost::multiprecision::isfinite;
using boost::multiprecision::sqrt;
using numeric::Code;
using numeric::Failure;
void check(bool ok, Code reason = Code::Unsupported) {
    if (!ok)
        throw Failure(reason, "pg wing mass");
}
void poll(const std::stop_token& stop) {
    check(!stop.stop_requested(), Code::Cancelled);
}
template <unsigned N = 15>
void integrate(const S& a, const S& b, const auto& f) {
    static_assert(N % 2 == 1);
    check(a <= b, Code::GeometryInvalid);
    if (a == b)
        return;
    using Rule = boost::math::quadrature::gauss<S, N>;
    const S centre = (a + b) / 2, half = (b - a) / 2;
    for (std::size_t i = 0; i < Rule::abscissa().size(); ++i) {
        const S delta = half * Rule::abscissa()[i], w = half * Rule::weights()[i];
        f(centre + delta, w);
        if (i != 0)
            f(centre - delta, w);
    }
}
void add(MassMoments& m, const Vec& p, const S& dm) {
    check(dm > 0, Code::GeometryInvalid);
    m.mass += dm;
    for (unsigned i = 0; i < 3; ++i) {
        m.first[i] += dm * p[i];
        for (unsigned j = i; j < 3; ++j) {
            m.second[i][j] += dm * p[i] * p[j];
            m.second[j][i] = m.second[i][j];
        }
    }
}
void accumulate(MassMoments& total, const MassMoments& m) {
    check(m.mass > 0, Code::PrecisionUnresolved);
    total.mass += m.mass;
    check(isfinite(total.mass), Code::Nonfinite);
    for (unsigned i = 0; i < 3; ++i) {
        total.first[i] += m.first[i];
        check(isfinite(total.first[i]), Code::Nonfinite);
        for (unsigned j = 0; j < 3; ++j) {
            total.second[i][j] += m.second[i][j];
            check(isfinite(total.second[i][j]), Code::Nonfinite);
        }
    }
}
struct Surface {
    const WingSkin& s;
    S h, xx, xy, yy;
    S chord(const S& y) const {
        return s.root - s.taper * y;
    }
    S height(const S& a, const S& y) const {
        return s.z + s.rise * y + s.camber * a * (chord(y) - a);
    }
    Vec normal(const S& a, const S& y) const {
        const S p = s.camber * (chord(y) - 2 * a),
                q = s.rise - s.sweep * p - s.camber * s.taper * a;
        const S nz = 1 / sqrt(1 + p * p + q * q);
        return {-p * nz, -q * nz, nz};
    }
    void skin(MassMoments& m, const std::stop_token& stop) const {
        integrate(0, s.span, [&](const S& y, const S& dy) {
            poll(stop);
            integrate(0, chord(y), [&](const S& a, const S& da) {
                const auto n = normal(a, y);
                const S x = s.x + a + s.sweep * y, z = height(a, y);
                // det(I - t * shape operator) / n_z.
                const S trace =
                    xx * (1 - n[0] * n[0]) - 2 * xy * n[0] * n[1] + yy * (1 - n[1] * n[1]);
                const S det = (xx * yy - xy * xy) * n[2] * n[2] * n[2];
                integrate<3>(-h, h, [&](const S& t, const S& dt) {
                    const S jac = 1 / n[2] - t * trace + t * t * det;
                    add(m, {x + t * n[0], y + t * n[1], z + t * n[2]},
                        s.density * dy * da * dt * jac);
                });
            });
        });
    }
    S underside(const S& x, const S& y) const {
        S v = y, a = x - s.x - s.sweep * v;
        for (unsigned i = 0; i < 32; ++i) {
            const auto n = normal(a, v);
            const S next_v = y + h * n[1], next_a = x - s.x + h * n[0] - s.sweep * next_v;
            if (abs(next_v - v) + abs(next_a - a) < s.span * S("1e-60")) {
                check(v >= 0 && v <= s.span && a >= 0 && a <= chord(v), Code::GeometryInvalid);
                return height(a, v) - h * n[2];
            }
            a = next_a;
            v = next_v;
        }
        throw Failure(Code::NonlinearUnconverged, "pg wing underside");
    }
};
struct Members {
    const Surface& surface;
    const WingBox& box;
    S x0, b, g, radius;
    // Area-preserving coordinates r=x-x0-b*y, l=y+b*r/g.
    // At a fixed skin end v solve for the material chord coordinate
    // mapping to r. Return the projected shift in l relative to v.
    S shift(const S& v, const S& r) const {
        const S base = box.web_fraction * surface.chord(v) + r;
        S a = base;
        for (unsigned i = 0; i < 32; ++i) {
            const auto n = surface.normal(a, v);
            const S next = base + surface.h * (n[0] - b * n[1]);
            if (abs(next - a) < surface.s.span * S("1e-60"))
                return b * r / g - surface.h * n[1];
            a = next;
        }
        throw Failure(Code::NonlinearUnconverged, "pg wing edge");
    }
    S crossing(const S& v) const {
        S lo = -radius, hi = radius;
        if (shift(v, lo) >= 0)
            return lo;
        if (shift(v, hi) <= 0)
            return hi;
        for (unsigned i = 0; i < 208; ++i) {
            const S mid = (lo + hi) / 2;
            if (shift(v, mid) < 0)
                lo = mid;
            else
                hi = mid;
        }
        return (lo + hi) / 2;
    }
    void column(MassMoments& m, const S& x, const S& y, const S& area) const {
        const S dm = area * box.depth * box.density;
        add(m, {x, y, surface.underside(x, y) - box.depth / 2}, dm);
        m.second[2][2] += dm * box.depth * box.depth / 12;
    }
    void web(WingMass& out, const std::stop_token& stop) const {
        const S span = surface.s.span;
        std::array<S, 4> knots{-radius, crossing(0), crossing(span), radius};
        if (knots[1] > knots[2])
            std::swap(knots[1], knots[2]);
        for (unsigned i = 1; i < knots.size(); ++i)
            integrate(knots[i - 1], knots[i], [&](const S& r, const S& dr) {
                poll(stop);
                const S root = std::max(S(0), shift(0, r));
                const S tip = std::max(S(0), -shift(span, r));
                out.root_cut_volume += dr * root * box.depth;
                out.tip_cut_volume += dr * tip * box.depth;
                integrate(root, span - tip, [&](const S& l, const S& dl) {
                    column(out.web, x0 + b * l + r / g, l - b * r / g, dl * dr);
                });
            });
    }
    MassMoments rib(const WingRib& rib, const std::stop_token& stop) const {
        const auto& s = surface.s;
        const S half = box.thickness / 2, c = surface.chord(rib.y);
        const S start = s.x + s.sweep * rib.y + rib.start_fraction * c;
        const S end = s.x + s.sweep * rib.y + rib.end_fraction * c;
        const S margin =
            half * (abs(s.sweep) + abs(s.taper)) + surface.h * (1 + abs(s.sweep) + abs(s.taper));
        check(rib.y > half + surface.h && s.span - rib.y > half + surface.h &&
              rib.start_fraction * c > margin && (1 - rib.end_fraction) * c > margin &&
              start < x0 + b * (rib.y - half) - radius && end > x0 + b * (rib.y + half) + radius &&
              rib.y > half + b * radius / g && s.span - rib.y > half + b * radius / g);
        MassMoments m{};
        integrate(rib.y - half, rib.y + half, [&](const S& y, const S& dy) {
            poll(stop);
            const auto point = [&](const S& x, const S& dx) { column(m, x, y, dy * dx); };
            integrate(start, x0 + b * y - radius, point);
            integrate(x0 + b * y + radius, end, point);
        });
        return m;
    }
};
} // namespace
numeric::Result<WingMass> pg_wing_mass(const WingSkin& s, std::optional<WingBox> box,
                                       const std::stop_token& stop) noexcept try {
    poll(stop);
    for (const auto* v : {&s.x, &s.z, &s.span, &s.root, &s.taper, &s.sweep, &s.rise, &s.camber,
                          &s.thickness, &s.density})
        check(isfinite(*v), Code::Nonfinite);
    const Surface surface{s, s.thickness / 2, -2 * s.camber, s.camber * (2 * s.sweep - s.taper),
                          2 * s.camber * s.sweep * (s.taper - s.sweep)};
    const S min_chord = std::min(s.root, surface.chord(s.span));
    check(s.span > 0 && min_chord > 0 && s.thickness > 0 && s.density > 0, Code::InvalidInput);
    // Bound the Lipschitz constant of h*n in horizontal coordinates.
    const S contraction = surface.h * (abs(surface.xx) + 2 * abs(surface.xy) + abs(surface.yy));
    check(contraction < S("0.001"));
    WingMass out{};
    surface.skin(out.skin, stop);
    accumulate(out.total, out.skin);
    if (!box)
        return out;
    const auto& w = *box;
    check(isfinite(w.web_fraction) && isfinite(w.thickness) && isfinite(w.depth) &&
              isfinite(w.density),
          Code::Nonfinite);
    check(w.thickness > 0 && w.depth > 0 && w.density > 0, Code::InvalidInput);
    const S b = s.sweep - w.web_fraction * s.taper, g = 1 + b * b,
            radius = w.thickness * sqrt(g) / 2;
    // Positive derivative of l at the ends; strip cannot hit either
    // chord edge. In the inverse projection v increases strictly with l.
    const S margin = radius + surface.h * (1 + abs(b));
    check(b > 0 && b <= 1 && b / g > 2 * contraction &&
          std::min(w.web_fraction, 1 - w.web_fraction) * min_chord > margin &&
          s.span > 2 * (surface.h + b * radius / g));
    const Members members{surface, w, s.x + w.web_fraction * s.root, b, g, radius};
    members.web(out, stop);
    check(isfinite(out.root_cut_volume) && isfinite(out.tip_cut_volume), Code::Nonfinite);
    accumulate(out.total, out.web);
    S previous = 0;
    for (const auto& rib : w.ribs) {
        check(isfinite(rib.y) && isfinite(rib.start_fraction) && isfinite(rib.end_fraction),
              Code::Nonfinite);
        check(rib.y - w.thickness / 2 > previous);
        previous = rib.y + w.thickness / 2;
        out.ribs.push_back(members.rib(rib, stop));
        accumulate(out.total, out.ribs.back());
    }
    return out;
} catch (const Failure& error) {
    return std::unexpected(error);
} catch (const std::bad_alloc&) {
    return std::unexpected(Failure(Code::ResourceExceeded, "pg wing mass"));
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg wing mass"));
}
numeric::Result<MassMoments> pg_mass_sum(std::span<const MassMoments> parts) noexcept try {
    check(!parts.empty(), Code::InvalidInput);
    MassMoments total{};
    for (const auto& part : parts) {
        check(part.mass > 0, Code::InvalidInput);
        accumulate(total, part);
    }
    return total;
} catch (const Failure& error) {
    return std::unexpected(error);
} catch (...) {
    return std::unexpected(Failure(Code::PrecisionUnresolved, "pg mass sum"));
}
} // namespace uvlas::structure::shell
