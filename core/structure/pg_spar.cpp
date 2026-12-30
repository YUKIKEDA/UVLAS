#include "structure/pg_spar.hpp"

namespace uvlas::structure::shell {
namespace {
using S = Scalar;
using numeric::Code;
using numeric::Failure;
void check(bool valid, Code code = Code::InvalidInput) {
    if (!valid)
        throw Failure(code, "pg.spar");
}
template <class T>
T take(numeric::Result<T> x) {
    if (!x)
        throw x.error();
    return std::move(*x);
}
template <class F>
auto guard(F f) noexcept -> numeric::Result<decltype(f())> {
    try {
        return f();
    } catch (const Failure& e) {
        return std::unexpected(e);
    } catch (const std::bad_alloc&) {
        return std::unexpected(Failure(Code::ResourceExceeded, "pg.spar"));
    } catch (...) {
        return std::unexpected(Failure(Code::PrecisionUnresolved, "pg.spar"));
    }
}
struct Foot {
    Vec position;
    S a, dz, area;
};
// Solve the horizontal strip equation on a fixed material span line.
// Increasing width points in the (-1,b,0) direction, not along x.
Foot foot(const WingSkin& s, const S& fraction, const S& v, const S& width) {
    const S b = s.sweep - s.taper * fraction;
    const S c = s.root - s.taper * v, base = fraction * c - width * sqrt(1 + b * b);
    S a = base;
    for (unsigned i = 0; i < 32; ++i) {
        const S p = s.camber * (c - 2 * a), q = s.rise - s.sweep * p - s.camber * s.taper * a;
        const S h = s.thickness / (2 * sqrt(1 + p * p + q * q)), next = base - h * (p - b * q);
        if (abs(next - a) <= s.span * S("1e-70")) {
            check(a >= 0 && a <= c, Code::GeometryInvalid);
            // Area of the normal offset per da dv, divided by the
            // derivative of the projected width coordinate at fixed v.
            const S nz = 2 * h / s.thickness, xx = -2 * s.camber,
                    xy = s.camber * (2 * s.sweep - s.taper),
                    yy = 2 * s.camber * s.sweep * (s.taper - s.sweep);
            const S trace = xx + yy - nz * nz * (xx * p * p + 2 * xy * p * q + yy * q * q);
            const S area = 1 / nz + s.thickness * trace / 2 + h * h * nz * (xx * yy - xy * xy);
            const S dr = 1 + h * (xx - b * xy - nz * nz * (p - b * q) * (p * xx + q * xy));
            check(area > 0 && dr > 0, Code::GeometryInvalid);
            return {{s.x + s.sweep * v + a + h * p, v + h * q,
                     s.z + s.rise * v + s.camber * a * (c - a) - h},
                    a,
                    b * p + q,
                    area * sqrt(1 + b * b) / dr};
        }
        a = next;
    }
    throw Failure(Code::NonlinearUnconverged, "pg.spar.foot");
}
beam::Frame frame(const WingSkin& s, const WingSpar& f, const S& v) {
    auto point = foot(s, f.fraction, v, 0);
    point.position[2] -= f.offset;
    // Rz(azimuth) Ry(-elevation): e1=tangent, e3=projected vertical.
    const S b = s.sweep - s.taper * f.fraction;
    const S z = atan2(S(1), b) / 2, y = -atan2(point.dz, sqrt(1 + b * b)) / 2;
    const S w = cos(z) * cos(y);
    Vec axis{-sin(z) * sin(y), cos(z) * sin(y), sin(z) * cos(y)};
    const S norm = sqrt(axis[0] * axis[0] + axis[1] * axis[1] + axis[2] * axis[2]);
    for (auto& x : axis)
        x *= 2 * atan2(norm, w) / norm;
    return {point.position, take(beam::Rotation::exponential(axis))};
}
void verify(const WingSkin& s, const WingSpar& f, const S& density, const beam::Section& section) {
    for (const auto* x : {&f.fraction, &f.width, &f.height, &f.offset, &density})
        check(isfinite(*x), Code::Nonfinite);
    check(f.width > 0 && f.height > 0 && f.offset > 0 && density > 0);
    const S b = s.sweep - s.taper * f.fraction;
    check(b > 0 && b <= 1 &&
              std::min(f.fraction, 1 - f.fraction) * std::min(s.root, s.root - s.span * s.taper) >
                  f.width * sqrt(1 + b * b) / 2 + s.thickness * (1 + b) / 2,
          Code::Unsupported);
    check(section.half_y == f.width / 2 && section.half_z == f.height / 2 &&
          section.centre == Vec{});
    const S line = f.width * f.height * density, iy = line * f.height * f.height / 12,
            iz = line * f.width * f.width / 12;
    const Vec j{iy + iz, iy, iz};
    check(abs(section.line_mass - line) <= line * S("1e-70"));
    for (unsigned i = 0; i < 3; ++i)
        for (unsigned k = 0; k < 3; ++k)
            check(abs(section.inertia[i][k] - (i == k ? j[i] : S(0))) <= j[i] * S("1e-70"));
}
} // namespace
numeric::Result<PgSparMesh> PgSparMesh::make(const WingSkin& s, WingGrid grid,
                                             const WingSpar& front, const S& density,
                                             const beam::Section& section,
                                             const std::stop_token& stop,
                                             std::span<const SparReference> references) noexcept {
    return guard([&] {
        check(references.empty() || references.size() == grid.rows);
        // Validate geometry and order before assigning contact chart IDs.
        take(pg_tiled_wing_mass(s, grid, std::nullopt, stop));
        verify(s, front, density, section);
        PgSparMesh mesh;
        mesh.skin_ = s;
        mesh.spar_ = front;
        mesh.columns_ = grid.columns;
        mesh.segments_.reserve(grid.rows);
        auto start = frame(s, front, 0);
        for (unsigned i = 0; i < grid.rows; ++i) {
            check(!stop.stop_requested(), Code::Cancelled);
            const auto end = frame(s, front, s.span * (i + 1) / grid.rows);
            beam::Nodes nodes{start, end};
            if (!references.empty()) {
                // The imported endpoints must represent these same axes
                // and section centres. Keep the supplied coordinates.
                for (unsigned j = 0; j < 2; ++j) {
                    const auto& node = references[i].nodes[j];
                    for (unsigned k = 0; k < 3; ++k) {
                        check(isfinite(node.origin[k]), Code::Nonfinite);
                        check(abs(node.origin[k] - nodes[j].origin[k]) < S("1e-42"),
                              Code::GeometryInvalid);
                    }
                    for (unsigned k = 0; k < 4; ++k)
                        check(abs(node.orientation.quaternion()[k] -
                                  nodes[j].orientation.quaternion()[k]) < S("1e-42"),
                              Code::GeometryInvalid);
                }
                nodes = references[i].nodes;
                if (i > 0) {
                    const auto& previous = mesh.segments_.back().nodes[1];
                    check(previous.origin == nodes[0].origin &&
                              previous.orientation.quaternion() ==
                                  nodes[0].orientation.quaternion(),
                          Code::GeometryInvalid);
                }
            }
            auto length = take(beam::arc_length(nodes));
            if (!references.empty()) {
                check(abs(length - references[i].length) < length * S("1e-42"),
                      Code::GeometryInvalid);
                length = references[i].length;
            }
            mesh.segments_.push_back(
                {nodes, length, take(beam::Element::prepare(nodes, length, 1, section))});
            start = end;
        }
        return mesh;
    });
}
numeric::Result<SparTrace> PgSparMesh::trace(unsigned row, const S& t,
                                             const S& width) const noexcept {
    return guard([&] {
        check(isfinite(t) && isfinite(width), Code::Nonfinite);
        check(row < segments_.size() && t >= 0 && t <= 1 && abs(width) <= spar_.width / 2);
        const S v = skin_.span * (row + t) / segments_.size();
        const auto p = foot(skin_, spar_.fraction, v, width);
        const S c = skin_.root - skin_.taper * v;
        const S root = skin_.root - skin_.taper * skin_.span * row / segments_.size();
        const auto col = floor(p.a * columns_ / c).convert_to<unsigned>();
        check(col < columns_, Code::GeometryInvalid);
        const auto& seg = segments_[row];
        const S coordinate = t * seg.length;
        const auto ref = take(seg.element.point(seg.nodes, coordinate, 0, 0, {}));
        Vec eta{};
        for (unsigned j = 0; j < 3; ++j)
            for (unsigned k = 0; k < 3; ++k)
                eta[j] += ref.rotation[k][j] * (p.position[k] - ref.position[k]);
        return SparTrace{row,        col,        (p.a * columns_ - col * c) / root,
                         t,          p.position, p.area * skin_.span / segments_.size(),
                         coordinate, eta};
    });
}
numeric::Result<std::vector<SparBand>> PgSparMesh::bands(unsigned row, const S& t) const noexcept {
    return guard([&] {
        check(isfinite(t), Code::Nonfinite);
        check(row < segments_.size() && t >= 0 && t <= 1);
        const S v = skin_.span * (row + t) / segments_.size();
        const S c = skin_.root - skin_.taper * v, b = skin_.sweep - skin_.taper * spar_.fraction;
        const S half = spar_.width / 2;
        std::vector<SparBand> result;
        S lower = -half;
        // Project chart boundaries onto the width axis. Increasing width
        // runs towards the leading edge, so traverse columns backwards.
        for (unsigned j = columns_; j > 0; --j) {
            const S a = c * (j - 1) / columns_;
            const S p = skin_.camber * (c - 2 * a),
                    q = skin_.rise - skin_.sweep * p - skin_.camber * skin_.taper * a;
            const S h = skin_.thickness / (2 * sqrt(1 + p * p + q * q));
            const S w = (spar_.fraction * c - a - h * (p - b * q)) / sqrt(1 + b * b);
            if (w <= lower)
                continue;
            const S upper = std::min(w, half);
            result.push_back({j - 1, lower, upper});
            lower = upper;
            if (lower == half)
                break;
        }
        check(lower == half, Code::GeometryInvalid);
        return result;
    });
}
numeric::Result<SparBond> PgSparMesh::bond(unsigned row, const S& t, const S& width,
                                           const beam::Nodes& nodes,
                                           const beam::Increment& velocity) const noexcept {
    return guard([&] {
        auto ref = take(trace(row, t, width));
        const auto& element = segments_[row].element;
        const S z = spar_.height / 2;
        Vec gap{ref.eta[0], ref.eta[1] - width, ref.eta[2] - z};
        auto top = take(element.point(nodes, ref.coordinate, width, z, velocity));
        auto attached = take(element.attachment(nodes, ref.coordinate, ref.eta, velocity));
        return SparBond{{std::move(attached)}, std::move(ref), gap, std::move(top)};
    });
}
numeric::Result<BondKinematics>
BeamAttachment::residual(const BondKinematics& shell,
                         const beam::Increment& acceleration) const noexcept {
    return guard([&] {
        BondKinematics out = shell;
        for (unsigned j = 0; j < 3; ++j) {
            out.position[j] -= attached.position[j];
            out.velocity[j] -= attached.velocity[j];
            out.acceleration[j] -= attached.convective_acceleration[j];
            for (unsigned i = 0; i < 12; ++i)
                out.acceleration[j] -= attached.translation[i][j] * acceleration[i];
            check(isfinite(out.position[j]) && isfinite(out.velocity[j]) &&
                      isfinite(out.acceleration[j]),
                  Code::Nonfinite);
        }
        return out;
    });
}
numeric::Result<beam::Increment> BeamAttachment::reaction(const Vec& force) const noexcept {
    return guard([&] { return take(attached.pullback({-force[0], -force[1], -force[2]}, {})); });
}
namespace {
S web_slope(const WingSkin& s, const WebSection& web, const S& depth) {
    check(isfinite(web.fraction) && isfinite(web.thickness) && isfinite(web.depth) &&
              isfinite(depth),
          Code::Nonfinite);
    check(web.fraction > 0 && web.fraction < 1 && web.thickness > 0 && web.depth > 0 &&
          depth >= 0 && depth <= web.depth);
    const S b = s.sweep - web.fraction * s.taper;
    check(b > 0 && b <= 1, Code::Unsupported);
    return b;
}
S rib_y(const WingSkin& s, const WebSection& web, const WingRib& rib, const S& across,
        CutSide side) {
    check(isfinite(rib.y) && isfinite(rib.start_fraction) && isfinite(rib.end_fraction) &&
              isfinite(across),
          Code::Nonfinite);
    check(side == CutSide::Leading || side == CutSide::Trailing);
    check(abs(across) <= web.thickness / 2 && rib.y > web.thickness / 2 &&
          rib.y + web.thickness / 2 < s.span);
    check(rib.start_fraction >= 0 && rib.end_fraction <= 1 &&
          rib.start_fraction < rib.end_fraction);
    return rib.y + across;
}
// Solve y=v+h*q*nz in the horizontal projection of the underside.
// The contraction bound used by the wing mass calculation also applies here.
S material_span(const WingSkin& s, const S& fraction, const S& width, const S& y) {
    S v = y;
    for (unsigned i = 0; i < 32; ++i) {
        const S delta = y - foot(s, fraction, v, width).position[1];
        if (abs(delta) < s.span * S("1e-70")) {
            check(v >= 0 && v <= s.span, Code::GeometryInvalid);
            return v;
        }
        v += delta;
    }
    throw Failure(Code::NonlinearUnconverged, "pg.rib.edge");
}
VerticalFace cut(const WingSkin& s, const WingRib& rib, Vec top, const S& depth, const S& b) {
    const S a = top[0] - s.x - s.sweep * rib.y, c = s.root - s.taper * rib.y;
    check(a >= rib.start_fraction * c && a <= rib.end_fraction * c, Code::GeometryInvalid);
    top[2] -= depth;
    return {top, sqrt(1 + b * b)};
}
} // namespace
numeric::Result<RibAttachment> PgSparMesh::rib_attachment(const WebSection& web, const WingRib& rib,
                                                          CutSide side, const S& across,
                                                          const S& depth) const noexcept {
    return guard([&] {
        web_slope(skin_, web, depth);
        const S y = rib_y(skin_, web, rib, across, side);
        check(web.fraction > spar_.fraction && web.depth == spar_.height, Code::Unsupported);
        const S width = (side == CutSide::Leading ? 1 : -1) * spar_.width / 2;
        const S v = material_span(skin_, spar_.fraction, width, y);
        const S station = v * segments_.size() / skin_.span;
        check(station >= 0 && station < segments_.size(), Code::GeometryInvalid);
        const auto row = floor(station).convert_to<unsigned>();
        auto edge = take(trace(row, station - row, width));
        const S b = skin_.sweep - skin_.taper * spar_.fraction;
        auto face = cut(skin_, rib, edge.position, depth, b);
        const auto& seg = segments_[row];
        const auto centre = take(seg.element.point(seg.nodes, edge.coordinate, 0, 0, {}));
        Vec eta = edge.eta;
        for (unsigned i = 0; i < 3; ++i)
            eta[i] -= depth * centre.rotation[2][i];
        return RibAttachment{face, std::move(edge), eta, seg.element};
    });
}
numeric::Result<VerticalFace> PgSparMesh::rib_web(const WebSection& web, const WingRib& rib,
                                                  CutSide side, const S& across,
                                                  const S& depth) const noexcept {
    return guard([&] {
        const S b = web_slope(skin_, web, depth);
        const S y = rib_y(skin_, web, rib, across, side);
        const S width = (side == CutSide::Leading ? 1 : -1) * web.thickness / 2;
        const S v = material_span(skin_, web.fraction, width, y);
        return cut(skin_, rib, foot(skin_, web.fraction, v, width).position, depth, b);
    });
}
numeric::Result<WebRoot> PgSparMesh::web_root(const WebSection& web, const S& r,
                                              const S& depth) const noexcept {
    return guard([&] {
        const S b = web_slope(skin_, web, depth), g = 1 + b * b;
        check(isfinite(r), Code::Nonfinite);
        check(abs(r) <= web.thickness * sqrt(g) / 2);
        const S width = -r / sqrt(g), y = -b * r / g;
        const auto edge = foot(skin_, web.fraction, 0, width);
        // The retained start is max(0,l_edge), with l=y+b*r/g.
        const bool trimmed = edge.position[1] >= y;
        auto position = edge.position;
        S area = 1 / sqrt(g);
        if (!trimmed) {
            position =
                foot(skin_, web.fraction, material_span(skin_, web.fraction, width, y), width)
                    .position;
        } else {
            // Derivative of the projected root curve at v=0, dr=dx-b*dy.
            const S p = skin_.camber * (skin_.root - 2 * edge.a);
            const S q = skin_.rise - skin_.sweep * p - skin_.camber * skin_.taper * edge.a;
            const S dp = -2 * skin_.camber, dq = skin_.camber * (2 * skin_.sweep - skin_.taper);
            const S norm2 = 1 + p * p + q * q, h = skin_.thickness / (2 * sqrt(norm2)),
                    dh = -h * (p * dp + q * dq) / norm2;
            const S dx = 1 + h * dp + p * dh, dy = h * dq + q * dh;
            check(dx - b * dy > 0, Code::GeometryInvalid);
            area = sqrt(dx * dx + dy * dy) / (dx - b * dy);
        }
        position[2] -= depth;
        return WebRoot{{position, area}, trimmed};
    });
}
numeric::Result<BondKinematics> WebRoot::residual(const BondKinematics& current) const noexcept {
    return current.difference({face.position, {}, {}});
}
numeric::Result<BondKinematics>
BondKinematics::difference(const BondKinematics& other) const noexcept {
    return guard([&] {
        auto value = *this;
        for (unsigned i = 0; i < 3; ++i) {
            value.position[i] -= other.position[i];
            value.velocity[i] -= other.velocity[i];
            value.acceleration[i] -= other.acceleration[i];
            check(isfinite(value.position[i]) && isfinite(value.velocity[i]) &&
                      isfinite(value.acceleration[i]),
                  Code::Nonfinite);
        }
        return value;
    });
}
numeric::Result<BeamAttachment> RibAttachment::motion(const beam::Nodes& nodes,
                                                      const beam::Increment& rate) const noexcept {
    return guard([&] {
        return BeamAttachment{take(element.attachment(nodes, edge.coordinate, eta, rate))};
    });
}
} // namespace uvlas::structure::shell
