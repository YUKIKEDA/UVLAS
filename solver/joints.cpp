#include "joints.hpp"

#include <Eigen/Cholesky>

#include <cmath>
#include <limits>
#include <stdexcept>

namespace uvlas::joints {
namespace {
constexpr double roundoff = 512 * std::numeric_limits<double>::epsilon();

void require(bool valid) {
    if (!valid)
        throw std::invalid_argument("invalid member, connection or spatial data");
}

Mat cross(const Vec& x) {
    Mat m;
    m << 0, -x.z(), x.y(), x.z(), 0, -x.x(), -x.y(), x.x(), 0;
    return m;
}

void rotation(const Mat& r) {
    require(r.allFinite() && (r.transpose() * r - Mat::Identity()).norm() <= roundoff &&
            r.determinant() > 0);
}

void check(const Frame& f) {
    require(f.position.allFinite());
    rotation(f.axes);
}

void tolerance(double tol) {
    require(tol >= 0 && std::isfinite(tol));
}

const Frame& frame(std::span<const Member> members, EndPoint index) {
    require(index.member < members.size());
    const auto& member = members[index.member];
    require(index.end == End::Start || index.end == End::Finish);
    const auto& f = index.end == End::Start ? member.start : member.finish;
    check(f);
    return f;
}

Vec locate(std::span<const Member> members, const Mount& mount) {
    const auto& f = frame(members, mount.point);
    const Vec point = f.position + f.axes * mount.offset;
    require(point.allFinite());
    return point;
}

Six shift(const Six& wrench, const Vec& arm) {
    Six result = wrench;
    result.tail<3>() += arm.cross(wrench.head<3>());
    require(result.allFinite());
    return result;
}

Six measures(const Gradient& g) {
    rotation(g.axes);
    const Mat k = g.axes.transpose() * g.axes_derivative;
    require(k.allFinite() &&
            (k + k.transpose()).cwiseAbs().maxCoeff() <= roundoff * (1 + k.cwiseAbs().maxCoeff()));
    Six value;
    value << g.axes.transpose() * g.center_derivative, k(2, 1), k(0, 2), k(1, 0);
    return value;
}

// Hessian of c.dot(exp(theta) * x) at zero.
Mat second(const Vec& c, const Vec& x) {
    return 0.5 * (x * c.transpose() + c * x.transpose()) - c.dot(x) * Mat::Identity();
}

void connected(std::span<const Member> members, const Weld& pair, double tol) {
    require(pair.left.point.member != pair.right.point.member &&
            (locate(members, pair.left) - locate(members, pair.right)).stableNorm() <= tol);
}
} // namespace

Frame advance(const Frame& f, const Six& increment) {
    check(f);
    const Vec spin = increment.tail<3>();
    const double angle = spin.stableNorm();
    require(std::isfinite(angle));
    Frame out{f.position + increment.head<3>(), f.axes};
    if (angle > 0)
        out.axes = Eigen::AngleAxisd(angle, spin / angle) * f.axes;
    check(out);
    return out;
}

Six strain(const Gradient& reference, const Gradient& current) {
    const Six result = measures(current) - measures(reference);
    require(result.allFinite());
    return result;
}

Constraint weld(std::span<const Member> reference, std::span<const Member> current,
                const Weld& pair, const Six& multiplier, double tol) {
    tolerance(tol);
    require(reference.size() == current.size() && multiplier.allFinite());
    connected(reference, pair, tol);
    const auto& left = frame(current, pair.left.point);
    const auto& right = frame(current, pair.right.point);
    const Vec x = left.axes * pair.left.offset;
    const Vec y = right.axes * pair.right.offset;
    const Mat a = left.axes * frame(reference, pair.left.point).axes.transpose();
    const Mat b = right.axes * frame(reference, pair.right.point).axes.transpose();
    require((a.transpose() * b).trace() > 1);
    Constraint out{};
    out.gap << (left.position - right.position) + (x - y), Vec::Zero();
    auto& j = out.jacobian;
    auto& h = out.tangent;
    j.setZero();
    h.setZero();
    j.topLeftCorner<3, 3>().setIdentity();
    j.block<3, 3>(0, 6) = -Mat::Identity();
    j.block<3, 3>(0, 3) = -cross(x);
    j.block<3, 3>(0, 9) = cross(y);
    h.block<3, 3>(3, 3) = second(multiplier.head<3>(), x);
    h.block<3, 3>(9, 9) = -second(multiplier.head<3>(), y);
    const Vec m = multiplier.tail<3>() / 2;
    for (int k = 0; k < 3; ++k) {
        const Vec u = a.col(k), v = b.col(k);
        out.gap.tail<3>() += 0.5 * v.cross(u);
        j.block<3, 3>(3, 3) -= 0.5 * cross(v) * cross(u);
        j.block<3, 3>(3, 9) += 0.5 * cross(u) * cross(v);
        h.block<3, 3>(3, 3) += second(m.cross(v), u);
        h.block<3, 3>(9, 9) += second(u.cross(m), v);
        h.block<3, 3>(3, 9) -= cross(u) * cross(m) * cross(v);
    }
    h.block<3, 3>(9, 3) = h.block<3, 3>(3, 9).transpose();
    require(out.gap.allFinite() && j.allFinite() && h.allFinite());
    return out;
}

Mat trace_map(Interval interval, double length) {
    const auto [lo, hi] = interval;
    require(std::abs(lo) <= 1 && std::abs(hi) <= 1 && lo != hi && length > 0 &&
            std::isfinite(length));
    const double c = (lo + hi) / 2, d = (hi - lo) / 2;
    Mat map;
    map << 1, c, c * c + d * d / 3, 0, d / 3, 2 * c * d / 3, 0, 0, 2 * d * d / 15;
    map *= length;
    require(map.allFinite() && map(2, 2) > 0);
    return map;
}

Tie attach(const Mat& shell, double zeta, const Frame& beam, const Vec& offset,
           const Vec& multiplier) {
    check(beam);
    require(std::abs(zeta) <= 1);
    const Vec arm = beam.axes * offset;
    Tie result{};
    result.gap = (shell.row(0).transpose() - beam.position) +
                 zeta * (shell.row(1) + zeta * shell.row(2)).transpose() - arm;
    result.jacobian << Mat::Identity(), zeta * Mat::Identity(), (zeta * zeta) * Mat::Identity(),
        -Mat::Identity(), cross(arm);
    result.rotational_tangent = -second(multiplier, arm);
    require(result.gap.allFinite() && result.jacobian.allFinite() &&
            result.rotational_tangent.allFinite());
    return result;
}
Inertia inertia(const Frame& f, const Body& body, const Vec& omega, const Six& acceleration) {
    check(f);
    const Mat& local = body.inertia;
    require(body.mass > 0 && std::isfinite(body.mass) && body.center.allFinite() &&
            local.allFinite() && local.isApprox(local.transpose(), roundoff));
    // The second moment of mass must be positive semidefinite (point masses included).
    const Mat second_moment = 0.5 * local.trace() * Mat::Identity() - local;
    require(second_moment.allFinite());
    const Eigen::LDLT<Mat> factor(second_moment);
    require(factor.info() == Eigen::Success && factor.isPositive());
    const Mat spin = f.axes * local * f.axes.transpose();
    const Vec arm = f.axes * body.center;
    const Mat s = cross(arm);
    Inertia out{};
    out.mass << body.mass * Mat::Identity(), -body.mass * s, body.mass * s,
        spin - body.mass * s * s;
    const Vec force = body.mass * omega.cross(omega.cross(arm));
    out.required << force, arm.cross(force) + omega.cross(spin * omega);
    out.required += out.mass * acceleration;
    require(out.mass.allFinite() && out.required.allFinite());
    return out;
}

Six pull_back(const Frame& f, const Vec& offset, const Six& wrench) {
    check(f);
    return shift(wrench, f.axes * offset);
}

Balance recover(std::span<const Member> members, std::span<const Weld> welds, Mount fixed,
                std::span<const Load> loads, double tol) {
    tolerance(tol);
    require(!members.empty() && welds.size() == members.size() - 1);
    const auto root = fixed.point.member;
    const Vec base = locate(members, fixed);
    struct Link {
        std::size_t index, other;
    };
    std::vector<std::vector<Link>> neighbors(members.size());
    for (const auto& member : members) {
        check(member.start);
        check(member.finish);
    }
    for (std::size_t i = 0; i < welds.size(); ++i) {
        const auto& pair = welds[i];
        connected(members, pair, tol);
        const auto a = pair.left.point.member, b = pair.right.point.member;
        neighbors[a].push_back({i, b});
        neighbors[b].push_back({i, a});
    }
    std::vector<std::size_t> order{root};
    std::vector<std::size_t> parent(members.size(), members.size());
    std::vector<Vec> origin(members.size());
    origin[root] = base;
    parent[root] = welds.size();
    for (std::size_t i = 0; i < order.size(); ++i) {
        for (auto [index, child] : neighbors[order[i]]) {
            if (parent[order[i]] == index)
                continue;
            require(parent[child] == members.size());
            parent[child] = index;
            origin[child] = locate(members, welds[index].left);
            order.push_back(child);
        }
    }
    require(order.size() == members.size());
    std::vector<Six> total(members.size(), Six::Zero());
    for (const auto& load : loads) {
        const Vec p = locate(members, load.mount);
        const auto m = load.mount.point.member;
        total[m] += shift(load.wrench, p - origin[m]);
    }
    Balance out{Six::Zero(), std::vector<Six>(welds.size())};
    for (std::size_t i = order.size() - 1; i > 0; --i) {
        const auto child = order[i], index = parent[child];
        const auto& pair = welds[index];
        const bool left = child == pair.left.point.member;
        const auto upstream = left ? pair.right.point.member : pair.left.point.member;
        out.welds[index] = left ? -total[child] : total[child];
        total[upstream] += shift(total[child], origin[child] - origin[upstream]);
    }
    out.support = -total[root];
    require(out.support.allFinite());
    return out;
}

Six section(std::span<const Member> members, std::span<const Load> loads, const Vec& origin,
            const Vec& normal, double tol) {
    tolerance(tol);
    require(origin.allFinite() && std::abs(normal.stableNorm() - 1) <= roundoff);
    Six out = Six::Zero();
    for (const auto& load : loads) {
        const Vec arm = locate(members, load.mount) - origin;
        const auto distance = arm.dot(normal);
        require(std::isfinite(distance) && std::abs(distance) > tol && load.wrench.allFinite());
        if (distance > 0)
            out -= shift(load.wrench, arm);
    }
    require(out.allFinite());
    return out;
}
} // namespace uvlas::joints
