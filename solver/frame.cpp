#include "frame.hpp"

#include <Eigen/Cholesky>
#include <Eigen/SparseLU>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <stdexcept>

namespace uvlas::joints {
namespace {
using Sparse = Eigen::SparseMatrix<double>;
using Vector = Eigen::VectorXd;
using Entries = std::vector<Eigen::Triplet<double>>;
constexpr double eps = 512 * std::numeric_limits<double>::epsilon();

void validate(bool valid, const char* why) {
    if (!valid)
        throw std::invalid_argument(why);
}
void feasible(bool valid) {
    if (!valid)
        throw std::domain_error("inadmissible beam configuration");
}

Mat skew(const Vec& x) {
    Mat m;
    m << 0, -x.z(), x.y(), x.z(), 0, -x.x(), -x.y(), x.x(), 0;
    return m;
}

Mat second(const Vec& c, const Vec& x) {
    return 0.5 * (x * c.transpose() + c * x.transpose()) - c.dot(x) * Mat::Identity();
}

void check_frame(const Frame& f) {
    validate(f.position.allFinite() &&
                 (f.axes.transpose() * f.axes - Mat::Identity()).norm() <= eps &&
                 f.axes.determinant() > 0,
             "invalid beam frame");
}

void constitutive(const Matrix& k, bool definite) {
    validate(k.allFinite() && k.isApprox(k.transpose(), eps), "invalid constitutive matrix");
    const Eigen::LDLT<Matrix> ldlt(k);
    validate(ldlt.info() == Eigen::Success && ldlt.isPositive() && ldlt.vectorD().allFinite() &&
                 (!definite || ldlt.vectorD().minCoeff() > 0),
             "invalid section or support stiffness");
}
// theta/sin(theta) and two derivatives in x=1-cos(theta).
// Near zero, sum a_n x^n with a_n=n*a_(n-1)/(2n+1) to avoid cancellation.
struct LogScale {
    double value, first, second;
};
LogScale log_scale(double x) {
    if (x < 0.1) {
        constexpr auto series = [] {
            std::array<double, 18> a{1};
            for (std::size_t n = 1; n < a.size(); ++n) {
                const double i = static_cast<double>(n);
                a[n] = a[n - 1] * i / (2 * i + 1);
            }
            return a;
        }();
        LogScale s{};
        for (auto it = series.rbegin(); it != series.rend(); ++it) {
            s.second = s.second * x + 2 * s.first;
            s.first = s.first * x + s.value;
            s.value = s.value * x + *it;
        }
        return s;
    }
    const double c = 1 - x, q = x * (2 - x), scale = std::acos(c) / std::sqrt(q);
    const double first = (1 - c * scale) / q;
    return {scale, first, (scale - 3 * c * first) / q};
}
} // namespace

Response beam_response(const Beam& beam, const Member& current) {
    const auto& ref = beam.reference;
    check_frame(ref.start);
    check_frame(ref.finish);
    check_frame(current.start);
    check_frame(current.finish);
    constitutive(beam.stiffness, true);
    const Vec initial = ref.finish.position - ref.start.position;
    const double length = initial.stableNorm();
    validate(length > 0 && std::isfinite(length) &&
                 (initial / length - ref.start.axes.col(0)).norm() <= eps &&
                 (ref.start.axes - ref.finish.axes).norm() <= eps,
             "invalid straight beam reference");
    const auto& a = current.start.axes;
    const auto& b = current.finish.axes;
    const Vec d = current.finish.position - current.start.position;
    feasible((a.transpose() * b).trace() > 1 && (a.col(0) + b.col(0)).dot(d) > 0);
    Response out{};
    Eigen::Matrix<double, 6, 12> jac;
    jac.setZero();
    // Differentiate L*strain with spatial left increments at both ends.
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        const Vec mid = (a.col(i) + b.col(i)) / 2;
        out.strains[i] =
            ((mid - ref.start.axes.col(i)).dot(initial) + mid.dot(d - initial)) / length;
        out.strains[3 + i] = (a.col(k).dot(b.col(j)) - a.col(j).dot(b.col(k))) / (2 * length);
        jac.block<1, 3>(i, 0) = -mid.transpose();
        jac.block<1, 3>(i, 6) = mid.transpose();
        jac.block<1, 3>(i, 3) = a.col(i).cross(d).transpose() / 2;
        jac.block<1, 3>(i, 9) = b.col(i).cross(d).transpose() / 2;
        jac.block<1, 3>(3 + i, 3) =
            (a.col(k).cross(b.col(j)) - a.col(j).cross(b.col(k))).transpose() / 2;
        jac.block<1, 3>(3 + i, 9) = -jac.block<1, 3>(3 + i, 3);
    }
    // Log(a^T b) is exact for a constant material curvature. Keep the
    // small-angle series for the first and second variations as well.
    const auto scale = log_scale((a - b).squaredNorm() / 4);
    using Delta = Eigen::Vector<double, 12>;
    Delta dx = Delta::Zero();
    for (int i = 0; i < 3; ++i)
        dx.segment<3>(3) -= a.col(i).cross(b.col(i)) / 2;
    dx.tail<3>() = -dx.segment<3>(3);
    const Vec axial = out.strains.tail<3>() * length;
    const Eigen::Matrix<double, 3, 12> da = jac.bottomRows<3>();
    jac.bottomRows<3>() = scale.value * da + scale.first * axial * dx.transpose();
    out.strains.tail<3>() *= scale.value;
    out.resultants = beam.stiffness * out.strains;
    out.energy = length * out.strains.dot(out.resultants) / 2;
    out.internal = jac.transpose() * out.resultants;
    auto& h = out.tangent;
    h = jac.transpose() * beam.stiffness * jac / length;
    const double weight = axial.dot(out.resultants.tail<3>());
    const Delta variation = da.transpose() * out.resultants.tail<3>();
    h += scale.second * weight * dx * dx.transpose() +
         scale.first * (variation * dx.transpose() + dx * variation.transpose());
    const auto director_pair = [&](const Vec& x, const Vec& y, double m) {
        h.block<3, 3>(3, 3) += m * second(y, x);
        h.block<3, 3>(9, 9) += m * second(x, y);
        h.block<3, 3>(3, 9) -= m * skew(x) * skew(y);
        h.block<3, 3>(9, 3) -= m * skew(y) * skew(x);
    };
    for (int i = 0; i < 3; ++i) {
        const int j = (i + 1) % 3, k = (i + 2) % 3;
        director_pair(a.col(i), b.col(i), -scale.first * weight / 2);
        director_pair(a.col(k), b.col(j), scale.value * out.resultants[3 + i] / 2);
        director_pair(a.col(j), b.col(k), -scale.value * out.resultants[3 + i] / 2);
    }
    for (const int r : {3, 9}) {
        const Vec x = (r == 3 ? a : b) * out.resultants.head<3>() / 2;
        h.block<3, 3>(r, r) += second(d, x);
        h.block<3, 3>(r, 0) -= skew(x);
        h.block<3, 3>(r, 6) += skew(x);
        h.block<3, 3>(0, r) += skew(x);
        h.block<3, 3>(6, r) -= skew(x);
    }
    feasible(h.allFinite() && out.internal.allFinite() && out.resultants.allFinite() &&
             std::isfinite(out.energy));
    return out;
}

namespace {
int index(EndPoint p, std::size_t count) {
    validate(p.member < count && (p.end == End::Start || p.end == End::Finish),
             "invalid beam endpoint");
    return 2 * static_cast<int>(p.member) + (p.end == End::Finish ? 1 : 0);
}

Frame& endpoint(std::vector<Member>& members, int id) {
    auto& m = members[static_cast<std::size_t>(id / 2)];
    return id % 2 == 0 ? m.start : m.finish;
}

struct System {
    std::span<const Beam> beams;
    std::span<const Weld> connections;
    std::span<const Prescribed> fixed;
    std::span<const Support> supports;
    std::span<const Load> loads;
    Limits limits;
    std::vector<Member> reference;
    std::vector<int> free;
    int unknowns{};

    // Six rigid weld equations identify the spatial motion of their two
    // ends. Cycles in this endpoint graph are redundant; loops containing
    // deformable spans remain independent.
    void prepare(std::vector<Member>& current) {
        const auto bound = static_cast<std::size_t>(std::numeric_limits<int>::max() / 512);
        validate(!beams.empty() && beams.size() < bound && connections.size() < bound &&
                     supports.size() < bound && limits.iterations > 0,
                 "invalid frame size or budget");
        for (const auto v : {limits.length, limits.angle, limits.force, limits.moment})
            validate(v > 0 && std::isfinite(v), "invalid frame tolerance");
        for (const auto& beam : beams)
            reference.push_back(beam.reference);
        current = reference;
        const auto count = 2 * beams.size();
        std::vector<int> parent(count);
        std::iota(parent.begin(), parent.end(), 0);
        const auto root = [&](int i) {
            while (parent[i] != i) {
                parent[i] = parent[parent[i]];
                i = parent[i];
            }
            return i;
        };
        bool dependent = false;
        for (const auto& pair : connections) {
            (void)weld(reference, reference, pair, Six::Zero(), limits.length);
            const int a = root(index(pair.left.point, beams.size()));
            const int b = root(index(pair.right.point, beams.size()));
            dependent |= a == b;
            parent[a] = b;
        }
        free.assign(count, 0);
        std::vector<int> anchors(count, -1);
        for (const auto& p : fixed) {
            check_frame(p.target);
            const int i = index(p.point, beams.size());
            int& anchor = anchors[root(i)];
            if (anchor != -1) {
                const auto& origin = endpoint(reference, anchor);
                const auto& target = endpoint(current, anchor);
                const auto& here = endpoint(reference, i);
                const Mat rot = target.axes * origin.axes.transpose();
                validate(
                    (p.target.position - target.position - rot * (here.position - origin.position))
                                .stableNorm() <= limits.length &&
                        (p.target.axes - rot * here.axes).norm() <= limits.angle,
                    "contradictory supports");
                dependent = true;
            }
            anchor = i;
            free[i] = -1;
            endpoint(current, i) = p.target;
        }
        validate(!dependent, "dependent constraints");
        for (auto& n : free)
            if (n != -1) {
                n = unknowns;
                unknowns += 6;
            }
        for (const auto& s : supports) {
            (void)index(s.point, beams.size());
            check_frame(s.target);
            constitutive(s.stiffness, false);
            constitutive(s.damping, false);
            validate(s.relative_velocity.allFinite(), "invalid support velocity");
        }
        for (const auto& load : loads)
            (void)index(load.mount.point, beams.size());
    }
};

struct State {
    std::vector<Member> members;
    Vector lambda;
};
struct Equations {
    Vector residual;
    Entries entries;
    std::vector<Six> prescribed, supports;
    Six maximum;
    double norm;
};

Equations assemble(const System& s, State& state) {
    Equations eq{};
    auto& members = state.members;
    eq.residual = Vector::Zero(s.unknowns + state.lambda.size());
    std::vector<Six> balance(members.size() * 2, Six::Zero());
    const auto add = [&](int row, int col, const Matrix& block) {
        if (row < 0 || col < 0)
            return;
        feasible(block.allFinite());
        for (int i = 0; i < 6; ++i)
            for (int j = 0; j < 6; ++j)
                if (block(i, j) != 0)
                    eq.entries.emplace_back(row + i, col + j, block(i, j));
    };
    const auto scatter = [&](int p, int q, const Eigen::Vector<double, 12>& force,
                             const Eigen::Matrix<double, 12, 12>& tangent) {
        balance[p] += force.head<6>();
        balance[q] += force.tail<6>();
        add(s.free[p], s.free[p], tangent.topLeftCorner<6, 6>());
        add(s.free[p], s.free[q], tangent.topRightCorner<6, 6>());
        add(s.free[q], s.free[p], tangent.bottomLeftCorner<6, 6>());
        add(s.free[q], s.free[q], tangent.bottomRightCorner<6, 6>());
    };
    for (std::size_t i = 0; i < members.size(); ++i) {
        const auto r = beam_response(s.beams[i], members[i]);
        const int p = 2 * static_cast<int>(i);
        scatter(p, p + 1, r.internal, r.tangent);
    }
    const auto lookup = [&](EndPoint p) { return index(p, members.size()); };
    for (const auto& load : s.loads) {
        const int p = lookup(load.mount.point);
        const auto& f = endpoint(members, p);
        const Six w = pull_back(f, load.mount.offset, load.wrench);
        balance[p] -= w;
        Matrix k = Matrix::Zero();
        k.bottomRightCorner<3, 3>() =
            -skew(load.wrench.head<3>()) * skew(f.axes * load.mount.offset) - skew(w.tail<3>()) / 2;
        add(s.free[p], s.free[p], k);
    }
    for (const auto& support : s.supports) {
        const int p = lookup(support.point);
        const auto& target = support.target;
        const auto& f = endpoint(members, p);
        // A spring senses the same position/rotation gap as a weld to ground.
        const std::array<Member, 2> rest{{{target, target}, {target, target}}};
        const std::array<Member, 2> pair{{{f, f}, {target, target}}};
        const Weld tie{{{0, End::Start}, Vec::Zero()}, {{1, End::Start}, Vec::Zero()}};
        feasible((f.axes.transpose() * target.axes).trace() > 1);
        const Six gap = weld(rest, pair, tie, Six::Zero(), 0).gap;
        const Six stress = support.stiffness * gap;
        const auto spring = weld(rest, pair, tie, stress, 0);
        const Matrix j = spring.jacobian.leftCols<6>();
        const Six viscous = support.damping * support.relative_velocity;
        const Six action = -j.transpose() * stress - viscous;
        balance[p] -= action;
        eq.supports.push_back(action);
        Matrix k = j.transpose() * support.stiffness * j + spring.tangent.topLeftCorner<6, 6>();
        k.bottomRightCorner<3, 3>() += skew(viscous.tail<3>()) / 2;
        add(s.free[p], s.free[p], k);
    }
    eq.norm = 0;
    for (std::size_t i = 0; i < s.connections.size(); ++i) {
        const auto& pair = s.connections[i];
        const int p = lookup(pair.left.point), q = lookup(pair.right.point);
        const int m = 6 * static_cast<int>(i);
        const int row = s.unknowns + m;
        const Six multiplier = state.lambda.segment<6>(m);
        const auto relative = [&](int id) -> Mat {
            const auto& ref = s.reference[static_cast<std::size_t>(id / 2)];
            return endpoint(members, id).axes *
                   (id % 2 == 0 ? ref.start : ref.finish).axes.transpose();
        };
        feasible((relative(p).transpose() * relative(q)).trace() > 1);
        const auto link = weld(s.reference, members, pair, multiplier, s.limits.length);
        scatter(p, q, link.jacobian.transpose() * multiplier, link.tangent);
        eq.residual.segment<6>(row) = link.gap;
        eq.norm = std::max({eq.norm, link.gap.head<3>().cwiseAbs().maxCoeff() / s.limits.length,
                            link.gap.tail<3>().cwiseAbs().maxCoeff() / s.limits.angle});
        const Matrix left = link.jacobian.leftCols<6>(), right = link.jacobian.rightCols<6>();
        add(row, s.free[p], left);
        add(row, s.free[q], right);
        add(s.free[p], row, left.transpose());
        add(s.free[q], row, right.transpose());
    }
    for (const auto& p : s.fixed)
        eq.prescribed.push_back(balance[lookup(p.point)]);
    eq.maximum.setZero();
    for (std::size_t i = 0; i < balance.size(); ++i) {
        feasible(balance[i].allFinite());
        if (s.free[i] >= 0) {
            eq.maximum = eq.maximum.cwiseMax(balance[i].cwiseAbs());
            eq.residual.segment<6>(s.free[i]) = balance[i];
        }
    }
    eq.norm = std::max({eq.norm, eq.maximum.head<3>().maxCoeff() / s.limits.force,
                        eq.maximum.tail<3>().maxCoeff() / s.limits.moment});
    feasible(std::isfinite(eq.norm));
    return eq;
}

Vector correction(const Equations& eq) {
    const auto n = eq.residual.size();
    if (n == 0)
        return {};
    Sparse matrix(n, n);
    matrix.setFromTriplets(eq.entries.begin(), eq.entries.end());
    feasible(matrix.coeffs().allFinite());
    Eigen::SparseLU<Sparse> factor;
    factor.compute(matrix);
    if (factor.info() != Eigen::Success)
        throw std::runtime_error("singular constrained frame");
    Vector delta = factor.solve(-eq.residual);
    if (factor.info() != Eigen::Success || !delta.allFinite())
        throw std::runtime_error("failed frame correction");
    return delta;
}
} // namespace

Equilibrium equilibrate(std::span<const Beam> beams, std::span<const Weld> connections,
                        std::span<const Prescribed> fixed, std::span<const Support> supports,
                        std::span<const Load> loads, Limits limits) {
    System system{beams, connections, fixed, supports, loads, limits, {}, {}, 0};
    State state;
    system.prepare(state.members);
    state.lambda = Vector::Zero(6 * static_cast<Eigen::Index>(connections.size()));
    auto eq = assemble(system, state);
    for (int step = 0;; ++step) {
        const auto delta = correction(eq);
        bool small = true;
        for (int i = 0; i < system.unknowns; i += 6)
            small = small && delta.segment<3>(i).cwiseAbs().maxCoeff() <= limits.length &&
                    delta.segment<3>(i + 3).cwiseAbs().maxCoeff() <= limits.angle;
        if (small && eq.norm <= 1) {
            Equilibrium result{std::move(state.members),
                               std::move(eq.prescribed),
                               std::move(eq.supports),
                               {},
                               eq.maximum,
                               step};
            for (Eigen::Index k = 0; k < state.lambda.size(); k += 6)
                result.welds.push_back(-state.lambda.segment<6>(k));
            return result;
        }
        if (step == limits.iterations)
            throw std::runtime_error("frame iteration limit");
        bool accepted = false;
        for (double alpha = 1; alpha >= 1.0 / 4096; alpha /= 2) {
            State trial = state;
            for (std::size_t i = 0; i < system.free.size(); ++i) {
                if (system.free[i] < 0)
                    continue;
                auto& f = endpoint(trial.members, static_cast<int>(i));
                f = advance(f, alpha * delta.segment<6>(system.free[i]));
            }
            trial.lambda += alpha * delta.tail(state.lambda.size());
            try {
                auto candidate = assemble(system, trial);
                if (candidate.norm < eq.norm * (1 - 1e-4 * alpha) || candidate.norm <= 1) {
                    state = std::move(trial);
                    eq = std::move(candidate);
                    accepted = true;
                    break;
                }
            } catch (const std::domain_error&) {
                // The candidate left the admissible rotation branch.
                continue;
            }
        }
        if (!accepted)
            throw std::runtime_error("frame line search exhausted");
    }
}
} // namespace uvlas::joints
