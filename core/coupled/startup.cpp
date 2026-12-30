#include "coupled/startup.hpp"

#include <Eigen/Geometry>
#include <Eigen/SparseLU>

#include <algorithm>
#include <cmath>
#include <limits>
#include <numbers>
#include <utility>

namespace uvlas::coupled {
namespace {
using Eigen::Index;
using numeric::Code;
void require(bool ok, Code reason = Code::InvalidInput) {
    if (!ok)
        throw reason;
}
void poll(std::stop_token stop) {
    require(!stop.stop_requested(), Code::Cancelled);
}
template <class Derived>
void validate(const Eigen::MatrixBase<Derived>& x, Index rows, Index cols = 1) {
    require(x.rows() == rows && x.cols() == cols);
    require(x.allFinite(), Code::Nonfinite);
}
void scale(const Vector& s, Index rows) {
    validate(s, rows);
    require((s.array() > 0).all());
}
Vector residual(const Vector& r, const Vector& s, double tolerance, Code failure) {
    validate(r, s.size());
    Vector result = r.cwiseQuotient(s);
    require(result.allFinite(), Code::Nonfinite);
    require((result.array().abs() <= tolerance).all(), failure);
    return result;
}
Index size_of(const StartupBlock& b, const Scales& s, StartupLimits limits) {
    const Index n = b.mass.rows(), m = b.bound.rows(), c = b.constraint.rows();
    require(limits.max_unknowns >= 0 && limits.max_transport_entries >= 0);
    // Check the dense local matrix and all stacked offsets before forming them.
    const auto cap =
        std::min<numeric::Index>(limits.max_unknowns, std::numeric_limits<Index>::max());
    require(n <= cap && m <= cap - n && c <= cap - n - m, Code::ResourceExceeded);
    const auto size = n + m + c;
    if (size != 0)
        require(size <=
                    std::numeric_limits<Index>::max() / static_cast<Index>(sizeof(double)) / size,
                Code::ResourceExceeded);
    validate(b.mass, n, n);
    validate(b.noncirculatory, n, m);
    validate(b.constraint, c, n);
    validate(b.velocity_derivative, m, n);
    validate(b.bound, m, m);
    validate(b.applied, n);
    validate(b.direct, m);
    validate(b.constraint_rhs, c);
    validate(b.circulation, m);
    scale(s.force, n);
    scale(s.flow_rate, m);
    scale(s.acceleration, c);
    scale(s.flow, m);
    scale(s.length, c);
    scale(s.velocity, c);
    residual(b.nonpenetration, s.flow, 1e-11, Code::InvalidInput);
    residual(b.position_error, s.length, 1e-11, Code::InvalidInput);
    residual(b.velocity_error, s.velocity, 1e-11, Code::InvalidInput);
    return size;
}
Vector age_rate(const Matrix& values, const Vector& times, Index i, double ratio) {
    // Derivative of the quadratic interpolant at row 1 (middle of
    // the first triple), or at the downstream end for later rows.
    const Index k = std::max<Index>(i, 2);
    const double h = times[k - 1] - times[k - 2], j = times[k] - times[k - 1];
    require(h > 0 && j > 0);
    require(std::max(h / j, j / h) <= ratio, Code::Unsupported);
    const auto left = (values.col(k - 1) - values.col(k - 2)) / h;
    const auto right = (values.col(k) - values.col(k - 1)) / j;
    const double weight = (i == 1 ? h : j) / (h + j);
    if (i == 1)
        return left + weight * (right - left);
    return right + weight * (right - left);
}
double traced(TrailingTrace trace, const Vector& gamma) {
    require(trace.panel >= 0 && trace.panel < gamma.size() &&
            (trace.sign == 1 || trace.sign == -1));
    return gamma[trace.panel] * trace.sign;
}
void age_terms(StartupSolution& result, const Vector& gamma, const AgeWindow& age,
               const Vector& velocity, StartupLimits limits, std::stop_token stop) {
    const Index m = result.known_rate.size();
    const auto rows = age.ages.size();
    require(rows >= 3 && age.ages[0] == 0 && age.ages.allFinite());
    require(std::isfinite(age.max_step_ratio) && age.max_step_ratio >= 1);
    const auto x = age.position.rows(), mu = age.strength.rows();
    require(x > 0 && x % 3 == 0 && mu > 0);
    require(x <= limits.max_transport_entries / (rows - 1) &&
                mu <= limits.max_transport_entries / (rows - 1) - x,
            Code::ResourceExceeded);
    validate(age.position, x, rows);
    validate(age.strength, mu, rows);
    validate(age.position_derivative, m, x * (rows - 1));
    validate(age.strength_derivative, m, mu * (rows - 1));
    validate(age.front, m, mu);
    require(std::cmp_equal(age.trace.size(), mu));
    validate(velocity, x * (rows - 1));
    result.source = Source::Age;
    for (Index i = 0; i < mu; ++i) {
        const auto trace = age.trace[static_cast<std::size_t>(i)];
        require(age.strength(i, 0) == traced(trace, gamma));
        result.rate_operator.col(trace.panel) += trace.sign * age.front.col(i);
    }
    for (Index i = 1; i < rows; ++i) {
        poll(stop);
        const Vector dx = velocity.segment((i - 1) * x, x) -
                          age_rate(age.position, age.ages, i, age.max_step_ratio);
        const Vector dmu = -age_rate(age.strength, age.ages, i, age.max_step_ratio);
        result.known_rate += age.position_derivative.middleCols((i - 1) * x, x) * dx;
        result.known_rate += age.strength_derivative.middleCols((i - 1) * mu, mu) * dmu;
    }
}
double birth_flux(const BirthSample& point, double circulation, const Eigen::Vector3d& fluid) {
    validate(point.separation, 3);
    validate(point.weighted_edge, 3);
    validate(point.structural_velocity, 3);
    validate(point.normal, 3);
    require(std::isfinite(point.radius), Code::Nonfinite);
    require(point.radius > 0);
    const double length = std::max(point.radius, point.separation.cwiseAbs().maxCoeff());
    const Eigen::Vector3d r = point.separation / length;
    const double e = point.radius / length;
    const double rr = r.squaredNorm(), ee = e * e;
    const double d = rr + ee;
    const Eigen::Vector3d area_rate =
        (fluid - point.structural_velocity).cross(point.weighted_edge);
    const Eigen::Vector3d kernel = (rr - 2 * ee) * area_rate - 3 * r * r.dot(area_rate);
    const double numerator = point.normal.dot(kernel) * circulation;
    const double value =
        numerator / (4 * std::numbers::pi * d * d * std::sqrt(d)) / length / length / length;
    require(std::isfinite(value), Code::Nonfinite);
    require(value != 0 || numerator == 0, Code::PrecisionUnresolved);
    return value;
}
void material_terms(StartupSolution& result, const Vector& gamma, const GrowingWake& wake,
                    const Vector& velocity, std::stop_token stop) {
    const auto n = wake.position_derivative.cols(), m = result.known_rate.size();
    require(n > 0 && n % 3 == 0 && !wake.boundary.empty());
    require(velocity.size() >= n && (velocity.size() - n) % 3 == 0 &&
            std::cmp_equal(wake.boundary.size(), (velocity.size() - n) / 3));
    validate(wake.position_derivative, m, n);
    result.source = Source::Material;
    result.known_rate += wake.position_derivative * velocity.head(n);
    Index j = n;
    for (const auto& sample : wake.boundary) {
        poll(stop);
        require(sample.target >= 0 && sample.target < m);
        result.known_rate[sample.target] +=
            birth_flux(sample, traced(sample.trace, gamma), velocity.segment<3>(j));
        j += 3;
    }
}
Vector solve(const StartupBlock& b, const StartupSolution& out, Index size, std::stop_token stop) {
    const auto n = b.mass.rows(), m = b.bound.rows(), c = b.constraint.rows();
    if (size == 0)
        return {};
    Matrix block = Matrix::Zero(size, size);
    block.topLeftCorner(n, n) = b.mass;
    block.block(0, n, n, m) = -b.noncirculatory;
    block.topRightCorner(n, c) = b.constraint.transpose();
    block.block(n, 0, m, n) = b.velocity_derivative;
    block.block(n, n, m, m) = out.rate_operator;
    block.bottomLeftCorner(c, n) = b.constraint;
    Vector rhs(size);
    rhs.head(n) = b.applied;
    rhs.segment(n, m) = -out.known_rate;
    rhs.tail(c) = b.constraint_rhs;
    using Sparse = Eigen::SparseMatrix<double, Eigen::ColMajor, numeric::Index>;
    Sparse sparse = block.sparseView();
    sparse.makeCompressed();
    Eigen::SparseLU<Sparse, Eigen::COLAMDOrdering<numeric::Index>> lu;
    poll(stop);
    lu.compute(sparse);
    require(lu.info() == Eigen::Success, Code::FactorizationFailed);
    poll(stop);
    Vector answer = lu.solve(rhs);
    require(lu.info() == Eigen::Success, Code::LinearUnconverged);
    validate(answer, size);
    return answer;
}
StartupSolution finish(const StartupBlock& b, const Scales& scales, StartupSolution result,
                       Index size, std::stop_token stop) {
    const auto n = b.mass.rows(), m = b.bound.rows(), c = b.constraint.rows();
    validate(result.rate_operator, m, m);
    validate(result.known_rate, m);
    const auto x = solve(b, result, size, stop);
    result.acceleration = x.head(n);
    result.circulation_rate = x.segment(n, m);
    result.reaction = x.tail(c);
    // Check the original physical equations independently of the sparse assembly.
    result.scaled_force_error =
        residual(b.mass * result.acceleration - b.noncirculatory * result.circulation_rate +
                     b.constraint.transpose() * result.reaction - b.applied,
                 scales.force, 1e-10, Code::LinearUnconverged);
    result.scaled_flow_rate_error =
        residual(b.velocity_derivative * result.acceleration +
                     result.rate_operator * result.circulation_rate + result.known_rate,
                 scales.flow_rate, 1e-11, Code::LinearUnconverged);
    result.scaled_acceleration_error =
        residual(b.constraint * result.acceleration - b.constraint_rhs, scales.acceleration, 1e-11,
                 Code::LinearUnconverged);
    poll(stop);
    return result;
}
} // namespace
numeric::Result<StartupSolution> solve_startup(const StartupBlock& b, const Scales& scales,
                                               const InitialWake& wake, const Transport& transport,
                                               StartupLimits limits,
                                               std::stop_token stop) noexcept {
    try {
        poll(stop);
        const auto size = size_of(b, scales, limits);
        auto free = std::get_if<Free>(&transport);
        const auto& velocity =
            free ? free->known_and_induced : std::get<Prescribed>(transport).velocity;
        require(velocity.size() <= limits.max_transport_entries, Code::ResourceExceeded);
        require(velocity.allFinite(), Code::Nonfinite);
        StartupSolution result{Source::Empty,
                               free ? Policy::Free : Policy::Prescribed,
                               {},
                               {},
                               {},
                               b.bound,
                               b.direct,
                               {},
                               {},
                               {}};
        if (const auto* age = std::get_if<AgeWindow>(&wake)) {
            age_terms(result, b.circulation, *age, velocity, limits, stop);
        } else if (const auto* growth = std::get_if<GrowingWake>(&wake)) {
            material_terms(result, b.circulation, *growth, velocity, stop);
        } else {
            require(std::holds_alternative<EmptyWake>(wake) && velocity.size() == 0 &&
                    b.circulation.isZero(0));
        }
        return finish(b, scales, std::move(result), size, stop);
    } catch (Code code) {
        return std::unexpected(numeric::Failure(code, "J1 startup"));
    } catch (const std::bad_alloc&) {
        return std::unexpected(numeric::Failure(Code::ResourceExceeded, "J1 startup"));
    } catch (...) {
        return std::unexpected(numeric::Failure(Code::FactorizationFailed, "J1 startup"));
    }
}
numeric::Result<StartupSolution>
j1::initial::solve_retained_block(Source source, Policy policy, const StartupBlock& b,
                                  const Scales& scales, StartupLimits limits,
                                  std::stop_token stop) noexcept try {
    poll(stop);
    require(
        (source == Source::Age || source == Source::Material) &&
        (policy == Policy::Prescribed || (source == Source::Material && policy == Policy::Free)));
    const auto size = size_of(b, scales, limits);
    return finish(b, scales, {source, policy, {}, {}, {}, b.bound, b.direct, {}, {}, {}}, size,
                  stop);
} catch (Code code) {
    return std::unexpected(numeric::Failure(code, "J1 retained"));
} catch (const std::bad_alloc&) {
    return std::unexpected(numeric::Failure(Code::ResourceExceeded, "J1 retained"));
} catch (...) {
    return std::unexpected(numeric::Failure(Code::FactorizationFailed, "J1 retained"));
}
} // namespace uvlas::coupled
