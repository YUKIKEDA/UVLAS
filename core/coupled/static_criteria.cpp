#include "coupled/static_criteria.hpp"

#include <algorithm>
#include <cmath>

namespace uvlas::coupled::j1::detail {
namespace {
using Q = structure::Rational;
using numeric::Code;
using numeric::Failure;
Q force(const NewtonLimits& options, std::size_t axis) {
    return options.criteria ? options.criteria->force.at(axis) : Q(options.force_scale);
}
struct Interval {
    Q value, width;
};
Interval decode(const aero::detail::P1Enclosure& x) {
    if (!std::isfinite(x.center.hi) || !std::isfinite(x.center.lo) || !std::isfinite(x.radius))
        throw Failure(Code::Nonfinite, "j1.newton.load");
    if (x.radius < 0 || x.exponent < -32768 || x.exponent > 32768)
        throw Failure(Code::PrecisionUnresolved, "j1.newton.load");
    const structure::shell::PlateInteger p = structure::shell::PlateInteger(1)
                                             << static_cast<unsigned>(std::abs(x.exponent));
    const Q scale = x.exponent < 0 ? Q(1, p) : Q(p);
    return {scale * (Q(x.center.hi) + Q(x.center.lo)), scale * Q(x.radius)};
}
} // namespace
Q allowance(const State& s, std::size_t i, const NewtonLimits& options) {
    const auto row = i / 3, k = i % 3;
    const auto f = force(options, k);
    Q cap = f * Q(options.force_relative);
    if (!options.criteria)
        return cap;
    const auto& c = *options.criteria;
    // J^T(f_int - b)=0. The same absolute chart transport bounds b
    // and the original residual. Cancellation cannot enlarge this RHS.
    const Q lower = abs(s.applied.at(row)[k]) - s.free_width.at(row)[k];
    const Q bound = c.absolute * f + c.relative * std::max(Q(0), lower);
    return std::min(cap, bound);
}
bool balanced(const State& s, const NewtonLimits& options) {
    for (std::size_t i = 0; i < s.dual.free_force.size(); ++i)
        for (unsigned k = 0; k < 3; ++k) {
            const Q upper = abs(s.dual.free_force[i][k]) + s.free_width.at(i)[k];
            if (upper > allowance(s, 3 * i + k, options))
                return false;
        }
    if (options.criteria)
        for (const auto& row : s.wing.rows) {
            const auto r = decode(row.residual);
            if ((abs(r.value) + r.width) * 100000000000LL > options.criteria->nonpenetration)
                throw Failure(Code::PrecisionUnresolved, "j1.newton.nonpenetration");
        }
    return true;
}
numeric::KrylovVector scales(const State& s, const NewtonLimits& options) {
    numeric::KrylovVector result(3 * s.dual.free_force.size(), options.force_scale);
    if (!options.criteria)
        return result;
    for (std::size_t i = 0; i < result.size(); ++i) {
        // Maintain the 1/20 inexact Newton target using the tighter
        // tolerance of each original row. Recheck zero-budget rows
        // exactly at acceptance, as Krylov requires positive scales.
        const Q bound = allowance(s, i, options);
        const Q scale = bound == 0 ? force(options, i % 3) : Q(bound / Q(options.force_relative));
        double d = scale.convert_to<double>();
        if (!std::isfinite(d))
            throw Failure(Code::PrecisionUnresolved, "j1.newton.scale");
        if (Q(d) > scale)
            d = std::nextafter(d, 0.);
        if (d <= 0)
            throw Failure(Code::PrecisionUnresolved, "j1.newton.scale");
        result[i] = d;
    }
    return result;
}
bool transport_balanced(const AgeBalance& age, const TransportCriteria& criteria) {
    if (age.width.size() != age.residual.size())
        throw Failure(Code::InvalidInput, "j1.transport.shape");
    for (std::size_t j = 0; j < age.residual.size(); ++j)
        for (unsigned k = 0; k < 3; ++k)
            if (age.width[j][k] < 0 ||
                abs(age.residual[j][k]) + age.width[j][k] > criteria.tolerance[k])
                return false;
    return true;
}
Q transport_search_limit(const TransportCriteria& criteria, std::size_t axis,
                         const NewtonLimits& options) {
    // Krylov needs a positive scale, including when the final original
    // residual is required to vanish exactly. Only the search uses this.
    const auto& limit = criteria.tolerance.at(axis);
    return limit == 0 ? Q(criteria.scale[axis] * Q(options.force_relative)) : limit;
}
Q correction(const numeric::Correction& step, const NewtonLimits& options,
             std::size_t plate_entries, const structure::PgTriple& wake_position) {
    if (plate_entries > step.value.size() || plate_entries % 3 || step.value.size() % 3)
        throw Failure(Code::InvalidInput, "j1.correction.shape");
    Q maximum = 0;
    for (std::size_t i = 0; i < step.value.size(); ++i) {
        const Q scale = i >= plate_entries ? wake_position[i % 3]
                        : options.criteria ? options.criteria->position[i % 3]
                                           : Q(options.length_scale);
        const Q ratio = abs(Q(step.value[i]) + Q(step.low.at(i))) / scale;
        maximum = std::max(maximum, ratio);
    }
    return maximum;
}
Q observation(const State& a, const State& b, const NewtonLimits& options) {
    Q maximum = 0;
    for (unsigned i = 0; i < 3; ++i) {
        const auto f = decode(a.wing.force[i]);
        const auto g = decode(b.wing.force[i]);
        const Q ratio = (abs(f.value - g.value) + f.width + g.width) / force(options, i);
        maximum = std::max(maximum, ratio);
    }
    return maximum;
}
} // namespace uvlas::coupled::j1::detail
