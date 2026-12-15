#include "beam_reference_log.hpp"

#include "pg_rank_storage.hpp"
#include "pg_reference_polynomials.hpp"

#include <algorithm>
#include <limits>

namespace uvlas::structure::detail {
namespace {
using core::FailureCode;
using R = ExactRational;
using Integer = RankInteger<768>;
constexpr auto grid_bits = 144U;
constexpr auto endpoint_bits = 384U;

struct Interval {
    Integer lower, upper;
};
using Vector = std::array<Interval, 3>;

template <class Word>
Word rounded_down(const Word& numerator, const Word& denominator) {
    const Word quotient = numerator / denominator;
    return numerator < 0 && numerator % denominator != 0 ? Word{quotient - 1} : quotient;
}

Interval endpoints(Integer lower, Integer upper) {
    if (rank_bits(lower) > endpoint_bits || rank_bits(upper) > endpoint_bits)
        partition_fail(FailureCode::ResourceExceeded);
    return {std::move(lower), std::move(upper)};
}

struct Intervals {
    using Value = Interval;
    ReferenceArithmetic& exact;
    const Integer grid{Integer{1} << grid_bits};

    Interval ratio(const Integer& n, const Integer& d = Integer{1}) {
        exact.charge();
        const Integer scaled = n * grid;
        return endpoints(rounded_down(scaled, d), -rounded_down(-scaled, d));
    }
    Interval exact_interval(const R& x) {
        if (x.numerator_bits() <= 768U - grid_bits && x.denominator_bits() <= 768U) {
            const auto p = rank_fraction<Integer>(x);
            return ratio(p.numerator, p.denominator);
        }
        // Composing exact rotations across a restart can grow the fraction
        // without growing its value. Only the conversion needs wider words.
        constexpr unsigned bits = std::numeric_limits<RankCell>::digits;
        if (x.numerator_bits() > bits - grid_bits || x.denominator_bits() > bits)
            partition_fail(FailureCode::ResourceExceeded);
        exact.charge();
        const auto p = rank_fraction<RankCell>(x);
        const RankCell scaled = p.numerator * RankCell{grid};
        const auto lo = rounded_down(scaled, p.denominator);
        const auto hi = -rounded_down(-scaled, p.denominator);
        if (rank_bits(lo) > endpoint_bits || rank_bits(hi) > endpoint_bits)
            partition_fail(FailureCode::ResourceExceeded);
        return {Integer{lo}, Integer{hi}};
    }
    Interval add(const Interval& a, const Interval& b) {
        exact.charge();
        return endpoints(a.lower + b.lower, a.upper + b.upper);
    }
    Interval subtract(const Interval& a, const Interval& b) {
        exact.charge();
        return endpoints(a.lower - b.upper, a.upper - b.lower);
    }
    Interval multiply(const Interval& a, const Interval& b) {
        exact.charge(4);
        const std::array<Integer, 4> corners{a.lower * b.lower, a.lower * b.upper,
                                             a.upper * b.lower, a.upper * b.upper};
        const auto [lo, hi] = std::ranges::minmax_element(corners);
        return endpoints(rounded_down(*lo, grid), -rounded_down(-*hi, grid));
    }
    Interval divide(const Interval& a, const Interval& b) {
        if (b.lower <= 0)
            partition_fail(FailureCode::PrecisionUnresolved);
        const std::array corners{ratio(a.lower, b.lower), ratio(a.lower, b.upper),
                                 ratio(a.upper, b.lower), ratio(a.upper, b.upper)};
        Integer lo = corners.front().lower, hi = corners.front().upper;
        for (const auto& corner : corners) {
            lo = std::min(lo, corner.lower);
            hi = std::max(hi, corner.upper);
        }
        return {lo, hi};
    }
    Interval sqrt(const Interval& x) {
        exact.charge(2);
        if (x.lower < 0)
            partition_fail(FailureCode::PrecisionUnresolved);
        const Integer lo = boost::multiprecision::sqrt(Integer{x.lower * grid});
        const Integer h = x.upper * grid;
        const Integer hi = boost::multiprecision::sqrt(h);
        return endpoints(lo, hi * hi == h ? hi : Integer{hi + 1});
    }
    Interval absolute(const Interval& x) {
        exact.charge();
        if (x.lower >= 0)
            return x;
        if (x.upper <= 0)
            return {-x.upper, -x.lower};
        return {Integer{0}, std::max(Integer{-x.lower}, x.upper)};
    }
    Interval square(const Interval& x) {
        const auto magnitude = absolute(x);
        return multiply(magnitude, magnitude);
    }
    Interval widen(const Interval& x) {
        exact.charge();
        return endpoints(x.lower - 1, x.upper + 1);
    }
    [[nodiscard]] const Integer& upper(const Interval& x) const {
        return x.upper;
    }
    Integer limit(int n, int d) {
        return ratio(n, d).lower;
    }
    Interval widen_series(const Interval& x, const Interval&) {
        return widen(x);
    }
    BeamLogInterval materialize(const Interval& x) {
        exact.charge(2);
        return {rank_materialize_dyadic(x.lower, grid_bits, exact.leaf_limits, exact.plan),
                rank_materialize_dyadic(x.upper, grid_bits, exact.leaf_limits, exact.plan)};
    }
    Vector cross(const Vector& a, const Vector& b) {
        Vector out;
        for (std::size_t i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            out[i] = subtract(multiply(a[j], b[k]), multiply(a[k], b[j]));
        }
        return out;
    }
    Interval norm_squared(const Vector& x) {
        return add(add(square(x[0]), square(x[1])), square(x[2]));
    }
};

std::pair<BeamMatrix3, BeamVector>
relative(const BeamReferenceFrame& first, const BeamReferenceFrame& last, ReferenceArithmetic& m) {
    BeamMatrix3 rotation;
    BeamVector displacement, origin;
    for (std::size_t k = 0; k < 3; ++k)
        displacement[k] = m.sub(last.origin_metres[k], first.origin_metres[k]);
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t k = 0; k < 3; ++k) {
            const auto& basis = first.rotation[k * 3 + i];
            origin[i] = m.add(origin[i], m.mul(basis, displacement[k]));
            for (std::size_t j = 0; j < 3; ++j)
                rotation[i * 3 + j] =
                    m.add(rotation[i * 3 + j], m.mul(basis, last.rotation[k * 3 + j]));
        }
    return {std::move(rotation), std::move(origin)};
}

std::pair<Interval, Vector> quaternion(const BeamMatrix3& rotation, Intervals& m) {
    auto& exact = m.exact;
    const auto one = exact.constant("1"), two = exact.constant("2");
    const auto trace = exact.add(exact.add(rotation[0], rotation[4]), rotation[8]);
    std::array<R, 4> radicands{exact.add(one, trace)};
    for (std::size_t i = 0; i < 3; ++i)
        radicands[i + 1] = exact.add(one, exact.sub(exact.mul(two, rotation[i * 4]), trace));
    std::size_t pivot = 0;
    for (std::size_t i = 1; i < 4; ++i)
        if (exact.compare(radicands[i], radicands[pivot]) > 0)
            pivot = i;
    const auto root = m.sqrt(m.exact_interval(radicands[pivot]));
    const auto denominator = m.multiply(m.ratio(2), root);
    auto axial = [&](std::size_t i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        return exact.sub(rotation[k * 3 + j], rotation[j * 3 + k]);
    };

    Vector axis;
    if (pivot == 0) {
        for (std::size_t i = 0; i < 3; ++i)
            axis[i] = m.divide(m.exact_interval(axial(i)), denominator);
        return {m.multiply(m.ratio(1, 2), root), axis};
    }

    const auto i = pivot - 1, j = (i + 1) % 3, k = (i + 2) % 3;
    const auto w_numerator = axial(i);
    if (w_numerator.sign() == 0)
        partition_fail(FailureCode::ChartSingular);
    const auto sign = w_numerator.sign();
    axis[i] = m.multiply(m.ratio(sign, 2), root);
    for (auto index : {j, k}) {
        const auto summed = exact.add(rotation[i * 3 + index], rotation[index * 3 + i]);
        axis[index] = m.multiply(m.ratio(sign), m.divide(m.exact_interval(summed), denominator));
    }
    return {m.divide(m.exact_interval(exact.abs(w_numerator)), denominator), axis};
}

void check_log_cut(const Interval& real, Intervals& m) {
    // Principal angle < pi - 1/10000 iff quaternion scalar > sin(1/20000).
    // Alternating Taylor terms through degree 11 leave less than one grid unit.
    Interval threshold;
    Integer factorial{1}, power{20000};
    for (unsigned k = 0; k < 6; ++k) {
        threshold = m.add(threshold, m.ratio(k % 2 == 0 ? 1 : -1, power * factorial));
        factorial *= (2 * k + 2) * (2 * k + 3);
        power *= 400000000;
    }
    threshold = m.widen(threshold);
    if (real.upper <= threshold.lower)
        partition_fail(FailureCode::ChartSingular);
    if (real.lower <= threshold.upper)
        partition_fail(FailureCode::PrecisionUnresolved);
}

template <class M>
auto angular_log(const typename M::Value& real, const std::array<typename M::Value, 3>& imaginary,
                 M& m) -> std::array<typename M::Value, 3> {
    const auto sum = m.add(m.ratio(1), real);
    const auto d = m.add(sum, m.sqrt(m.multiply(m.ratio(2), sum)));
    const auto x = m.divide(m.norm_squared(imaginary), m.square(d));
    if (m.upper(x) > m.limit(181, 1000))
        partition_fail(FailureCode::PrecisionUnresolved);
    // atan(sqrt(x))/sqrt(x) on [0,.181], 80 terms, exact alternating tail < 2^-144.
    typename M::Value f;
    for (int k = 79; k >= 0; --k)
        f = m.add(m.ratio(k % 2 == 0 ? 1 : -1, 2 * k + 1), m.multiply(x, f));
    const auto scale = m.divide(m.multiply(m.ratio(8), m.widen_series(f, x)), d);
    return {m.multiply(scale, imaginary[0]), m.multiply(scale, imaginary[1]),
            m.multiply(scale, imaginary[2])};
}

template <class M>
auto translation_log(const std::array<typename M::Value, 3>& displacement,
                     const std::array<typename M::Value, 3>& omega, M& m)
    -> std::array<typename M::Value, 3> {
    const auto x = m.multiply(m.norm_squared(omega), m.ratio(1, 20));
    if (m.upper(x) > m.limit(1, 1))
        partition_fail(FailureCode::PrecisionUnresolved);
    // x = theta^2/20. These sinc and correction series have 28 fixed terms.
    // Their alternating tails at x <= 1 are each smaller than 2^-144.
    Integer power{1}, factorial{1};
    std::array<typename M::Value, 28> sinc, derivative;
    for (std::size_t k = 0; k < sinc.size(); ++k) {
        const auto sign = k % 2 == 0 ? 1 : -1;
        const auto next = (2 * k + 2) * (2 * k + 3);
        sinc[k] = m.ratio(power * sign, factorial);
        derivative[k] = m.ratio(power * sign * (2 * k + 2), factorial * next);
        power *= 5;
        factorial *= next;
    }
    typename M::Value s, b;
    for (std::size_t k = sinc.size(); k > 0; --k) {
        s = m.add(sinc[k - 1], m.multiply(x, s));
        b = m.add(derivative[k - 1], m.multiply(x, b));
    }
    const auto coefficient =
        m.divide(m.widen_series(b, x), m.multiply(m.ratio(4), m.widen_series(s, x)));
    const auto cross_once = m.cross(omega, displacement);
    const auto cross_twice = m.cross(omega, cross_once);
    std::array<typename M::Value, 3> twist;
    for (std::size_t i = 0; i < 3; ++i)
        twist[i] = m.add(m.subtract(displacement[i], m.multiply(m.ratio(1, 2), cross_once[i])),
                         m.multiply(coefficient, cross_twice[i]));
    return twist;
}

struct LogJet {
    Interval value, slope, curvature;
};

template <bool SecondOrder>
struct LogJetIntervals {
    using Value = LogJet;
    using JetVector = std::array<LogJet, 3>;
    Intervals& base;

    LogJet ratio(const Integer& n, const Integer& d = Integer{1}) {
        return {base.ratio(n, d), {}, {}};
    }
    [[nodiscard]] const Integer& upper(const LogJet& x) const {
        return x.value.upper;
    }
    Integer limit(int n, int d) {
        return base.limit(n, d);
    }
    LogJet add(const LogJet& a, const LogJet& b) {
        LogJet result{base.add(a.value, b.value), base.add(a.slope, b.slope), {}};
        if constexpr (SecondOrder)
            result.curvature = base.add(a.curvature, b.curvature);
        return result;
    }
    LogJet subtract(const LogJet& a, const LogJet& b) {
        LogJet result{base.subtract(a.value, b.value), base.subtract(a.slope, b.slope), {}};
        if constexpr (SecondOrder)
            result.curvature = base.subtract(a.curvature, b.curvature);
        return result;
    }
    Interval twice_product(const Interval& a, const Interval& b) {
        const auto product = base.multiply(a, b);
        return base.add(product, product);
    }
    LogJet multiply(const LogJet& a, const LogJet& b) {
        LogJet result{base.multiply(a.value, b.value),
                      base.add(base.multiply(a.slope, b.value), base.multiply(a.value, b.slope)),
                      {}};
        if constexpr (SecondOrder)
            result.curvature = base.add(
                base.add(base.multiply(a.curvature, b.value), base.multiply(a.value, b.curvature)),
                twice_product(a.slope, b.slope));
        return result;
    }
    LogJet divide(const LogJet& a, const LogJet& b) {
        const auto value = base.divide(a.value, b.value);
        const auto slope =
            base.divide(base.subtract(a.slope, base.multiply(value, b.slope)), b.value);
        LogJet result{value, slope, {}};
        if constexpr (SecondOrder)
            result.curvature = base.divide(
                base.subtract(base.subtract(a.curvature, base.multiply(value, b.curvature)),
                              twice_product(slope, b.slope)),
                b.value);
        return result;
    }
    LogJet square(const LogJet& x) {
        LogJet result{base.square(x.value),
                      base.multiply(base.ratio(2), base.multiply(x.value, x.slope)),
                      {}};
        if constexpr (SecondOrder)
            result.curvature =
                base.add(twice_product(x.value, x.curvature), twice_product(x.slope, x.slope));
        return result;
    }
    LogJet sqrt(const LogJet& x) {
        const auto value = base.sqrt(x.value);
        const auto twice = base.multiply(base.ratio(2), value);
        const auto slope = base.divide(x.slope, twice);
        LogJet result{value, slope, {}};
        if constexpr (SecondOrder)
            result.curvature =
                base.divide(base.subtract(x.curvature, twice_product(slope, slope)), twice);
        return result;
    }
    LogJet norm_squared(const JetVector& x) {
        return add(add(square(x[0]), square(x[1])), square(x[2]));
    }
    JetVector cross(const JetVector& a, const JetVector& b) {
        JetVector out;
        for (std::size_t i = 0; i < 3; ++i) {
            const std::size_t j = (i + 1) % 3, k = (i + 2) % 3;
            out[i] = subtract(multiply(a[j], b[k]), multiply(a[k], b[j]));
        }
        return out;
    }
    LogJet widen_series(const LogJet& f, const LogJet& x) {
        const Interval unit_error{Integer{-1}, Integer{1}};
        LogJet result{
            base.widen(f.value), base.add(f.slope, base.multiply(x.slope, unit_error)), {}};
        if constexpr (SecondOrder)
            result.curvature =
                base.add(f.curvature, base.add(base.multiply(x.curvature, unit_error),
                                               base.multiply(base.square(x.slope), unit_error)));
        return result;
    }
};

Interval negate(const Interval& v) {
    return {-v.upper, -v.lower};
}

void check_width(const BeamLogInterval& interval, const R& width, ReferenceArithmetic& m) {
    if (m.compare(m.sub(interval.upper, interval.lower), width) > 0)
        partition_fail(FailureCode::PrecisionUnresolved);
}
} // namespace

core::Result<BeamReferenceLog>
qualify_beam_reference_log(const BeamReferenceFrame& first, const BeamReferenceFrame& last,
                           const ExactRational& material_length_metres,
                           const std::array<ExactRational, 2>& envelope_yz, BeamTubeShape shape,
                           const BeamLogPrecision& precision, const PgReferenceLimits& limits,
                           core::ResourcePlan& plan) noexcept {
    auto result = partition_entry([&]() -> core::Result<BeamReferenceLog> {
        ReferenceArithmetic exact{limits, plan};
        exact.admit(96);
        if (precision.maximum_translation_width_metres.sign() <= 0 ||
            precision.maximum_rotation_width_radians.sign() <= 0)
            partition_fail(FailureCode::InvalidInput);
        Intervals math{exact};
        const auto [rotation, displacement] = relative(first, last, exact);
        const auto [real, imaginary] = quaternion(rotation, math);
        check_log_cut(real, math);
        const auto omega = angular_log(real, imaginary, math);
        const Vector d{math.exact_interval(displacement[0]), math.exact_interval(displacement[1]),
                       math.exact_interval(displacement[2])};
        const auto tangent = translation_log(d, omega, math);
        const auto y = math.exact_interval(envelope_yz[0]), z = math.exact_interval(envelope_yz[1]);
        const auto numerator =
            math.subtract(tangent[0], math.add(math.multiply(math.absolute(omega[1]), z),
                                               math.multiply(math.absolute(omega[2]), y)));
        if (tangent[0].upper <= 0 || (shape == BeamTubeShape::Rectangle && numerator.upper <= 0))
            partition_fail(FailureCode::GeometryInvalid);
        if (numerator.lower <= 0)
            partition_fail(FailureCode::PrecisionUnresolved);

        BeamReferenceLog output;
        for (std::size_t i = 0; i < 3; ++i) {
            output.translation_metres[i] = math.materialize(tangent[i]);
            output.rotation_radians[i] = math.materialize(omega[i]);
            check_width(output.translation_metres[i], precision.maximum_translation_width_metres,
                        exact);
            check_width(output.rotation_radians[i], precision.maximum_rotation_width_radians,
                        exact);
        }
        output.tube_margin =
            math.materialize(math.divide(numerator, math.exact_interval(material_length_metres)));
        if (output.tube_margin.lower.sign() <= 0)
            partition_fail(FailureCode::PrecisionUnresolved);
        exact.cancel();
        output.work = exact.info();
        return output;
    });
    if (!result)
        result.error().operation = core::Operation::PrepareModel;
    return result;
}

core::Result<BeamReferenceLogColumns>
beam_reference_log_columns(const BeamReferenceFrame& first, const BeamReferenceFrame& last,
                           const PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    auto result = partition_entry([&]() -> core::Result<BeamReferenceLogColumns> {
        ReferenceArithmetic exact{limits, plan};
        exact.admit(256);
        Intervals math{exact};
        LogJetIntervals<false> dual{math};
        const auto [rotation, position] = relative(first, last, exact);
        const auto [w, axis] = quaternion(rotation, math);
        check_log_cut(w, math);
        const Vector d{math.exact_interval(position[0]), math.exact_interval(position[1]),
                       math.exact_interval(position[2])};
        const auto half = math.ratio(1, 2);
        BeamReferenceLogColumns out{};
        for (std::size_t row = 0; row < out.columns.size(); ++row) {
            const auto component = row % 6;
            const bool first_end = row < 6;
            Vector dx{}, dq{};
            Interval dw{};
            if (component < 3) {
                for (std::size_t i = 0; i < 3; ++i) {
                    const auto value = math.exact_interval(first.rotation[component * 3 + i]);
                    dx[i] = first_end ? negate(value) : value;
                }
            } else {
                const auto i = component - 3;
                Vector unit{};
                unit[i] = math.ratio(1);
                // Differentiate q_rel = Exp(-δ_A) q Exp(δ_B) at zero increments.
                dw = math.multiply(half, first_end ? axis[i] : negate(axis[i]));
                const auto cross = math.cross(axis, unit);
                for (std::size_t k = 0; k < 3; ++k) {
                    const auto tangent = math.multiply(w, unit[k]);
                    dq[k] = math.multiply(
                        half, math.add(cross[k], first_end ? negate(tangent) : tangent));
                }
                if (first_end)
                    dx = math.cross(d, unit);
            }
            const std::array<LogJet, 3> u{
                {{axis[0], dq[0], {}}, {axis[1], dq[1], {}}, {axis[2], dq[2], {}}}};
            const std::array<LogJet, 3> r{
                {{d[0], dx[0], {}}, {d[1], dx[1], {}}, {d[2], dx[2], {}}}};
            const auto omega = angular_log(LogJet{w, dw, {}}, u, dual);
            const auto tangent = translation_log(r, omega, dual);
            for (std::size_t i = 0; i < 3; ++i) {
                out.columns[row][i] = math.materialize(tangent[i].slope);
                out.columns[row][i + 3] = math.materialize(omega[i].slope);
            }
        }
        exact.cancel();
        out.work = exact.info();
        return out;
    });
    if (!result)
        result.error().operation = core::Operation::EvaluateStructure;
    return result;
}

core::Result<BeamPlacementLogRates>
beam_placement_log_rates(const BeamReferenceFrame& first, const BeamReferenceFrame& last,
                         const std::array<BeamWorldVelocity, 2>& velocity,
                         const PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    auto result = partition_entry([&]() -> core::Result<BeamPlacementLogRates> {
        ReferenceArithmetic exact{limits, plan};
        exact.admit(128);
        Intervals m{exact};
        const auto [rotation, translation] = relative(first, last, exact);
        const auto [w, u] = quaternion(rotation, m);
        check_log_cut(w, m);
        auto interval = [&](const BeamLogInterval& bounds) {
            if (exact.compare(bounds.lower, bounds.upper) > 0)
                partition_fail(FailureCode::InvalidInput);
            return Interval{m.exact_interval(bounds.lower).lower,
                            m.exact_interval(bounds.upper).upper};
        };
        auto body = [&](const BeamMatrix3& frame, const auto& component) {
            Vector body_values{};
            for (std::size_t i = 0; i < 3; ++i) {
                const auto world = component(i);
                for (std::size_t j = 0; j < 3; ++j)
                    body_values[j] = m.add(body_values[j],
                                           m.multiply(m.exact_interval(frame[3 * i + j]), world));
            }
            return body_values;
        };
        const auto a =
            body(first.rotation, [&](std::size_t i) { return interval(velocity[0].angular[i]); });
        const auto b =
            body(last.rotation, [&](std::size_t i) { return interval(velocity[1].angular[i]); });
        const auto delta_v = body(first.rotation, [&](std::size_t i) {
            return m.subtract(interval(velocity[1].translation[i]),
                              interval(velocity[0].translation[i]));
        });
        const Vector d{m.exact_interval(translation[0]), m.exact_interval(translation[1]),
                       m.exact_interval(translation[2])};
        Vector left{}, right{};
        for (std::size_t i = 0; i < 3; ++i) {
            left[i] = m.multiply(m.ratio(-1, 2), a[i]);
            right[i] = m.multiply(m.ratio(1, 2), b[i]);
        }
        // q(t)=exp(t*left) q exp(t*right), with pure imaginary generators.
        auto quaternion_rate = [&](const Interval& scalar, const Vector& imaginary) {
            const auto cross_left = m.cross(left, imaginary);
            const auto cross_right = m.cross(imaginary, right);
            Interval scalar_rate{};
            Vector imaginary_rate{};
            for (std::size_t i = 0; i < 3; ++i) {
                const auto diagonal = m.add(left[i], right[i]);
                scalar_rate = m.subtract(scalar_rate, m.multiply(imaginary[i], diagonal));
                imaginary_rate[i] =
                    m.add(m.multiply(scalar, diagonal), m.add(cross_left[i], cross_right[i]));
            }
            return std::pair{scalar_rate, imaginary_rate};
        };
        const auto [dw, du] = quaternion_rate(w, u);
        const auto [ddw, ddu] = quaternion_rate(dw, du);
        const auto rotating_translation = m.cross(d, a);
        Vector d_rate, before_second_cross;
        for (std::size_t i = 0; i < 3; ++i) {
            d_rate[i] = m.add(delta_v[i], rotating_translation[i]);
            before_second_cross[i] = m.add(d_rate[i], delta_v[i]);
        }
        const auto d_acceleration = m.cross(before_second_cross, a);

        LogJetIntervals<true> jets{m};
        std::array<LogJet, 3> spin, position;
        for (std::size_t i = 0; i < 3; ++i) {
            spin[i] = {u[i], du[i], ddu[i]};
            position[i] = {d[i], d_rate[i], d_acceleration[i]};
        }
        const auto omega = angular_log(LogJet{w, dw, ddw}, spin, jets);
        const auto linear = translation_log(position, omega, jets);
        BeamPlacementLogRates out{};
        for (std::size_t i = 0; i < 3; ++i) {
            out.first_derivative[i] = m.materialize(linear[i].slope);
            out.first_derivative[i + 3] = m.materialize(omega[i].slope);
            out.second_derivative[i] = m.materialize(linear[i].curvature);
            out.second_derivative[i + 3] = m.materialize(omega[i].curvature);
            out.first_endpoint_body_spin[i] = m.materialize(a[i]);
        }
        exact.cancel();
        out.work = exact.info();
        return out;
    });
    if (!result)
        result.error().operation = core::Operation::EvaluateStructure;
    return result;
}

core::Result<BeamRightChartJacobian>
beam_right_chart_jacobian(const BeamMatrix3& anchor, const BeamReferenceFrame& current,
                          const ExactRational& material_length_metres,
                          const ExactRational& rotation_width, const PgReferenceLimits& limits,
                          core::ResourcePlan& plan) noexcept {
    auto result = partition_entry([&]() -> core::Result<BeamRightChartJacobian> {
        ReferenceArithmetic exact{limits, plan};
        exact.admit(112);
        if (rotation_width.sign() <= 0)
            partition_fail(FailureCode::InvalidInput);
        validate_frame(exact, {anchor, current.origin_metres, material_length_metres});
        validate_frame(exact, {current.rotation, current.origin_metres, material_length_metres});
        Intervals m{exact};
        const auto rotation = relative({anchor, current.origin_metres}, current, exact).first;
        const auto [real, imaginary] = quaternion(rotation, m);
        check_log_cut(real, m);
        const auto theta = angular_log(real, imaginary, m);
        for (const auto& component : theta)
            check_width(m.materialize(component), rotation_width, exact);
        const auto x = m.multiply(m.norm_squared(theta), m.ratio(1, 10));
        if (m.upper(x) > m.limit(1, 1))
            partition_fail(FailureCode::PrecisionUnresolved);

        // J_r(theta) = I - cosc(|theta|)[theta]_x + sincc(|theta|)[theta]_x^2.
        // Cosine and sine use x=|theta|^2/10. At x<=1 the alternating tails
        // are bounded by 10^28/58! and 10^28/59!, each below one grid unit.
        std::array<Interval, 28> cosc, sincc;
        RankInteger<768> power{1}, factorial{2};
        for (std::size_t k = 0; k < cosc.size(); ++k) {
            cosc[k] = m.ratio(power, factorial);
            sincc[k] = m.ratio(power, factorial * (2 * k + 3));
            power *= -10;
            factorial *= (2 * k + 3) * (2 * k + 4);
        }
        Interval a{}, b{};
        for (std::size_t k = cosc.size(); k > 0; --k) {
            a = m.add(cosc[k - 1], m.multiply(x, a));
            b = m.add(sincc[k - 1], m.multiply(x, b));
        }
        a = m.widen(a);
        b = m.widen(b);
        std::array<Vector, 3> skew{};
        for (std::size_t i = 0; i < 3; ++i) {
            const auto j = (i + 1) % 3, k = (i + 2) % 3;
            skew[j][k] = negate(theta[i]);
            skew[k][j] = theta[i];
        }
        const auto norm = m.norm_squared(theta);
        BeamRightChartJacobian out{};
        for (std::size_t i = 0; i < 3; ++i)
            for (std::size_t j = 0; j < 3; ++j) {
                const auto identity = m.ratio(i == j ? 1 : 0);
                const auto square =
                    m.subtract(m.multiply(theta[i], theta[j]), i == j ? norm : Interval{});
                out.entries[3 * i + j] = m.materialize(
                    m.add(m.subtract(identity, m.multiply(a, skew[i][j])), m.multiply(b, square)));
            }
        exact.cancel();
        out.work = exact.info();
        return out;
    });
    if (!result)
        result.error().operation = core::Operation::EvaluateStructure;
    return result;
}

} // namespace uvlas::structure::detail
