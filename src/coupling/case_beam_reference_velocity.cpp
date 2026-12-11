#include "case_beam_reference_velocity.hpp"

#include "case_component_precision_private.hpp"
#include "io/si_exact_words.hpp"

namespace uvlas::coupling::detail {
namespace m = aero::detail::p1;
namespace {
using core::FailureCode;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr std::size_t exponent_degree = 64;
constexpr std::size_t n = exponent_degree + 1;
constexpr std::size_t coefficients = CaseBeamMassAction::maximum_coefficients;
static_assert(coefficients == 2 * n - 1);
using Matrix = std::array<std::array<m::Interval, 4>, 4>;
using Vector = std::array<m::Interval, 3>;

template <class T>
T read(core::Result<T> v) {
    if (!v)
        throw v.error();
    return std::move(*v);
}

void fail(FailureCode code) {
    throw m::ArithmeticFailure{code};
}

m::Interval exact(const structure::ExactRational& x, const CaseBeamMassLimits& limits,
                  m::Work& work, core::ResourcePlan& plan) {
    const auto words = read(io::detail::copy_rational_words(x, plan, limits.cancellation));
    const auto s = words.view();
    return case_components::rational({s.sign, s.numerator, s.denominator},
                                     limits.maximum_exact_section_bits, work);
}

m::Interval bounds(const structure::detail::BeamLogInterval& x, const CaseBeamMassLimits& limits,
                   m::Work& work, core::ResourcePlan& plan) {
    return {exact(x.lower, limits, work, plan).lower, exact(x.upper, limits, work, plan).upper};
}

Matrix generator(const Vector& w, const Vector& x) {
    Matrix result{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto j = (i + 1) % 3, k = (i + 2) % 3;
        result[j][k] = {m::negated(w[i].upper), m::negated(w[i].lower)};
        result[k][j] = w[i];
        result[i][3] = x[i];
    }
    return result;
}

m::Interval infinity_norm(const Matrix& x, m::Work& work) {
    m::Interval result{};
    for (const auto& row : x) {
        m::Interval sum{};
        for (const auto& v : row)
            sum = m::add(sum, m::absolute(v), work);
        if (m::compare(sum.upper, result.upper) > 0)
            result.upper = sum.upper;
    }
    return result;
}

Matrix mult(const Matrix& a, const Matrix& b, m::Work& work) {
    Matrix result{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            for (std::size_t k = 0; k < 4; ++k) {
                const auto& coefficient = a[i][k];
                if (coefficient.lower.mantissa == 0 && coefficient.upper.mantissa == 0)
                    continue;
                result[i][j] = m::add(result[i][j], m::multiply(coefficient, b[k][j], work), work);
            }
    return result;
}

Matrix combine(const Matrix& a, const Matrix& b, const m::Interval& scale, m::Work& work) {
    Matrix result{};
    for (std::size_t i = 0; i < 3; ++i)
        for (std::size_t j = 0; j < 4; ++j)
            result[i][j] = m::multiply(m::add(a[i][j], b[i][j], work), scale, work);
    return result;
}

m::Interval entry_norm(std::span<const Matrix> samples, std::size_t row, std::size_t col,
                       m::Work& work) {
    m::Interval sum{};
    for (const auto& point : samples)
        sum = m::add(sum, m::absolute(point[row][col]), work);
    return sum;
}

m::Interval contract(std::span<m::Interval> result, std::span<const Matrix> base,
                     std::span<const Matrix> action, std::size_t row, std::size_t left,
                     std::size_t right, const m::Interval& factor, const m::Interval& base_tail,
                     const m::Interval& action_tail, m::Work& work) {
    for (std::size_t i = 0; i < n; ++i) {
        const auto& p = base[i][row][left];
        if (p.lower.mantissa == 0 && p.upper.mantissa == 0)
            continue;
        for (std::size_t j = 0; j < n; ++j) {
            const auto& q = action[j][row][right];
            if (q.lower.mantissa == 0 && q.upper.mantissa == 0)
                continue;
            const auto pq = m::multiply(p, q, work);
            result[i + j] = m::add(result[i + j], m::multiply(pq, factor, work), work);
        }
    }
    const auto a = entry_norm(base, row, left, work), b = entry_norm(action, row, right, work);
    const auto error = m::add(m::multiply(base_tail, b, work),
                              m::multiply(m::add(a, base_tail, work), action_tail, work), work);
    return m::multiply(m::absolute(factor), error, work);
}
void add_body_polynomial(std::span<m::Interval> result, std::array<m::Interval, 6>& tails,
                         std::span<const Matrix> left, std::span<const Matrix> right,
                         const m::Interval& left_tail, const m::Interval& right_rotation_tail,
                         const m::Interval& right_translation_tail, m::Work& work,
                         bool angular = true) {
    const auto one = m::integer(1), half = m::scale(one, -1);
    const auto minus_half = m::scale(m::integer(-1), -1);
    for (std::size_t axis = 0; axis < 3; ++axis) {
        const auto j = (axis + 1) % 3, k = (axis + 2) % 3;
        auto linear = result.subspan(axis * coefficients, coefficients);
        auto spin = result.subspan((axis + 3) * coefficients, coefficients);
        for (std::size_t row = 0; row < 3; ++row) {
            tails[axis] = m::add(tails[axis],
                                 contract(linear, left, right, row, axis, 3, one, left_tail,
                                          right_translation_tail, work),
                                 work);
            if (angular) {
                tails[axis + 3] = m::add(tails[axis + 3],
                                         contract(spin, left, right, row, k, j, half, left_tail,
                                                  right_rotation_tail, work),
                                         work);
                tails[axis + 3] = m::add(tails[axis + 3],
                                         contract(spin, left, right, row, j, k, minus_half,
                                                  left_tail, right_rotation_tail, work),
                                         work);
            }
        }
    }
}

void undo_translation_scale(Matrix& matrix, const m::Interval& length, m::Work& work) {
    for (std::size_t i = 0; i < 3; ++i)
        matrix[i][3] = m::multiply(matrix[i][3], length, work);
}

struct ExponentialColumn {
    std::span<const Matrix> base;
    std::span<const m::Interval> reciprocal;
    Matrix generator;
    m::Interval value_tail, slope_tail, curvature_tail;
};

void material_motion_polynomials(const ExponentialColumn& exponential,
                                 const CaseBeamReferenceEndpoint& first,
                                 const structure::detail::BeamWorldVelocity& first_velocity,
                                 const structure::detail::BeamPlacementLogRates& rates,
                                 const m::Interval& length, std::span<m::Interval> output,
                                 std::array<std::array<m::Bound, 6>, 2>& tails,
                                 const CaseBeamMassLimits& limits, m::Work& work,
                                 core::ResourcePlan& plan) {
    Vector rotation_rate, translation_rate, rotation_acceleration, translation_acceleration, spin;
    for (std::size_t i = 0; i < 3; ++i) {
        rotation_rate[i] = bounds(rates.first_derivative[i + 3], limits, work, plan);
        translation_rate[i] =
            m::divide(bounds(rates.first_derivative[i], limits, work, plan), length, work);
        rotation_acceleration[i] = bounds(rates.second_derivative[i + 3], limits, work, plan);
        translation_acceleration[i] =
            m::divide(bounds(rates.second_derivative[i], limits, work, plan), length, work);
        spin[i] = bounds(rates.first_endpoint_body_spin[i], limits, work, plan);
    }
    const auto E = generator(rotation_rate, translation_rate);
    const auto F = generator(rotation_acceleration, translation_acceleration);
    const auto K = generator(spin, {});
    const auto K2 = mult(K, K, work);
    const auto norm_E = infinity_norm(E, work);
    const auto norm_K = infinity_norm(K, work);
    const auto E_tail = m::multiply(norm_E, exponential.slope_tail, work);
    const auto first_tail = m::add(E_tail, m::multiply(norm_K, exponential.value_tail, work), work);
    const auto second_tail = m::add(
        m::add(m::multiply(infinity_norm(F, work), exponential.slope_tail, work),
               m::multiply(m::multiply(norm_E, norm_E, work), exponential.curvature_tail, work),
               work),
        m::add(m::multiply(m::multiply(m::integer(2), norm_K, work), E_tail, work),
               m::multiply(infinity_norm(K2, work), exponential.value_tail, work), work),
        work);
    const auto first_trans_tail = m::multiply(first_tail, length, work);
    const auto second_trans_tail = m::multiply(second_tail, length, work);
    auto tables = read(plan.allocate<Matrix>(2 * n, operation));
    auto rate = tables.values().first(n), acceleration = tables.values().last(n);
    Matrix derivative{}, curvature{};
    const auto one = m::integer(1), two = m::integer(2);
    for (std::size_t i = 0; i < n; ++i) {
        if (i > 0) {
            const auto mixed = combine(mult(derivative, E, work), {}, two, work);
            const auto source = combine(mixed, mult(exponential.base[i - 1], F, work), one, work);
            curvature = combine(mult(curvature, exponential.generator, work), source,
                                exponential.reciprocal[i], work);
            derivative =
                combine(mult(derivative, exponential.generator, work),
                        mult(exponential.base[i - 1], E, work), exponential.reciprocal[i], work);
        }
        const auto& value = exponential.base[i];
        rate[i] = combine(derivative, mult(K, value, work), one, work);
        const auto mixed = combine(mult(K, derivative, work), {}, two, work);
        acceleration[i] =
            combine(combine(curvature, mixed, one, work), mult(K2, value, work), one, work);
        undo_translation_scale(rate[i], length, work);
        undo_translation_scale(acceleration[i], length, work);
    }
    for (std::size_t world = 0; world < 3; ++world) {
        const auto v = bounds(first_velocity.translation[world], limits, work, plan);
        for (std::size_t body = 0; body < 3; ++body)
            rate[0][body][3] = m::add(
                rate[0][body][3],
                m::multiply(exact(first.rotation[3 * world + body], limits, work, plan), v, work),
                work);
    }

    std::array<m::Interval, 6> velocity_tails{}, acceleration_tails{};
    add_body_polynomial(output.first(6 * coefficients), velocity_tails, exponential.base, rate,
                        exponential.value_tail, first_tail, first_trans_tail, work);
    auto rate_output = output.last(6 * coefficients);
    add_body_polynomial(rate_output, acceleration_tails, exponential.base, acceleration,
                        exponential.value_tail, second_tail, second_trans_tail, work);
    // Angular skew(Rdot^T Rdot) is exactly zero.
    add_body_polynomial(rate_output, acceleration_tails, rate, rate, first_tail, first_tail,
                        first_trans_tail, work, false);
    for (std::size_t axis = 0; axis < 6; ++axis) {
        tails[0][axis] = velocity_tails[axis].upper;
        tails[1][axis] = acceleration_tails[axis].upper;
    }
}
} // namespace

core::Result<CaseBeamVelocityColumns> CaseBeamReferenceVelocity::view() const& noexcept {
    if (coefficients_.size() != 72 * coefficients && coefficients_.size() != 84 * coefficients)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    CaseBeamVelocityColumns out;
    for (std::size_t row = 0; row < 12; ++row)
        for (std::size_t axis = 0; axis < 6; ++axis)
            out[row][axis] = {coefficients_.values().subspan(
                                  (6 * row + axis) * CaseBeamMassAction::maximum_coefficients,
                                  CaseBeamMassAction::maximum_coefficients),
                              tails_[row][axis]};
    return out;
}

core::Result<CaseBeamMaterialMotion> CaseBeamReferenceVelocity::material_motion() const& noexcept {
    if (coefficients_.size() != 84 * coefficients)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    CaseBeamMaterialMotion out;
    const auto input = coefficients_.values().last(12 * coefficients);
    for (std::size_t axis = 0; axis < 6; ++axis) {
        out.velocity[axis] = {input.subspan(axis * coefficients, coefficients),
                              motion_tails_[0][axis]};
        out.body_velocity_rate[axis] = {input.subspan((6 + axis) * coefficients, coefficients),
                                        motion_tails_[1][axis]};
    }
    return out;
}

core::Result<CaseBeamReferenceVelocity> prepare_case_beam_placement_velocity(
    const CaseBeamReferenceData& data, const std::array<CaseBeamReferenceEndpoint, 2>& placement,
    const structure::detail::BeamLogPrecision& precision,
    const structure::PgReferenceLimits& geometry, const CaseBeamMassLimits& limits,
    core::ResourcePlan& plan,
    const std::array<structure::detail::BeamWorldVelocity, 2>* velocity) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CaseBeamReferenceVelocity> {
            try {
                m::Work work{0, limits.maximum_scalar_work, limits.cancellation};
                work.step();
                const auto& first = placement[0];
                const auto& last = placement[1];
                using structure::detail::BeamTubeShape;
                const auto shape = data.section_kind == CaseBeamSectionKind::Rectangle
                                       ? BeamTubeShape::Rectangle
                                       : BeamTubeShape::BoundingEnvelope;
                const auto log = read(structure::detail::qualify_beam_reference_log(
                    {first.rotation, first.origin_metres}, {last.rotation, last.origin_metres},
                    data.material_length_metres, data.section.envelope, shape, precision, geometry,
                    plan));
                auto remaining_geometry = geometry;
                remaining_geometry.maximum_scalar_operations -= log.work.scalar_operations;
                const auto derivatives = read(structure::detail::beam_reference_log_columns(
                    {first.rotation, first.origin_metres}, {last.rotation, last.origin_metres},
                    remaining_geometry, plan));
                const auto length = exact(data.material_length_metres, limits, work, plan);
                Vector w, x;
                for (std::size_t i = 0; i < 3; ++i) {
                    w[i] = bounds(log.rotation_radians[i], limits, work, plan);
                    x[i] = m::divide(bounds(log.translation_metres[i], limits, work, plan), length,
                                     work);
                }
                const auto A = generator(w, x);
                const auto six = m::integer(6);
                if (m::compare(infinity_norm(A, work).upper, six.upper) > 0)
                    fail(FailureCode::PrecisionUnresolved);
                auto table = read(plan.allocate<Matrix>(3 * n, operation));
                auto reciprocal = read(plan.allocate<m::Interval>(n, operation));
                auto base = table.values().first(n), derivative = table.values().subspan(n, n),
                     action = table.values().last(n);
                for (std::size_t i = 0; i < 4; ++i)
                    base[0][i][i] = m::integer(1);
                auto tail = m::integer(1);
                for (std::size_t degree = 1; degree < n; ++degree) {
                    reciprocal.values()[degree] = m::divide(
                        m::integer(1), m::integer(static_cast<std::int64_t>(degree)), work);
                    tail = m::multiply(m::multiply(tail, six, work), reciprocal.values()[degree],
                                       work);
                    base[degree] = combine(mult(base[degree - 1], A, work), {},
                                           reciprocal.values()[degree], work);
                }
                // exp series tails for ||A||_infty <= 6. The derivative tail has
                // one fewer power and factorial after differentiating A^k.
                const auto slope_tail =
                    m::multiply(tail, m::divide(m::integer(65), m::integer(59), work), work);
                const auto constant_tail =
                    m::multiply(tail, m::divide(m::integer(396), m::integer(3900), work), work);
                const auto extent = (velocity == nullptr ? 72 : 84) * coefficients;
                auto output =
                    read(plan.allocate<m::Interval>(static_cast<core::Index>(extent), operation));
                CaseBeamReferenceVelocity result{std::move(output)};
                const auto plus = m::integer(1);
                for (std::size_t column = 0; column < 12; ++column) {
                    const auto component = column % 6;
                    const bool first_rotation = column < 6 && component >= 3;
                    Vector dw, dx;
                    for (std::size_t i = 0; i < 3; ++i) {
                        dw[i] = bounds(derivatives.columns[column][i + 3], limits, work, plan);
                        dx[i] =
                            m::divide(bounds(derivatives.columns[column][i], limits, work, plan),
                                      length, work);
                    }
                    const auto E = generator(dw, dx);
                    Vector direction{};
                    if (first_rotation)
                        direction[component - 3] = plus;
                    const auto K = generator(direction, {});
                    auto rot_tail = m::multiply(infinity_norm(E, work), slope_tail, work);
                    if (first_rotation)
                        rot_tail = m::add(rot_tail, constant_tail, work);
                    const auto trans_tail = m::multiply(length, rot_tail, work);
                    for (std::size_t degree = 0; degree < n; ++degree) {
                        if (degree > 0)
                            derivative[degree] = combine(mult(derivative[degree - 1], A, work),
                                                         mult(base[degree - 1], E, work),
                                                         reciprocal.values()[degree], work);
                        action[degree] =
                            combine(derivative[degree], mult(K, base[degree], work), plus, work);
                        undo_translation_scale(action[degree], length, work);
                    }
                    if (column < 3)
                        for (std::size_t i = 0; i < 3; ++i)
                            action[0][i][3] = m::add(
                                action[0][i][3],
                                exact(first.rotation[column * 3 + i], limits, work, plan), work);
                    std::array<m::Interval, 6> errors{};
                    add_body_polynomial(result.coefficients_.values().subspan(
                                            column * 6 * coefficients, 6 * coefficients),
                                        errors, base, action, constant_tail, rot_tail, trans_tail,
                                        work);
                    for (std::size_t axis = 0; axis < errors.size(); ++axis)
                        result.tails_[column][axis] = errors[axis].upper;
                }
                if (velocity != nullptr) {
                    remaining_geometry.maximum_scalar_operations -=
                        derivatives.work.scalar_operations;
                    const auto rates = read(structure::detail::beam_placement_log_rates(
                        {first.rotation, first.origin_metres}, {last.rotation, last.origin_metres},
                        *velocity, remaining_geometry, plan));
                    // The two first-generator insertions leave degree 63/63!.
                    const auto curvature_tail =
                        m::multiply(tail, m::divide(m::integer(4096), m::integer(348), work), work);
                    material_motion_polynomials(
                        {base, reciprocal.values(), A, constant_tail, slope_tail, curvature_tail},
                        first, velocity->front(), rates, length,
                        result.coefficients_.values().last(12 * coefficients), result.motion_tails_,
                        limits, work, plan);
                }
                work.step();
                result.scalar_work_ = work.used;
                return result;
            } catch (core::Failure failure) {
                return std::unexpected(failure);
            } catch (const m::ArithmeticFailure& failure) {
                return std::unexpected(core::Failure{failure.code, operation});
            }
        });
}
} // namespace uvlas::coupling::detail
