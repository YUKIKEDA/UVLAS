#include "j1_initial_system.hpp"

#include "enclosed_linear_private.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>
#include <uvlas/numerics/dense_solve.hpp>

namespace uvlas::coupling::detail {
namespace {
namespace a = aero::detail;
namespace p = a::p1;
namespace linear = numerics::linear;
using enclosed_linear::finite_word;
using enclosed_linear::reject;
using enum core::FailureCode;
constexpr auto operation = core::Operation::SolveLinear;
constexpr std::size_t axes = 3;

template <class T>
T take(core::Result<T>&& value) {
    if (!value)
        throw value.error();
    return std::move(*value);
}

p::Interval interval(const J1Enclosures& rows, std::size_t index, p::Work& work) {
    const auto* value = rows.value(index);
    if (value == nullptr)
        reject(InvalidInput);
    return enclosed_linear::physical_enclosure(*value, work);
}

std::size_t lower_triangle_offset(std::size_t row) noexcept {
    return row * (row + 1) / 2;
}

struct Block {
    const J1InitialRows& rows;
    std::size_t first_gamma, first_constraint, order, original_order;
    [[nodiscard]] std::size_t original_row(std::size_t index) const noexcept {
        if (index < first_constraint || !rows.independent_constraints)
            return index;
        return first_constraint + (*rows.independent_constraints)[index - first_constraint];
    }

    [[nodiscard]] p::Interval mass(std::size_t row, std::size_t column, p::Work& work) const {
        const auto& compact = rows.cartesian_mass;
        if (!compact)
            return interval(rows.mass, row * first_gamma + column, work);
        if (row % axes != column % axes) {
            work.step();
            return {};
        }
        const auto outer = std::max(row, column) / axes;
        const auto inner = std::min(row, column) / axes;
        return interval(compact->lower, lower_triangle_offset(outer) + inner, work);
    }

    [[nodiscard]] p::Interval constraint(std::size_t row, std::size_t column, p::Work& work) const {
        const auto& sparse = rows.cartesian_constraints;
        if (!sparse)
            return interval(rows.constraint, row * first_gamma + column, work);
        const auto triple = row / axes;
        const auto target = column / axes;
        if (row % axes == column % axes) {
            auto first = sparse->offsets[triple];
            auto last = sparse->offsets[triple + 1];
            while (first < last) {
                work.step();
                const auto mid = first + (last - first) / 2;
                const auto candidate = sparse->columns[mid];
                if (candidate == target)
                    return interval(sparse->coefficients, mid, work);
                if (candidate < target)
                    first = mid + 1;
                else
                    last = mid;
            }
        }
        work.step();
        return {};
    }

    [[nodiscard]] p::Interval action(std::size_t row, std::span<const p::Interval> values,
                                     p::Work& work) const {
        p::Interval result{};
        if (rows.cartesian_constraints && row >= first_constraint) {
            const auto& sparse = *rows.cartesian_constraints;
            const auto original = row - first_constraint;
            const auto triple = original / axes;
            const auto axis = original % axes;
            for (auto i = sparse.offsets[triple]; i < sparse.offsets[triple + 1]; ++i)
                result = p::add(result,
                                p::multiply(interval(sparse.coefficients, i, work),
                                            values[axes * sparse.columns[i] + axis], work),
                                work);
            return result;
        }
        for (std::size_t j = 0; j < order; ++j)
            result = p::add(result, p::multiply(coefficient(row, j, work), values[j], work), work);
        return result;
    }

    [[nodiscard]] p::Interval coefficient(std::size_t i, std::size_t j, p::Work& work) const {
        const auto c = rows.layout.circulation;
        if (i < first_gamma) {
            if (j < first_gamma)
                return mass(i, j, work);
            if (j < first_constraint)
                return p::negate(interval(rows.noncirculatory_load, i * c + j - first_gamma, work),
                                 work);
            return constraint(original_row(j) - first_constraint, i, work);
        }
        if (i < first_constraint) {
            if (j < first_gamma)
                return interval(rows.velocity_derivative, (i - first_gamma) * first_gamma + j,
                                work);
            if (j < first_constraint)
                return interval(rows.circulation_derivative,
                                (i - first_gamma) * c + j - first_gamma, work);
        } else if (j < first_gamma) {
            return constraint(i - first_constraint, j, work);
        }
        work.step();
        return {};
    }

    [[nodiscard]] p::Interval right(std::size_t i, p::Work& work) const {
        if (i < first_gamma)
            return interval(rows.force, i, work);
        if (i < first_constraint)
            return p::negate(interval(rows.known_derivative, i - first_gamma, work), work);
        return interval(rows.acceleration_rhs, i - first_constraint, work);
    }
};

// A homogeneous support with a single certified nonzero coefficient
// establishes an exact zero acceleration. Substitute it before the dense
// factorization, then replay all physical rows with their original coefficients.
auto prescribed_zero_accelerations(const Block& block, core::ResourcePlan& plan, p::Work& work) {
    auto pivot_rows =
        take(plan.allocate<std::size_t>(static_cast<core::Index>(block.first_gamma), operation));
    std::ranges::fill(pivot_rows.values(), block.original_order);
    const auto zero = [](const p::Interval& value) {
        return p::compare(value.lower, {}) == 0 && p::compare(value.upper, {}) == 0;
    };
    for (std::size_t i = block.first_constraint; i < block.order; ++i) {
        work.step();
        const auto original = block.original_row(i);
        if (!zero(block.right(original, work)))
            continue;
        auto pivot = block.first_gamma;
        for (std::size_t j = 0; j < block.first_gamma; ++j) {
            const auto coefficient = block.constraint(original - block.first_constraint, j, work);
            if (zero(coefficient))
                continue;
            if (pivot != block.first_gamma || (p::compare(coefficient.lower, {}) <= 0 &&
                                               p::compare(coefficient.upper, {}) >= 0)) {
                pivot = block.first_gamma;
                break;
            }
            pivot = j;
        }
        if (pivot != block.first_gamma) {
            if (pivot_rows.values()[pivot] != block.original_order)
                reject(RankUnresolved);
            pivot_rows.values()[pivot] = original;
        }
    }
    return pivot_rows;
}

double nearest_binary64(const p::Interval& original, const p::Interval& budget,
                        a::LocalRootScratch& rounding, p::Work& work) {
    const auto center = a::enclose_p1_value(original, core::Precision::TwoWord, rounding);
    const auto words = std::get<a::DoubleWord>(center.center());
    const auto rounded = std::scalbn(words.high + words.low, center.exponent());
    if (!std::isfinite(rounded) ||
        p::compare(p::absolute(p::subtract(original, finite_word(rounded), work)).upper,
                   budget.lower) > 0)
        reject(PrecisionUnresolved);
    return rounded;
}

void validate_constraint(const J1InitialRows& rows, p::Work& work) {
    const auto a = rows.layout.acceleration, c = rows.layout.constraint;
    if (!rows.cartesian_constraints) {
        if (c > std::numeric_limits<std::size_t>::max() / a)
            reject(ResourceExceeded);
        if (rows.constraint.size() != a * c)
            reject(InvalidInput);
        return;
    }
    const auto& sparse = *rows.cartesian_constraints;
    if (rows.constraint.size() != 0 || a % axes != 0 || c % axes != 0 ||
        sparse.offsets.size() != c / axes + 1 || sparse.offsets.front() != 0 ||
        sparse.offsets.back() != sparse.columns.size() ||
        sparse.coefficients.size() != sparse.columns.size())
        reject(InvalidInput);
    for (std::size_t row = 0; row < c / axes; ++row) {
        work.step();
        const auto begin = sparse.offsets[row], end = sparse.offsets[row + 1];
        if (begin > end || end > sparse.columns.size())
            reject(InvalidInput);
        for (auto i = begin; i < end; ++i) {
            work.step();
            if (sparse.columns[i] >= a / axes ||
                (i > begin && sparse.columns[i - 1] >= sparse.columns[i]))
                reject(InvalidInput);
        }
    }
}

enum class J1SystemKind : std::uint8_t { Initial, EndpointBalance };

Block validate(const J1InitialRows& rows, const linear::Scales& scales,
               const J1InitialAccuracy& accuracy, const linear::Limits& limits, p::Work& work,
               core::ResourcePlan& plan, J1SystemKind kind) {
    const auto [a, g, c] = rows.layout;
    constexpr auto maximum =
        std::min(static_cast<std::uint64_t>(std::numeric_limits<core::Index>::max()),
                 static_cast<std::uint64_t>(std::numeric_limits<std::size_t>::max()));
    if (a == 0 || (kind == J1SystemKind::Initial ? g == 0 : g != 0))
        reject(InvalidInput);
    if (a > maximum || g > maximum - a || c > maximum - a - g)
        reject(ResourceExceeded);
    const auto original_order = a + g + c;
    const auto independent = rows.independent_constraints;
    if (independent && independent->size() > c)
        reject(InvalidInput);
    const auto order = a + g + (independent ? independent->size() : c);
    if (order > maximum / order || limits.maximum_order < static_cast<core::Index>(order))
        reject(ResourceExceeded);
    if (independent) {
        auto selected = take(plan.allocate<std::uint8_t>(static_cast<core::Index>(c), operation));
        for (const auto row : *independent) {
            work.step();
            if (row >= c || selected.values()[row] != 0)
                reject(InvalidInput);
            selected.values()[row] = 1;
        }
    }
    if (const auto& mass = rows.cartesian_mass) {
        if (rows.mass.size() != 0 || a % axes != 0 ||
            mass->lower.size() != lower_triangle_offset(a / axes))
            reject(InvalidInput);
    } else if (rows.mass.size() != a * a) {
        reject(InvalidInput);
    }
    if (rows.noncirculatory_load.size() != a * g || rows.velocity_derivative.size() != g * a ||
        rows.circulation_derivative.size() != g * g || rows.force.size() != a ||
        rows.known_derivative.size() != g || rows.acceleration_rhs.size() != c ||
        scales.unknown.size() != original_order || scales.residual.size() != original_order ||
        scales.unknown_units.size() != original_order ||
        scales.residual_units.size() != original_order)
        reject(InvalidInput);
    validate_constraint(rows, work);
    for (const double value : {accuracy.matrix_projection, accuracy.rhs_projection,
                               accuracy.original_absolute, accuracy.original_relative}) {
        if (p::compare(finite_word(value).lower, {}) < 0)
            reject(InvalidInput);
    }
    constexpr linear::UnitDimensions gamma_rate_units{2, 0, -2, 0, 0, 0, 0};
    constexpr linear::UnitDimensions normal_rate_units{1, 0, -2, 0, 0, 0, 0};
    constexpr linear::UnitDimensions force_units{1, 1, -2, 0, 0, 0, 0};
    for (std::size_t i = 0; i < original_order; ++i) {
        work.step();
        if (p::compare(finite_word(scales.unknown[i]).lower, {}) <= 0 ||
            p::compare(finite_word(scales.residual[i]).lower, {}) <= 0)
            reject(InvalidInput);
        if (i >= a && i < a + g &&
            (scales.unknown_units[i] != gamma_rate_units ||
             scales.residual_units[i] != normal_rate_units))
            reject(InvalidInput);
        if ((rows.cartesian_constraints || rows.cartesian_mass) && i < a &&
            (scales.unknown_units[i] != normal_rate_units ||
             scales.residual_units[i] != force_units))
            reject(InvalidInput);
        if (rows.cartesian_constraints && i >= a + g &&
            (scales.unknown_units[i] != force_units ||
             scales.residual_units[i] != normal_rate_units))
            reject(InvalidInput);
    }
    return {rows, a, a + g, order, original_order};
}

struct ScaleStorage {
    core::PlannedBuffer<double> unknown, residual;
    core::PlannedBuffer<linear::UnitDimensions> unknown_units, residual_units;

    linear::Scales select(const linear::Scales& original, const Block& block,
                          core::ResourcePlan& plan, p::Work& work) {
        if (!block.rows.independent_constraints)
            return original;
        const auto count = static_cast<core::Index>(block.order);
        unknown = take(plan.allocate<double>(count, operation));
        residual = take(plan.allocate<double>(count, operation));
        unknown_units = take(plan.allocate<linear::UnitDimensions>(count, operation));
        residual_units = take(plan.allocate<linear::UnitDimensions>(count, operation));
        for (std::size_t i = 0; i < block.order; ++i) {
            work.step();
            const auto j = block.original_row(i);
            unknown.values()[i] = original.unknown[j];
            residual.values()[i] = original.residual[j];
            unknown_units.values()[i] = original.unknown_units[j];
            residual_units.values()[i] = original.residual_units[j];
        }
        return {unknown.values(), residual.values(), unknown_units.values(),
                residual_units.values(), original.context};
    }
};

core::Result<J1InitialSolution>
solve_j1_system(const J1InitialRows& rows, const linear::Scales& scales,
                const linear::Precision<double>& precision, const linear::Accuracy& algebraic,
                const linear::Limits& limits, const J1InitialAccuracy& accuracy,
                core::RhsGeneration generation, std::uint64_t maximum_interval_steps,
                core::ResourcePlan& plan, const std::stop_token& stop, J1SystemKind kind,
                core::Precision rhs_precision, std::optional<J1EndpointRefinement> refinement = {},
                std::optional<J1ProjectionRelative> relative = {}) noexcept {
    return core::guard_entry(
        operation, PrecisionUnresolved, {}, [&]() -> core::Result<J1InitialSolution> {
            try {
                p::Work work{0, maximum_interval_steps, stop};
                work.step();
                if (!a::p1_environment_supported())
                    reject(PrecisionUnsupported);
                if (refinement) {
                    const auto* requested =
                        std::get_if<linear::RetainedPrecision>(&precision.returned);
                    if (!requested)
                        reject(PrecisionUnsupported);
                    if (refinement->rhs.value() == 0 || refinement->rhs == generation ||
                        refinement->retained_solution.value() == 0 ||
                        refinement->retained_solution == requested->generation)
                        reject(StaleGeneration);
                }
                const auto block = validate(rows, scales, accuracy, limits, work, plan, kind);
                ScaleStorage scale_storage;
                const auto solve_scales = scale_storage.select(scales, block, plan, work);
                const bool retained_initial =
                    kind == J1SystemKind::Initial && rhs_precision == core::Precision::TwoWord;
                core::PlannedBuffer<std::size_t> zero_acceleration;
                if (retained_initial)
                    zero_acceleration = prescribed_zero_accelerations(block, plan, work);
                const auto n = static_cast<core::Index>(block.order);
                auto matrix = take(numerics::DenseReal::zeroed({n, n, n}, plan, operation));
                auto rhs = take(numerics::DenseReal::zeroed({n, 1, n}, plan, operation));
                std::optional<numerics::DenseReal> low_rhs;
                if (rhs_precision == core::Precision::TwoWord)
                    low_rhs.emplace(take(numerics::DenseReal::zeroed({n, 1, n}, plan, operation)));
                else if (rhs_precision != core::Precision::Binary64)
                    reject(PrecisionUnsupported);
                a::LocalRootScratch rounding;
                const auto project = [&](const p::Interval& value, const p::Interval& budget) {
                    if (retained_initial)
                        return nearest_binary64(value, budget, rounding, work);
                    return enclosed_linear::project_binary64(value, budget, rounding, work);
                };
                if (relative && (!(relative->matrix >= 0.) || !(relative->rhs >= 0.)))
                    reject(InvalidInput);
                const auto matrix_relative = finite_word(relative ? relative->matrix : 0.);
                const auto rhs_relative = finite_word(relative ? relative->rhs : 0.);
                const auto projection_budget = [&](const p::Interval& value,
                                                   const p::Interval& absolute,
                                                   const p::Interval& fraction) {
                    if (!relative)
                        return absolute;
                    return p::add(absolute, p::multiply(fraction, p::absolute(value), work), work);
                };
                const auto matrix_tolerance = finite_word(accuracy.matrix_projection);
                const auto rhs_tolerance = finite_word(accuracy.rhs_projection);
                for (std::size_t i = 0; i < block.order; ++i) {
                    work.step();
                    const auto original = block.original_row(i);
                    const auto row_scale = finite_word(solve_scales.residual[i]);
                    const auto original_rhs = block.right(original, work);
                    const auto rhs_budget = projection_budget(
                        original_rhs, p::multiply(rhs_tolerance, row_scale, work), rhs_relative);
                    if (low_rhs) {
                        const auto projected =
                            a::enclose_p1_value(original_rhs, core::Precision::TwoWord, rounding);
                        const auto words = std::get<a::DoubleWord>(projected.center());
                        const a::DoubleWord value{std::scalbn(words.high, projected.exponent()),
                                                  std::scalbn(words.low, projected.exponent())};
                        const auto represented = enclosed_linear::word_enclosure(value, work);
                        if (p::compare(
                                p::absolute(p::subtract(original_rhs, represented, work)).upper,
                                rhs_budget.lower) > 0)
                            reject(PrecisionUnresolved);
                        rhs.values()[i] = value.high;
                        low_rhs->values()[i] = value.low;
                    } else {
                        rhs.values()[i] = project(original_rhs, rhs_budget);
                    }
                    const auto row_budget = p::multiply(matrix_tolerance, row_scale, work);
                    for (std::size_t j = 0; j < block.order; ++j) {
                        const auto budget =
                            p::divide(row_budget, finite_word(solve_scales.unknown[j]), work);
                        if (j < zero_acceleration.size()) {
                            const auto support = zero_acceleration.values()[j];
                            if (support != block.original_order && original != support)
                                continue;
                        }
                        const auto coefficient = block.coefficient(original, j, work);
                        matrix.values()[j * block.order + i] = project(
                            coefficient, projection_budget(coefficient, budget, matrix_relative));
                    }
                }
                const linear::DenseOperator op{matrix, scales.context};
                const core::NumericalGeneration rhs_generation{generation.value()};
                const auto rhs_values =
                    low_rhs ? take(numerics::PrecisionBuffer<double>::two_word(
                                  std::move(rhs), std::move(*low_rhs), rhs_generation))
                            : take(numerics::PrecisionBuffer<double>::binary64(std::move(rhs),
                                                                               rhs_generation));
                const linear::Rhs<double> right{rhs_values, scales.context, generation};
                work.step();
                auto factors = take(linear::DensePrepared::prepare(op, solve_scales, limits, plan));
                auto solution = take(linear::solve_linear(op, right, solve_scales, precision,
                                                          algebraic, limits, factors, plan));
                auto values = take(plan.allocate<p::Interval>(n, operation));
                auto multipliers = take(plan.allocate<std::array<double, 2>>(
                    static_cast<core::Index>(rows.layout.constraint), operation));
                const auto read_solution = [&] {
                    std::visit(
                        [&](const auto& words) {
                            for (std::size_t i = 0; i < block.order; ++i) {
                                std::array<double, 2> retained{};
                                if constexpr (requires { words.lo; }) {
                                    retained = {words.hi.values()[i], words.lo.values()[i]};
                                    values.values()[i] = enclosed_linear::word_enclosure(
                                        a::DoubleWord{retained[0], retained[1]}, work);
                                } else {
                                    retained[0] = words.values.values()[i];
                                    values.values()[i] = enclosed_linear::word_enclosure(
                                        a::SingleWord{retained[0]}, work);
                                }
                                if (i >= block.first_constraint)
                                    multipliers
                                        .values()[block.original_row(i) - block.first_constraint] =
                                        retained;
                            }
                        },
                        solution.values().storage());
                };
                auto residual = take(plan.allocate<std::optional<a::ScaledEnclosure>>(
                    static_cast<core::Index>(block.original_order), operation));
                double normalized_original_upper = 0.;
                const auto check_original = [&]() -> std::optional<core::FailureCode> {
                    enclosed_linear::ResidualCheck check{algebraic.norm, accuracy.original_absolute,
                                                         accuracy.original_relative};
                    for (std::size_t i = 0; i < block.original_order; ++i) {
                        const auto sum = block.action(i, values.values(), work);
                        const auto original_rhs = block.right(i, work);
                        const auto row = p::subtract(sum, original_rhs, work);
                        try {
                            check.add(row, original_rhs, scales.residual[i], work);
                        } catch (const p::ArithmeticFailure& error) {
                            if (error.code != LinearUnconverged &&
                                error.code != PrecisionUnresolved)
                                throw;
                            return error.code;
                        }
                        residual.values()[i].emplace(
                            a::enclose_p1_value(row, core::Precision::TwoWord, rounding));
                    }
                    try {
                        check.finish();
                        if (kind == J1SystemKind::Initial)
                            normalized_original_upper = check.normalized_upper(work);
                    } catch (const p::ArithmeticFailure& error) {
                        return error.code;
                    }
                    return {};
                };
                read_solution();
                if (const auto failure = check_original()) {
                    if (!refinement)
                        reject(*failure);
                    auto high = take(numerics::DenseReal::zeroed({n, 1, n}, plan, operation));
                    auto low = take(numerics::DenseReal::zeroed({n, 1, n}, plan, operation));
                    // Reuse the factor of P to solve b - (A - P)x for the current candidate x.
                    for (std::size_t i = 0; i < block.order; ++i) {
                        work.step();
                        const auto original = block.original_row(i);
                        p::Interval defect{};
                        for (std::size_t j = 0; j < block.order; ++j) {
                            const auto projected =
                                finite_word(matrix.values()[j * block.order + i]);
                            const auto difference =
                                p::subtract(block.coefficient(original, j, work), projected, work);
                            defect = p::add(
                                defect, p::multiply(difference, values.values()[j], work), work);
                        }
                        const auto corrected_rhs =
                            p::subtract(block.right(original, work), defect, work);
                        const auto retained =
                            a::enclose_p1_value(corrected_rhs, core::Precision::TwoWord, rounding);
                        const auto words = std::get<a::DoubleWord>(retained.center());
                        high.values()[i] = std::scalbn(words.high, retained.exponent());
                        low.values()[i] = std::scalbn(words.low, retained.exponent());
                        const auto actual = enclosed_linear::word_enclosure(
                            a::DoubleWord{high.values()[i], low.values()[i]}, work);
                        const auto error = p::absolute(p::subtract(corrected_rhs, actual, work));
                        const auto budget = projection_budget(
                            corrected_rhs,
                            p::multiply(rhs_tolerance, finite_word(solve_scales.residual[i]), work),
                            rhs_relative);
                        if (p::compare(error.upper, budget.lower) > 0)
                            reject(PrecisionUnresolved);
                    }
                    const auto corrected = take(numerics::PrecisionBuffer<double>::two_word(
                        std::move(high), std::move(low),
                        core::NumericalGeneration{refinement->rhs.value()}));
                    const linear::Rhs<double> refined_right{corrected, scales.context,
                                                            refinement->rhs};
                    auto refined_precision = precision;
                    refined_precision.returned =
                        linear::RetainedPrecision{refinement->retained_solution};
                    solution = take(linear::solve_linear(op, refined_right, solve_scales,
                                                         refined_precision, algebraic, limits,
                                                         factors, plan));
                    read_solution();
                    if (const auto refined_failure = check_original())
                        reject(*refined_failure);
                }
                work.step();
                return J1InitialSolution{
                    rows.layout,         std::move(solution), std::move(multipliers),
                    std::move(residual), work.used,           normalized_original_upper};
            } catch (const p::ArithmeticFailure& error) {
                return std::unexpected(core::Failure{error.code, operation});
            } catch (const core::Failure& error) {
                return std::unexpected(error);
            }
        });
}

} // namespace

core::Result<J1InitialSolution>
solve_j1_initial_system(const J1InitialRows& rows, const linear::Scales& scales,
                        const linear::Precision<double>& precision,
                        const linear::Accuracy& algebraic, const linear::Limits& limits,
                        const J1InitialAccuracy& accuracy, core::RhsGeneration generation,
                        std::uint64_t maximum_interval_steps, core::ResourcePlan& plan,
                        const std::stop_token& stop, core::Precision rhs_precision) noexcept {
    return solve_j1_system(rows, scales, precision, algebraic, limits, accuracy, generation,
                           maximum_interval_steps, plan, stop, J1SystemKind::Initial,
                           rhs_precision);
}

core::Result<J1InitialSolution>
solve_j1_initial_system(const J1InitialRows& rows, const linear::Scales& scales,
                        const linear::Precision<double>& precision,
                        const linear::Accuracy& algebraic, const linear::Limits& limits,
                        const J1InitialAccuracy& accuracy, core::RhsGeneration generation,
                        std::uint64_t maximum_interval_steps, core::ResourcePlan& plan,
                        const std::stop_token& stop) noexcept {
    return solve_j1_initial_system(rows, scales, precision, algebraic, limits, accuracy, generation,
                                   maximum_interval_steps, plan, stop, core::Precision::Binary64);
}

core::Result<J1EndpointBalanceSolution> solve_j1_endpoint_balance(
    const J1InitialRows& rows, const linear::Scales& scales,
    const linear::Precision<double>& precision, const linear::Accuracy& algebraic,
    const linear::Limits& limits, const J1InitialAccuracy& accuracy, core::RhsGeneration generation,
    std::uint64_t maximum_interval_steps, core::ResourcePlan& plan, const std::stop_token& stop,
    std::optional<J1EndpointRefinement> refinement) noexcept {
    auto solution = solve_j1_system(
        rows, scales, precision, algebraic, limits, accuracy, generation, maximum_interval_steps,
        plan, stop, J1SystemKind::EndpointBalance, core::Precision::Binary64, refinement);
    if (!solution)
        return std::unexpected(solution.error());
    return J1EndpointBalanceSolution{
        std::move(solution->solved), std::move(solution->original_multipliers),
        std::move(solution->original_residual), solution->interval_steps};
}

core::Result<J1EndpointBalanceSolution> solve_j1_endpoint_balance(
    const J1InitialRows& rows, const linear::Scales& scales,
    const linear::Precision<double>& precision, const linear::Accuracy& algebraic,
    const linear::Limits& limits, const J1InitialAccuracy& accuracy, core::RhsGeneration generation,
    std::uint64_t maximum_interval_steps, core::ResourcePlan& plan, const std::stop_token& stop,
    std::optional<J1EndpointRefinement> refinement, J1ProjectionRelative projection) noexcept {
    auto solution =
        solve_j1_system(rows, scales, precision, algebraic, limits, accuracy, generation,
                        maximum_interval_steps, plan, stop, J1SystemKind::EndpointBalance,
                        core::Precision::Binary64, refinement, projection);
    if (!solution)
        return std::unexpected(solution.error());
    return J1EndpointBalanceSolution{
        std::move(solution->solved), std::move(solution->original_multipliers),
        std::move(solution->original_residual), solution->interval_steps};
}

} // namespace uvlas::coupling::detail
