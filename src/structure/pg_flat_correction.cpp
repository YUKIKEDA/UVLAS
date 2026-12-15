#include "pg_flat_correction.hpp"

#include "../numerics/sparse_spd_enclosure.hpp"
#include "pg_reference_accumulate.hpp"
#include "pg_reference_projection.hpp"

#include <cmath>

namespace uvlas::structure::detail {
namespace {
namespace ls = numerics::linear;
using R = ExactRational;
constexpr auto operation = core::Operation::AdvanceTrial;

struct Row {
    R center;
    R radius;
    R backward_floor;
};

R magnitude_floor(const PgMaterialEnclosure& interval, ReferenceArithmetic& arithmetic) {
    if (interval.lower.sign() > 0)
        return arithmetic.copy(interval.lower);
    if (interval.upper.sign() < 0)
        return arithmetic.neg(interval.upper);
    return {};
}

void apply_center_and_radius(const numerics::SparseReal& center, std::span<const double> radii,
                             const numerics::PrecisionBuffer<double>& correction,
                             std::span<Row> rows, ReferenceArithmetic& arithmetic) {
    const auto offsets = center.column_offsets();
    const auto indices = center.row_indices();
    const auto values = center.values();
    R product, value, radius;
    for (std::size_t column = 0; column < rows.size(); ++column) {
        const auto step = pg_flat_correction_entry(correction, column, arithmetic);
        const auto abs_step = arithmetic.abs(step);
        for (auto entry = offsets[column]; entry < offsets[column + 1]; ++entry) {
            arithmetic.charge();
            const auto index = static_cast<std::size_t>(entry);
            if (!std::isfinite(radii[index]))
                partition_fail(core::FailureCode::Nonfinite);
            if (radii[index] < 0)
                partition_fail(core::FailureCode::InvalidInput);
            value = reference_binary64(arithmetic, values[index], &value);
            radius = reference_binary64(arithmetic, radii[index], &radius);
            auto& row = rows[static_cast<std::size_t>(indices[index])];
            accumulate_exact_product(arithmetic, row.center, value, step, product);
            accumulate_exact_product(arithmetic, row.radius, radius, abs_step, product);
            // The center is no longer needed with its sign. Reuse its private
            // coefficient for max(|center| - radius, 0) in the backward bound.
            if (value.sign() < 0) {
                arithmetic.charge();
                value = partition_take(ExactFactory::difference({}, value, arithmetic.leaf_limits,
                                                                arithmetic.plan, value));
            }
            arithmetic.charge();
            value = partition_take(ExactFactory::difference(value, radius, arithmetic.leaf_limits,
                                                            arithmetic.plan, value));
            if (value.sign() > 0)
                accumulate_exact_product(arithmetic, row.backward_floor, value, abs_step, product);
            ExactFactory::retire(value);
            ExactFactory::retire(radius);
        }
    }
}

PgReferenceCallInfo qualify(const ls::SparseOperator& center, std::span<const double> radii,
                            std::span<const PgMaterialEnclosure> rhs,
                            const ls::Solution<double>& correction, const PgReferenceLimits& limits,
                            core::ResourcePlan& plan, bool* uncertain_tangent) {
    ReferenceArithmetic arithmetic{limits, plan};
    arithmetic.cancel();
    const auto& matrix = center.values();
    const auto& certificate = correction.certificate();
    const auto shape = correction.values().shape();
    const auto scales = certificate.residual_scales();
    if (certificate.context() != center.context() ||
        certificate.orientation() != ls::LinearSystemOrientation::Original)
        partition_fail(core::FailureCode::StaleGeneration);
    if (matrix.rows() != matrix.columns() || shape.rows != matrix.rows() || shape.columns != 1 ||
        !std::cmp_equal(rhs.size(), matrix.rows()) || scales.size() != rhs.size() ||
        radii.size() != matrix.values().size())
        partition_fail(core::FailureCode::InvalidInput);

    const auto size = partition_mul(5, rhs.size()); // Three accumulators and two RHS words per row.
    arithmetic.admit(partition_add(reference_live_rationals, size));
    auto storage = partition_take(plan.allocate<Row>(matrix.rows(), operation));
    auto rows = storage.values();
    apply_center_and_radius(matrix, radii, correction.values(), rows, arithmetic);

    const auto accuracy = certificate.accuracy();
    if (accuracy.norm != ls::Norm::Infinity && accuracy.norm != ls::Norm::L2)
        partition_fail(core::FailureCode::InvalidInput);
    const auto absolute = reference_binary64(arithmetic, accuracy.absolute_tolerance);
    const auto relative = reference_binary64(arithmetic, accuracy.relative_tolerance);
    const auto backward = reference_binary64(arithmetic, accuracy.componentwise_backward_tolerance);
    const auto one = arithmetic.constant("1");
    R sum_squares;
    for (std::size_t i = 0; i < rows.size(); ++i) {
        const auto& force = rhs[i];
        const auto& row = rows[i];
        if (arithmetic.compare(force.lower, force.upper) > 0)
            partition_fail(core::FailureCode::InvalidInput);
        const auto scale = reference_binary64(arithmetic, scales[i]);
        if (scale.sign() <= 0)
            partition_fail(core::FailureCode::InvalidInput);
        const auto lower = arithmetic.sub(arithmetic.sub(force.lower, row.center), row.radius);
        const auto upper = arithmetic.add(arithmetic.sub(force.upper, row.center), row.radius);
        const auto abs_lower = arithmetic.abs(lower), abs_upper = arithmetic.abs(upper);
        const auto& residual = arithmetic.compare(abs_lower, abs_upper) > 0 ? abs_lower : abs_upper;
        const auto rhs_floor = magnitude_floor(force, arithmetic);

        const auto allowed =
            arithmetic.add(arithmetic.mul(absolute, scale), arithmetic.mul(relative, rhs_floor));
        const auto backward_allowed =
            arithmetic.mul(backward, arithmetic.add(rhs_floor, row.backward_floor));
        if (arithmetic.compare(residual, allowed) > 0 ||
            arithmetic.compare(residual, backward_allowed) > 0) {
            if (uncertain_tangent)
                *uncertain_tangent = row.radius.sign() > 0;
            partition_fail(core::FailureCode::PrecisionUnresolved);
        }
        if (accuracy.norm == ls::Norm::L2 && residual.sign() != 0) {
            // The per-row check above implies a positive allowance here.
            const auto ratio = arithmetic.div(residual, allowed);
            sum_squares = arithmetic.add(sum_squares, arithmetic.square(ratio));
        }
    }
    if (arithmetic.compare(sum_squares, one) > 0)
        partition_fail(core::FailureCode::PrecisionUnresolved);
    arithmetic.cancel();
    return arithmetic.info();
}
} // namespace

ExactRational pg_flat_correction_entry(const numerics::PrecisionBuffer<double>& correction,
                                       std::size_t i, ReferenceArithmetic& arithmetic) {
    if (const auto* binary = std::get_if<numerics::Binary64<double>>(&correction.storage()))
        return reference_binary64(arithmetic, binary->values.values()[i]);
    const auto& two_word = std::get<numerics::TwoWord<double>>(correction.storage());
    return arithmetic.add(reference_binary64(arithmetic, two_word.hi.values()[i]),
                          reference_binary64(arithmetic, two_word.lo.values()[i]));
}

core::Result<PgFlatNewtonCorrection>
solve_pg_flat_correction(const PgFlatNewtonSystem& system, const ls::Precision<double>& precision,
                         const ls::Accuracy& accuracy, const ls::Limits& linear_limits,
                         const PgReferenceLimits& reference_limits, core::ResourcePlan& plan,
                         bool* uncertain_tangent) noexcept {
    if (uncertain_tangent)
        *uncertain_tangent = false;
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatNewtonCorrection> {
            try {
                if (reference_limits.cancellation.stop_requested())
                    partition_fail(core::FailureCode::Cancelled);
                const auto context = system.center.context();
                if (context != system.projected_rhs.context() || context != system.scales.context)
                    partition_fail(core::FailureCode::StaleGeneration);
                if (system.projected_rhs.values().shape().columns != 1 ||
                    !std::cmp_equal(system.original_rhs.size(), system.center.values().rows()))
                    partition_fail(core::FailureCode::InvalidInput);
                const auto eta = partition_take(ls::detail::inspect_sparse_spd_enclosure(
                    system.center, system.tangent_radii, linear_limits, plan));
                if (reference_limits.cancellation.stop_requested())
                    partition_fail(core::FailureCode::Cancelled);
                auto factors = partition_take(ls::SparsePrepared::prepare(
                    system.center, system.scales, ls::SparseMethod::PositiveDefiniteLlt,
                    linear_limits, plan));
                if (reference_limits.cancellation.stop_requested())
                    partition_fail(core::FailureCode::Cancelled);
                auto solved = partition_take(ls::solve_linear(system.center, system.projected_rhs,
                                                              system.scales, precision, accuracy,
                                                              linear_limits, factors, plan));
                const auto work = qualify(system.center, system.tangent_radii, system.original_rhs,
                                          solved, reference_limits, plan, uncertain_tangent);
                return PgFlatNewtonCorrection{std::move(solved), eta, work};
            } catch (const PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::structure::detail
