#include "case_pg_flat_equilibrium.hpp"
#include "numerics/eigen_generalized_two_word.hpp"
#include "numerics/sparse_spd.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace eig = numerics::eigen;
namespace ls = numerics::linear;
using R = pg::ExactRational;
using pg::detail::partition_add;
using pg::detail::partition_fail;
using pg::detail::partition_mul;
using pg::detail::partition_take;
using pg::detail::reference_binary64;
constexpr auto operation = core::Operation::ExtractEigen;

struct Planes {
    Planes(core::Index order, core::ResourcePlan& plan)
        : high(partition_take(numerics::DenseReal::zeroed({order, order, order}, plan, operation))),
          low(partition_take(numerics::DenseReal::zeroed({order, order, order}, plan, operation))) {
    }

    void set(std::size_t row, std::size_t col, numerics::TwoWordValue value) {
        const auto size = static_cast<std::size_t>(high.shape().rows);
        high.values()[col * size + row] = high.values()[row * size + col] = value.hi;
        low.values()[col * size + row] = low.values()[row * size + col] = value.lo;
    }

    numerics::PrecisionBuffer<double> finish(core::NumericalGeneration generation) && {
        return partition_take(numerics::PrecisionBuffer<double>::two_word(
            std::move(high), std::move(low), generation));
    }

    numerics::DenseReal high, low;
};

numerics::TwoWordValue split(pg::detail::ReferenceArithmetic& math,
                             const pg::detail::PgProjectionComparator& compare, const R& x) {
    const double high = pg::detail::pg_round_word(compare, x);
    const auto remainder = math.sub(x, reference_binary64(math, high));
    return {high, pg::detail::pg_round_word(compare, remainder)};
}

double outward(pg::detail::ReferenceArithmetic& math,
               const pg::detail::PgProjectionComparator& compare, const R& x) {
    const auto word = pg::detail::pg_round_word(compare, x);
    const auto upper = math.compare(reference_binary64(math, word), x) < 0
                           ? std::nextafter(word, std::numeric_limits<double>::infinity())
                           : word;
    if (!std::isfinite(upper))
        partition_fail(core::FailureCode::PrecisionUnresolved);
    return upper;
}

void assemble_pair(Planes& physical, Planes& scaled, std::span<double> error, std::size_t row,
                   std::size_t col, const R& coefficient, const R& radius, const R& normalization,
                   std::span<const R> components, pg::detail::ReferenceArithmetic& math,
                   const pg::detail::PgProjectionComparator& compare) {
    math.visit(1);
    if (coefficient.sign() == 0 && radius.sign() == 0)
        return;
    const auto words = split(math, compare, coefficient);
    physical.set(row, col, words);
    const auto remainder = math.sub(math.sub(coefficient, reference_binary64(math, words.hi)),
                                    reference_binary64(math, words.lo));
    const auto bound = outward(math, compare, math.add(math.abs(remainder), radius));
    error[row] = ls::detail::sparse_up_add(error[row], bound);
    if (row != col)
        error[col] = ls::detail::sparse_up_add(error[col], bound);

    const auto measure = math.mul(components[row], components[col]);
    const auto normalized = math.div(math.mul(coefficient, measure), normalization);
    scaled.set(row, col, split(math, compare, normalized));
}
} // namespace

core::Result<CasePgFlatEigenSpectrum> CasePgFlatEquilibriumAccepted::eigen_spectrum_two_word(
    CasePgFlatReducedMass mass, core::NumericalGeneration mass_generation,
    const eig::GeneralizedRequest& request, const pg::PgReferenceLimits& limits,
    core::ResourcePlan& plan) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<CasePgFlatEigenSpectrum> {
            using core::FailureCode;
            try {
                pg::detail::ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto original = reduced_.original_tangent();
                const auto* retained =
                    std::get_if<ls::RetainedPrecision>(&request.precision.returned);
                if (!original || !retained || !request.precision.required_checks.empty() ||
                    request.precision.evaluator ||
                    request.measurement != eig::GeneralizedMeasurement::Disabled)
                    partition_fail(FailureCode::PrecisionUnsupported);
                const auto stiffness_generation = identity_.context.cache.matrix;
                if (retained->generation == stiffness_generation ||
                    retained->generation == mass_generation)
                    partition_fail(FailureCode::StaleGeneration);
                const auto& csc = reduced_.center();
                const auto order = csc.rows();
                const auto size = static_cast<std::size_t>(order);
                if (request.limits.actions.forward < size ||
                    (size != 0 && request.limits.actions.attempts == 0))
                    partition_fail(FailureCode::ResourceExceeded);
                for (const auto metric : {request.accuracy.residual, request.accuracy.normalization,
                                          request.accuracy.orthogonality}) {
                    if (!std::isfinite(metric.budget))
                        partition_fail(FailureCode::Nonfinite);
                    if (metric.budget < 0)
                        partition_fail(FailureCode::InvalidInput);
                }
                math.admit(partition_add(
                    partition_add(original->lower_centers.size(), mass.upper_kg.size()),
                    partition_add(size, pg::detail::reference_live_rationals)));
                auto component_scales = partition_take(plan.allocate<R>(order, operation));
                const auto positive_scale = [&](double value) {
                    if (!std::isfinite(value))
                        partition_fail(FailureCode::Nonfinite);
                    if (value <= 0)
                        partition_fail(FailureCode::InvalidInput);
                    return reference_binary64(math, value);
                };
                for (std::size_t i = 0; i < size; ++i)
                    component_scales.values()[i] =
                        positive_scale(request.scales.metric.components[i]);
                const auto m0 = positive_scale(request.scales.mass_scale);
                const auto s_lambda = positive_scale(request.scales.metric.eigenvalue_scale);
                const auto stiffness_measure = math.mul(m0, s_lambda);
                const R zero;
                const pg::detail::PgProjectionComparator compare{math, zero, 0};
                Planes k{order, plan}, m{order, plan}, scaled_k{order, plan}, scaled_m{order, plan};
                auto kr = partition_take(plan.allocate<double>(order, operation));
                auto mr = partition_take(plan.allocate<double>(order, operation));
                const auto offsets = csc.column_offsets();
                const auto indices = csc.row_indices();
                std::size_t lower_slot = 0;
                for (std::size_t col = 0; col < size; ++col) {
                    math.cancel();
                    for (auto position = offsets[col]; position < offsets[col + 1]; ++position) {
                        const auto slot = static_cast<std::size_t>(position);
                        const auto row = static_cast<std::size_t>(indices[slot]);
                        if (row >= col)
                            assemble_pair(k, scaled_k, kr.values(), row, col,
                                          original->lower_centers[lower_slot++],
                                          original->entry_radius, stiffness_measure,
                                          component_scales.values(), math, compare);
                    }
                }
                std::size_t slot = 0;
                for (std::size_t col = 0; col < size / 3; ++col) {
                    math.cancel();
                    for (std::size_t row = 0; row <= col; ++row) {
                        const auto& coefficient = mass.upper_kg.values()[slot++];
                        for (std::size_t axis = 0; axis < 3; ++axis)
                            assemble_pair(m, scaled_m, mr.values(), 3 * row + axis, 3 * col + axis,
                                          coefficient, zero, m0, component_scales.values(), math,
                                          compare);
                    }
                }
                auto original_k = std::move(k).finish(stiffness_generation);
                auto original_m = std::move(m).finish(mass_generation);
                const auto candidate_k = std::move(scaled_k).finish(stiffness_generation);
                const auto candidate_m = std::move(scaled_m).finish(mass_generation);
                math.cancel();
                const eig::detail::TwoWordMatrixEnclosure k_enclosure{original_k, kr.values()};
                const eig::detail::TwoWordMatrixEnclosure m_enclosure{original_m, mr.values()};
                const double mass_shift =
                    partition_take(eig::detail::qualify_two_word_original_mass(
                        m_enclosure, request.limits.backend_memory, plan));
                math.cancel();
                auto candidate = partition_take(eig::detail::generalized_two_word_candidate(
                    candidate_k, candidate_m, request.scales.metric.components,
                    request.scales.metric.eigenvalue_scale, retained->generation,
                    request.limits.backend_memory, plan));
                const auto bounds = partition_take(eig::detail::bound_two_word_generalized(
                    k_enclosure, m_enclosure, candidate, request.scales.metric.components,
                    request.scales.metric.eigenvalue_scale, request.scales.mass_scale,
                    limits.cancellation, plan));
                if (bounds.residual > request.accuracy.residual.budget ||
                    bounds.normalization > request.accuracy.normalization.budget ||
                    bounds.orthogonality > request.accuracy.orthogonality.budget ||
                    (size && bounds.orthogonality >= 1))
                    partition_fail(FailureCode::PrecisionUnresolved);
                auto mass_context = identity_.context;
                mass_context.cache.matrix = mass_generation;
                eig::AttemptDiagnostics diagnostics;
                diagnostics.requested_count = size;
                diagnostics.converged_count = size;
                diagnostics.extraction_attempts = size == 0 ? 0 : 1;
                diagnostics.forward_applications = size;
                auto reported_scales = partition_take(plan.allocate<double>(order, operation));
                std::ranges::copy(request.scales.metric.components,
                                  reported_scales.values().begin());
                math.cancel();
                return CasePgFlatEigenSpectrum{
                    identity_,
                    CasePgFlatTwoWordSpectrum{std::move(candidate.eigenvalues),
                                              std::move(candidate.basis),
                                              {std::move(original_k), std::move(kr)},
                                              {std::move(original_m), std::move(mr)},
                                              mass_context,
                                              std::move(reported_scales),
                                              request.scales.metric.eigenvalue_scale,
                                              request.scales.mass_scale,
                                              request.accuracy,
                                              request.limits,
                                              request.state,
                                              diagnostics,
                                              {},
                                              mass_shift,
                                              candidate.admission},
                    reference_binary64(math, bounds.residual),
                    {reference_binary64(math, bounds.normalization),
                     reference_binary64(math, bounds.orthogonality)},
                    std::move(mass)};
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
