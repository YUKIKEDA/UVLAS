#include "eigen_generalized_two_word.hpp"

#include "backend_memory_detail.hpp"

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <boost/multiprecision/cpp_bin_float.hpp>
#include <boost/multiprecision/eigen.hpp>

#include <array>
#include <cmath>
#include <limits>

namespace uvlas::numerics::eigen::detail {
namespace {
constexpr auto operation = core::Operation::ExtractEigen;
using Quad = boost::multiprecision::cpp_bin_float_quad;
using Matrix = Eigen::Matrix<Quad, Eigen::Dynamic, Eigen::Dynamic, Eigen::ColMajor>;

core::Failure failure(core::FailureCode code) noexcept {
    return {code, operation};
}

struct BackendRows {
    Eigen::Index size;
    CandidateOrder order;
    Eigen::Index operator()(Eigen::Index i) const noexcept {
        return order == CandidateOrder::Reverse ? size - 1 - i : i;
    }
};

bool unpack(const TwoWord<double>& words, Matrix& target, BackendRows index) {
    const auto shape = words.hi.shape();
    const auto size = static_cast<std::size_t>(shape.rows);
    const auto stride = static_cast<std::size_t>(shape.leading_dimension);
    const auto high = words.hi.values();
    const auto low = words.lo.values();
    for (std::size_t col = 0; col < size; ++col) {
        for (std::size_t row = col; row < size; ++row) {
            const auto direct = col * stride + row;
            const auto transpose = row * stride + col;
            if (!std::isfinite(high[direct]) || !std::isfinite(low[direct]) ||
                high[direct] != high[transpose] || low[direct] != low[transpose])
                return false;
            const Quad value = Quad{high[direct]} + Quad{low[direct]};
            target(index(static_cast<Eigen::Index>(row)), index(static_cast<Eigen::Index>(col))) =
                value;
            target(index(static_cast<Eigen::Index>(col)), index(static_cast<Eigen::Index>(row))) =
                value;
        }
    }
    return true;
}

bool store_words(const Quad& value, double& high, double& low) {
    if (!boost::multiprecision::isfinite(value))
        return false;
    high = value.convert_to<double>();
    if (!std::isfinite(high))
        return false;
    low = (value - Quad{high}).convert_to<double>();
    return std::isfinite(low) && (value == 0 || high != 0 || low != 0);
}
} // namespace

core::Result<TwoWordGeneralizedCandidate> generalized_two_word_candidate(
    const PrecisionBuffer<double>& stiffness, const PrecisionBuffer<double>& mass,
    std::span<const double> component_scales, double eigenvalue_scale,
    core::NumericalGeneration generation, linear::BackendMemoryLimit memory,
    core::ResourcePlan& plan, CandidateOrder coordinates) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<TwoWordGeneralizedCandidate> {
            using core::FailureCode;
            const auto* stiffness_words = std::get_if<TwoWord<double>>(&stiffness.storage());
            const auto* mass_words = std::get_if<TwoWord<double>>(&mass.storage());
            if (!stiffness_words || !mass_words)
                return std::unexpected(failure(FailureCode::PrecisionUnsupported));
            const auto shape = stiffness.shape();
            const auto mass_shape = mass.shape();
            const auto order = shape.rows;
            if (order < 0 || !std::in_range<Eigen::Index>(order) || shape.columns != order ||
                mass_shape.rows != order || mass_shape.columns != order ||
                !std::cmp_equal(order, component_scales.size()) ||
                !std::isfinite(eigenvalue_scale) || eigenvalue_scale <= 0)
                return std::unexpected(failure(FailureCode::InvalidInput));
            for (const double scale : component_scales)
                if (!std::isfinite(scale) || scale <= 0)
                    return std::unexpected(failure(FailureCode::InvalidInput));
            const auto iterations =
                core::checked_extent_product(std::array{order, core::Index{30}}, operation);
            if (!iterations)
                return std::unexpected(iterations.error());
            if (!std::in_range<Eigen::Index>(*iterations))
                return std::unexpected(failure(FailureCode::ResourceExceeded));
            // External forecast for both dense inputs, two factorizations,
            // eigenvectors, solver work, and expression temporaries.
            const auto slots =
                core::checked_extent_product(std::array{order, order, core::Index{32}}, operation);
            if (!slots)
                return std::unexpected(slots.error());
            const auto bytes = core::checked_byte_count(*slots, sizeof(Quad), operation);
            if (!bytes)
                return std::unexpected(bytes.error());
            const auto admission = linear::admit_backend_memory(
                linear::detail::BackendPlanFactory::make(
                    *bytes, order == 0 ? std::optional<std::uint64_t>{0} : std::nullopt),
                memory);
            if (!admission)
                return std::unexpected(admission.error());

            auto values_high = DenseReal::zeroed({order, 1, order}, plan, operation);
            if (!values_high)
                return std::unexpected(values_high.error());
            auto values_low = DenseReal::zeroed({order, 1, order}, plan, operation);
            if (!values_low)
                return std::unexpected(values_low.error());
            auto basis_high = DenseReal::zeroed({order, order, order}, plan, operation);
            if (!basis_high)
                return std::unexpected(basis_high.error());
            auto basis_low = DenseReal::zeroed({order, order, order}, plan, operation);
            if (!basis_low)
                return std::unexpected(basis_low.error());

            if (order != 0) {
                const auto n = static_cast<Eigen::Index>(order);
                Matrix k(n, n), m(n, n);
                const BackendRows index{n, coordinates};
                if (!unpack(*stiffness_words, k, index) || !unpack(*mass_words, m, index))
                    return std::unexpected(failure(FailureCode::InvalidInput));
                const Eigen::LLT<Matrix> cholesky(m);
                if (cholesky.info() != Eigen::Success)
                    return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                for (Eigen::Index i = 0; i < n; ++i) {
                    const auto& diagonal = cholesky.matrixLLT()(i, i);
                    if (!boost::multiprecision::isfinite(diagonal) || diagonal <= 0)
                        return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                }
                const Eigen::GeneralizedSelfAdjointEigenSolver<Matrix> solver(k, m);
                if (solver.info() != Eigen::Success)
                    return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                const auto size = static_cast<std::size_t>(order);
                for (std::size_t column = 0; column < size; ++column) {
                    const auto col = static_cast<Eigen::Index>(column);
                    if (!store_words(solver.eigenvalues()(col) * Quad{eigenvalue_scale},
                                     values_high->values()[column], values_low->values()[column]))
                        return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                    Eigen::Index pivot = 0;
                    for (Eigen::Index row = 1; row < n; ++row) {
                        if (abs(solver.eigenvectors()(index(row), col)) >
                            abs(solver.eigenvectors()(index(pivot), col)))
                            pivot = row;
                    }
                    const auto sign = solver.eigenvectors()(index(pivot), col) < 0 ? -1 : 1;
                    for (std::size_t row = 0; row < size; ++row) {
                        const auto slot = column * size + row;
                        const Quad value =
                            solver.eigenvectors()(index(static_cast<Eigen::Index>(row)), col) *
                            Quad{component_scales[row]} * sign;
                        if (!store_words(value, basis_high->values()[slot],
                                         basis_low->values()[slot]))
                            return std::unexpected(failure(FailureCode::PrecisionUnresolved));
                    }
                }
            }
            auto values = PrecisionBuffer<double>::two_word(std::move(*values_high),
                                                            std::move(*values_low), generation);
            if (!values)
                return std::unexpected(values.error());
            auto basis = PrecisionBuffer<double>::two_word(std::move(*basis_high),
                                                           std::move(*basis_low), generation);
            if (!basis)
                return std::unexpected(basis.error());
            return TwoWordGeneralizedCandidate{std::move(*values), std::move(*basis), *admission};
        });
}

} // namespace uvlas::numerics::eigen::detail
