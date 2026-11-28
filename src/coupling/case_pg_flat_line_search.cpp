#include "case_pg_flat_line_search.hpp"

#include "io/si_case_detail.hpp"
#include "structure/pg_reference_arithmetic.hpp"

namespace uvlas::coupling::detail {
namespace {
using structure::detail::partition_fail;
using structure::detail::partition_take;
using structure::detail::PgFlatLineSearch;
constexpr auto operation = core::Operation::AdvanceTrial;
} // namespace

core::Result<PgFlatLineSearch> prepare_case_pg_flat_line_search(
    const io::SiCase& source, const std::array<structure::PgMaterialEnclosure, 5>& potential,
    const structure::PgMaterialEnclosure& force_direction_dual,
    const structure::PgReferenceLimits& limits, core::ResourcePlan& plan,
    structure::PgReferenceCallInfo* work) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatLineSearch> {
            try {
                structure::detail::ReferenceArithmetic arithmetic{limits, plan};
                arithmetic.charge();
                const auto& schema = partition_take(source.source_case()).get();
                const auto root = partition_take(schema.root());
                const auto analysis = root.analysis.record();
                const auto* statics = std::get_if<io::schema::AnalysisStatic>(&analysis);
                if (statics == nullptr || statics->physics.selected() !=
                                              decltype(statics->physics.selected())::ItemStructural)
                    partition_fail(core::FailureCode::Unsupported);
                const auto policy = root.numerics.record().newton.record();
                const auto recipe = partition_take(source.quantity(policy.minimum_step)).recipe;
                constexpr io::SchemaDimension dimensionless{{0, 0, 0, 0}};
                if (recipe.dimensions.exponents != dimensionless.exponents || recipe.pi_power != 0)
                    partition_fail(core::FailureCode::InvalidInput);
                arithmetic.admit();
                const auto minimum =
                    partition_take(io::materialize_rational(recipe, arithmetic.leaf_limits, plan));
                auto remaining = limits;
                remaining.maximum_scalar_operations -= arithmetic.scalar_operations;
                arithmetic.reserve_nested_rationals(remaining.algebra, 1);
                auto search = partition_take(PgFlatLineSearch::prepare(
                    potential, force_direction_dual, minimum,
                    policy.maximum_line_searches.unsigned_value(), remaining, plan));
                const auto consumed = search.preparation_work();
                arithmetic.charge(consumed.scalar_operations);
                arithmetic.visit(consumed.partition_visits);
                if (work)
                    *work = arithmetic.info();
                return search;
            } catch (const structure::detail::PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace uvlas::coupling::detail
