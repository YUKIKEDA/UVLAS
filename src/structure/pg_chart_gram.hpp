#pragma once

#include "pg_rank_storage.hpp"

#include <uvlas/structure/pg_discrete_gram.hpp>

namespace uvlas::structure::detail {

// Borrow the rescaled endpoints only during conditioning. No view escapes
// into the result, which owns the transform, basis and original finite rule.
struct PgLatticeGram {
    [[nodiscard]] virtual std::size_t size() const noexcept = 0;
    [[nodiscard]] virtual std::array<RankCell, 2> at(std::size_t index) const = 0;

protected:
    ~PgLatticeGram() = default;
};

struct PgChartGram {
    PgConditioningGeneration generation;
    const PgConditioningLimits& limits;
    [[nodiscard]] core::Result<PgFixedDiscreteGramCertificate>
    prepare(PgReferenceBasis&&, PgDiscreteGram::RuleInput, PgDiscreteGramGrid,
            const PgDiscreteGramLimits&, core::Workspace&, core::ResourcePlan&) const noexcept;
};

} // namespace uvlas::structure::detail
