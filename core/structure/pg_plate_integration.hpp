#pragma once
#include "numeric/owned_array.hpp"
#include "structure/pg_quadrature.hpp"
#include "structure/pg_stiffness.hpp"

namespace uvlas::structure::shell {
struct PlateRuleSpec {
    unsigned surface_degree{}, thickness_points{};
};
struct PlateAxis {
    numeric::Array<PgRuleNode> nodes; // unit interval, increasing, strictly interior
    numeric::Array<Rational> moments;
};
struct PlateRule {
    PlateAxis first, second, thickness; // Duffy first, second (= edge), depth
    // (i,j) at (i+j)*(i+j+1)/2 + j. Triangle on the unit simplex;
    // cell means in local [-1,1]^2, depth means in [-1,1].
    numeric::Array<Rational> triangle, cell, depth, edge;
    std::uint64_t volume_points{}, lateral_points{};
};
struct PlateProof {
    PgTraceId chart{}, partition{};
    unsigned surface{}, depth{}; // envelope certified for both rules
    numeric::Array<PgVolumeTriangle> volumes;
    numeric::Array<PgLateralFace> lateral;
    PlateRule primary, independent;
    numeric::Array<Rational> continuous_cell, continuous_depth;
    Rational primary_error, independent_error,
        rule_difference; // maximum absolute moment differences
    std::uint64_t bytes{}, actions{};
};
class PlateIntegration {
public:
    // Product rules and exact integration must agree for every monomial
    // before publishing the operator. Projection radii stay in PlateSystem.
    [[nodiscard]] static numeric::Result<PlateIntegration>
    prepare(const PlateTrial&, PlateRuleSpec primary, PlateRuleSpec independent, unsigned bits,
            PlateLimits, PgTraceLimits certification, const std::stop_token& stop = {}) noexcept;
    [[nodiscard]] const PlateProof& proof() const& noexcept {
        return proof_;
    }
    [[nodiscard]] const PlateProof& proof() const&& = delete;
    [[nodiscard]] const PlateStiffness& stiffness() const& noexcept {
        return stiffness_;
    }
    [[nodiscard]] const PlateStiffness& stiffness() const&& = delete;

private:
    PlateIntegration(PlateStiffness op, PlateProof&& proof)
        : stiffness_(std::move(op)), proof_(std::move(proof)) {}
    PlateStiffness stiffness_;
    PlateProof proof_;
};
} // namespace uvlas::structure::shell
