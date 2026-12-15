#include "pg_flat_elastic_action.hpp"

#include "pg_material_grid.hpp"
#include "pg_partition_common.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <charconv>
#include <optional>

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr unsigned dim = 3;
constexpr std::uint64_t tensor_width = std::uint64_t{dim} * dim;
constexpr unsigned strain_plane = 18, strain_depth = 4;
constexpr unsigned moment_plane = 2 * strain_plane, moment_depth = 2 * strain_depth;
constexpr unsigned mandel_components = 6;
constexpr unsigned trace_slot = mandel_components;
constexpr unsigned polynomials = mandel_components + 1;

constexpr unsigned planar_count(unsigned degree) noexcept {
    return (degree + 1) * (degree + 2) / 2;
}
constexpr unsigned planar_key(unsigned u, unsigned v) noexcept {
    const auto d = u + v;
    return d * (d + 1) / 2 + u;
}

struct Powers {
    unsigned u, v, depth;
};
constexpr unsigned strain_slots = planar_count(strain_plane) * (strain_depth + 1);
constexpr std::uint64_t strain_width = std::uint64_t{polynomials} * strain_slots;
constexpr std::uint64_t stress_width = std::uint64_t{mandel_components} * strain_slots;

constexpr unsigned strain_key(Powers p) noexcept {
    return p.depth * planar_count(strain_plane) + planar_key(p.u, p.v);
}
constexpr auto all_powers = [] {
    std::array<Powers, strain_slots> result{};
    for (unsigned z = 0; z <= strain_depth; ++z)
        for (unsigned d = 0; d <= strain_plane; ++d)
            for (unsigned u = 0; u <= d; ++u)
                result[strain_key({u, d - u, z})] = {u, d - u, z};
    return result;
}();
constexpr std::array indices{
    std::pair{0U, 0U}, std::pair{1U, 1U}, std::pair{2U, 2U},
    std::pair{1U, 2U}, std::pair{0U, 2U}, std::pair{0U, 1U},
};
template <class T>
auto allocate(ReferenceArithmetic& math, std::uint64_t count) {
    return partition_take(math.plan.allocate<T>(partition_index(count), operation));
}

R integer(ReferenceArithmetic& math, std::uint64_t value) {
    std::array<char, 20> buffer{};
    const auto end = std::to_chars(buffer.data(), buffer.data() + buffer.size(), value).ptr;
    return math.constant({buffer.data(), static_cast<std::size_t>(end - buffer.data())});
}

struct IsotropicLaw {
    const R& lambda;
    const R& twice_mu;
};

IsotropicLaw isotropic(const PgShellElasticLaw& law, ReferenceArithmetic& math) {
    const auto& stiffness = law.stiffness();
    const auto& lambda = stiffness[1].rational;
    const auto& twice_mu = stiffness[3 * mandel_components + 3].rational;
    const auto normal = math.add(lambda, twice_mu);
    const R zero;
    if (twice_mu.sign() <= 0 ||
        math.add(twice_mu, math.mul(math.constant("3"), lambda)).sign() <= 0)
        partition_fail(core::FailureCode::Unsupported);
    for (unsigned j = 0; j < mandel_components; ++j) {
        for (unsigned i = 0; i < mandel_components; ++i) {
            math.visit(1);
            const auto& coefficient = stiffness[i * mandel_components + j];
            const R& expected =
                i < dim && j < dim ? (i == j ? normal : lambda) : (i == j ? twice_mu : zero);
            if (coefficient.radical.sign() != 0 || coefficient.rational != expected)
                partition_fail(core::FailureCode::Unsupported);
        }
    }
    return {lambda, twice_mu};
}

void check_terms(const PgFlatVolumeGradient& gradient, ReferenceArithmetic& math) {
    unsigned previous = 0;
    bool first = true;
    if (gradient.terms.size() == 0 || gradient.jacobian_cubic_metres.sign() <= 0)
        partition_fail(core::FailureCode::InvalidInput);
    for (const auto& term : gradient.terms.values()) {
        math.visit(1);
        if (term.u > strain_plane / 2 || term.v > strain_plane / 2 ||
            term.u + term.v > strain_plane / 2 || term.depth > strain_depth / 2)
            partition_fail(core::FailureCode::PrecisionUnresolved);
        const auto key = strain_key({term.u, term.v, term.depth});
        if (!first && key <= previous)
            partition_fail(core::FailureCode::InvalidInput);
        previous = key;
        first = false;
    }
}

bool has_identity_gradient(const PgFlatVolumeGradient& gradient, ReferenceArithmetic& math) {
    const auto terms = gradient.terms.values();
    const auto& constant = terms.front();
    if (constant.u != 0 || constant.v != 0 || constant.depth != 0)
        return false;
    for (std::size_t i = 0; i < constant.tensor.size(); ++i) {
        math.visit(1);
        const auto& value = constant.tensor[i];
        const bool matches = i % (dim + 1) == 0 ? value.sign() > 0 && value.numerator_bits() == 1 &&
                                                      value.denominator_bits() == 1
                                                : value.sign() == 0;
        if (!matches)
            return false;
    }
    return std::ranges::all_of(terms.subspan(1), [&](const auto& term) {
        return std::ranges::all_of(term.tensor, [&](const R& value) {
            math.visit(1);
            return value.sign() == 0;
        });
    });
}

void match_direction(const PgFlatVolumeGradient& placement, const PgFlatVolumeGradient& direction,
                     ReferenceArithmetic& math) {
    if (direction.kind != PgFlatGradientKind::Direction)
        partition_fail(core::FailureCode::InvalidInput);
    if (direction.patch != placement.patch || direction.volume != placement.volume ||
        direction.triangle != placement.triangle || direction.layer != placement.layer ||
        direction.jacobian_cubic_metres != placement.jacobian_cubic_metres)
        partition_fail(core::FailureCode::StaleGeneration);
    check_terms(direction, math);
}

// Coefficients for six symmetric components and their trace. Each row keeps
// canonical nonzero indices so the moment contraction skips exact zeros only.
class Quadratics {
public:
    explicit Quadratics(ReferenceArithmetic& math)
        : values_(allocate<R>(math, strain_width)),
          indices_(allocate<unsigned>(math, strain_width)) {}

    std::span<R> polynomial(unsigned component) {
        return values_.values().subspan(std::size_t{component} * strain_slots, strain_slots);
    }

    R& coefficient(unsigned component, unsigned term) {
        return polynomial(component)[term];
    }

    [[nodiscard]] const R& coefficient(unsigned component, unsigned term) const {
        return values_.values()[std::size_t{component} * strain_slots + term];
    }

    [[nodiscard]] std::span<const unsigned> nonzero(unsigned component) const {
        return indices_.values().subspan(std::size_t{component} * strain_slots, sizes_[component]);
    }

    void finish(ReferenceArithmetic& math) {
        for (unsigned k = 0; k < strain_slots; ++k) {
            math.visit(1);
            coefficient(trace_slot, k) =
                math.add(math.add(coefficient(0, k), coefficient(1, k)), coefficient(2, k));
        }
        for (unsigned component = 0; component < polynomials; ++component) {
            for (unsigned k = 0; k < strain_slots; ++k) {
                math.visit(1);
                if (coefficient(component, k).sign() != 0)
                    retain_index(component, k);
            }
        }
    }

    void retain_index(unsigned component, unsigned key) {
        indices_.values()[std::size_t{component} * strain_slots + sizes_[component]++] = key;
    }

private:
    core::PlannedBuffer<R> values_;
    core::PlannedBuffer<unsigned> indices_;
    std::array<unsigned, polynomials> sizes_{};
};

auto active_terms(const PgFlatVolumeGradient& gradient, ReferenceArithmetic& math) {
    auto active = allocate<const PgFlatGradientTerm*>(math, gradient.terms.size());
    std::size_t count = 0;
    for (const auto& term : gradient.terms.values()) {
        math.visit(1);
        if (std::ranges::any_of(term.tensor, [](const R& x) { return x.sign() != 0; }))
            active.values()[count++] = &term;
    }
    return std::pair{std::move(active), count};
}

void add_product(R& accumulator, const R& left, const R& right, ReferenceArithmetic& math) {
    if (left.sign() != 0 && right.sign() != 0)
        accumulator = math.add(accumulator, math.mul(left, right));
}

/// E is half the shifted F^T F. The other calls use sym(A^T B).
Quadratics strain(const PgFlatVolumeGradient& a, const PgFlatVolumeGradient& b, bool green,
                  const R& two, ReferenceArithmetic& math) {
    auto [left, left_count] = active_terms(a, math);
    auto [right, right_count] = active_terms(b, math);
    Quadratics output{math};
    for (const auto* x : left.values().first(left_count)) {
        for (const auto* y : right.values().first(right_count)) {
            math.visit(1);
            const auto key = strain_key({x->u + y->u, x->v + y->v, x->depth + y->depth});
            for (unsigned component = 0; component < mandel_components; ++component) {
                const auto [i, j] = indices[component];
                auto& coefficient = output.coefficient(component, key);
                for (unsigned k = 0; k < dim; ++k) {
                    add_product(coefficient, x->tensor[k * dim + i], y->tensor[k * dim + j], math);
                    if (!green && i != j)
                        add_product(coefficient, x->tensor[k * dim + j], y->tensor[k * dim + i],
                                    math);
                }
            }
        }
    }
    if (green) {
        const auto one = math.constant("1");
        for (unsigned i = 0; i < dim; ++i)
            output.coefficient(i, 0) = math.sub(output.coefficient(i, 0), one);
    }
    for (unsigned component = green ? 0 : dim; component < mandel_components; ++component) {
        for (auto& value : output.polynomial(component)) {
            math.visit(1);
            if (value.sign() != 0)
                value = math.div(value, two);
        }
    }
    output.finish(math);
    return output;
}

R weighted_pair(const Quadratics& a, const Quadratics& b, unsigned component,
                const PgFlatMoments& moments, ReferenceArithmetic& math) {
    const auto plane = moments.plane();
    const auto depth = moments.depth();
    R integral;
    for (auto left : a.nonzero(component)) {
        const auto p = all_powers[left];
        const auto& x = a.coefficient(component, left);
        for (auto right : b.nonzero(component)) {
            const auto q = all_powers[right];
            const auto weight =
                math.mul(plane[planar_key(p.u + q.u, p.v + q.v)], depth[p.depth + q.depth]);
            const auto term = math.mul(math.mul(x, b.coefficient(component, right)), weight);
            integral = math.add(integral, term);
        }
    }
    return integral;
}

R elastic_pair(const Quadratics& a, const Quadratics& b, const IsotropicLaw& law,
               const PgFlatMoments& moments, const R& two, ReferenceArithmetic& math) {
    R symmetric;
    for (unsigned component = 0; component < mandel_components; ++component) {
        math.visit(1);
        const auto value = weighted_pair(a, b, component, moments, math);
        symmetric = component < dim ? math.add(symmetric, value)
                                    : math.add(symmetric, math.mul(two, value));
    }
    auto result = math.mul(law.twice_mu, symmetric);
    if (law.lambda.sign() != 0)
        result =
            math.add(result, math.mul(law.lambda, weighted_pair(a, b, trace_slot, moments, math)));
    return result;
}

R magnitude(const R& value, ReferenceArithmetic& math) {
    return value.sign() < 0 ? math.sub(R{}, value) : math.copy(value);
}

struct ProjectionLane {
    R norm, error;
    std::uint64_t rounded_terms{};
};

R project_coefficient(const R& original, std::uint32_t bits, ProjectionLane& lane,
                      ReferenceArithmetic& math) {
    auto center = outward_material_grid(original, bits, GridEnd::Lower, math);
    if (original != center)
        ++lane.rounded_terms;
    if (center.sign() != 0)
        lane.norm = math.add(lane.norm, magnitude(center, math));
    return center;
}

template <std::size_t Count>
void bound_projection_errors(std::array<ProjectionLane, Count>& lanes, const R& spacing,
                             ReferenceArithmetic& math) {
    for (auto& lane : lanes)
        if (lane.rounded_terms != 0)
            lane.error = math.mul(spacing, integer(math, lane.rounded_terms));
}

R product_projection_error(const ProjectionLane& a, const ProjectionLane& b,
                           ReferenceArithmetic& math) {
    // Each canonical monomial is in [0,1], so coefficient l1 errors bound each factor pointwise.
    return math.add(math.mul(a.error, math.add(b.norm, b.error)), math.mul(b.error, a.norm));
}

struct ProjectedStrain {
    Quadratics value;
    std::array<ProjectionLane, polynomials> lanes;
};

ProjectedStrain project_strain(const Quadratics& input, std::uint32_t bits, const R& spacing,
                               ReferenceArithmetic& math) {
    ProjectedStrain result{Quadratics{math}, {}};
    for (unsigned component = 0; component < polynomials; ++component) {
        for (const auto key : input.nonzero(component)) {
            math.visit(1);
            const auto& original = input.coefficient(component, key);
            auto& estimate = result.value.coefficient(component, key);
            estimate = project_coefficient(original, bits, result.lanes[component], math);
            if (estimate.sign() != 0)
                result.value.retain_index(component, key);
        }
    }
    bound_projection_errors(result.lanes, spacing, math);
    return result;
}

struct ProjectedEnergyGradient {
    PgFlatVolumeGradient value;
    std::array<ProjectionLane, tensor_width> lanes;
};

ProjectedEnergyGradient project_energy_gradient(const PgFlatVolumeGradient& input,
                                                std::uint32_t bits, const R& spacing,
                                                ReferenceArithmetic& math) {
    auto terms = allocate<PgFlatGradientTerm>(math, input.terms.size());
    std::array<ProjectionLane, tensor_width> lanes{};
    for (std::size_t i = 0; i < terms.size(); ++i) {
        math.visit(1);
        const auto& from = input.terms.values()[i];
        auto& to = terms.values()[i];
        to.u = from.u;
        to.v = from.v;
        to.depth = from.depth;
        for (unsigned component = 0; component < dim * dim; ++component)
            to.tensor[component] =
                project_coefficient(from.tensor[component], bits, lanes[component], math);
    }
    bound_projection_errors(lanes, spacing, math);
    return {{input.patch,
             input.volume,
             input.triangle,
             input.layer,
             input.kind,
             math.copy(input.jacobian_cubic_metres),
             std::move(terms),
             {}},
            std::move(lanes)};
}

ProjectedStrain bounded_gradient_strain(const ProjectedEnergyGradient& a,
                                        const ProjectedEnergyGradient& b, bool green, const R& two,
                                        ReferenceArithmetic& math) {
    ProjectedStrain result{strain(a.value, b.value, green, two, math), {}};
    const auto error = [&](unsigned i, unsigned j) {
        R bound;
        for (unsigned k = 0; k < dim; ++k)
            bound = math.add(
                bound, product_projection_error(a.lanes[k * dim + i], b.lanes[k * dim + j], math));
        return bound;
    };
    for (unsigned component = 0; component < mandel_components; ++component) {
        const auto [i, j] = indices[component];
        auto radius = error(i, j);
        if (!green && i != j)
            radius = math.add(radius, error(j, i));
        if (green || i != j)
            radius = math.div(radius, two);
        result.lanes[component].error = std::move(radius);
        if (i == j)
            result.lanes[trace_slot].error =
                math.add(result.lanes[trace_slot].error, result.lanes[component].error);
    }
    for (unsigned component = 0; component < polynomials; ++component) {
        auto& norm = result.lanes[component].norm;
        for (const auto key : result.value.nonzero(component)) {
            math.visit(1);
            norm = math.add(norm, magnitude(result.value.coefficient(component, key), math));
        }
    }
    return result;
}

struct EnergyEstimate {
    R center, radius;
};

EnergyEstimate pair_estimate(const ProjectedStrain& a, const ProjectedStrain& b,
                             const IsotropicLaw& law, const PgFlatMoments& moments, const R& two,
                             ReferenceArithmetic& math) {
    // Each canonical monomial has magnitude at most one, and the rule is positive.
    const auto error = [&](unsigned c) {
        return product_projection_error(a.lanes[c], b.lanes[c], math);
    };
    R symmetric;
    for (unsigned component = 0; component < mandel_components; ++component) {
        const auto term = error(component);
        symmetric =
            component < dim ? math.add(symmetric, term) : math.add(symmetric, math.mul(two, term));
    }
    auto radius = math.mul(law.twice_mu, symmetric);
    if (law.lambda.sign() != 0)
        radius = math.add(radius, math.mul(magnitude(law.lambda, math), error(trace_slot)));
    const auto volume = math.mul(moments.plane().front(), moments.depth().front());
    return {elastic_pair(a.value, b.value, law, moments, two, math), math.mul(radius, volume)};
}

PgMaterialEnclosure energy_enclosure(const EnergyEstimate& estimate, const R& measure,
                                     const R& divisor, std::uint32_t bits,
                                     ReferenceArithmetic& math) {
    const auto scale = math.div(measure, divisor);
    const auto lower = math.mul(scale, math.sub(estimate.center, estimate.radius));
    const auto upper = math.mul(scale, math.add(estimate.center, estimate.radius));
    return {outward_material_grid(lower, bits, GridEnd::Lower, math),
            outward_material_grid(upper, bits, GridEnd::Upper, math)};
}

bool exact_width_exceeded(const core::Failure& failure) noexcept {
    const auto& usage = failure.details.resources;
    return failure.code == core::FailureCode::ResourceExceeded && usage &&
           usage->kind == core::ResourceKind::Bits && usage->required > usage->observed;
}

std::uint32_t projection_bits(const PgReferenceLimits& limits, std::uint64_t default_grid = 128) {
    const auto bits =
        static_cast<std::uint32_t>(std::min({default_grid, limits.algebra.maximum_value_bits / 4,
                                             limits.algebra.maximum_work_bits / 8}));
    if (bits == 0)
        partition_fail(core::FailureCode::ResourceExceeded);
    return bits;
}

PgMaterialEnclosure strain_energy(const Quadratics& green, const PgFlatVolumeGradient& placement,
                                  const IsotropicLaw& law, const PgFlatMoments& moments,
                                  const R& measure, const R& two, std::uint64_t input_live,
                                  ReferenceArithmetic& math) {
    try {
        auto energy =
            math.mul(measure, math.div(elastic_pair(green, green, law, moments, two, math), two));
        auto upper = math.copy(energy);
        return {std::move(energy), std::move(upper)};
    } catch (const PartitionAbort& exact) {
        if (!exact_width_exceeded(exact.failure))
            throw;
    }

    // The absolute parent-energy enclosure also bounds the Armijo comparison.
    // Preserve small certified decreases near equilibrium as in the force projection.
    const auto bits = projection_bits(math.limits, 256);
    math.leaf_limits = math.limits.algebra;
    // The strain stays exact for the original-force contraction below.
    const auto base_live = partition_add(
        input_live, 2 * strain_width + std::uint64_t{2} * polynomials + reference_live_rationals);
    math.admit(base_live);
    math.charge();
    const auto spacing = rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
    // The original internal force still uses the exact Green strain. The early
    // projection reduces the width of the separate energy contraction.
    bool gradient_admitted = false;
    try {
        math.leaf_limits = math.limits.algebra;
        const auto slots = partition_mul(tensor_width, partition_add(placement.terms.size(), 2));
        math.admit(partition_add(base_live, partition_add(slots, 1)));
        gradient_admitted = true;
        const auto projected_gradient = project_energy_gradient(placement, bits, spacing, math);
        const auto strain =
            bounded_gradient_strain(projected_gradient, projected_gradient, true, two, math);
        return energy_enclosure(pair_estimate(strain, strain, law, moments, two, math), measure,
                                two, bits, math);
    } catch (const PartitionAbort& projected) {
        const bool exceeds_optional_admission =
            !gradient_admitted && projected.failure.code == core::FailureCode::ResourceExceeded;
        if (!exceeds_optional_admission && !exact_width_exceeded(projected.failure))
            throw;
    }
    math.leaf_limits = math.limits.algebra;
    math.admit(base_live);
    const auto projected = project_strain(green, bits, spacing, math);
    return energy_enclosure(pair_estimate(projected, projected, law, moments, two, math), measure,
                            two, bits, math);
}

using Symmetric = std::array<R, mandel_components>;
using Tensor = PgFlatGradientDual;
constexpr unsigned native_plane = strain_plane / 2, native_depth = strain_depth / 2;
constexpr unsigned cubic_plane = strain_plane + native_plane;
constexpr unsigned cubic_depth = strain_depth + native_depth;
constexpr unsigned cubic_slots = planar_count(cubic_plane) * (cubic_depth + 1);
constexpr unsigned native_slots = planar_count(native_plane) * (native_depth + 1);
constexpr std::uint64_t native_tensor_slots = tensor_width * native_slots;

unsigned cubic_key(Powers p) noexcept {
    return p.depth * planar_count(cubic_plane) + planar_key(p.u, p.v);
}

struct Stress {
    core::PlannedBuffer<Symmetric> values;
    core::PlannedBuffer<unsigned> keys;
    std::size_t count;
};

Stress second_piola(const Quadratics& strain, const IsotropicLaw& law, ReferenceArithmetic& math) {
    auto sums = allocate<Symmetric>(math, strain_slots);
    auto keys = allocate<unsigned>(math, strain_slots);
    std::size_t count = 0;
    for (unsigned k = 0; k < strain_slots; ++k) {
        math.visit(1);
        auto& value = sums.values()[k];
        const auto& trace = strain.coefficient(trace_slot, k);
        R normal;
        if (trace.sign() != 0 && law.lambda.sign() != 0)
            normal = math.mul(trace, law.lambda);
        bool active = false;
        for (unsigned c = 0; c < mandel_components; ++c) {
            const auto& coefficient = strain.coefficient(c, k);
            if (coefficient.sign() != 0)
                value[c] = math.mul(coefficient, law.twice_mu);
            if (c < dim && normal.sign() != 0)
                value[c] = math.add(value[c], normal);
            active |= value[c].sign() != 0;
        }
        if (active)
            keys.values()[count++] = k;
    }
    return {std::move(sums), std::move(keys), count};
}

constexpr std::array<unsigned, 9> symmetric_index{0, 5, 4, 5, 1, 3, 4, 3, 2};

void add_first_piola(const PgFlatVolumeGradient& f, const Stress& s, std::span<Tensor> output,
                     ReferenceArithmetic& math) {
    auto [active, count] = active_terms(f, math);
    for (const auto* term : active.values().first(count)) {
        for (const auto k : s.keys.values().first(s.count)) {
            math.visit(1);
            const auto power = all_powers[k];
            auto& p = output[cubic_key(
                {term->u + power.u, term->v + power.v, term->depth + power.depth})];
            const auto& sym = s.values.values()[k];
            for (unsigned i = 0; i < dim; ++i)
                for (unsigned j = 0; j < dim; ++j)
                    for (unsigned a = 0; a < dim; ++a)
                        add_product(p[i * dim + j], term->tensor[i * dim + a],
                                    sym[symmetric_index[a * dim + j]], math);
        }
    }
}

struct ActiveStress {
    Powers powers{};
    const Tensor* tensor{};
};

auto active_stress(std::span<const Tensor> coefficients, ReferenceArithmetic& math) {
    auto output = allocate<ActiveStress>(math, cubic_slots);
    std::size_t count = 0;
    for (unsigned depth = 0; depth <= cubic_depth; ++depth)
        for (unsigned degree = 0; degree <= cubic_plane; ++degree)
            for (unsigned u = 0; u <= degree; ++u) {
                math.visit(1);
                const Powers powers{u, degree - u, depth};
                const auto& value = coefficients[cubic_key(powers)];
                if (std::ranges::any_of(value, [](const R& q) { return q.sign() != 0; }))
                    output.values()[count++] = {powers, &value};
            }
    return std::pair{std::move(output), count};
}

core::PlannedBuffer<Tensor> stress_moments(std::span<const Tensor> stress,
                                           const PgFlatMoments& moments, const R& measure,
                                           ReferenceArithmetic& math) {
    const auto [terms, count] = active_stress(stress, math);
    auto output = allocate<Tensor>(math, native_slots);
    std::size_t slot = 0;
    for (unsigned depth = 0; depth <= native_depth; ++depth)
        for (unsigned degree = 0; degree <= native_plane; ++degree)
            for (unsigned u = 0; u <= degree; ++u) {
                math.visit(1);
                auto& response = output.values()[slot++];
                for (const auto& term : terms.values().first(count)) {
                    const auto p = term.powers;
                    const auto surface = planar_key(u + p.u, degree - u + p.v);
                    const auto w =
                        math.mul(moments.plane()[surface], moments.depth()[depth + p.depth]);
                    for (unsigned i = 0; i < dim * dim; ++i)
                        add_product(response[i], (*term.tensor)[i], w, math);
                }
                for (R& value : response)
                    if (value.sign() != 0)
                        value = math.mul(value, measure);
            }
    return output;
}

PgReferenceLimits for_scatter(const ReferenceArithmetic& math, std::uint64_t live) {
    auto limits = math.limits;
    limits.maximum_scalar_operations -= math.scalar_operations;
    limits.maximum_partition_visits -= math.partition_visits;
    math.reserve_nested_rationals(limits.algebra, live);
    return limits;
}

auto scatter(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
             std::span<const Tensor> coefficients, const PgFlatMoments& moments, std::uint64_t live,
             ReferenceArithmetic& math) {
    const auto dual = stress_moments(coefficients, moments, f.jacobian_cubic_metres, math);
    PgReferenceCallInfo spent;
    auto result = scatter_pg_flat_gradient(patch, f, dual.values(), for_scatter(math, live),
                                           math.plan, spent);
    math.charge(spent.scalar_operations);
    math.visit(spent.partition_visits);
    return partition_take(std::move(result));
}

Tensor piola_radius(std::span<const ProjectionLane, tensor_width> f,
                    std::span<const ProjectionLane, mandel_components> s,
                    ReferenceArithmetic& math) {
    Tensor radius;
    for (unsigned i = 0; i < dim; ++i)
        for (unsigned j = 0; j < dim; ++j)
            for (unsigned a = 0; a < dim; ++a) {
                const auto& g = f[i * dim + a];
                const auto& h = s[symmetric_index[a * dim + j]];
                const auto term = product_projection_error(g, h, math);
                radius[i * dim + j] = math.add(radius[i * dim + j], term);
            }
    return radius;
}

using NativeEnclosures = core::PlannedBuffer<PgShellCartesianEnclosure>;

NativeEnclosures enclose_force(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                               const PgFlatMoments& moments, const Tensor& piola_error,
                               std::span<const PgCartesianExactPosition> center, std::uint32_t bits,
                               std::uint64_t live, ReferenceArithmetic& math) {
    auto columns = allocate<core::Index>(math, center.size());
    for (std::size_t i = 0; i < columns.size(); ++i) {
        math.visit(1);
        columns.values()[i] = partition_index(i);
    }
    const auto output_slots = partition_mul(dim, center.size());
    const auto basis = partition_take(PgFlatOriginalBasisVolume::prepare(
        patch, f, columns.values(), for_scatter(math, partition_add(live, output_slots)),
        math.plan));
    math.charge(basis.work().scalar_operations);
    math.visit(basis.work().partition_visits);
    math.leaf_limits = math.limits.algebra;
    const auto all_live = partition_add(partition_add(live, basis.retained_rational_slots()),
                                        partition_mul(3, output_slots));
    math.admit(all_live);
    auto output = allocate<PgShellCartesianEnclosure>(math, center.size());
    for (std::size_t i = 0; i < center.size(); ++i) {
        std::array<R, dim> absolute_moment;
        for (const auto& term : partition_take(basis.gradient(i))) {
            math.visit(1);
            const auto weight =
                math.mul(moments.plane()[planar_key(term.u, term.v)], moments.depth()[term.depth]);
            for (unsigned j = 0; j < dim; ++j)
                if (term.physical[j].sign() != 0)
                    absolute_moment[j] = math.add(
                        absolute_moment[j], math.mul(weight, magnitude(term.physical[j], math)));
        }
        for (unsigned a = 0; a < dim; ++a) {
            R radius;
            for (unsigned j = 0; j < dim; ++j)
                add_product(radius, piola_error[a * dim + j], absolute_moment[j], math);
            radius = math.mul(radius, basis.measure());
            const auto lower = math.sub(center[i][a], radius);
            const auto upper = math.add(center[i][a], radius);
            output.values()[i][a] = {outward_material_grid(lower, bits, GridEnd::Lower, math),
                                     outward_material_grid(upper, bits, GridEnd::Upper, math)};
        }
    }
    return output;
}

NativeEnclosures projected_force(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                                 const Stress& s, std::span<Tensor> first_piola,
                                 const PgFlatMoments& moments, std::uint32_t bits,
                                 std::uint64_t live, ReferenceArithmetic& math) {
    // Exact F, S and geometry remain available while projecting their factors.
    const auto extra = partition_add(partition_mul(tensor_width, f.terms.size()), stress_width);
    math.leaf_limits = math.limits.algebra;
    const auto projected_live = partition_add(partition_add(live, extra), 1);
    math.admit(partition_add(projected_live, native_tensor_slots));
    math.charge();
    const auto spacing = rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
    const auto radius = [&] {
        auto terms = allocate<PgFlatGradientTerm>(math, f.terms.size());
        std::array<ProjectionLane, tensor_width> f_lanes;
        std::array<ProjectionLane, mandel_components> s_lanes;
        for (std::size_t i = 0; i < terms.size(); ++i) {
            math.visit(1);
            const auto& from = f.terms.values()[i];
            auto& to = terms.values()[i];
            to.u = from.u;
            to.v = from.v;
            to.depth = from.depth;
            for (unsigned component = 0; component < dim * dim; ++component)
                to.tensor[component] =
                    project_coefficient(from.tensor[component], bits, f_lanes[component], math);
        }
        auto projected_stress = allocate<Symmetric>(math, strain_slots);
        auto keys = allocate<unsigned>(math, s.count);
        std::ranges::copy(s.keys.values().first(s.count), keys.values().begin());
        for (const auto k : keys.values()) {
            math.visit(1);
            for (unsigned component = 0; component < mandel_components; ++component)
                projected_stress.values()[k][component] = project_coefficient(
                    s.values.values()[k][component], bits, s_lanes[component], math);
        }
        const PgFlatVolumeGradient projected_gradient{
            f.patch,          f.volume, f.triangle,
            f.layer,          f.kind,   math.copy(f.jacobian_cubic_metres),
            std::move(terms), {}};
        const Stress projected_s{std::move(projected_stress), std::move(keys), s.count};
        for (auto& term : first_piola) {
            math.visit(1);
            term = {};
        }
        add_first_piola(projected_gradient, projected_s, first_piola, math);
        bound_projection_errors(f_lanes, spacing, math);
        bound_projection_errors(s_lanes, spacing, math);
        return piola_radius(f_lanes, s_lanes, math);
    }();
    // The canonical native gradient is exact and the fitted primary moments
    // were checked against positive independent and continuous moments.
    const auto with_radius = partition_add(live, dim * dim + 1);
    math.leaf_limits = math.limits.algebra;
    math.admit(partition_add(with_radius, native_tensor_slots));
    const auto center = scatter(patch, f, first_piola, moments, with_radius, math);
    return enclose_force(patch, f, moments, radius, center.values(), bits, with_radius, math);
}

// Leave room for the quartic energy, material coefficients, and exact moment
// contractions before attempting the finer grid. The existing grid remains a
// recovery path if the finer action exhausts the available rational width.
template <class Project>
auto project_force_on_admitted_grid(const PgReferenceLimits& limits, bool allow_coarse,
                                    Project project) {
    constexpr std::uint64_t fine_bits = 384;
    const auto baseline = projection_bits(limits, 256);
    if (limits.algebra.maximum_value_bits / 8 >= fine_bits &&
        limits.algebra.maximum_work_bits / 8 >= fine_bits) {
        try {
            return project(static_cast<std::uint32_t>(fine_bits));
        } catch (const PartitionAbort& error) {
            if (!exact_width_exceeded(error.failure))
                throw;
        }
    }
    try {
        return project(baseline);
    } catch (const PartitionAbort& error) {
        const auto coarse = projection_bits(limits);
        if (!allow_coarse || baseline == coarse || !exact_width_exceeded(error.failure))
            throw;
        return project(coarse);
    }
}

NativeEnclosures original_force(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                                const Stress& s, std::span<Tensor> first_piola,
                                const PgFlatMoments& moments, std::uint64_t live,
                                std::optional<std::uint32_t>& force_grid,
                                ReferenceArithmetic& math) {
    try {
        add_first_piola(f, s, first_piola, math);
        auto exact = scatter(patch, f, first_piola, moments, live, math);
        const auto rows = partition_mul(dim, exact.size());
        math.leaf_limits = math.limits.algebra;
        math.admit(partition_add(live, partition_mul(3, rows)));
        auto force = allocate<PgShellCartesianEnclosure>(math, exact.size());
        for (std::size_t i = 0; i < exact.size(); ++i)
            for (unsigned a = 0; a < dim; ++a) {
                auto& entry = exact.values()[i][a];
                auto upper = math.copy(entry);
                force.values()[i][a] = {std::move(entry), std::move(upper)};
            }
        return force;
    } catch (const PartitionAbort& error) {
        if (!exact_width_exceeded(error.failure))
            throw;
    }
    // The force enclosure serves componentwise Newton residuals, which can
    // require much tighter absolute widths than the strain energy.
    return project_force_on_admitted_grid(math.limits, true, [&](std::uint32_t bits) {
        auto force = projected_force(patch, f, s, first_piola, moments, bits, live, math);
        force_grid = bits;
        return force;
    });
}

PgFlatOriginalElasticVolumeAction
projected_original_action(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                          const IsotropicLaw& material, const PgFlatMoments& moments, const R& two,
                          std::uint32_t bits, std::uint64_t live, ReferenceArithmetic& math) {
    math.leaf_limits = math.limits.algebra;
    const auto gradient_slots = partition_mul(tensor_width, partition_add(f.terms.size(), 2));
    const auto projected_live =
        partition_add(live, partition_add(gradient_slots, 4 * polynomials + 3));
    math.admit(partition_add(projected_live, native_tensor_slots));
    math.charge();
    const auto spacing = rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
    const auto gradient = project_energy_gradient(f, bits, spacing, math);
    const auto green = bounded_gradient_strain(gradient, gradient, true, two, math);
    auto energy = energy_enclosure(pair_estimate(green, green, material, moments, two, math),
                                   f.jacobian_cubic_metres, two, bits, math);

    const auto stress = second_piola(green.value, material, math);
    std::array<ProjectionLane, mandel_components> stress_lanes{};
    const auto lambda = magnitude(material.lambda, math);
    for (unsigned c = 0; c < mandel_components; ++c) {
        // S = 2 mu E + lambda tr(E) I. Retain both the projected polynomial
        // norm and a bound on the error against the original gradient.
        auto& lane = stress_lanes[c];
        lane.error = math.mul(material.twice_mu, green.lanes[c].error);
        if (c < dim)
            lane.error = math.add(lane.error, math.mul(lambda, green.lanes[trace_slot].error));
        for (const auto k : stress.keys.values().first(stress.count)) {
            math.visit(1);
            lane.norm = math.add(lane.norm, magnitude(stress.values.values()[k][c], math));
        }
    }
    auto first_piola = allocate<Tensor>(math, cubic_slots);
    add_first_piola(gradient.value, stress, first_piola.values(), math);
    const auto radius = piola_radius(gradient.lanes, stress_lanes, math);
    const auto center = scatter(patch, f, first_piola.values(), moments, projected_live, math);
    auto force =
        enclose_force(patch, f, moments, radius, center.values(), bits, projected_live, math);
    math.cancel();
    return {f.patch,          f.volume,     f.layer,     std::move(energy),
            std::move(force), std::nullopt, math.info(), bits};
}

constexpr unsigned gradient_lanes = dim * dim;
constexpr std::uint64_t native_dual_slots = std::uint64_t{native_slots} * gradient_lanes * dim;
constexpr unsigned packed_key(unsigned first, unsigned second) noexcept {
    const auto lo = std::min(first, second);
    const auto hi = std::max(first, second);
    return hi * (hi + 1) / 2 + lo;
}

constexpr std::array<unsigned, 9> symmetric_slot{0, 5, 4, 5, 1, 3, 4, 3, 2};

constexpr unsigned tangent_table_count = packed_key(gradient_lanes - 1, gradient_lanes - 1) + 1;

enum ReferenceTangentTable : std::uint8_t { Lambda, Mu, Normal, Zero };

constexpr auto reference_tangent_indices = [] {
    std::array<unsigned, tangent_table_count> result{};
    for (unsigned second = 0; second < gradient_lanes; ++second) {
        for (unsigned first = 0; first <= second; ++first) {
            const unsigned i = first / dim, j = first % dim;
            const unsigned k = second / dim, l = second % dim;
            auto& slot = result[packed_key(first, second)];
            if (i == j && k == l)
                slot = first == second ? Normal : Lambda;
            else if ((i == l && j == k) || (i == k && j == l))
                slot = Mu;
            else
                slot = Zero;
        }
    }
    return result;
}();

struct NativeMomentTables {
    std::span<const core::PlannedBuffer<R>> owned;
    std::span<const unsigned> indices;
};

void tangent_polynomial(unsigned first, unsigned second,
                        std::span<const PgFlatGradientTerm* const> gradient, const Stress& s,
                        const IsotropicLaw& law, const R& mu, std::span<R> coefficient,
                        ReferenceArithmetic& math) {
    const unsigned i = first / dim, j = first % dim;
    const unsigned k = second / dim, l = second % dim;
    for (const auto* x : gradient) {
        const auto f_ij = math.mul(x->tensor[first], law.lambda);
        const auto f_il = math.mul(x->tensor[i * dim + l], mu);
        std::array<R, dim> gram_left;
        if (j == l)
            for (unsigned a = 0; a < dim; ++a)
                gram_left[a] = math.mul(x->tensor[i * dim + a], mu);
        for (const auto* y : gradient) {
            math.visit(1);
            auto& q = coefficient[strain_key({x->u + y->u, x->v + y->v, x->depth + y->depth})];
            add_product(q, f_ij, y->tensor[second], math);
            add_product(q, f_il, y->tensor[k * dim + j], math);
            if (j == l)
                for (unsigned a = 0; a < dim; ++a)
                    add_product(q, gram_left[a], y->tensor[k * dim + a], math);
        }
    }
    if (i == k) {
        for (const auto key : s.keys.values().first(s.count)) {
            math.visit(1);
            const auto& geometric = s.values.values()[key][symmetric_slot[l * dim + j]];
            if (geometric.sign() != 0)
                coefficient[key] = math.add(coefficient[key], geometric);
        }
    }
}

constexpr unsigned native_key(Powers p) noexcept {
    return p.depth * planar_count(native_plane) + planar_key(p.u, p.v);
}

struct NativeProbePowers {
    std::array<Powers, native_slots> powers{};
    std::array<unsigned, native_slots> axes{};
    std::size_t count = 0;

    void include(std::span<const PgFlatScalarGradientTerm> gradient, ReferenceArithmetic& math) {
        for (const auto& term : gradient) {
            math.visit(1);
            const Powers p{term.u, term.v, term.depth};
            auto& mask = axes[native_key(p)];
            if (mask == 0)
                powers[count++] = p;
            for (unsigned j = 0; j < dim; ++j)
                if (term.physical[j].sign() != 0)
                    mask |= 1U << j;
        }
    }
};

// Slots per monomial: world row axis * dim + world column axis, then derivative.
using NativeDual = std::array<std::array<R, dim>, gradient_lanes>;

void native_dual(std::span<NativeDual> destination, const NativeProbePowers& probes,
                 std::span<const PgFlatScalarGradientTerm> trial, NativeMomentTables entries,
                 ReferenceArithmetic& math) {
    for (const auto p : std::span{probes.powers}.first(probes.count)) {
        math.visit(1);
        const auto at = native_key(p);
        auto& response = destination[at];
        response = {};
        const auto mask = probes.axes[at];
        for (const auto& q : trial) {
            math.visit(1);
            const auto key = strain_key({p.u + q.u, p.v + q.v, p.depth + q.depth});
            for (unsigned j = 0; j < dim; ++j) {
                if ((mask & (1U << j)) == 0)
                    continue;
                for (unsigned l = 0; l < dim; ++l) {
                    if (q.physical[l].sign() == 0)
                        continue;
                    for (unsigned a = 0; a < dim; ++a)
                        for (unsigned b = 0; b < dim; ++b) {
                            const auto index =
                                entries.indices[packed_key(a * dim + j, b * dim + l)];
                            const auto& table = entries.owned[index];
                            if (table.size() != 0)
                                add_product(response[a * dim + b][j], q.physical[l],
                                            table.values()[key], math);
                        }
                }
            }
        }
    }
}

Tensor native_block(std::span<const PgFlatScalarGradientTerm> probe,
                    std::span<const NativeDual> dual, bool diagonal, ReferenceArithmetic& math) {
    Tensor block;
    for (const auto& term : probe) {
        math.visit(1);
        const auto& response = dual[native_key({term.u, term.v, term.depth})];
        for (unsigned b = 0; b < dim; ++b)
            for (unsigned a = 0; a < (diagonal ? b + 1 : dim); ++a)
                for (unsigned j = 0; j < dim; ++j)
                    add_product(block[a * dim + b], term.physical[j], response[a * dim + b][j],
                                math);
    }
    return block;
}

template <class T>
struct NativeDualClear {
    core::PlannedBuffer<T>& storage;
    ~NativeDualClear() {
        for (auto& cell : storage.values())
            cell = {};
    }
};

std::size_t assemble_rational_native(std::span<PgFlatNativeStiffnessEntry> output,
                                     const PgFlatOriginalBasisVolume& basis,
                                     NativeMomentTables entries, ReferenceArithmetic& math,
                                     core::PlannedBuffer<NativeDual>& response) {
    const auto columns = basis.columns();
    std::size_t used = 0;
    if (response.size() == 0)
        response = allocate<NativeDual>(math, native_slots);
    const NativeDualClear reset{response};
    NativeProbePowers probe_powers;
    // For fixed right gradient, apply the moment operator only once
    // to each active probe monomial and physical derivative. Then
    // dot that dual with each left basis gradient. All operations
    // remain exact, including cancellations across probe terms.
    for (std::size_t right = 0; right < columns.size(); ++right) {
        math.visit(1);
        const auto trial = partition_take(basis.gradient(right));
        probe_powers.include(trial, math);
        if (trial.empty())
            continue;
        native_dual(response.values(), probe_powers, trial, entries, math);
        for (std::size_t left = 0; left <= right; ++left) {
            math.visit(1);
            const auto probe = partition_take(basis.gradient(left));
            auto block = native_block(probe, response.values(), left == right, math);
            for (unsigned b = 0; b < dim; ++b)
                for (unsigned a = 0; a < (left == right ? b + 1 : dim); ++a) {
                    auto& coefficient = block[a * dim + b];
                    if (coefficient.sign() != 0)
                        output[used++] = {columns[left] * dim + a, columns[right] * dim + b,
                                          std::move(coefficient)};
                }
        }
    }
    return used;
}

// The coefficient l1 norm bounds the Frobenius norm everywhere on the
// canonical triangle and layer. Include the full positive physical measure.
PgFlatVolumeGradient project_tangent_gradient(const PgFlatVolumeGradient& f,
                                              const IsotropicLaw& law, const PgFlatMoments& moments,
                                              R& error, ReferenceArithmetic& math) {
    const auto bits = projection_bits(math.limits, 256);
    auto terms = allocate<PgFlatGradientTerm>(math, f.terms.size());
    ProjectionLane envelope;
    for (std::size_t i = 0; i < terms.size(); ++i) {
        math.visit(1);
        const auto& original = f.terms.values()[i];
        auto& center = terms.values()[i];
        center.u = original.u;
        center.v = original.v;
        center.depth = original.depth;
        for (std::size_t lane = 0; lane < center.tensor.size(); ++lane)
            center.tensor[lane] = project_coefficient(original.tensor[lane], bits, envelope, math);
    }
    if (envelope.rounded_terms != 0) {
        const auto spacing =
            rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
        const auto delta = math.mul(spacing, integer(math, envelope.rounded_terms));
        const auto sum_norms = math.add(math.add(envelope.norm, envelope.norm), delta);

        // The difference of the StVK tangent actions at F and C is bounded
        // by (3 mu + 9 |lambda|/2) (||F||+||C||) ||F-C|| ||H||.
        // twice_mu is already twice the nonnegative shear modulus.
        const auto stiffness =
            math.div(math.add(math.mul(math.constant("3"), law.twice_mu),
                              math.mul(math.constant("9"), magnitude(law.lambda, math))),
                     math.constant("2"));
        const auto volume = math.mul(f.jacobian_cubic_metres,
                                     math.mul(moments.plane().front(), moments.depth().front()));
        error = math.mul(volume, math.mul(stiffness, math.mul(sum_norms, delta)));
    }
    return {f.patch,          f.volume, f.triangle,
            f.layer,          f.kind,   math.copy(f.jacobian_cubic_metres),
            std::move(terms), {}};
}

R maximum_gradient_norm(const PgFlatOriginalBasisVolume& basis, ReferenceArithmetic& math) {
    R maximum;
    for (std::size_t i = 0; i < basis.columns().size(); ++i) {
        R norm;
        for (const auto& term : partition_take(basis.gradient(i))) {
            math.visit(1);
            for (const auto& component : term.physical)
                if (component.sign() != 0)
                    norm = math.add(norm, magnitude(component, math));
        }
        if (math.compare(norm, maximum) > 0)
            maximum = std::move(norm);
    }
    return maximum;
}

constexpr std::uint32_t tangent_grid_bits = 128;

using ScaledGradient = std::array<Integer, dim>;
using ScaledDual = std::array<ScaledGradient, gradient_lanes>;

void check_native_width(std::uint64_t width, std::uint64_t cap) {
    if (width > cap) {
        core::FailureDetails details;
        details.resources = core::ResourceUsage{core::ResourceKind::Bits, width, cap};
        throw PartitionAbort{{core::FailureCode::ResourceExceeded, operation, details}};
    }
}

void include_denominator(Integer& common, const R& value, ReferenceArithmetic& math) {
    if (value.sign() == 0)
        return;
    math.charge(3);
    check_native_width(value.denominator_bits(), math.limits.algebra.maximum_work_bits);
    const auto d = rank_copy_integer<Integer>(ExactFactory::value(value).backend().denom());
    if (common % d == 0)
        return;
    const Integer factor = d / boost::multiprecision::gcd(common, d);
    check_native_width(partition_add(rank_bits(common), rank_bits(factor)),
                       math.limits.algebra.maximum_work_bits);
    common *= factor;
}

Integer scale_native(const Integer& common, const R& value, ReferenceArithmetic& math) {
    if (value.sign() == 0)
        return {};
    math.charge(2);
    const auto& raw = ExactFactory::value(value).backend();
    const Integer quotient = common / rank_copy_integer<Integer>(raw.denom());
    check_native_width(partition_add(rank_bits(quotient), value.numerator_bits()),
                       math.limits.algebra.maximum_work_bits);
    return quotient * rank_copy_integer<Integer>(raw.num());
}

void add_native_product(Integer& sum, const Integer& a, const Integer& b,
                        ReferenceArithmetic& math) {
    if (a == 0 || b == 0)
        return;
    math.charge(2);
    const Integer product = a * b;
    sum += product;
}

struct NativeDenominator {
    Integer full;
    Integer odd;
    std::uint64_t twos = 0;
};

R materialize_scaled_native(const Integer& numerator, const NativeDenominator& scale,
                            bool outward_grid, ReferenceArithmetic& math) {
    if (!outward_grid) {
        // All entries share the denominator. Remove its power of two before
        // computing the remaining GCD, which only needs the odd component.
        math.charge(2);
        const auto magnitude = rank_abs(numerator);
        const auto shift =
            std::min<std::uint64_t>(scale.twos, boost::multiprecision::lsb(magnitude));
        Integer n = magnitude >> shift;
        const auto divisor = rank_gcd(math, n, scale.odd);
        math.charge(partition_mul(divisor.backend().size(),
                                  partition_add(n.backend().size(), scale.odd.backend().size())));
        n /= divisor;
        if (numerator < 0)
            n = -n;
        Integer d = scale.odd / divisor;
        d <<= scale.twos - shift;
        return rank_exact(RankFraction<Integer>{std::move(n), std::move(d)}, math.leaf_limits,
                          math.plan);
    }

    // The lower endpoint has error at most one grid spacing,
    // including when it is zero and omitted from storage.
    constexpr auto grid = tangent_grid_bits;
    check_native_width(partition_add(rank_bits(numerator), grid + 1),
                       math.limits.algebra.maximum_work_bits);
    math.charge(4);
    Integer scaled = rank_abs(numerator);
    scaled <<= grid;
    Integer units, remainder;
    boost::multiprecision::divide_qr(scaled, scale.full, units, remainder);
    if (numerator < 0) {
        if (remainder != 0)
            ++units;
        units = -units;
    }
    using Fixed = RankInteger<32768>;
    check_native_width(rank_bits(units),
                       std::min<std::uint64_t>(32768, math.limits.algebra.maximum_work_bits));
    return rank_materialize_dyadic(rank_copy_integer<Fixed>(units.backend()), grid,
                                   math.leaf_limits, math.plan);
}

std::optional<std::size_t> assemble_scaled_native(std::span<PgFlatNativeStiffnessEntry> output,
                                                  const PgFlatOriginalBasisVolume& basis,
                                                  NativeMomentTables moments,
                                                  std::uint64_t retained_moments, bool outward_grid,
                                                  ReferenceArithmetic& math,
                                                  core::PlannedBuffer<ScaledDual>& dual) {
    const auto columns = basis.columns();
    std::uint64_t terms = 0, maximum_terms = 0;
    // Admit aggregate-sized integer work before constructing the shared denominators.
    math.admit(partition_add(
        reference_live_rationals,
        partition_add(output.size(),
                      partition_add(retained_moments, basis.retained_rational_slots()))));
    // A common denominator for gradients and another for moments make both
    // contractions exact integer sums. Only publication depends on the mode.
    Integer dg{1}, dm{1};
    for (std::size_t k = 0; k < columns.size(); ++k) {
        const auto gradient = partition_take(basis.gradient(k));
        terms = partition_add(terms, gradient.size());
        maximum_terms = std::max<std::uint64_t>(maximum_terms, gradient.size());
        for (const auto& term : gradient) {
            math.visit(1);
            for (const auto& component : term.physical)
                include_denominator(dg, component, math);
        }
    }
    std::uint64_t table_slots = 0;
    for (const auto& table : moments.owned) {
        table_slots = partition_add(table_slots, table.size());
        for (const auto& value : table.values()) {
            math.visit(1);
            include_denominator(dm, value, math);
        }
    }
    const auto integer_slots = partition_add(partition_add(partition_mul(terms, dim), table_slots),
                                             partition_add(native_dual_slots, gradient_lanes));
    const auto live =
        partition_add(partition_add(reference_live_rationals, integer_slots),
                      partition_add(output.size(), partition_add(retained_moments,
                                                                 basis.retained_rational_slots())));
    if (!outward_grid) {
        RankSizer storage;
        storage.add<ScaledGradient>(terms);
        storage.add<std::uint64_t>(partition_add(columns.size(), 1));
        storage.add<core::PlannedBuffer<Integer>>(moments.owned.size());
        storage.add<Integer>(table_slots);
        if (dual.size() == 0)
            storage.add<ScaledDual>(native_slots);
        if (storage.bytes > math.plan.remaining_bytes())
            return std::nullopt;
    }
    math.leaf_limits = math.limits.algebra;
    try {
        math.admit(live);
    } catch (const PartitionAbort& refusal) {
        if (outward_grid || refusal.failure.code != core::FailureCode::ResourceExceeded)
            throw;
        // The rational route can use a smaller simultaneous working set.
        return std::nullopt;
    }

    auto scaled_gradients = allocate<ScaledGradient>(math, terms);
    auto offsets = allocate<std::uint64_t>(math, partition_add(columns.size(), 1));
    auto scaled_moments = allocate<core::PlannedBuffer<Integer>>(math, moments.owned.size());
    if (dual.size() == 0)
        dual = allocate<ScaledDual>(math, native_slots);
    const NativeDualClear reset{dual};
    std::uint64_t gradient_bits = 0, moment_bits = 0;
    std::size_t offset = 0;
    for (std::size_t k = 0; k < columns.size(); ++k) {
        offsets.values()[k] = offset;
        for (const auto& term : partition_take(basis.gradient(k))) {
            math.visit(1);
            for (unsigned axis = 0; axis < dim; ++axis) {
                auto& component = scaled_gradients.values()[offset][axis];
                component = scale_native(dg, term.physical[axis], math);
                gradient_bits = std::max(gradient_bits, rank_bits(component));
            }
            ++offset;
        }
    }
    offsets.values().back() = offset;
    for (std::size_t k = 0; k < moments.owned.size(); ++k) {
        if (moments.owned[k].size() == 0)
            continue;
        auto table = allocate<Integer>(math, moments.owned[k].size());
        for (std::size_t j = 0; j < table.size(); ++j) {
            math.visit(1);
            table.values()[j] = scale_native(dm, moments.owned[k].values()[j], math);
            moment_bits = std::max(moment_bits, rank_bits(table.values()[j]));
        }
        scaled_moments.values()[k] = std::move(table);
    }
    const auto scalar_terms = partition_mul(dim, maximum_terms);
    const auto sum_bits = partition_add(partition_add(partition_mul(2, gradient_bits), moment_bits),
                                        partition_mul(2, partition_log(scalar_terms)));
    const auto denominator_bits = partition_add(partition_mul(2, rank_bits(dg)), rank_bits(dm));
    check_native_width(std::max(sum_bits, denominator_bits), math.limits.algebra.maximum_work_bits);
    math.charge(2);
    Integer denominator = dg * dg;
    denominator *= dm;
    const std::uint64_t twos = outward_grid ? 0U : boost::multiprecision::lsb(denominator);
    auto odd = outward_grid ? Integer{1} : Integer{denominator >> twos};
    const NativeDenominator scale{std::move(denominator), std::move(odd), twos};

    NativeProbePowers probes;
    std::size_t used = 0;
    for (std::size_t right = 0; right < columns.size(); ++right) {
        math.visit(1);
        const auto trial = partition_take(basis.gradient(right));
        probes.include(trial, math);
        if (trial.empty())
            continue;
        const auto right_coefficients =
            scaled_gradients.values().subspan(offsets.values()[right], trial.size());
        for (const auto p : std::span{probes.powers}.first(probes.count)) {
            math.visit(1);
            const auto at = native_key(p);
            auto& response = dual.values()[at];
            response = {};
            const auto mask = probes.axes[at];
            for (std::size_t index = 0; index < trial.size(); ++index) {
                math.visit(1);
                const auto& q = trial[index];
                const auto key = strain_key({p.u + q.u, p.v + q.v, p.depth + q.depth});
                for (unsigned j = 0; j < dim; ++j) {
                    if ((mask & (1U << j)) == 0)
                        continue;
                    for (unsigned l = 0; l < dim; ++l) {
                        if (right_coefficients[index][l] == 0)
                            continue;
                        for (unsigned a = 0; a < dim; ++a)
                            for (unsigned b = 0; b < dim; ++b) {
                                const auto table_index =
                                    moments.indices[packed_key(a * dim + j, b * dim + l)];
                                const auto& table = scaled_moments.values()[table_index];
                                if (table.size() != 0)
                                    add_native_product(response[a * dim + b][j],
                                                       right_coefficients[index][l],
                                                       table.values()[key], math);
                            }
                    }
                }
            }
        }
        for (std::size_t left = 0; left <= right; ++left) {
            math.visit(1);
            const auto probe = partition_take(basis.gradient(left));
            const auto left_coefficients =
                scaled_gradients.values().subspan(offsets.values()[left], probe.size());
            std::array<Integer, gradient_lanes> block;
            for (std::size_t index = 0; index < probe.size(); ++index) {
                math.visit(1);
                const auto& p = probe[index];
                const auto& response = dual.values()[native_key({p.u, p.v, p.depth})];
                for (unsigned b = 0; b < dim; ++b)
                    for (unsigned a = 0; a < (left == right ? b + 1 : dim); ++a)
                        for (unsigned j = 0; j < dim; ++j)
                            add_native_product(block[a * dim + b], left_coefficients[index][j],
                                               response[a * dim + b][j], math);
            }
            for (unsigned b = 0; b < dim; ++b)
                for (unsigned a = 0; a < (left == right ? b + 1 : dim); ++a) {
                    const auto& numerator = block[a * dim + b];
                    if (numerator == 0)
                        continue;
                    auto lower = materialize_scaled_native(numerator, scale, outward_grid, math);
                    if (lower.sign() != 0)
                        output[used++] = {columns[left] * dim + a, columns[right] * dim + b,
                                          std::move(lower)};
                }
        }
    }
    return used;
}

core::PlannedBuffer<R> integrate_tangent_polynomial(std::span<const R> coefficient,
                                                    const PgFlatMoments& moments, const R& measure,
                                                    ReferenceArithmetic& math) {
    std::array<unsigned, strain_slots> keys{};
    std::size_t count = 0;
    for (unsigned key = 0; key < coefficient.size(); ++key) {
        math.visit(1);
        if (coefficient[key].sign() != 0)
            keys[count++] = key;
    }
    if (count == 0)
        return {};
    const auto plane = moments.plane();
    const auto depth = moments.depth();
    auto weighted = allocate<R>(math, strain_slots);
    constexpr auto plane_slots = planar_count(strain_plane);
    if (count >= strain_depth + 1) {
        try {
            // The planar contractions are independent of the output thickness power.
            for (unsigned g = 0; g < plane_slots; ++g) {
                math.visit(1);
                const auto q = all_powers[g];
                std::array<R, strain_depth + 1> planar_integral;
                for (const auto p_index : std::span{keys}.first(count)) {
                    const auto p = all_powers[p_index];
                    add_product(planar_integral[p.depth], coefficient[p_index],
                                plane[planar_key(p.u + q.u, p.v + q.v)], math);
                }
                for (unsigned d = 0; d <= strain_depth; ++d) {
                    math.visit(1);
                    R integral;
                    for (unsigned p_depth = 0; p_depth <= strain_depth; ++p_depth)
                        add_product(integral, planar_integral[p_depth], depth[p_depth + d], math);
                    weighted.values()[strain_key({q.u, q.v, d})] = math.mul(integral, measure);
                }
            }
            return weighted;
        } catch (const PartitionAbort& error) {
            if (!exact_width_exceeded(error.failure))
                throw;
            // A subtotal can be wider in this order. Retrying retains the spent work.
        }
    }
    for (unsigned g = 0; g < strain_slots; ++g) {
        math.visit(1);
        const auto q = all_powers[g];
        R integral;
        for (const auto p_index : std::span{keys}.first(count)) {
            const auto p = all_powers[p_index];
            const auto weight =
                math.mul(plane[planar_key(p.u + q.u, p.v + q.v)], depth[p.depth + q.depth]);
            integral = math.add(integral, math.mul(coefficient[p_index], weight));
        }
        weighted.values()[g] = math.mul(integral, measure);
    }
    return weighted;
}

auto integrate_reference_tangent(const PgFlatMoments& moments, const R& measure,
                                 const IsotropicLaw& material, ReferenceArithmetic& math) {
    const auto mu = math.div(material.twice_mu, math.constant("2"));
    const auto normal = math.add(material.lambda, material.twice_mu);
    const std::array<const R*, 3> coefficients{&material.lambda, &mu, &normal};
    std::array<core::PlannedBuffer<R>, tangent_table_count> tables;
    for (std::size_t k = 0; k < coefficients.size(); ++k)
        if (coefficients[k]->sign() != 0)
            tables[k] = allocate<R>(math, strain_slots);

    // F=I and zero initial Green strain give S=0 and constant isotropic dP/dF.
    // The exact identity is representable on every gradient projection grid.
    for (unsigned key = 0; key < strain_slots; ++key) {
        math.visit(1);
        const auto p = all_powers[key];
        const auto weight =
            math.mul(moments.plane()[planar_key(p.u, p.v)], moments.depth()[p.depth]);
        for (std::size_t k = 0; k < coefficients.size(); ++k)
            if (tables[k].size() != 0)
                tables[k].values()[key] = math.mul(math.mul(*coefficients[k], weight), measure);
    }
    return tables;
}

void accumulate_line(std::span<const PgLineQuadratureNode> nodes, std::span<R> moments,
                     const R& one, ReferenceArithmetic& math) {
    if (nodes.empty())
        partition_fail(core::FailureCode::InvalidInput);
    const R* previous = nullptr;
    for (const auto& node : nodes) {
        math.visit(1);
        if (node.weight.sign() <= 0 || node.coordinate.sign() <= 0 ||
            math.compare(node.coordinate, one) >= 0 ||
            (previous != nullptr && math.compare(*previous, node.coordinate) >= 0))
            partition_fail(core::FailureCode::InvalidInput);
        previous = &node.coordinate;
        auto weighted = math.copy(node.weight);
        for (std::size_t degree = 0; degree < moments.size(); ++degree) {
            moments[degree] = math.add(moments[degree], weighted);
            if (degree + 1 < moments.size())
                weighted = math.mul(weighted, node.coordinate);
        }
    }
}

/// The radial factor is u^a(1-u)^(b+1), including the Duffy Jacobian.
R duffy_moment(unsigned a, unsigned b, std::span<const R> radial, const R& transverse,
               ReferenceArithmetic& math) {
    const unsigned order = b + 1;
    // C(37,18) and its 37-fold intermediate both fit uint64_t.
    std::uint64_t choose = 1;
    R sum;
    for (unsigned k = 0; k <= order; ++k) {
        const auto contribution = math.mul(integer(math, choose), radial[a + k]);
        sum = k % 2 == 0 ? math.add(sum, contribution) : math.sub(sum, contribution);
        if (k < order)
            choose = choose * (order - k) / (k + 1);
    }
    return math.mul(sum, transverse);
}

} // namespace

core::Result<PgFlatMoments> PgFlatMoments::prepare(const PgReferenceLimits& limits,
                                                   core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {}, [&]() -> core::Result<PgFlatMoments> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.admit(planar_count(moment_plane) + moment_depth + 1 +
                           reference_live_rationals);
                auto plane = allocate<R>(math, planar_count(moment_plane));
                auto depth = allocate<R>(math, moment_depth + 1);
                const auto one = math.constant("1");
                for (unsigned d = 0; d <= moment_depth; ++d)
                    depth.values()[d] = math.div(one, integer(math, d + 1));
                plane.values()[0] = math.copy(depth.values()[1]);
                for (unsigned d = 1; d <= moment_plane; ++d) {
                    const auto denominator = integer(math, d + 2);
                    for (unsigned u = 0; u <= d; ++u) {
                        const auto previous =
                            u == 0 ? planar_key(0, d - 1) : planar_key(u - 1, d - u);
                        const auto numerator = u == 0 ? d : u;
                        plane.values()[planar_key(u, d - u)] =
                            math.div(math.mul(plane.values()[previous], integer(math, numerator)),
                                     denominator);
                    }
                }
                return PgFlatMoments{std::move(plane), std::move(depth), math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgFlatMoments> PgFlatMoments::from_product(PgVolumeProductRule rule,
                                                        const PgReferenceLimits& limits,
                                                        core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {}, [&]() -> core::Result<PgFlatMoments> {
            try {
                ReferenceArithmetic math{limits, memory};
                constexpr auto scratch = (moment_plane + 2) + (moment_plane + 1);
                math.admit(planar_count(moment_plane) + moment_depth + 1 + scratch +
                           reference_live_rationals);
                std::array<R, moment_plane + 2> radial;
                std::array<R, moment_plane + 1> transverse;
                auto plane = allocate<R>(math, planar_count(moment_plane));
                auto depth = allocate<R>(math, moment_depth + 1);
                const auto one = math.constant("1");
                accumulate_line(rule.radial, radial, one, math);
                accumulate_line(rule.transverse, transverse, one, math);
                accumulate_line(rule.depth, depth.values(), one, math);
                for (unsigned d = 0; d <= moment_plane; ++d)
                    for (unsigned u = 0; u <= d; ++u)
                        plane.values()[planar_key(u, d - u)] =
                            duffy_moment(u, d - u, radial, transverse[d - u], math);
                return PgFlatMoments{std::move(plane), std::move(depth), math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgReferenceCallInfo> qualify_pg_flat_isotropic(const PgShellElasticLaw& law,
                                                            const PgReferenceLimits& limits,
                                                            core::ResourcePlan& memory) noexcept {
    return core::guard_entry(operation, core::FailureCode::InvalidInput, {},
                             [&]() -> core::Result<PgReferenceCallInfo> {
                                 try {
                                     ReferenceArithmetic math{limits, memory};
                                     math.admit(reference_live_rationals);
                                     static_cast<void>(isotropic(law, math));
                                     return math.info();
                                 } catch (const PartitionAbort& error) {
                                     return std::unexpected(error.failure);
                                 }
                             });
}

PgFlatTangentMoments::PgFlatTangentMoments(const PgFlatVolumeGradient& f, R&& measure,
                                           Entries&& entries, EntryIndices entry_indices,
                                           R&& projected_volume_error,
                                           PgReferenceCallInfo used) noexcept
    : work(used),
      patch_(f.patch),
      volume_(f.volume),
      triangle_(f.triangle),
      layer_(f.layer),
      measure_(std::move(measure)),
      projected_volume_error_(std::move(projected_volume_error)),
      entries_(std::move(entries)),
      entry_indices_(entry_indices) {}

core::Result<PgFlatTangentMoments> PgFlatTangentMoments::prepare_viscosity(
    const PgFlatMoments& moments, PgFlatRestViscosity viscosity, const PgFlatVolumeGradient& f,
    const PgReferenceLimits& limits, core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatTangentMoments> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (f.kind != PgFlatGradientKind::Placement ||
                    moments.plane().size() != planar_count(moment_plane) ||
                    moments.depth().size() != moment_depth + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                check_terms(f, math);
                constexpr auto shared_live =
                    planar_count(moment_plane) + moment_depth + 1 + reference_live_rationals;
                const auto gradient_slots = partition_mul(gradient_lanes, f.terms.size());
                if (!has_identity_gradient(f, math))
                    partition_fail(core::FailureCode::Unsupported);
                math.admit(
                    partition_add(shared_live + std::uint64_t{3} * strain_slots, gradient_slots));
                const IsotropicLaw material{viscosity.lambda, viscosity.twice_mu};
                const auto bulk =
                    math.add(material.twice_mu, math.mul(math.constant("3"), material.lambda));
                if (material.twice_mu.sign() < 0 || bulk.sign() < 0)
                    partition_fail(core::FailureCode::InvalidInput);
                auto tables =
                    integrate_reference_tangent(moments, f.jacobian_cubic_metres, material, math);
                auto measure = math.copy(f.jacobian_cubic_metres);
                math.cancel();
                return PgFlatTangentMoments{
                    f,  std::move(measure), std::move(tables), reference_tangent_indices,
                    {}, math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgFlatTangentMoments>
PgFlatTangentMoments::prepare(const PgFlatMoments& moments, const PgShellElasticLaw& law,
                              const PgFlatVolumeGradient& f, const PgReferenceLimits& limits,
                              core::ResourcePlan& memory, PgFlatTangentAssembly mode) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatTangentMoments> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (f.kind != PgFlatGradientKind::Placement ||
                    moments.plane().size() != planar_count(moment_plane) ||
                    moments.depth().size() != moment_depth + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                check_terms(f, math);
                constexpr auto shared_live =
                    planar_count(moment_plane) + moment_depth + 1 + reference_live_rationals;
                const auto gradient_slots = partition_mul(gradient_lanes, f.terms.size());
                if (has_identity_gradient(f, math)) {
                    math.admit(partition_add(shared_live + std::uint64_t{3} * strain_slots,
                                             gradient_slots));
                    const auto material = isotropic(law, math);
                    auto tables = integrate_reference_tangent(moments, f.jacobian_cubic_metres,
                                                              material, math);
                    auto measure = math.copy(f.jacobian_cubic_metres);
                    math.cancel();
                    return PgFlatTangentMoments{
                        f,  std::move(measure), std::move(tables), reference_tangent_indices,
                        {}, math.info()};
                }
                constexpr std::uint64_t live =
                    (polynomials + mandel_components + tangent_table_count + 1) * strain_slots +
                    (strain_depth + 1) + shared_live;
                const bool enclose = mode == PgFlatTangentAssembly::BoundedDyadic &&
                                     limits.algebra.maximum_value_bits > tangent_grid_bits;
                const auto gradient_storage = partition_mul(enclose ? 2 : 1, gradient_slots);
                math.admit(partition_add(live, partition_add(gradient_storage, enclose ? 2 : 0)));
                const auto material = isotropic(law, math);
                const auto two = math.constant("2");
                const auto mu = math.div(material.twice_mu, two);
                R projected_error;
                std::optional<PgFlatVolumeGradient> projected;
                if (enclose)
                    projected.emplace(
                        project_tangent_gradient(f, material, moments, projected_error, math));
                const auto& center = projected ? *projected : f;
                const auto green = strain(center, center, true, two, math);
                const auto stress = second_piola(green, material, math);
                const auto [active, count] = active_terms(center, math);
                auto scratch = allocate<R>(math, strain_slots);
                Entries entries;
                for (unsigned second = 0; second < gradient_lanes; ++second) {
                    for (unsigned first = 0; first <= second; ++first) {
                        tangent_polynomial(first, second, active.values().first(count), stress,
                                           material, mu, scratch.values(), math);
                        entries[packed_key(first, second)] = integrate_tangent_polynomial(
                            scratch.values(), moments, f.jacobian_cubic_metres, math);
                        for (auto& slot : scratch.values()) {
                            math.visit(1);
                            slot = {};
                        }
                    }
                }
                auto measure = math.copy(f.jacobian_cubic_metres);
                math.cancel();
                EntryIndices entry_indices;
                for (unsigned i = 0; i < entry_indices.size(); ++i)
                    entry_indices[i] = i;
                return PgFlatTangentMoments{f,
                                            std::move(measure),
                                            std::move(entries),
                                            entry_indices,
                                            std::move(projected_error),
                                            math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

std::uint64_t PgFlatTangentMoments::retained_rational_slots() const noexcept {
    // Measure, absent-lane zero and any nonzero physical projection bound.
    std::uint64_t slots = projected_volume_error_.sign() == 0 ? 2 : 3;
    for (const auto& table : entries_)
        slots += table.size();
    return slots;
}

core::Result<std::reference_wrapper<const R>>
PgFlatTangentMoments::moment(PgFlatTangentMomentKey key) const& noexcept {
    if (projected_volume_error_.sign() != 0)
        return std::unexpected(core::Failure{core::FailureCode::PrecisionUnresolved, operation});
    if (measure_.sign() <= 0 || key.first >= gradient_lanes || key.second >= gradient_lanes ||
        key.u > strain_plane || key.v > strain_plane || key.u + key.v > strain_plane ||
        key.depth > strain_depth)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    const auto& table = entries_[entry_indices_[packed_key(key.first, key.second)]];
    return table.size() == 0 ? std::cref(zero_)
                             : std::cref(table.values()[strain_key({key.u, key.v, key.depth})]);
}

core::Result<PgFlatTangentContraction> PgFlatTangentMoments::contract(
    const PgFlatVolumeGradient& probe, const PgFlatVolumeGradient& direction,
    const PgReferenceLimits& limits, core::ResourcePlan& memory) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatTangentContraction> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (projected_volume_error_.sign() != 0)
                    partition_fail(core::FailureCode::PrecisionUnresolved);
                if (measure_.sign() <= 0)
                    partition_fail(core::FailureCode::InvalidInput);
                for (const auto* input : {&probe, &direction}) {
                    if (input->kind != PgFlatGradientKind::Direction)
                        partition_fail(core::FailureCode::InvalidInput);
                    if (input->patch != patch_ || input->volume != volume_ ||
                        input->triangle != triangle_ || input->layer != layer_ ||
                        input->jacobian_cubic_metres != measure_)
                        partition_fail(core::FailureCode::StaleGeneration);
                    check_terms(*input, math);
                }
                const auto directions = partition_mul(
                    gradient_lanes, partition_add(probe.terms.size(), direction.terms.size()));
                const auto live = partition_add(
                    reference_live_rationals, partition_add(directions, retained_rational_slots()));
                math.admit(live);
                const auto [left, left_count] = active_terms(probe, math);
                const auto [right, right_count] = active_terms(direction, math);
                R work_value;
                for (const auto* x : left.values().first(left_count)) {
                    for (const auto* y : right.values().first(right_count)) {
                        math.visit(1);
                        const auto key =
                            strain_key({x->u + y->u, x->v + y->v, x->depth + y->depth});
                        for (unsigned i = 0; i < gradient_lanes; ++i) {
                            if (x->tensor[i].sign() == 0)
                                continue;
                            for (unsigned j = 0; j < gradient_lanes; ++j) {
                                const auto& table = entries_[entry_indices_[packed_key(i, j)]];
                                if (table.size() == 0 || y->tensor[j].sign() == 0)
                                    continue;
                                const auto& weight = table.values()[key];
                                if (weight.sign() != 0)
                                    work_value = math.add(
                                        work_value,
                                        math.mul(math.mul(x->tensor[i], y->tensor[j]), weight));
                            }
                        }
                    }
                }
                return PgFlatTangentContraction{std::move(work_value), math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

struct PgFlatNativeTangentWorkspace::State {
    core::ResourcePlan* memory = nullptr;
    std::uint64_t maximum_triangle_entries = 0;
    core::PlannedBuffer<PgFlatNativeStiffnessEntry> triangle;
    const PgFlatNativeStiffnessEntry* checked_out = nullptr;
    core::PlannedBuffer<NativeDual> rational;
    core::PlannedBuffer<ScaledDual> scaled;
};

PgFlatNativeTangentWorkspace::PgFlatNativeTangentWorkspace(
    core::PlannedBuffer<State> state) noexcept
    : state_(std::move(state)) {}
PgFlatNativeTangentWorkspace::PgFlatNativeTangentWorkspace(
    PgFlatNativeTangentWorkspace&&) noexcept = default;
PgFlatNativeTangentWorkspace&
PgFlatNativeTangentWorkspace::operator=(PgFlatNativeTangentWorkspace&&) noexcept = default;
PgFlatNativeTangentWorkspace::~PgFlatNativeTangentWorkspace() = default;

core::Result<PgFlatNativeTangentWorkspace>
PgFlatNativeTangentWorkspace::prepare(std::uint64_t maximum_triangle_entries,
                                      const PgReferenceLimits& limits,
                                      core::ResourcePlan& memory) noexcept {
    return core::guard_entry(operation, core::FailureCode::InvalidInput, {},
                             [&]() -> core::Result<PgFlatNativeTangentWorkspace> {
                                 try {
                                     ReferenceArithmetic math{limits, memory};
                                     math.cancel();
                                     auto state = allocate<State>(math, 1);

                                     state.values().front().memory = &memory;
                                     static_cast<void>(partition_index(maximum_triangle_entries));
                                     state.values().front().maximum_triangle_entries =
                                         maximum_triangle_entries;
                                     math.cancel();
                                     return PgFlatNativeTangentWorkspace{std::move(state)};
                                 } catch (const PartitionAbort& error) {
                                     return std::unexpected(error.failure);
                                 }
                             });
}

core::Result<void>
PgFlatNativeTangentWorkspace::recycle(PgFlatNativeStiffnessTriangle&& result) noexcept {
    if (state_.size() != 1)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    auto& state = state_.values().front();
    if (state.triangle.size() != 0 || state.checked_out != result.storage.values().data() ||
        state.maximum_triangle_entries != result.storage.size() ||
        result.used > result.storage.size())
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    for (auto& entry : result.storage.values())
        entry = {};
    state.triangle = std::move(result.storage);
    state.checked_out = nullptr;
    result.used = 0;
    return {};
}

core::Result<PgFlatNativeStiffnessTriangle>
PgFlatTangentMoments::assemble_native(const PgFlatOriginalBasisVolume& basis,
                                      std::uint64_t maximum_entries,
                                      const PgReferenceLimits& limits, core::ResourcePlan& memory,
                                      PgFlatTangentAssembly mode) const noexcept {
    return assemble_native(basis, maximum_entries, limits, memory, mode, nullptr);
}

core::Result<PgFlatNativeStiffnessTriangle> PgFlatTangentMoments::assemble_native(
    const PgFlatOriginalBasisVolume& basis, std::uint64_t maximum_entries,
    const PgReferenceLimits& limits, core::ResourcePlan& memory, PgFlatTangentAssembly mode,
    PgFlatNativeTangentWorkspace* workspace) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatNativeStiffnessTriangle> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                const auto columns = basis.columns();
                if (measure_.sign() <= 0 || columns.empty())
                    partition_fail(core::FailureCode::InvalidInput);
                if (basis.patch() != patch_ || basis.volume() != volume_ ||
                    basis.triangle() != triangle_ || basis.layer() != layer_ ||
                    basis.measure() != measure_)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto size = partition_mul(columns.size(), dim);
                const auto possible = partition_mul(size, partition_add(size, 1)) / 2;
                if (possible > maximum_entries)
                    partition_fail(core::FailureCode::ResourceExceeded);
                const auto live = partition_add(
                    partition_add(reference_live_rationals + native_dual_slots, possible),
                    partition_add(retained_rational_slots(), basis.retained_rational_slots()));
                math.admit(live);
                if (workspace && (workspace->state_.size() != 1 ||
                                  workspace->state_.values().front().memory != &memory))
                    partition_fail(core::FailureCode::InvalidInput);
                std::optional<PgFlatNativeTangentWorkspace::State> local;
                auto& state = workspace ? workspace->state_.values().front() : local.emplace();
                const auto capacity = workspace ? state.maximum_triangle_entries : possible;
                if (capacity < possible || state.checked_out != nullptr)
                    partition_fail(core::FailureCode::InvalidInput);
                auto output = state.triangle.size() == capacity
                                  ? std::move(state.triangle)
                                  : allocate<PgFlatNativeStiffnessEntry>(math, capacity);
                auto local_triangle = output.values().first(possible);
                const bool outward_grid = mode == PgFlatTangentAssembly::BoundedDyadic &&
                                          limits.algebra.maximum_value_bits > tangent_grid_bits;
                const NativeMomentTables tables{entries_, entry_indices_};
                std::optional<std::size_t> scaled;
                math.leaf_limits = limits.algebra;
                try {
                    scaled = assemble_scaled_native(local_triangle, basis, tables,
                                                    retained_rational_slots(), outward_grid, math,
                                                    state.scaled);
                } catch (const PartitionAbort& refusal) {
                    if (outward_grid || !exact_width_exceeded(refusal.failure))
                        throw;
                }
                std::size_t used = 0;
                ExactRational radius;
                if (scaled) {
                    used = *scaled;
                    if (outward_grid)
                        radius = rank_materialize_dyadic(RankWide{1}, tangent_grid_bits,
                                                         math.leaf_limits, math.plan);
                } else {
                    // Exact rational products can fit after local cancellations even
                    // when a common denominator exceeds the admitted working width.
                    math.leaf_limits = limits.algebra;
                    math.admit(live);
                    used = assemble_rational_native(local_triangle, basis, tables, math,
                                                    state.rational);
                }
                if (projected_volume_error_.sign() != 0) {
                    math.leaf_limits = limits.algebra;
                    math.admit(live);
                    radius =
                        math.add(radius, math.mul(projected_volume_error_,
                                                  math.square(maximum_gradient_norm(basis, math))));
                }
                std::ranges::sort(output.values().first(used), [&](const auto& a, const auto& b) {
                    math.visit(1);
                    return std::pair{a.column, a.row} < std::pair{b.column, b.row};
                });
                math.cancel();
                if (workspace)
                    state.checked_out = output.values().data();
                return PgFlatNativeStiffnessTriangle{patch_, volume_,        basis.native_order(),
                                                     layer_, columns.size(), std::move(output),
                                                     used,   math.info(),    std::move(radius)};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgFlatOriginalElasticVolumeAction> integrate_pg_flat_original_elastic_action(
    const PgPreparedPatch& patch, const PgFlatMoments& moments, const PgShellElasticLaw& law,
    const PgFlatVolumeGradient& f, const PgFlatVolumeGradient* h, const PgReferenceLimits& limits,
    core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatOriginalElasticVolumeAction> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (f.kind != PgFlatGradientKind::Placement ||
                    moments.plane().size() != planar_count(moment_plane) ||
                    moments.depth().size() != moment_depth + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                const auto patch_info = partition_take(patch.info());
                if (f.patch != patch_info.identity)
                    partition_fail(core::FailureCode::StaleGeneration);
                check_terms(f, math);
                if (h != nullptr)
                    match_direction(f, *h, math);

                const auto input_live =
                    tensor_width * (f.terms.size() + (h == nullptr ? 0 : h->terms.size())) +
                    moments.plane().size() + moments.depth().size();
                if (h == nullptr && has_identity_gradient(f, math)) {
                    // F = I gives E = S = P = 0 for the qualified zero-initial-strain law.
                    // The tangent is not zero and continues through the general path.
                    const auto rows = patch.reference_coordinates().size();
                    math.admit(partition_add(input_live + reference_live_rationals,
                                             partition_mul(std::uint64_t{2} * dim, rows)));
                    static_cast<void>(isotropic(law, math));
                    verify_pg_flat_gradient_domain(patch, f, math);
                    auto force = allocate<PgShellCartesianEnclosure>(math, rows);
                    math.cancel();
                    return PgFlatOriginalElasticVolumeAction{
                        f.patch, f.volume, f.layer, {}, std::move(force), {}, math.info(), {}};
                }
                constexpr std::uint64_t constitutive_live =
                    2 * (strain_width + stress_width) + tensor_width * cubic_slots;
                const auto active_live =
                    input_live + constitutive_live + reference_live_rationals + 2;
                math.admit(partition_add(active_live, native_tensor_slots));
                const auto material = isotropic(law, math);
                const auto two = math.constant("2");
                std::optional<Quadratics> green;
                std::optional<Stress> s;
                try {
                    green.emplace(strain(f, f, true, two, math));
                    s.emplace(second_piola(*green, material, math));
                } catch (const PartitionAbort& exact) {
                    if (h != nullptr || !exact_width_exceeded(exact.failure))
                        throw;
                    green.reset();
                    return project_force_on_admitted_grid(limits, false, [&](std::uint32_t bits) {
                        return projected_original_action(patch, f, material, moments, two, bits,
                                                         active_live, math);
                    });
                }
                auto energy = strain_energy(*green, f, material, moments, f.jacobian_cubic_metres,
                                            two, partition_add(input_live, stress_width), math);
                math.leaf_limits = limits.algebra;
                math.admit(partition_add(active_live, native_tensor_slots));
                auto first_piola = allocate<Tensor>(math, cubic_slots);
                std::optional<std::uint32_t> force_grid;
                auto force = original_force(patch, f, *s, first_piola.values(), moments,
                                            active_live, force_grid, math);
                std::optional<core::PlannedBuffer<PgCartesianExactPosition>> tangent;
                if (h != nullptr) {
                    const auto tangent_live = partition_add(
                        active_live, partition_mul(std::uint64_t{2} * dim, force.size()));
                    math.leaf_limits = limits.algebra;
                    math.admit(partition_add(tangent_live, native_tensor_slots));
                    for (auto& term : first_piola.values()) {
                        math.visit(1);
                        term = {};
                    }
                    const auto variation = strain(f, *h, false, two, math);
                    const auto ds = second_piola(variation, material, math);
                    add_first_piola(*h, *s, first_piola.values(), math);
                    add_first_piola(f, ds, first_piola.values(), math);
                    tangent.emplace(
                        scatter(patch, f, first_piola.values(), moments, tangent_live, math));
                }
                math.cancel();
                return PgFlatOriginalElasticVolumeAction{
                    f.patch,          f.volume,           f.layer,     std::move(energy),
                    std::move(force), std::move(tangent), math.info(), force_grid};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgFlatElasticWork> integrate_pg_flat_elastic_work(
    const PgFlatMoments& moments, const PgShellElasticLaw& law,
    const PgFlatVolumeGradient& placement, const PgFlatVolumeGradient& probe,
    const PgFlatVolumeGradient* tangent_direction, const PgReferenceLimits& limits,
    core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {}, [&]() -> core::Result<PgFlatElasticWork> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (placement.kind != PgFlatGradientKind::Placement ||
                    moments.plane().size() != planar_count(moment_plane) ||
                    moments.depth().size() != moment_depth + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                check_terms(placement, math);
                match_direction(placement, probe, math);
                if (tangent_direction != nullptr)
                    match_direction(placement, *tangent_direction, math);

                const auto gradients =
                    placement.terms.size() + probe.terms.size() +
                    (tangent_direction == nullptr ? 0 : tangent_direction->terms.size());
                const auto count = tangent_direction == nullptr ? 2U : 4U;
                math.admit(gradients * dim * dim + count * strain_width + moments.plane().size() +
                           moments.depth().size() + reference_live_rationals);
                const auto material = isotropic(law, math);
                const auto two = math.constant("2");
                const auto& measure = placement.jacobian_cubic_metres;
                const auto green = strain(placement, placement, true, two, math);
                const auto test = strain(placement, probe, false, two, math);
                auto energy = math.mul(
                    measure,
                    math.div(elastic_pair(green, green, material, moments, two, math), two));
                auto force =
                    math.mul(measure, elastic_pair(green, test, material, moments, two, math));

                std::optional<PgFlatElasticTangentWork> tangent;
                if (tangent_direction != nullptr) {
                    const auto variation = strain(placement, *tangent_direction, false, two, math);
                    const auto mixed = strain(*tangent_direction, probe, false, two, math);
                    tangent.emplace(math.mul(measure, elastic_pair(variation, test, material,
                                                                   moments, two, math)),
                                    math.mul(measure, elastic_pair(green, mixed, material, moments,
                                                                   two, math)));
                }
                math.cancel();
                return PgFlatElasticWork{placement.patch,   placement.volume, placement.layer,
                                         std::move(energy), std::move(force), std::move(tangent),
                                         math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

core::Result<PgFlatElasticEnergyCoefficients> integrate_pg_flat_elastic_energy_coefficients(
    const PgFlatMoments& moments, const PgShellElasticLaw& law,
    const PgFlatVolumeGradient& placement, const PgFlatVolumeGradient& direction,
    const PgReferenceLimits& limits, core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatElasticEnergyCoefficients> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (placement.kind != PgFlatGradientKind::Placement ||
                    moments.plane().size() != planar_count(moment_plane) ||
                    moments.depth().size() != moment_depth + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                check_terms(placement, math);
                match_direction(placement, direction, math);
                const auto gradients =
                    partition_add(placement.terms.size(), direction.terms.size());
                const auto held =
                    partition_add(partition_mul(tensor_width, gradients),
                                  partition_add(moments.plane().size(), moments.depth().size()));
                math.admit(partition_add(held, 3 * strain_width + reference_live_rationals));
                const auto elastic = isotropic(law, math);
                const auto two = math.constant("2");
                const auto eight = math.constant("8");
                std::optional<Quadratics> green, mixed, gram;
                // E(alpha) = green + alpha * mixed + alpha^2 * gram / 2.
                const auto pair = [&](const Quadratics& x, const Quadratics& y) {
                    return elastic_pair(x, y, elastic, moments, two, math);
                };
                const auto& measure = placement.jacobian_cubic_metres;
                try {
                    green.emplace(strain(placement, placement, true, two, math));
                    mixed.emplace(strain(placement, direction, false, two, math));
                    gram.emplace(strain(direction, direction, false, two, math));
                    const auto point = [&](R value) -> PgMaterialEnclosure {
                        auto upper = math.copy(value);
                        return {std::move(value), std::move(upper)};
                    };
                    auto quadratic = point(math.mul(
                        measure,
                        math.div(math.add(pair(*mixed, *mixed), pair(*green, *gram)), two)));
                    auto cubic = point(math.mul(measure, math.div(pair(*mixed, *gram), two)));
                    auto quartic = point(math.mul(measure, math.div(pair(*gram, *gram), eight)));
                    math.cancel();
                    return PgFlatElasticEnergyCoefficients{std::move(quadratic), std::move(cubic),
                                                           std::move(quartic), math.info(),
                                                           std::nullopt};
                } catch (const PartitionAbort& exact) {
                    if (!exact_width_exceeded(exact.failure))
                        throw;
                }

                // Prefer projecting the gradient coefficients. Forming dyadic products before
                // combining strains avoids rounding many wide rational strain coefficients.
                // Propagate the input projection error to every constitutive lane.
                constexpr auto projection_slots = 6 * (strain_width + polynomials);
                const auto base_live =
                    partition_add(held, projection_slots + reference_live_rationals);
                const auto project = [&](std::uint32_t bits) {
                    const auto bounded = [&](const ProjectedStrain& projected_green,
                                             const ProjectedStrain& projected_mixed,
                                             const ProjectedStrain& projected_gram) {
                        const auto pair_range = [&](const ProjectedStrain& x,
                                                    const ProjectedStrain& y) {
                            return pair_estimate(x, y, elastic, moments, two, math);
                        };
                        auto square = pair_range(projected_mixed, projected_mixed);
                        const auto mixed_green = pair_range(projected_green, projected_gram);
                        square.center = math.add(square.center, mixed_green.center);
                        square.radius = math.add(square.radius, mixed_green.radius);
                        auto quadratic = energy_enclosure(square, measure, two, bits, math);
                        auto cubic = energy_enclosure(pair_range(projected_mixed, projected_gram),
                                                      measure, two, bits, math);
                        auto quartic = energy_enclosure(pair_range(projected_gram, projected_gram),
                                                        measure, eight, bits, math);
                        math.cancel();
                        return PgFlatElasticEnergyCoefficients{std::move(quadratic),
                                                               std::move(cubic), std::move(quartic),
                                                               math.info(), bits};
                    };
                    math.leaf_limits = limits.algebra;
                    math.admit(base_live);
                    math.charge();
                    const auto spacing =
                        rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
                    bool gradient_admitted = false;
                    try {
                        math.leaf_limits = limits.algebra;
                        const auto projected_live = partition_add(
                            partition_mul(tensor_width, partition_add(gradients, 4)), 2);
                        math.admit(partition_add(base_live, projected_live));
                        gradient_admitted = true;
                        const auto f = project_energy_gradient(placement, bits, spacing, math);
                        const auto h = project_energy_gradient(direction, bits, spacing, math);
                        const auto projected_green = bounded_gradient_strain(f, f, true, two, math);
                        const auto projected_mixed =
                            bounded_gradient_strain(f, h, false, two, math);
                        const auto projected_gram = bounded_gradient_strain(h, h, false, two, math);
                        return bounded(projected_green, projected_mixed, projected_gram);
                    } catch (const PartitionAbort& projected) {
                        const bool exceeds_optional_admission =
                            !gradient_admitted &&
                            projected.failure.code == core::FailureCode::ResourceExceeded;
                        if (!green || !mixed || !gram ||
                            (!exceeds_optional_admission &&
                             !exact_width_exceeded(projected.failure)))
                            throw;
                        // Wider strain products and additional gradient storage are optional.
                        // Retry with strain projection within the same work ledger.
                    }
                    math.leaf_limits = limits.algebra;
                    math.admit(base_live);
                    const auto projected_green = project_strain(*green, bits, spacing, math);
                    const auto projected_mixed = project_strain(*mixed, bits, spacing, math);
                    const auto projected_gram = project_strain(*gram, bits, spacing, math);
                    return bounded(projected_green, projected_mixed, projected_gram);
                };
                const auto fine = projection_bits(limits, 256);
                try {
                    return project(fine);
                } catch (const PartitionAbort& error) {
                    const auto coarse = projection_bits(limits);
                    if (coarse == fine || !exact_width_exceeded(error.failure))
                        throw;
                    // The quartic contraction can require more than four grid widths
                    // once its material factors are included. Retry on the same ledger.
                    return project(coarse);
                }
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::structure::detail
