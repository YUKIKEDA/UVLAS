#include "pg_flat_elastic_action.hpp"

#include "pg_flat_scaled_integer.hpp"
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

using Powers = PgFlatActionScratch::Powers;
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

using ActiveGradient = std::span<const PgFlatGradientTerm* const>;

// At depth a+b the product degree is bounded by the sum of the two
// planar degrees at a and b. Keep canonical keys in the nonzero lists.
struct StrainLayout {
    std::array<unsigned, strain_depth + 2> offsets{};

    [[nodiscard]] unsigned size() const noexcept {
        return offsets.back();
    }

    [[nodiscard]] unsigned index(unsigned key) const {
        const auto depth = key / planar_count(strain_plane);
        const auto slot = offsets[depth] + key % planar_count(strain_plane);
        if (slot >= offsets[depth + 1])
            partition_fail(core::FailureCode::InvalidInput);
        return slot;
    }
};

StrainLayout strain_layout(ActiveGradient lhs, ActiveGradient rhs, ReferenceArithmetic& math) {
    const auto widths = [&](ActiveGradient terms) {
        std::array<unsigned, strain_depth / 2 + 1> result{};
        for (const auto* term : terms) {
            math.visit(1);
            auto& width = result[term->depth];
            width = std::max(width, term->u + term->v + 1);
        }
        return result;
    };
    const auto a = widths(lhs);
    const auto b = widths(rhs);
    StrainLayout layout;
    layout.offsets[1] = 1; // The constant in (F^T F - I)/2 is always addressable.
    for (unsigned i = 0; i < a.size(); ++i)
        for (unsigned j = 0; j < b.size(); ++j)
            if (a[i] != 0 && b[j] != 0) {
                auto& count = layout.offsets[i + j + 1];
                count = std::max(count, planar_count(a[i] + b[j] - 2));
            }
    for (unsigned d = 0; d <= strain_depth; ++d)
        layout.offsets[d + 1] += layout.offsets[d];
    return layout;
}

// Coefficients for six symmetric components and their trace. Each row keeps
// canonical nonzero indices so the moment contraction skips exact zeros only.
class Quadratics {
public:
    Quadratics(ReferenceArithmetic& math, StrainLayout layout, PgFlatEnergyScratch::Terms* reuse)
        : layout_(layout), reuse_(reuse) {
        const auto width = polynomials * layout.size();
        if (reuse && reuse->values.size() >= width && reuse->indices.size() >= width) {
            for (auto& value : reuse->values.values())
                value = R{};
            values_ = std::move(reuse->values);
            indices_ = std::move(reuse->indices);
        } else {
            values_ = allocate<R>(math, width);
            indices_ = allocate<unsigned>(math, width);
        }
    }
    Quadratics(Quadratics&&) noexcept = default;
    Quadratics& operator=(Quadratics&&) = delete;
    Quadratics(const Quadratics&) = delete;
    Quadratics& operator=(const Quadratics&) = delete;

    ~Quadratics() {
        // A moved-from result has no storage. An interrupted exact contraction
        // may have written terms that were never added to the nonzero lists.
        if (reuse_ && values_.size() != 0) {
            for (auto& value : values_.values())
                value = R{};
            reuse_->values = std::move(values_);
            reuse_->indices = std::move(indices_);
        }
    }

    [[nodiscard]] const StrainLayout& layout() const noexcept {
        return layout_;
    }

    std::span<R> polynomial(unsigned component) {
        return values_.values().subspan(std::size_t{component} * layout_.size(), layout_.size());
    }

    R& coefficient(unsigned component, unsigned term) {
        return polynomial(component)[layout_.index(term)];
    }

    [[nodiscard]] const R& coefficient(unsigned component, unsigned term) const {
        return values_.values()[std::size_t{component} * layout_.size() + layout_.index(term)];
    }

    [[nodiscard]] std::span<const unsigned> nonzero(unsigned component) const {
        return indices_.values().subspan(std::size_t{component} * layout_.size(),
                                         sizes_[component]);
    }

    void finish(ReferenceArithmetic& math) {
        for (unsigned d = 0; d <= strain_depth; ++d) {
            const auto count = layout_.offsets[d + 1] - layout_.offsets[d];
            for (unsigned n = 0; n < count; ++n) {
                math.visit(1 + polynomials);
                const auto k = d * planar_count(strain_plane) + n;
                coefficient(trace_slot, k) =
                    math.add(math.add(coefficient(0, k), coefficient(1, k)), coefficient(2, k));
                for (unsigned component = 0; component < polynomials; ++component)
                    if (coefficient(component, k).sign() != 0)
                        retain_index(component, k);
            }
        }
    }

    void retain_index(unsigned component, unsigned key) {
        indices_.values()[std::size_t{component} * layout_.size() + sizes_[component]++] = key;
    }

private:
    StrainLayout layout_;
    core::PlannedBuffer<R> values_;
    core::PlannedBuffer<unsigned> indices_;
    std::array<unsigned, polynomials> sizes_{};
    PgFlatEnergyScratch::Terms* reuse_;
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

// The destination is unpublished. ExactFactory evaluates the operation
// before replacing its storage, even when the left operand is the target.
void accumulate_exact(R& target, const R& term, ReferenceArithmetic& math) {
    math.charge();
    target = partition_take(
        ExactFactory::sum_or_copy(target, &term, math.leaf_limits, math.plan, &target));
}

void multiply_exact(R& target, const R& x, const R& y, ReferenceArithmetic& math) {
    math.charge();
    target = partition_take(ExactFactory::product(x, y, math.leaf_limits, math.plan, target));
}

void add_product(R& accumulator, const R& left, const R& right, ReferenceArithmetic& math) {
    if (left.sign() != 0 && right.sign() != 0)
        accumulate_exact(accumulator, math.mul(left, right), math);
}

using GramBuffer = core::PlannedBuffer<Integer>;
bool integer_gram(ActiveGradient, ActiveGradient, Quadratics&, ReferenceArithmetic&, GramBuffer*,
                  unsigned first = 0, unsigned last = mandel_components);

/// E is half the shifted F^T F. The other calls use sym(A^T B).
Quadratics strain(const PgFlatVolumeGradient& a, const PgFlatVolumeGradient& b, bool green,
                  const R& two, ReferenceArithmetic& math,
                  PgFlatEnergyScratch::Terms* reuse = nullptr, GramBuffer* workspace = nullptr) {
    auto [left, left_count] = active_terms(a, math);
    auto [right, right_count] = active_terms(b, math);
    const auto lhs = left.values().first(left_count);
    const auto rhs = &a == &b ? lhs : right.values().first(right_count);
    Quadratics output{math, strain_layout(lhs, rhs, math), reuse};
    const bool scaled = integer_gram(lhs, rhs, output, math, workspace);
    if (!scaled) {
        R product;
        const auto accumulate = [&](R& coefficient, const R& x, const R& y) {
            if (x.sign() == 0 || y.sign() == 0)
                return;
            multiply_exact(product, x, y, math);
            accumulate_exact(coefficient, product, math);
        };
        for (const auto* x : lhs) {
            for (const auto* y : rhs) {
                math.visit(1);
                const auto key = strain_key({x->u + y->u, x->v + y->v, x->depth + y->depth});
                for (unsigned component = 0; component < mandel_components; ++component) {
                    const auto [i, j] = indices[component];
                    auto& coefficient = output.coefficient(component, key);
                    for (unsigned k = 0; k < dim; ++k) {
                        accumulate(coefficient, x->tensor[k * dim + i], y->tensor[k * dim + j]);
                        if (!green && i != j)
                            accumulate(coefficient, x->tensor[k * dim + j], y->tensor[k * dim + i]);
                    }
                }
            }
        }
    }
    if (green) {
        const auto one = math.constant("1");
        for (unsigned i = 0; i < dim; ++i)
            output.coefficient(i, 0) = math.sub(output.coefficient(i, 0), one);
    }
    for (unsigned component = green ? 0 : (scaled ? mandel_components : dim);
         component < mandel_components; ++component) {
        for (auto& value : output.polynomial(component)) {
            math.visit(1);
            if (value.sign() != 0) {
                math.charge();
                value = partition_take(
                    ExactFactory::quotient(value, two, math.leaf_limits, math.plan, value));
            }
        }
    }
    output.finish(math);
    return output;
}

constexpr auto energy_slots = strain_slots + planar_count(moment_plane) + moment_depth + 1;
std::span<Integer> polynomial_workspace(std::uint64_t live, ReferenceArithmetic& math,
                                        GramBuffer& buffer) {
    if (buffer.size() < energy_slots &&
        energy_slots * sizeof(Integer) > math.plan.remaining_bytes())
        return {};
    const auto previous = math.leaf_limits;
    math.leaf_limits = math.limits.algebra;
    try {
        math.admit(partition_add(live, energy_slots));
        if (buffer.size() < energy_slots)
            buffer = allocate<Integer>(math, energy_slots);
        return buffer.values().first(energy_slots);
    } catch (const PartitionAbort& failure) {
        if (failure.failure.code != core::FailureCode::ResourceExceeded)
            throw;
        math.leaf_limits = previous;
        return {};
    }
}

std::span<Integer> energy_workspace(const Quadratics& gram, std::uint64_t live,
                                    ReferenceArithmetic& math, GramBuffer& buffer) {
    for (unsigned k = 0; k < mandel_components; ++k) {
        const auto n = gram.nonzero(k).size();
        if (n * n > energy_slots)
            return polynomial_workspace(live, math, buffer);
    }
    return {};
}

R integer_pair(const Quadratics&, const Quadratics&, unsigned, const PgFlatMoments&,
               ReferenceArithmetic&, std::span<Integer>);
bool exact_width_exceeded(const core::Failure&) noexcept;

R weighted_pair(const Quadratics& a, const Quadratics& b, unsigned component,
                const PgFlatMoments& moments, ReferenceArithmetic& math,
                std::span<Integer> scratch) {
    if (!scratch.empty() &&
        a.nonzero(component).size() * b.nonzero(component).size() > energy_slots) {
        try {
            return integer_pair(a, b, component, moments, math, scratch);
        } catch (const PartitionAbort& error) {
            if (!exact_width_exceeded(error.failure))
                throw;
        }
    }
    const auto plane = moments.plane();
    const auto depth = moments.depth();
    R integral, weight, term;
    for (auto left : a.nonzero(component)) {
        const auto p = all_powers[left];
        const auto& x = a.coefficient(component, left);
        for (auto right : b.nonzero(component)) {
            const auto q = all_powers[right];
            multiply_exact(weight, plane[planar_key(p.u + q.u, p.v + q.v)],
                           depth[p.depth + q.depth], math);
            multiply_exact(term, x, b.coefficient(component, right), math);
            multiply_exact(term, term, weight, math);
            accumulate_exact(integral, term, math);
        }
    }
    return integral;
}

R elastic_pair(const Quadratics& a, const Quadratics& b, const IsotropicLaw& law,
               const PgFlatMoments& moments, const R& two, ReferenceArithmetic& math,
               std::span<Integer> scratch = {}) {
    R symmetric;
    for (unsigned component = 0; component < mandel_components; ++component) {
        math.visit(1);
        const auto value = weighted_pair(a, b, component, moments, math, scratch);
        symmetric = component < dim ? math.add(symmetric, value)
                                    : math.add(symmetric, math.mul(two, value));
    }
    auto result = math.mul(law.twice_mu, symmetric);
    if (law.lambda.sign() != 0)
        result = math.add(
            result, math.mul(law.lambda, weighted_pair(a, b, trace_slot, moments, math, scratch)));
    return result;
}

R magnitude(const R& value, ReferenceArithmetic& math) {
    return value.sign() < 0 ? math.sub(R{}, value) : math.copy(value);
}

// Add |value| directly. No separate positive copy is needed, and the
// accumulated norm owns the only storage retained between coefficients.
void add_magnitude(R& norm, const R& value, ReferenceArithmetic& math) {
    if (value.sign() < 0) {
        math.charge();
        norm = partition_take(
            ExactFactory::difference(norm, value, math.leaf_limits, math.plan, norm));
    } else if (value.sign() > 0) {
        accumulate_exact(norm, value, math);
    }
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
    add_magnitude(lane.norm, center, math);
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
                               ReferenceArithmetic& math,
                               PgFlatEnergyScratch::Terms* reuse = nullptr) {
    ProjectedStrain result{Quadratics{math, input.layout(), reuse}, {}};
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

using GradientTerms = core::PlannedBuffer<PgFlatGradientTerm>;

struct ProjectedEnergyGradient {
    PgFlatVolumeGradient value;
    std::array<ProjectionLane, tensor_width> lanes{};
    GradientTerms* reuse;

    ProjectedEnergyGradient(const PgFlatVolumeGradient& input, std::uint32_t bits,
                            ReferenceArithmetic& math, GradientTerms* storage)
        : value{input.patch, input.volume, input.triangle, input.layer, input.kind, {}, {}, {}},
          reuse(storage) {
        const auto count = input.terms.size();
        auto terms = reuse && reuse->size() == count ? std::move(*reuse)
                                                     : allocate<PgFlatGradientTerm>(math, count);
        for (std::size_t i = 0; i < count; ++i) {
            math.visit(1);
            const auto& from = input.terms.values()[i];
            auto& to = terms.values()[i];
            to.u = from.u;
            to.v = from.v;
            to.depth = from.depth;
            for (unsigned component = 0; component < tensor_width; ++component)
                to.tensor[component] =
                    project_coefficient(from.tensor[component], bits, lanes[component], math);
        }
        value.jacobian_cubic_metres = math.copy(input.jacobian_cubic_metres);
        value.terms = std::move(terms);
    }

    ProjectedEnergyGradient(const ProjectedEnergyGradient&) = delete;
    ProjectedEnergyGradient(ProjectedEnergyGradient&&) = delete;
    ProjectedEnergyGradient& operator=(const ProjectedEnergyGradient&) = delete;
    ProjectedEnergyGradient& operator=(ProjectedEnergyGradient&&) = delete;

    ~ProjectedEnergyGradient() {
        if (reuse) {
            for (auto& term : value.terms.values())
                term = {};
            *reuse = std::move(value.terms);
        }
    }
};

ProjectedStrain bounded_gradient_strain(const ProjectedEnergyGradient& a,
                                        const ProjectedEnergyGradient& b, bool green, const R& two,
                                        ReferenceArithmetic& math,
                                        PgFlatEnergyScratch::Terms* reuse = nullptr,
                                        GramBuffer* workspace = nullptr) {
    ProjectedStrain result{strain(a.value, b.value, green, two, math, reuse, workspace), {}};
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
            add_magnitude(norm, result.value.coefficient(component, key), math);
        }
    }
    return result;
}

struct EnergyEstimate {
    R center, radius;
};

EnergyEstimate pair_estimate(const ProjectedStrain& a, const ProjectedStrain& b,
                             const IsotropicLaw& law, const PgFlatMoments& moments, const R& two,
                             ReferenceArithmetic& math, std::span<Integer> scratch = {}) {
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
    return {elastic_pair(a.value, b.value, law, moments, two, math, scratch),
            math.mul(radius, volume)};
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

template <class T>
struct NativeDualClear {
    core::PlannedBuffer<T>& storage;
    ~NativeDualClear() {
        for (auto& cell : storage.values())
            cell = {};
    }
};

PgMaterialEnclosure projected_strain_energy(const ProjectedStrain& strain, const IsotropicLaw& law,
                                            const PgFlatMoments& moments, const R& measure,
                                            const R& two, std::uint32_t bits, std::uint64_t live,
                                            ReferenceArithmetic& math, GramBuffer& products) {
    auto scratch = energy_workspace(strain.value, live, math, products);
    const NativeDualClear clear{products};
    const auto estimate = pair_estimate(strain, strain, law, moments, two, math, scratch);
    return energy_enclosure(estimate, measure, two, bits, math);
}

PgMaterialEnclosure strain_energy(const Quadratics& green, const PgFlatVolumeGradient& placement,
                                  const IsotropicLaw& law, const PgFlatMoments& moments,
                                  const R& measure, const R& two, std::uint64_t input_live,
                                  ReferenceArithmetic& math, PgFlatActionScratch& storage) {
    auto& products = storage.products;
    try {
        const auto live = partition_add(input_live, strain_width + reference_live_rationals);
        auto scratch = energy_workspace(green, live, math, products);
        const NativeDualClear clear{products};
        auto energy = math.mul(
            measure, math.div(elastic_pair(green, green, law, moments, two, math, scratch), two));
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
        ProjectedEnergyGradient projected_gradient{placement, bits, math, &storage.gradient};
        bound_projection_errors(projected_gradient.lanes, spacing, math);
        const auto strain = bounded_gradient_strain(projected_gradient, projected_gradient, true,
                                                    two, math, &storage.projected_green, &products);
        return projected_strain_energy(strain, law, moments, measure, two, bits,
                                       partition_add(base_live, partition_add(slots, 1)), math,
                                       products);
    } catch (const PartitionAbort& projected) {
        const bool exceeds_optional_admission =
            !gradient_admitted && projected.failure.code == core::FailureCode::ResourceExceeded;
        if (!exceeds_optional_admission && !exact_width_exceeded(projected.failure))
            throw;
    }
    math.leaf_limits = math.limits.algebra;
    math.admit(base_live);
    const auto projected = project_strain(green, bits, spacing, math, &storage.projected_green);
    return projected_strain_energy(projected, law, moments, measure, two, bits, base_live, math,
                                   products);
}

using Symmetric = std::array<R, mandel_components>;
using Tensor = PgFlatGradientDual;
constexpr unsigned native_plane = strain_plane / 2, native_depth = strain_depth / 2;
constexpr unsigned cubic_plane = strain_plane + native_plane;
constexpr unsigned cubic_depth = strain_depth + native_depth;
constexpr unsigned cubic_slots = planar_count(cubic_plane) * (cubic_depth + 1);
constexpr std::size_t stress_plane_slots = planar_count(cubic_plane);
constexpr unsigned native_slots = planar_count(native_plane) * (native_depth + 1);
constexpr std::uint64_t native_tensor_slots = tensor_width * native_slots;

// Differentiating the planar degrees (10, 9, 2) leaves (9, 8, 1)
// at depths 0, 1, 2. Bound each depth of F S by the triple product
// of that envelope. Other admissible gradients keep the full array.
constexpr std::array gradient_degrees{9U, 8U, 1U};
constexpr auto piola_degrees = [] {
    std::array<unsigned, cubic_depth + 1> degrees{};
    for (unsigned i = 0; i <= native_depth; ++i)
        for (unsigned j = 0; j <= native_depth; ++j)
            for (unsigned k = 0; k <= native_depth; ++k)
                degrees[i + j + k] =
                    std::max(degrees[i + j + k],
                             gradient_degrees[i] + gradient_degrees[j] + gradient_degrees[k]);
    return degrees;
}();
constexpr auto piola_offsets = [] {
    std::array<unsigned, cubic_depth + 2> offsets{};
    for (unsigned d = 0; d <= cubic_depth; ++d)
        offsets[d + 1] = offsets[d] + planar_count(piola_degrees[d]);
    return offsets;
}();

unsigned cubic_key(Powers p, std::size_t slots) {
    if (p.depth > cubic_depth || p.u + p.v > cubic_plane)
        partition_fail(core::FailureCode::InvalidInput);
    if (slots == cubic_slots)
        return p.depth * planar_count(cubic_plane) + planar_key(p.u, p.v);
    if (slots != piola_offsets.back() || p.u + p.v > piola_degrees[p.depth])
        partition_fail(core::FailureCode::InvalidInput);
    return piola_offsets[p.depth] + planar_key(p.u, p.v);
}

// A retired coefficient owns at most a canonical unit, never a previous
// stress. The next product must replace every slot before reading any.
auto& piola_storage(core::PlannedBuffer<Tensor>& storage, ReferenceArithmetic& math,
                    const PgFlatVolumeGradient& f, const PgFlatVolumeGradient* h) {
    if (storage.size() == cubic_slots)
        return storage;
    if (storage.size() != 0 && storage.size() != piola_offsets.back())
        partition_fail(core::FailureCode::InvalidInput);
    const auto fits = [&](const PgFlatVolumeGradient& gradient) {
        return std::ranges::all_of(gradient.terms.values(), [&](const auto& term) {
            math.visit(1);
            return term.u + term.v <= gradient_degrees[term.depth] ||
                   std::ranges::all_of(term.tensor,
                                       [](const R& value) { return value.sign() == 0; });
        });
    };
    const auto slots = fits(f) && (!h || fits(*h)) ? piola_offsets.back() : cubic_slots;
    if (storage.size() < slots)
        storage = allocate<Tensor>(math, slots);
    return storage;
}

struct RetirePiola {
    core::PlannedBuffer<Tensor>& storage;
    ~RetirePiola() {
        for (auto& term : storage.values())
            for (auto& value : term)
                ExactFactory::retire(value);
    }
};

using Stress = PgFlatActionScratch::Stress;

// Keys retain the canonical powers. Their positions index the packed
// coefficients, including when a projection rounds every lane to zero.
void prepare_stress(Stress& stress, std::size_t capacity, ReferenceArithmetic& math) {
    stress.count = 0;
    if (stress.values.size() < capacity)
        stress.values = allocate<Symmetric>(math, capacity);
    if (stress.keys.size() < capacity)
        stress.keys = allocate<unsigned>(math, capacity);
    for (auto& cell : stress.values.values())
        cell = {};
}

void second_piola(const Quadratics& strain, const IsotropicLaw& law, ReferenceArithmetic& math,
                  Stress& stress) {
    prepare_stress(stress, strain.layout().size(), math);
    auto& sums = stress.values;
    auto& keys = stress.keys;
    auto& count = stress.count;
    for (unsigned k = 0; k < strain_slots; ++k) {
        math.visit(1);
        const auto& offsets = strain.layout().offsets;
        const auto depth = k / planar_count(strain_plane);
        if (k % planar_count(strain_plane) >= offsets[depth + 1] - offsets[depth])
            continue;
        auto& value = sums.values()[count];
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
                accumulate_exact(value[c], normal, math);
            active |= value[c].sign() != 0;
        }
        if (active)
            keys.values()[count++] = k;
    }
}

constexpr std::array<unsigned, 9> symmetric_index{0, 5, 4, 5, 1, 3, 4, 3, 2};

constexpr auto stress_moment_slots =
    planar_count(moment_plane) + moment_depth + 1 + stress_plane_slots * (native_depth + 1);

struct PiolaMoments {
    const PgFlatMoments& table;
    const R& measure;
    core::PlannedBuffer<Tensor>& dual;
};

std::uint64_t scale_table(std::span<const R>, std::span<Integer>, Integer&, ReferenceArithmetic&);

void finish_moment_rows(std::span<const Integer> rows, std::span<const Integer> plane,
                        const Integer& denominator, const R& measure, std::span<Tensor> output,
                        std::size_t c, ReferenceArithmetic& math) {
    std::size_t index = 0;
    for (unsigned d = 0; d <= native_depth; ++d) {
        const auto row = rows.subspan(d * stress_plane_slots, stress_plane_slots);
        for (unsigned degree = 0; degree <= native_plane; ++degree)
            for (unsigned u = 0; u <= degree; ++u) {
                math.charge(2 * row.size());
                Integer total{};
                for (unsigned n = 0; n <= cubic_plane; ++n)
                    for (unsigned a = 0; a <= n; ++a)
                        total += row[planar_key(a, n - a)] *
                                 plane[planar_key(u + a, degree - u + n - a)];
                auto value = reduced_integer(std::move(total), denominator, math);
                if (value.sign() != 0)
                    value = math.mul(value, measure);
                output[index++][c] = std::move(value);
            }
    }
}

bool integer_piola(ActiveGradient, const Stress&, std::span<Tensor>, ReferenceArithmetic&,
                   GramBuffer&, PiolaMoments* = nullptr);

void accumulate_first_piola(ActiveGradient gradient, const Stress& s, std::span<Tensor> output,
                            ReferenceArithmetic& math) {
    R product;
    for (const auto* term : gradient) {
        for (std::size_t n = 0; n < s.count; ++n) {
            const auto k = s.keys.values()[n];
            math.visit(1);
            const auto power = all_powers[k];
            auto& p = output[cubic_key(
                {term->u + power.u, term->v + power.v, term->depth + power.depth}, output.size())];
            const auto& sym = s.values.values()[n];
            for (unsigned i = 0; i < dim; ++i)
                for (unsigned j = 0; j < dim; ++j)
                    for (unsigned a = 0; a < dim; ++a) {
                        const auto& x = term->tensor[i * dim + a];
                        const auto& y = sym[symmetric_index[a * dim + j]];
                        if (x.sign() == 0 || y.sign() == 0)
                            continue;
                        multiply_exact(product, x, y, math);
                        accumulate_exact(p[i * dim + j], product, math);
                    }
        }
    }
}

void add_first_piola(const PgFlatVolumeGradient& f, const Stress& s, std::span<Tensor> output,
                     ReferenceArithmetic& math) {
    auto [active, count] = active_terms(f, math);
    accumulate_first_piola(active.values().first(count), s, output, math);
}

std::span<const Powers> active_stress(std::span<const Tensor> coefficients,
                                      ReferenceArithmetic& math,
                                      core::PlannedBuffer<Powers>& output) {
    if (output.size() == 0)
        output = allocate<Powers>(math, cubic_slots);
    else if (output.size() != cubic_slots)
        partition_fail(core::FailureCode::InvalidInput);
    std::size_t count = 0;
    for (unsigned depth = 0; depth <= cubic_depth; ++depth)
        for (unsigned degree = 0; degree <= cubic_plane; ++degree)
            for (unsigned u = 0; u <= degree; ++u) {
                math.visit(1);
                const Powers powers{u, degree - u, depth};
                if (coefficients.size() != cubic_slots && degree > piola_degrees[depth])
                    continue;
                const auto& value = coefficients[cubic_key(powers, coefficients.size())];
                if (std::ranges::any_of(value, [](const R& q) { return q.sign() != 0; }))
                    output.values()[count++] = powers;
            }
    return output.values().first(count);
}

bool integer_stress_moments(std::span<const Powers>, std::span<const Tensor>, const PgFlatMoments&,
                            const R&, std::span<Tensor>, std::uint64_t, ReferenceArithmetic&,
                            GramBuffer&);

void stress_moments(std::span<const Tensor> stress, const PgFlatMoments& moments, const R& measure,
                    std::uint64_t live, ReferenceArithmetic& math, PgFlatActionScratch& storage) {
    const auto terms = active_stress(stress, math, storage.active_stress);
    auto& output = storage.dual;
    if (output.size() == 0)
        output = allocate<Tensor>(math, native_slots);
    else if (output.size() != native_slots)
        partition_fail(core::FailureCode::InvalidInput);
    else
        for (auto& term : output.values())
            term = {};
    if (terms.size() > native_slots &&
        integer_stress_moments(terms, stress, moments, measure, output.values(), live, math,
                               storage.products))
        return;
    std::size_t slot = 0;
    for (unsigned depth = 0; depth <= native_depth; ++depth)
        for (unsigned degree = 0; degree <= native_plane; ++degree)
            for (unsigned u = 0; u <= degree; ++u) {
                math.visit(1);
                auto& response = output.values()[slot++];
                for (const auto p : terms) {
                    const auto surface = planar_key(u + p.u, degree - u + p.v);
                    const auto w =
                        math.mul(moments.plane()[surface], moments.depth()[depth + p.depth]);
                    for (unsigned i = 0; i < dim * dim; ++i)
                        add_product(response[i], stress[cubic_key(p, stress.size())][i], w, math);
                }
                for (R& value : response)
                    if (value.sign() != 0)
                        value = math.mul(value, measure);
            }
}

PgReferenceLimits for_scatter(const ReferenceArithmetic& math, std::uint64_t live) {
    auto limits = math.limits;
    limits.maximum_scalar_operations -= math.scalar_operations;
    limits.maximum_partition_visits -= math.partition_visits;
    math.reserve_nested_rationals(limits.algebra, live);
    return limits;
}

// For a dense product consume each integer lane before forming the next.
// Sparse inputs and products outside the shared width retain the rational path.
std::span<Tensor> form_piola(const PgFlatVolumeGradient& gradient, const Stress& stress,
                             const PgFlatMoments& moments, ReferenceArithmetic& math,
                             PgFlatActionScratch& storage) {
    const auto [active, count] = active_terms(gradient, math);
    PiolaMoments integral{moments, gradient.jacobian_cubic_metres, storage.dual};
    if (integer_piola(active.values().first(count), stress, {}, math, storage.products, &integral))
        return {};
    for (auto& term : storage.dual.values())
        term = {};
    const auto first = piola_storage(storage.piola, math, gradient, nullptr).values();
    const auto terms = active.values().first(count);
    if (!integer_piola(terms, stress, first, math, storage.products)) {
        // Accumulation must never read a retired coefficient.
        for (auto& term : first)
            term = {};
        accumulate_first_piola(terms, stress, first, math);
    }
    return first;
}

auto scatter(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
             std::span<const Tensor> coefficients, const PgFlatMoments& moments, std::uint64_t live,
             ReferenceArithmetic& math, PgFlatActionScratch& storage) {
    // An empty span means form_piola has populated the dual directly.
    if (!coefficients.empty())
        stress_moments(coefficients, moments, f.jacobian_cubic_metres, live, math, storage);
    PgReferenceCallInfo spent;
    auto result = scatter_pg_flat_gradient(patch, f, storage.dual.values(), for_scatter(math, live),
                                           math.plan, spent, &storage);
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

NativeEnclosures force_rows(ReferenceArithmetic& math, std::size_t count,
                            PgFlatActionScratch* scratch) {
    if (!scratch || scratch->retired_force.size() != count)
        return allocate<PgShellCartesianEnclosure>(math, count);
    auto rows = std::move(scratch->retired_force);
    // Identity placements return immediately, without a scatter pass.
    for (auto& row : rows.values())
        row = {};
    return rows;
}

NativeEnclosures enclose_force(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                               const PgFlatMoments& moments, const Tensor& piola_error,
                               std::span<const PgCartesianExactPosition> center, std::uint32_t bits,
                               std::uint64_t live, ReferenceArithmetic& math,
                               PgFlatActionScratch& storage) {
    auto columns = allocate<core::Index>(math, center.size());
    for (std::size_t i = 0; i < columns.size(); ++i) {
        math.visit(1);
        columns.values()[i] = partition_index(i);
    }
    const auto output_slots = partition_mul(dim, center.size());
    const auto basis_limits = for_scatter(math, partition_add(live, output_slots));
    if (!storage.basis)
        storage.basis.emplace(
            partition_take(PgFlatOriginalBasisWorkspace::prepare(basis_limits, math.plan)));
    auto basis = partition_take(PgFlatOriginalBasisVolume::prepare(
        patch, f, columns.values(), basis_limits, math.plan, &*storage.basis));
    math.charge(basis.work().scalar_operations);
    math.visit(basis.work().partition_visits);
    math.leaf_limits = math.limits.algebra;
    const auto all_live = partition_add(partition_add(live, basis.retained_rational_slots()),
                                        partition_mul(3, output_slots));
    math.admit(all_live);
    auto output = force_rows(math, center.size(), &storage);
    // Only the outward-rounded endpoints escape this loop. Keep the
    // contraction scratch across rows, but start each moment and radius at zero.
    R weight, absolute, product, lower, upper;
    for (std::size_t i = 0; i < center.size(); ++i) {
        std::array<R, dim> absolute_moment;
        for (const auto& term : partition_take(basis.gradient(i))) {
            math.visit(1);
            multiply_exact(weight, moments.plane()[planar_key(term.u, term.v)],
                           moments.depth()[term.depth], math);
            for (unsigned j = 0; j < dim; ++j) {
                const auto& value = term.physical[j];
                if (value.sign() == 0)
                    continue;
                math.charge();
                absolute = value.sign() < 0
                               ? partition_take(ExactFactory::difference(
                                     R{}, value, math.leaf_limits, math.plan, absolute))
                               : partition_take(ExactFactory::sum_or_copy(
                                     value, nullptr, math.leaf_limits, math.plan, &absolute));
                multiply_exact(product, weight, absolute, math);
                accumulate_exact(absolute_moment[j], product, math);
            }
        }
        for (unsigned a = 0; a < dim; ++a) {
            R radius;
            for (unsigned j = 0; j < dim; ++j)
                add_product(radius, piola_error[a * dim + j], absolute_moment[j], math);
            multiply_exact(radius, radius, basis.measure(), math);
            math.charge();
            lower = partition_take(
                ExactFactory::difference(center[i][a], radius, math.leaf_limits, math.plan, lower));
            math.charge();
            upper = partition_take(ExactFactory::sum_or_copy(center[i][a], &radius,
                                                             math.leaf_limits, math.plan, &upper));
            output.values()[i][a] = {outward_material_grid(lower, bits, GridEnd::Lower, math),
                                     outward_material_grid(upper, bits, GridEnd::Upper, math)};
        }
    }
    partition_take(std::move(basis).recycle(*storage.basis));
    return output;
}

NativeEnclosures projected_force(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                                 const Stress& s, const PgFlatMoments& moments, std::uint32_t bits,
                                 std::uint64_t live, ReferenceArithmetic& math,
                                 PgFlatActionScratch& storage) {
    // Exact F, S and geometry remain available while projecting their factors.
    const auto extra = partition_add(partition_mul(tensor_width, f.terms.size()), stress_width);
    math.leaf_limits = math.limits.algebra;
    const auto projected_live = partition_add(partition_add(live, extra), 1);
    math.admit(partition_add(projected_live, native_tensor_slots));
    math.charge();
    const auto spacing = rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
    const NativeDualClear reset_dual{storage.dual};
    std::span<Tensor> first_piola;
    const auto radius = [&] {
        ProjectedEnergyGradient projected_gradient{f, bits, math, &storage.gradient};
        std::array<ProjectionLane, mandel_components> s_lanes;
        auto& projected_s = storage.projected;
        prepare_stress(projected_s, s.values.size(), math);
        const NativeDualClear clear{projected_s.values};
        projected_s.count = s.count;
        std::ranges::copy(s.keys.values().first(s.count), projected_s.keys.values().begin());
        for (std::size_t k = 0; k < s.count; ++k) {
            math.visit(1);
            for (unsigned component = 0; component < mandel_components; ++component)
                projected_s.values.values()[k][component] = project_coefficient(
                    s.values.values()[k][component], bits, s_lanes[component], math);
        }
        // Release limbs of a partially computed exact stress before retrying.
        for (auto& term : storage.piola.values()) {
            math.visit(1);
            for (auto& value : term)
                ExactFactory::retire(value);
        }
        first_piola = form_piola(projected_gradient.value, projected_s, moments, math, storage);
        bound_projection_errors(projected_gradient.lanes, spacing, math);
        bound_projection_errors(s_lanes, spacing, math);
        return piola_radius(projected_gradient.lanes, s_lanes, math);
    }();
    // The canonical native gradient is exact and the fitted primary moments
    // were checked against positive independent and continuous moments.
    const auto with_radius = partition_add(live, dim * dim + 1);
    math.leaf_limits = math.limits.algebra;
    math.admit(partition_add(with_radius, native_tensor_slots));
    const auto center = scatter(patch, f, first_piola, moments, with_radius, math, storage);
    return enclose_force(patch, f, moments, radius, center.values(), bits, with_radius, math,
                         storage);
}

// Leave room for the quartic energy, material coefficients, and exact moment
// contractions before attempting the finer grid. The existing grid remains a
// recovery path if the finer action exhausts the available rational width.
template <class Project>
auto project_force_on_admitted_grid(const PgReferenceLimits& limits, bool allow_coarse,
                                    PgFlatForceGrid grid, Project project) {
    // Once the tangent has required refinement, enclose the next residual
    // on a finer grid too. Preserve the same width checks and work ledger.
    const auto baseline = projection_bits(limits, 256);
    for (const auto bits : std::array<std::uint32_t, 2>{512, 384}) {
        if ((bits == 512 && grid == PgFlatForceGrid::Standard) ||
            limits.algebra.maximum_value_bits / 8 < bits ||
            limits.algebra.maximum_work_bits / 8 < bits)
            continue;
        try {
            return project(bits);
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
                                const Stress& s, const PgFlatMoments& moments, std::uint64_t live,
                                std::optional<std::uint32_t>& force_grid, ReferenceArithmetic& math,
                                PgFlatActionScratch& storage, PgFlatForceGrid grid) {
    try {
        const NativeDualClear reset_dual{storage.dual};
        const auto first_piola = form_piola(f, s, moments, math, storage);
        auto exact = scatter(patch, f, first_piola, moments, live, math, storage);
        const auto rows = partition_mul(dim, exact.size());
        math.leaf_limits = math.limits.algebra;
        math.admit(partition_add(live, partition_mul(3, rows)));
        auto force = force_rows(math, exact.size(), &storage);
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
    return project_force_on_admitted_grid(math.limits, true, grid, [&](std::uint32_t bits) {
        auto force = projected_force(patch, f, s, moments, bits, live, math, storage);
        force_grid = bits;
        return force;
    });
}

PgFlatOriginalElasticVolumeAction
projected_original_action(const PgPreparedPatch& patch, const PgFlatVolumeGradient& f,
                          const IsotropicLaw& material, const PgFlatMoments& moments, const R& two,
                          std::uint32_t bits, std::uint64_t live, ReferenceArithmetic& math,
                          PgFlatActionScratch& storage) {
    math.leaf_limits = math.limits.algebra;
    const auto gradient_slots = partition_mul(tensor_width, partition_add(f.terms.size(), 2));
    const auto projected_live =
        partition_add(live, partition_add(gradient_slots, 4 * polynomials + 3));
    math.admit(partition_add(projected_live, native_tensor_slots));
    math.charge();
    const auto spacing = rank_materialize_dyadic(RankWide{1}, bits, math.leaf_limits, math.plan);
    ProjectedEnergyGradient gradient{f, bits, math, &storage.gradient};
    bound_projection_errors(gradient.lanes, spacing, math);
    const auto green = bounded_gradient_strain(gradient, gradient, true, two, math, &storage.green,
                                               &storage.products);
    auto energy = projected_strain_energy(green, material, moments, f.jacobian_cubic_metres, two,
                                          bits, partition_add(projected_live, native_tensor_slots),
                                          math, storage.products);

    auto& stress = storage.second;
    second_piola(green.value, material, math, stress);
    std::array<ProjectionLane, mandel_components> stress_lanes{};
    const auto lambda = magnitude(material.lambda, math);
    for (unsigned c = 0; c < mandel_components; ++c) {
        // S = 2 mu E + lambda tr(E) I. Retain both the projected polynomial
        // norm and a bound on the error against the original gradient.
        auto& lane = stress_lanes[c];
        lane.error = math.mul(material.twice_mu, green.lanes[c].error);
        if (c < dim)
            lane.error = math.add(lane.error, math.mul(lambda, green.lanes[trace_slot].error));
        for (std::size_t k = 0; k < stress.count; ++k) {
            math.visit(1);
            add_magnitude(lane.norm, stress.values.values()[k][c], math);
        }
    }
    const NativeDualClear reset_dual{storage.dual};
    const auto first_piola = form_piola(gradient.value, stress, moments, math, storage);
    const auto radius = piola_radius(gradient.lanes, stress_lanes, math);
    const auto center = scatter(patch, f, first_piola, moments, projected_live, math, storage);
    auto force = enclose_force(patch, f, moments, radius, center.values(), bits, projected_live,
                               math, storage);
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

void add_native_product(Integer&, const Integer&, const Integer&, ReferenceArithmetic&);

// Clear the denominators of the two gradient rows and the Lamé moduli.
// Borrow the moment workspace only until the polynomial is complete.
bool integer_material(unsigned first, unsigned second,
                      std::span<const PgFlatGradientTerm* const> gradient, const R& lambda,
                      const R& mu, std::span<R> coefficient, ReferenceArithmetic& math,
                      std::span<Integer> workspace) {
    const auto lanes = partition_mul(gradient.size(), dim);
    if (partition_mul(gradient.size(), gradient.size()) <= strain_slots ||
        workspace.size() < partition_add(strain_slots, lanes))
        return false;
    const unsigned i = first / dim, j = first % dim, k = second / dim, l = second % dim;
    const auto sums = workspace.first(strain_slots);
    const auto right = workspace.last(static_cast<std::size_t>(lanes));
    try {
        Integer unit = 1, material = 1;
        include_denominator(material, lambda, math);
        include_denominator(material, mu, math);
        const auto a = scale_native(material, lambda, math);
        const auto b = scale_native(material, mu, math);
        std::uint64_t width = 0;
        for (const auto* x : gradient) {
            math.visit(1);
            for (unsigned axis = 0; axis < dim; ++axis) {
                for (const auto row : {i, k}) {
                    const auto& value = x->tensor[row * dim + axis];
                    include_denominator(unit, value, math);
                    width = std::max(width, value.numerator_bits());
                }
            }
        }
        const auto cap = math.limits.algebra.maximum_work_bits;
        const auto pairs = partition_mul(gradient.size(), gradient.size());
        const auto extra = partition_log(partition_mul(2 + dim, pairs));
        const auto product_bits = partition_mul(2, partition_add(rank_bits(unit), width));
        check_native_width(
            partition_add(product_bits, partition_add(extra, std::max(rank_bits(a), rank_bits(b)))),
            cap);
        check_native_width(partition_add(partition_mul(2, rank_bits(unit)), rank_bits(material)),
                           cap);
        math.charge(2);
        const Integer denominator = unit * unit * material;
        for (auto& sum : sums)
            sum = 0;
        for (std::size_t y = 0; y < gradient.size(); ++y) {
            math.visit(1);
            for (unsigned axis = 0; axis < dim; ++axis)
                right[y * dim + axis] =
                    scale_native(unit, gradient[y]->tensor[k * dim + axis], math);
        }
        for (const auto* x : gradient) {
            std::array<Integer, dim> left;
            math.charge(1 + dim);
            for (unsigned axis = 0; axis < dim; ++axis)
                left[axis] = scale_native(unit, x->tensor[i * dim + axis], math);
            const Integer normal = a * left[j];
            for (auto& v : left)
                v *= b;
            for (std::size_t y = 0; y < gradient.size(); ++y) {
                math.visit(1);
                const auto& t = *gradient[y];
                auto& q = sums[strain_key({x->u + t.u, x->v + t.v, x->depth + t.depth})];
                const auto row = right.subspan(y * dim, dim);
                add_native_product(q, normal, row[l], math);
                add_native_product(q, left[l], row[j], math);
                if (j == l)
                    for (unsigned axis = 0; axis < dim; ++axis)
                        add_native_product(q, left[axis], row[axis], math);
            }
        }
        for (std::size_t n = 0; n < sums.size(); ++n) {
            math.visit(1);
            // The preceding component can leave a retired slot even
            // where the new polynomial has no support.
            coefficient[n] =
                reduced_integer(std::move(sums[n]), denominator, math, &coefficient[n]);
        }
        return true;
    } catch (const PartitionAbort& error) {
        if (!exact_width_exceeded(error.failure))
            throw;
        return false;
    }
}

void tangent_polynomial(unsigned first, unsigned second,
                        std::span<const PgFlatGradientTerm* const> gradient, const Stress& s,
                        const IsotropicLaw& law, const R& mu, std::span<R> coefficient,
                        ReferenceArithmetic& math, std::span<Integer> workspace) {
    const unsigned i = first / dim, j = first % dim;
    const unsigned k = second / dim, l = second % dim;
    if (!integer_material(first, second, gradient, law.lambda, mu, coefficient, math, workspace)) {
        // Rational accumulation needs true zeros even after a partial integer result.
        for (auto& value : coefficient)
            value = {};
        R product;
        const auto add = [&](R& q, const R& x, const R& y) {
            if (x.sign() == 0 || y.sign() == 0)
                return;
            multiply_exact(product, x, y, math);
            accumulate_exact(q, product, math);
        };
        R f_ij, f_il;
        std::array<R, dim> gram_left;
        for (const auto* x : gradient) {
            multiply_exact(f_ij, x->tensor[first], law.lambda, math);
            multiply_exact(f_il, x->tensor[i * dim + l], mu, math);
            if (j == l)
                for (unsigned a = 0; a < dim; ++a)
                    multiply_exact(gram_left[a], x->tensor[i * dim + a], mu, math);
            for (const auto* y : gradient) {
                math.visit(1);
                auto& q = coefficient[strain_key({x->u + y->u, x->v + y->v, x->depth + y->depth})];
                add(q, f_ij, y->tensor[second]);
                add(q, f_il, y->tensor[k * dim + j]);
                if (j == l)
                    for (unsigned a = 0; a < dim; ++a)
                        add(q, gram_left[a], y->tensor[k * dim + a]);
            }
        }
    }
    if (i == k) {
        for (std::size_t n = 0; n < s.count; ++n) {
            const auto key = s.keys.values()[n];
            math.visit(1);
            const auto& geometric = s.values.values()[n][symmetric_slot[l * dim + j]];
            if (geometric.sign() != 0)
                accumulate_exact(coefficient[key], geometric, math);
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
                                              R& error, std::uint32_t grid,
                                              ReferenceArithmetic& math) {
    // Retain the same 128 guard bits on both grids, subject to the algebra limits.
    const auto bits = projection_bits(math.limits, grid + 128);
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
                add_magnitude(norm, component, math);
        }
        if (math.compare(norm, maximum) > 0)
            maximum = std::move(norm);
    }
    return maximum;
}

std::uint32_t tangent_grid_bits(PgFlatTangentAssembly mode, const PgReferenceLimits& limits) {
    switch (mode) {
    case PgFlatTangentAssembly::Exact:
        return 0;
    case PgFlatTangentAssembly::BoundedDyadic:
        return limits.algebra.maximum_value_bits > 128 ? 128 : 0;
    case PgFlatTangentAssembly::RefinedDyadic:
        if (limits.algebra.maximum_value_bits <= refined_tangent_bits)
            partition_fail(core::FailureCode::ResourceExceeded);
        return refined_tangent_bits;
    }
    partition_fail(core::FailureCode::InvalidInput);
}

using ScaledGradient = std::array<Integer, dim>;
using ScaledDual = std::array<ScaledGradient, gradient_lanes>;

void add_native_product(Integer& sum, const Integer& a, const Integer& b,
                        ReferenceArithmetic& math) {
    if (a == 0 || b == 0)
        return;
    math.charge(2);
    const Integer product = a * b;
    sum += product;
}

// At the origin only the two constant coefficients contribute. Test the
// reduced entries of F(0) S(0) before convolving every pair of monomials.
// Oversized intermediates alone do not prove that projection is needed.
std::uint64_t constant_piola_width(const PgFlatGradientTerm& f, const Symmetric& s,
                                   ReferenceArithmetic& math) {
    const auto cap = math.limits.algebra.maximum_work_bits;
    Integer df{1}, ds{1};
    for (const auto& x : f.tensor)
        include_denominator(df, x, math);
    for (const auto& y : s)
        include_denominator(ds, y, math);
    check_native_width(partition_add(rank_bits(df), rank_bits(ds)), cap);
    math.charge();
    const Integer d = df * ds;
    for (unsigned i = 0; i < dim; ++i)
        for (unsigned j = 0; j < dim; ++j) {
            math.visit(1);
            Integer sum;
            for (unsigned k = 0; k < dim; ++k) {
                const auto x = scale_native(df, f.tensor[i * dim + k], math);
                const auto y = scale_native(ds, s[symmetric_index[k * dim + j]], math);
                check_native_width(partition_add(partition_add(rank_bits(x), rank_bits(y)), 2),
                                   cap);
                add_native_product(sum, x, y, math);
            }
            if (sum == 0)
                continue;
            math.charge(3);
            const Integer g = boost::multiprecision::gcd(rank_abs(sum), d);
            const auto width = std::max(rank_bits(Integer{sum / g}), rank_bits(Integer{d / g}));
            if (width > math.leaf_limits.maximum_value_bits)
                return width;
        }
    return 0;
}

// Accumulate F S in integer units. Either integrate each lane immediately
// or replace every retired coefficient, including zero sums.
bool integer_piola(ActiveGradient gradient, const Stress& stress, std::span<Tensor> output,
                   ReferenceArithmetic& math, GramBuffer& buffer, PiolaMoments* integral) {
    const auto pairs = partition_mul(gradient.size(), stress.count);
    const auto left = partition_mul(gradient.size(), tensor_width);
    const auto product_slots = partition_add(
        cubic_slots, partition_add(left, partition_mul(stress.count, mandel_components)));
    const auto slots = partition_add(product_slots, integral ? stress_moment_slots : 0);
    if (pairs <= slots || (buffer.size() < slots &&
                           partition_mul(slots, sizeof(Integer)) > math.plan.remaining_bytes()))
        return false;
    const auto previous = math.leaf_limits;
    try {
        math.reserve_nested_rationals(math.leaf_limits, slots);
        constexpr std::uint64_t limb = IntegerBackend::limb_bits;
        const auto limbs = math.leaf_limits.maximum_work_bits / limb;
        partition_take(exact_rational_admission(math.leaf_limits, (limbs - 2) * limb, 0));
    } catch (const PartitionAbort& error) {
        math.leaf_limits = previous;
        if (error.failure.code != core::FailureCode::ResourceExceeded)
            throw;
        return false;
    }
    const auto& first = *gradient.front();
    if (first.u == 0 && first.v == 0 && first.depth == 0 && stress.keys.values().front() == 0) {
        std::uint64_t width = 0;
        try {
            width = constant_piola_width(first, stress.values.values().front(), math);
        } catch (const PartitionAbort& error) {
            math.leaf_limits = previous;
            if (!exact_width_exceeded(error.failure))
                throw;
            return false;
        }
        if (width != 0) {
            math.leaf_limits = previous;
            check_native_width(width, previous.maximum_value_bits);
        }
    }
    try {
        const auto keys = stress.keys.values().first(stress.count);
        if (buffer.size() < slots)
            buffer = allocate<Integer>(math, slots);
        const NativeDualClear clear{buffer};
        auto sums = buffer.values().first(cubic_slots);
        auto a = buffer.values().subspan(cubic_slots, static_cast<std::size_t>(left));
        auto b = buffer.values()
                     .first(static_cast<std::size_t>(product_slots))
                     .subspan(cubic_slots + a.size());
        const auto scale = [&](const auto& items, const auto& read, std::span<Integer> values) {
            Integer common{1};
            for (const auto& key : items)
                for (const auto& value : read(key))
                    include_denominator(common, value, math);
            std::uint64_t bits = 0;
            std::size_t offset = 0;
            for (const auto& key : items)
                for (const auto& value : read(key)) {
                    auto& cell = values[offset++];
                    cell = scale_native(common, value, math);
                    bits = std::max(bits, rank_bits(cell));
                }
            return std::pair{std::move(common), bits};
        };
        const auto [da, wa] =
            scale(gradient, [](const auto* term) -> const auto& { return term->tensor; }, a);
        const auto [db, wb] = scale(
            stress.values.values().first(stress.count),
            [](const auto& value) -> const auto& { return value; }, b);
        const auto cap = math.limits.algebra.maximum_work_bits;
        check_native_width(partition_add(rank_bits(da), rank_bits(db)), cap);
        const auto product_bits =
            partition_add(partition_add(wa, wb), partition_log(partition_mul(dim, pairs)));
        check_native_width(product_bits, cap);
        math.charge();
        const Integer denominator = da * db;
        std::span<Integer> plane, depth, rows;
        Integer combined;
        if (integral) {
            // Only bypass materialization if every coefficient would fit.
            // Otherwise reduce them individually before deciding to project.
            check_native_width(std::max(product_bits, rank_bits(denominator)),
                               math.leaf_limits.maximum_value_bits);
            const auto tail = buffer.values().subspan(static_cast<std::size_t>(product_slots),
                                                      stress_moment_slots);
            plane = tail.first(planar_count(moment_plane));
            depth = tail.subspan(plane.size(), moment_depth + 1);
            rows = tail.subspan(plane.size() + depth.size());
            Integer dp{1}, dz{1};
            const auto pb = scale_table(integral->table.plane(), plane, dp, math);
            const auto zb = scale_table(integral->table.depth(), depth, dz, math);
            // Each pair contributes to exactly one monomial before the
            // contraction. All terms for a given native row share a denominator.
            check_native_width(partition_add(product_bits, partition_add(pb, zb)), cap);
            check_native_width(
                partition_add(rank_bits(denominator), partition_add(rank_bits(dp), rank_bits(dz))),
                cap);
            math.charge(2);
            combined = denominator * dp * dz;
            if (integral->dual.size() == 0)
                integral->dual = allocate<Tensor>(math, native_slots);
            else if (integral->dual.size() != native_slots)
                partition_fail(core::FailureCode::InvalidInput);
        }
        for (std::size_t i = 0; i < dim; ++i)
            for (unsigned j = 0; j < dim; ++j) {
                for (std::size_t x = 0; x < gradient.size(); ++x) {
                    const auto& u = *gradient[x];
                    math.visit(keys.size());
                    for (std::size_t y = 0; y < keys.size(); ++y) {
                        const auto v = all_powers[keys[y]];
                        auto& sum = sums[cubic_key({u.u + v.u, u.v + v.v, u.depth + v.depth},
                                                   integral ? cubic_slots : output.size())];
                        for (unsigned k = 0; k < dim; ++k)
                            add_native_product(
                                sum, a[x * tensor_width + i * dim + k],
                                b[y * mandel_components + symmetric_index[k * dim + j]], math);
                    }
                }
                math.visit(cubic_slots);
                if (integral) {
                    for (auto& row : rows)
                        row = 0;
                    for (unsigned k = 0; k < cubic_slots; ++k) {
                        auto& x = sums[k];
                        if (x == 0)
                            continue;
                        const auto z = k / stress_plane_slots;
                        const auto plane_key = k % stress_plane_slots;
                        for (unsigned d = 0; d <= native_depth; ++d) {
                            math.charge(2);
                            rows[d * stress_plane_slots + plane_key] += x * depth[d + z];
                        }
                        x = 0;
                    }
                    finish_moment_rows(rows, plane, combined, integral->measure,
                                       integral->dual.values(), i * dim + j, math);
                    continue;
                }
                for (unsigned k = 0; k < output.size(); ++k) {
                    auto& target = output[k][i * dim + j];
                    if (sums[k] == 0)
                        target = {};
                    else {
                        target = reduced_integer(std::move(sums[k]), denominator, math, &target);
                        sums[k] = 0;
                    }
                }
            }
    } catch (const PartitionAbort& error) {
        math.leaf_limits = previous;
        if (!exact_width_exceeded(error.failure))
            throw;
        for (auto& term : output)
            term = {};
        return false;
    }
    math.leaf_limits = previous;
    return true;
}

struct NativeDenominator {
    Integer full;
    Integer odd;
    std::uint64_t twos = 0;
};

R materialize_scaled_native(const Integer& numerator, const NativeDenominator& scale,
                            std::uint32_t grid, ReferenceArithmetic& math, R& scratch) {
    if (grid == 0) {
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
                          math.plan, &scratch);
    }

    // The lower endpoint has error at most one grid spacing,
    // including when it is zero and omitted from storage.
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
                                   math.leaf_limits, math.plan, &scratch);
}

// Form sym(A^T B) after clearing a separate denominator on each side.
// For A == B the product is already symmetric. Otherwise each off-diagonal
// coefficient sums both orders and is divided by two exactly once.
bool integer_gram(ActiveGradient left, ActiveGradient right, Quadratics& output,
                  ReferenceArithmetic& math, GramBuffer* workspace, unsigned first, unsigned last) {
    const bool self = left.data() == right.data();
    const auto pairs = partition_mul(left.size(), right.size());
    const auto terms = partition_add(left.size(), self ? 0 : right.size());
    const auto slots = partition_add(strain_slots, partition_mul(tensor_width, terms));
    GramBuffer local;
    auto& buffer = workspace ? *workspace : local;
    if (pairs <= slots || (buffer.size() < slots &&
                           partition_mul(slots, sizeof(Integer)) > math.plan.remaining_bytes()))
        return false;
    const auto previous = math.leaf_limits;
    try {
        math.reserve_nested_rationals(math.leaf_limits, slots);
        // Also leave room for the leaf that publishes a reduced coefficient.
        constexpr std::uint64_t limb = IntegerBackend::limb_bits;
        const auto limbs = math.leaf_limits.maximum_work_bits / limb;
        partition_take(exact_rational_admission(math.leaf_limits, (limbs - 2) * limb, 0));
    } catch (const PartitionAbort& error) {
        math.leaf_limits = previous;
        if (error.failure.code != core::FailureCode::ResourceExceeded)
            throw;
        return false;
    }
    try {
        const auto cap = math.limits.algebra.maximum_work_bits;
        const auto denominator_for = [&](ActiveGradient gradient) {
            Integer common{1};
            for (const auto* term : gradient)
                for (const auto& x : term->tensor)
                    include_denominator(common, x, math);
            return common;
        };
        const auto da = denominator_for(left);
        const auto db = self ? da : denominator_for(right);
        check_native_width(partition_add(partition_add(rank_bits(da), rank_bits(db)), self ? 0 : 1),
                           cap);
        if (buffer.size() < slots)
            buffer = allocate<Integer>(math, slots);
        // A failed exact product may retry on a projected grid. Release every
        // dynamic limb and clear partial sums before the next admission.
        const NativeDualClear clear{buffer};
        const auto scaled =
            buffer.values().first(static_cast<std::size_t>(slots)).subspan(strain_slots);
        const auto a = scaled.first(left.size() * tensor_width);
        const auto b = self ? a : scaled.subspan(a.size());
        const auto scale = [&](ActiveGradient gradient, const Integer& denominator,
                               std::span<Integer> target) {
            std::uint64_t bits = 0;
            std::size_t offset = 0;
            for (const auto* term : gradient)
                for (const auto& x : term->tensor) {
                    auto& value = target[offset++];
                    value = scale_native(denominator, x, math);
                    bits = std::max(bits, rank_bits(value));
                }
            return bits;
        };
        const auto a_bits = scale(left, da, a);
        const auto b_bits = self ? a_bits : scale(right, db, b);
        check_native_width(partition_add(partition_add(a_bits, b_bits),
                                         partition_log(partition_mul(self ? dim : 2 * dim, pairs))),
                           cap);
        math.charge(self ? 1 : 2);
        const Integer denominator = da * db;
        const Integer symmetric_denominator = self ? denominator : denominator * 2;
        auto sums = buffer.values().first(strain_slots);
        for (unsigned component = first; component < last; ++component) {
            const auto [i, j] = indices[component];
            const bool mixed = !self && i != j;
            for (std::size_t x = 0; x < left.size(); ++x) {
                math.visit(right.size());
                const auto& u = *left[x];
                for (std::size_t y = 0; y < right.size(); ++y) {
                    const auto& v = *right[y];
                    auto& sum = sums[strain_key({u.u + v.u, u.v + v.v, u.depth + v.depth})];
                    for (std::size_t k = 0; k < dim; ++k) {
                        const auto row_a = x * tensor_width + k * dim;
                        const auto row_b = y * tensor_width + k * dim;
                        add_native_product(sum, a[row_a + i], b[row_b + j], math);
                        if (mixed)
                            add_native_product(sum, a[row_a + j], b[row_b + i], math);
                    }
                }
            }
            math.visit(strain_slots);
            for (unsigned k = 0; k < strain_slots; ++k) {
                if (sums[k] != 0) {
                    output.coefficient(component, k) = reduced_integer(
                        std::move(sums[k]), mixed ? symmetric_denominator : denominator, math);
                    sums[k] = 0;
                }
            }
        }
    } catch (const PartitionAbort& error) {
        math.leaf_limits = previous;
        if (!exact_width_exceeded(error.failure))
            throw;
        for (unsigned c = 0; c < mandel_components; ++c)
            for (auto& value : output.polynomial(c))
                value = R{};
        return false;
    }
    math.leaf_limits = previous;
    return true;
}

// A wide denominator is a scheduling hint, never evidence of precision loss.
// In the loaded flat cases the second diagonal of H^T H exhausts the exact
// width in the quartic contraction. Try that same integral before the other
// five components. A successful probe does not replace any coefficient.
void check_quartic_width(const PgFlatVolumeGradient& direction, const PgFlatMoments& moments,
                         std::uint64_t live, ReferenceArithmetic& math,
                         PgFlatEnergyScratch& reuse) {
    bool wide = false;
    for (const auto& term : direction.terms.values()) {
        math.visit(1);
        for (const auto& x : term.tensor)
            wide |= x.denominator_bits() > math.leaf_limits.maximum_value_bits / 4;
    }
    if (!wide)
        return;
    auto [terms, count] = active_terms(direction, math);
    const auto active = terms.values().first(count);
    if (partition_mul(count, count) <=
        partition_add(strain_slots, partition_mul(tensor_width, count)))
        return;
    Quadratics pilot{math, strain_layout(active, active, math), &reuse.gram};
    constexpr unsigned axis = 1;
    if (!integer_gram(active, active, pilot, math, &reuse.products, axis, axis + 1))
        return;
    pilot.finish(math);
    const auto limits = math.leaf_limits;
    auto scratch = energy_workspace(pilot, live, math, reuse.products);
    const NativeDualClear clear{reuse.products};
    (void)weighted_pair(pilot, pilot, axis, moments, math, scratch);
    math.leaf_limits = limits;
}

std::uint64_t scale_table(std::span<const R> source, std::span<Integer> dest, Integer& denominator,
                          ReferenceArithmetic& math) {
    for (const auto& x : source)
        include_denominator(denominator, x, math);
    std::uint64_t width = 0;
    for (std::size_t i = 0; i < source.size(); ++i) {
        dest[i] = scale_native(denominator, source[i], math);
        width = std::max(width, rank_bits(dest[i]));
    }
    return width;
}

// The prism moments separate into a triangular surface and a depth
// integral. Collapse depth once per native depth and stress component,
// then reuse the surface coefficients for every native planar monomial.
void contract_stress(std::span<const Powers> terms, std::span<const Tensor> stress,
                     const PgFlatMoments& moments, const R& measure, std::span<Tensor> output,
                     std::span<Integer> scratch, ReferenceArithmetic& math) {
    const auto cap = math.limits.algebra.maximum_work_bits;
    auto plane = scratch.first(planar_count(moment_plane));
    auto depth = scratch.subspan(plane.size(), moment_depth + 1);
    auto rows = scratch.last(stress_plane_slots * (native_depth + 1));
    Integer dp{1}, dz{1};
    const auto plane_bits = scale_table(moments.plane(), plane, dp, math);
    const auto depth_bits = scale_table(moments.depth(), depth, dz, math);
    const auto extra =
        partition_add(partition_add(plane_bits, depth_bits), partition_log(terms.size()));
    for (unsigned c = 0; c < tensor_width; ++c) {
        Integer ds{1};
        for (const auto& term : terms)
            include_denominator(ds, stress[cubic_key(term, stress.size())][c], math);
        check_native_width(
            partition_add(rank_bits(ds), partition_add(rank_bits(dp), rank_bits(dz))), cap);
        math.charge(2);
        const Integer denominator = ds * dp * dz;
        for (auto& row : rows)
            row = 0;
        for (const auto& term : terms) {
            const auto& value = stress[cubic_key(term, stress.size())][c];
            if (value.sign() == 0)
                continue;
            const auto x = scale_native(ds, value, math);
            check_native_width(partition_add(rank_bits(x), extra), cap);
            const auto& p = term;
            for (unsigned d = 0; d <= native_depth; ++d) {
                math.charge(2);
                rows[d * stress_plane_slots + planar_key(p.u, p.v)] += x * depth[d + p.depth];
            }
        }
        finish_moment_rows(rows, plane, denominator, measure, output, c, math);
    }
}

bool integer_stress_moments(std::span<const Powers> terms, std::span<const Tensor> stress,
                            const PgFlatMoments& moments, const R& measure,
                            std::span<Tensor> output, std::uint64_t live, ReferenceArithmetic& math,
                            GramBuffer& scratch) {
    constexpr auto slots = stress_moment_slots;
    if (scratch.size() < slots && slots * sizeof(Integer) > math.plan.remaining_bytes())
        return false;
    const auto previous = math.leaf_limits;
    math.leaf_limits = math.limits.algebra;
    bool admitted = false;
    try {
        math.admit(partition_add(live, native_tensor_slots + slots));
        if (scratch.size() < slots)
            scratch = allocate<Integer>(math, slots);
        const NativeDualClear clear{scratch};
        admitted = true;
        math.visit(native_slots);
        contract_stress(terms, stress, moments, measure, output, scratch.values().first(slots),
                        math);
        math.leaf_limits = previous;
        return true;
    } catch (const PartitionAbort& failure) {
        if ((admitted || failure.failure.code != core::FailureCode::ResourceExceeded) &&
            !exact_width_exceeded(failure.failure))
            throw;
        math.leaf_limits = previous;
        for (auto& value : output)
            value = {};
        return false;
    }
}

// For a dense component, clear denominators separately for each polynomial
// and each moment table. All products then share one denominator. The bound
// includes every summand, so cancellation is never needed to justify a fit.
R integer_pair(const Quadratics& a, const Quadratics& b, unsigned component,
               const PgFlatMoments& moments, ReferenceArithmetic& math,
               std::span<Integer> scratch) {
    const auto left = a.nonzero(component);
    const auto right = b.nonzero(component);
    auto plane = scratch.first(planar_count(moment_plane));
    auto depth = scratch.subspan(plane.size(), moment_depth + 1);
    auto terms = scratch.last(strain_slots);
    const auto cap = math.limits.algebra.maximum_work_bits;
    Integer da{1}, db{1}, dp{1}, dz{1};
    for (auto k : left)
        include_denominator(da, a.coefficient(component, k), math);
    for (auto k : right)
        include_denominator(db, b.coefficient(component, k), math);
    const auto plane_bits = scale_table(moments.plane(), plane, dp, math);
    const auto depth_bits = scale_table(moments.depth(), depth, dz, math);
    check_native_width(partition_add(partition_add(rank_bits(da), rank_bits(db)),
                                     partition_add(rank_bits(dp), rank_bits(dz))),
                       cap);
    std::uint64_t right_bits = 0;
    for (auto k : right) {
        terms[k] = scale_native(db, b.coefficient(component, k), math);
        right_bits = std::max(right_bits, rank_bits(terms[k]));
    }
    const auto count = partition_mul(left.size(), right.size());
    const auto other_bits = partition_add(partition_add(plane_bits, depth_bits),
                                          partition_add(right_bits, partition_log(count)));
    // The prism moment factors into a planar and a thickness moment.
    // Contract the right polynomial through the thickness once per planar
    // key. Only marked slots belong to this component of the scratch array.
    check_native_width(other_bits, cap);
    constexpr auto stride = planar_count(strain_plane);
    std::array<unsigned, stride> masks{};
    std::array<unsigned, stride> keys{};
    unsigned used = 0;
    for (auto k : right) {
        const auto key = k % stride;
        if (masks[key] == 0)
            keys[used++] = key;
        masks[key] |= 1U << (k / stride);
    }
    unsigned depths = 0;
    for (auto k : left)
        depths |= 1U << (k / stride);
    const auto active = std::span{keys}.first(used);
    for (auto key : active) {
        std::array<Integer, strain_depth + 1> rows{};
        for (unsigned d = 0; d <= strain_depth; ++d) {
            if ((depths & (1U << d)) == 0)
                continue;
            for (unsigned z = 0; z <= strain_depth; ++z) {
                if ((masks[key] & (1U << z)) == 0)
                    continue;
                math.charge(2);
                rows[d] += terms[key + z * stride] * depth[d + z];
            }
        }
        // Read every input depth before overwriting this column in place.
        for (unsigned d = 0; d <= strain_depth; ++d)
            terms[key + d * stride] = std::move(rows[d]);
    }
    Integer total{};
    for (auto i : left) {
        const auto x = scale_native(da, a.coefficient(component, i), math);
        check_native_width(partition_add(rank_bits(x), other_bits), cap);
        const auto p = all_powers[i];
        math.charge(partition_mul(2, used));
        Integer row{};
        for (auto key : active) {
            const auto q = all_powers[key];
            row += terms[key + p.depth * stride] * plane[planar_key(p.u + q.u, p.v + q.v)];
        }
        math.charge(2);
        total += x * row;
    }
    if (total == 0)
        return {};
    math.charge(4);
    Integer denominator = da * db * dp * dz;
    return reduced_integer(std::move(total), std::move(denominator), math);
}

// Only the backing arrays survive a volume. Never retain multiprecision
// payloads across calls, including failed conversions to the integer grid.
struct ScaledWorkspace {
    core::PlannedBuffer<ScaledDual> dual;
    core::PlannedBuffer<ScaledGradient> gradients;
    core::PlannedBuffer<std::uint64_t> offsets;
    core::PlannedBuffer<Integer> moments;
};

template <class T>
std::span<T> active_prefix(core::PlannedBuffer<T>& storage, std::uint64_t count,
                           ReferenceArithmetic& math) {
    if (storage.size() < count)
        storage = allocate<T>(math, count);
    return storage.values().first(static_cast<std::size_t>(count));
}

std::optional<std::size_t> assemble_scaled_native(std::span<PgFlatNativeStiffnessEntry> output,
                                                  const PgFlatOriginalBasisVolume& basis,
                                                  NativeMomentTables moments,
                                                  std::uint64_t retained_moments,
                                                  std::uint32_t grid, ReferenceArithmetic& math,
                                                  ScaledWorkspace& scratch) {
    const bool outward_grid = grid != 0;
    auto& dual = scratch.dual;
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
        if (scratch.gradients.size() < terms)
            storage.add<ScaledGradient>(terms);
        if (scratch.offsets.size() <= columns.size())
            storage.add<std::uint64_t>(partition_add(columns.size(), 1));
        if (scratch.moments.size() < table_slots)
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

    auto scaled_gradients = active_prefix(scratch.gradients, terms, math);
    const NativeDualClear clear_gradients{scratch.gradients};
    auto offsets = active_prefix(scratch.offsets, partition_add(columns.size(), 1), math);
    auto remaining = active_prefix(scratch.moments, table_slots, math);
    const NativeDualClear clear_moments{scratch.moments};
    std::array<std::span<const Integer>, tangent_table_count> scaled_moments{};
    if (dual.size() == 0)
        dual = allocate<ScaledDual>(math, native_slots);
    const NativeDualClear reset{dual};
    std::uint64_t gradient_bits = 0, moment_bits = 0;
    std::size_t offset = 0;
    for (std::size_t k = 0; k < columns.size(); ++k) {
        offsets[k] = offset;
        for (const auto& term : partition_take(basis.gradient(k))) {
            math.visit(1);
            for (unsigned axis = 0; axis < dim; ++axis) {
                auto& component = scaled_gradients[offset][axis];
                component = scale_native(dg, term.physical[axis], math);
                gradient_bits = std::max(gradient_bits, rank_bits(component));
            }
            ++offset;
        }
    }
    offsets.back() = offset;
    for (std::size_t k = 0; k < moments.owned.size(); ++k) {
        if (moments.owned[k].size() == 0)
            continue;
        auto table = remaining.first(moments.owned[k].size());
        remaining = remaining.subspan(table.size());
        for (std::size_t j = 0; j < table.size(); ++j) {
            math.visit(1);
            table[j] = scale_native(dm, moments.owned[k].values()[j], math);
            moment_bits = std::max(moment_bits, rank_bits(table[j]));
        }
        scaled_moments[k] = table;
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

    // Both contractions have the same product-width bound. Retain the
    // temporary limbs until this volume is complete, never across calls.
    Integer product;
    const auto accumulate = [&](Integer& sum, const Integer& x, const Integer& y) {
        if (x == 0 || y == 0)
            return;
        math.charge(2);
        boost::multiprecision::multiply(product, x, y);
        sum += product;
    };
    // The reference tangent has only three nonzero moment tables.
    // Keep one contraction for each (table, trial derivative) pair in
    // the existing dual storage. A deformed tangent uses all 27 lanes.
    const bool reference = std::ranges::equal(moments.indices, reference_tangent_indices) &&
                           scaled_moments[Zero].empty();
    NativeProbePowers probes;
    std::size_t used = 0;
    for (std::size_t right = 0; right < columns.size(); ++right) {
        math.visit(1);
        const auto trial = partition_take(basis.gradient(right));
        probes.include(trial, math);
        if (trial.empty())
            continue;
        const auto right_coefficients = scaled_gradients.subspan(offsets[right], trial.size());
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
                if (reference) {
                    for (unsigned l = 0; l < dim; ++l) {
                        const auto& x = right_coefficients[index][l];
                        if (x == 0)
                            continue;
                        if (!scaled_moments[Mu].empty())
                            accumulate(response[Mu][l], x, scaled_moments[Mu][key]);
                        if ((mask & (1U << l)) && !scaled_moments[Normal].empty())
                            accumulate(response[Normal][l], x, scaled_moments[Normal][key]);
                        if ((mask & ~(1U << l)) && !scaled_moments[Lambda].empty())
                            accumulate(response[Lambda][l], x, scaled_moments[Lambda][key]);
                    }
                    continue;
                }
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
                                const auto& table = scaled_moments[table_index];
                                if (table.size() != 0)
                                    accumulate(response[a * dim + b][j],
                                               right_coefficients[index][l], table[key]);
                            }
                    }
                }
            }
        }
        for (std::size_t left = 0; left <= right; ++left) {
            math.visit(1);
            const auto probe = partition_take(basis.gradient(left));
            const auto left_coefficients = scaled_gradients.subspan(offsets[left], probe.size());
            std::array<Integer, gradient_lanes> block;
            for (std::size_t index = 0; index < probe.size(); ++index) {
                math.visit(1);
                const auto& p = probe[index];
                const auto& response = dual.values()[native_key({p.u, p.v, p.depth})];
                if (reference) {
                    const auto& x = left_coefficients[index];
                    for (unsigned a = 0; a < dim; ++a) {
                        // D_aa = (lambda + 2 mu) x_a y_a + mu sum_{j!=a} x_j y_j.
                        accumulate(block[a * dim + a], x[a], response[Normal][a]);
                        for (unsigned j = 0; j < dim; ++j)
                            if (j != a)
                                accumulate(block[a * dim + a], x[j], response[Mu][j]);
                        for (unsigned b = left == right ? a + 1 : 0; b < dim; ++b) {
                            if (a == b)
                                continue;
                            // D_ab = lambda x_a y_b + mu x_b y_a.
                            accumulate(block[a * dim + b], x[a], response[Lambda][b]);
                            accumulate(block[a * dim + b], x[b], response[Mu][a]);
                        }
                    }
                    continue;
                }
                for (unsigned b = 0; b < dim; ++b)
                    for (unsigned a = 0; a < (left == right ? b + 1 : dim); ++a)
                        for (unsigned j = 0; j < dim; ++j)
                            accumulate(block[a * dim + b], left_coefficients[index][j],
                                       response[a * dim + b][j]);
            }
            for (unsigned b = 0; b < dim; ++b)
                for (unsigned a = 0; a < (left == right ? b + 1 : dim); ++a) {
                    const auto& numerator = block[a * dim + b];
                    if (numerator == 0)
                        continue;
                    auto lower = materialize_scaled_native(numerator, scale, grid, math,
                                                           output[used].newtons_per_metre);
                    if (lower.sign() != 0)
                        output[used++] = {columns[left] * dim + a, columns[right] * dim + b,
                                          std::move(lower)};
                }
        }
    }
    return used;
}

// Integrate all 950 test monomials against one material/geometric
// coefficient. The Jacobian is applied after the normalized moment sum.
void integer_tangent_moments(std::span<const R> coefficient, std::span<const unsigned> keys,
                             const PgFlatMoments& moments, const R& measure, std::span<R> output,
                             std::span<Integer> scratch, ReferenceArithmetic& math) {
    auto plane = scratch.first(planar_count(moment_plane));
    auto depth = scratch.subspan(plane.size(), moment_depth + 1);
    auto terms = scratch.last(strain_slots);
    Integer dp{1}, dz{1}, dc{1};
    const auto plane_bits = scale_table(moments.plane(), plane, dp, math);
    const auto depth_bits = scale_table(moments.depth(), depth, dz, math);
    for (auto k : keys)
        include_denominator(dc, coefficient[k], math);
    const auto cap = math.limits.algebra.maximum_work_bits;
    check_native_width(partition_add(rank_bits(dc), partition_add(rank_bits(dp), rank_bits(dz))),
                       cap);
    math.charge(2);
    const Integer denominator = dc * dp * dz;
    const auto extra =
        partition_add(partition_add(plane_bits, depth_bits), partition_log(keys.size()));
    for (auto k : keys) {
        terms[k] = scale_native(dc, coefficient[k], math);
        check_native_width(partition_add(rank_bits(terms[k]), extra), cap);
    }
    for (unsigned g = 0; g < planar_count(strain_plane); ++g) {
        math.visit(1);
        const auto q = all_powers[g];
        std::array<Integer, strain_depth + 1> subtotal{};
        math.charge(partition_mul(2, keys.size()));
        for (auto k : keys) {
            const auto p = all_powers[k];
            subtotal[p.depth] += terms[k] * plane[planar_key(p.u + q.u, p.v + q.v)];
        }
        for (unsigned d = 0; d <= strain_depth; ++d) {
            math.visit(1);
            math.charge(std::uint64_t{2} * (strain_depth + 1));
            Integer integral{};
            for (unsigned z = 0; z <= strain_depth; ++z)
                integral += subtotal[z] * depth[z + d];
            auto& value = output[strain_key({q.u, q.v, d})];
            value = reduced_integer(std::move(integral), denominator, math, &value);
            multiply_exact(value, value, measure, math);
        }
    }
}

core::PlannedBuffer<R> integrate_tangent_polynomial(std::span<const R> coefficient,
                                                    const PgFlatMoments& moments, const R& measure,
                                                    ReferenceArithmetic& math, std::uint64_t live,
                                                    core::PlannedBuffer<Integer>& workspace,
                                                    core::PlannedBuffer<R>* previous) {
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
    // Every successful path overwrites all slots, including exact zeros.
    core::PlannedBuffer<R> weighted;
    if (previous && previous->size() == strain_slots) {
        math.visit(strain_slots);
        weighted = std::move(*previous);
    } else {
        weighted = allocate<R>(math, strain_slots);
    }
    constexpr auto plane_slots = planar_count(strain_plane);
    // A single table already needs all planar and thickness moments.
    // Clear denominators for the separated contraction whenever the
    // number of terms spans at least one full thickness polynomial.
    if (count >= strain_depth + 1) {
        if (workspace.size() == 0)
            (void)polynomial_workspace(live, math, workspace);
        if (workspace.size() != 0) {
            try {
                integer_tangent_moments(coefficient, std::span{keys}.first(count), moments, measure,
                                        weighted.values(), workspace.values(), math);
                return weighted;
            } catch (const PartitionAbort& error) {
                if (!exact_width_exceeded(error.failure))
                    throw;
                // A common denominator may overflow even when the reduced terms fit.
            }
        }
        try {
            R product;
            const auto add = [&](R& sum, const R& x, const R& y) {
                if (x.sign() != 0 && y.sign() != 0) {
                    multiply_exact(product, x, y, math);
                    accumulate_exact(sum, product, math);
                }
            };
            // The planar contractions are independent of the output thickness power.
            for (unsigned g = 0; g < plane_slots; ++g) {
                math.visit(1);
                const auto q = all_powers[g];
                std::array<R, strain_depth + 1> planar_integral;
                for (const auto p_index : std::span{keys}.first(count)) {
                    const auto p = all_powers[p_index];
                    add(planar_integral[p.depth], coefficient[p_index],
                        plane[planar_key(p.u + q.u, p.v + q.v)]);
                }
                for (unsigned d = 0; d <= strain_depth; ++d) {
                    math.visit(1);
                    R integral;
                    for (unsigned p_depth = 0; p_depth <= strain_depth; ++p_depth)
                        add(integral, planar_integral[p_depth], depth[p_depth + d]);
                    multiply_exact(integral, integral, measure, math);
                    weighted.values()[strain_key({q.u, q.v, d})] = std::move(integral);
                }
            }
            return weighted;
        } catch (const PartitionAbort& error) {
            if (!exact_width_exceeded(error.failure))
                throw;
            // A subtotal can be wider in this order. Retrying retains the spent work.
        }
    }
    R weight, product;
    for (unsigned g = 0; g < strain_slots; ++g) {
        math.visit(1);
        const auto q = all_powers[g];
        R integral;
        for (const auto p_index : std::span{keys}.first(count)) {
            const auto p = all_powers[p_index];
            multiply_exact(weight, plane[planar_key(p.u + q.u, p.v + q.v)],
                           depth[p.depth + q.depth], math);
            multiply_exact(product, coefficient[p_index], weight, math);
            accumulate_exact(integral, product, math);
        }
        multiply_exact(integral, integral, measure, math);
        weighted.values()[g] = std::move(integral);
    }
    return weighted;
}

auto integrate_reference_tangent(const PgFlatMoments& moments, const R& measure,
                                 const IsotropicLaw& material, ReferenceArithmetic& math,
                                 std::span<core::PlannedBuffer<R>> previous) {
    const auto mu = math.div(material.twice_mu, math.constant("2"));
    const auto normal = math.add(material.lambda, material.twice_mu);
    const std::array<const R*, 3> coefficients{&material.lambda, &mu, &normal};
    std::array<core::PlannedBuffer<R>, tangent_table_count> tables;
    for (std::size_t k = 0; k < coefficients.size(); ++k)
        if (coefficients[k]->sign() != 0) {
            if (!previous.empty() && previous[k].size() == strain_slots) {
                math.visit(strain_slots);
                tables[k] = std::move(previous[k]);
            } else {
                tables[k] = allocate<R>(math, strain_slots);
            }
        }

    // F=I and zero initial Green strain give S=0 and constant isotropic dP/dF.
    // The exact identity is representable on every gradient projection grid.
    R weight, weighted;
    for (unsigned key = 0; key < strain_slots; ++key) {
        math.visit(1);
        const auto p = all_powers[key];
        math.charge();
        weight = partition_take(ExactFactory::product(moments.plane()[planar_key(p.u, p.v)],
                                                      moments.depth()[p.depth], math.leaf_limits,
                                                      math.plan, weight));
        for (std::size_t k = 0; k < coefficients.size(); ++k) {
            if (tables[k].size() == 0)
                continue;
            math.charge();
            weighted = partition_take(ExactFactory::product(*coefficients[k], weight,
                                                            math.leaf_limits, math.plan, weighted));
            auto& slot = tables[k].values()[key];
            math.charge();
            slot = partition_take(
                ExactFactory::product(weighted, measure, math.leaf_limits, math.plan, slot));
        }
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
                // At the start of each row radial[a] integrates u^a (1-u)^b.
                // Ascending a preserves the old right neighbor. The first
                // difference supplies the Duffy Jacobian even for b == 0.
                for (unsigned b = 0; b <= moment_plane; ++b) {
                    for (unsigned a = 0; a <= moment_plane - b; ++a) {
                        radial[a] = math.sub(radial[a], radial[a + 1]);
                        plane.values()[planar_key(a, b)] = math.mul(radial[a], transverse[b]);
                    }
                }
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

namespace {
struct TangentPolynomialStorage {
    PgFlatEnergyScratch::Terms strain_terms;
    GramBuffer gram;
    Stress stress;
    core::PlannedBuffer<R> coefficients;
};

// Discard values even when the sweep stops partway through a component.
// Only empty slots may survive into another volume's arithmetic admission.
struct ClearTangentPolynomial {
    TangentPolynomialStorage& storage;
    ~ClearTangentPolynomial() {
        for (auto& cell : storage.stress.values.values())
            cell = {};
        storage.stress.count = 0;
        for (auto& value : storage.coefficients.values())
            value = R{};
    }
};
} // namespace

struct PgFlatNativeTangentWorkspace::State {
    core::ResourcePlan* memory = nullptr;
    std::uint64_t maximum_triangle_entries = 0;
    core::PlannedBuffer<PgFlatNativeStiffnessEntry> triangle;
    const PgFlatNativeStiffnessEntry* checked_out = nullptr;
    core::PlannedBuffer<NativeDual> rational;
    ScaledWorkspace scaled;
    TangentPolynomialStorage polynomial;
    std::array<core::PlannedBuffer<R>, tangent_table_count> tables;
};

core::Result<void>
PgFlatTangentMoments::recycle_tables(PgFlatNativeTangentWorkspace& workspace) && noexcept {
    if (measure_.sign() <= 0 || workspace.state_.size() != 1)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    auto& state = workspace.state_.values().front();
    if (table_plan_ != state.memory)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    for (std::size_t k = 0; k < state.tables.size(); ++k) {
        if (entries_[k].size() == 0)
            continue;
        for (auto& value : entries_[k].values())
            ExactFactory::retire(value);
        state.tables[k] = std::move(entries_[k]);
    }
    measure_ = {};
    return {};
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
                auto tables = integrate_reference_tangent(moments, f.jacobian_cubic_metres,
                                                          material, math, {});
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
                              core::ResourcePlan& memory, PgFlatTangentAssembly mode,
                              PgFlatNativeTangentWorkspace* reuse) noexcept {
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
                std::span<core::PlannedBuffer<R>> previous;
                if (reuse) {
                    if (reuse->state_.size() != 1 ||
                        reuse->state_.values().front().memory != &memory)
                        partition_fail(core::FailureCode::InvalidInput);
                    auto& state = reuse->state_.values().front();
                    previous = state.tables;
                }
                if (has_identity_gradient(f, math)) {
                    math.admit(partition_add(shared_live + std::uint64_t{3} * strain_slots,
                                             gradient_slots));
                    const auto material = isotropic(law, math);
                    auto tables = integrate_reference_tangent(moments, f.jacobian_cubic_metres,
                                                              material, math, previous);
                    auto measure = math.copy(f.jacobian_cubic_metres);
                    math.cancel();
                    PgFlatTangentMoments result{
                        f,  std::move(measure), std::move(tables), reference_tangent_indices,
                        {}, math.info()};
                    result.table_plan_ = &memory;
                    return result;
                }
                constexpr std::uint64_t live =
                    (polynomials + mandel_components + tangent_table_count + 1) * strain_slots +
                    (strain_depth + 1) + shared_live;
                const auto grid = tangent_grid_bits(mode, limits);
                const bool enclose = grid != 0;
                const auto gradient_storage = partition_mul(enclose ? 2 : 1, gradient_slots);
                const auto retained =
                    partition_add(live, partition_add(gradient_storage, enclose ? 2 : 0));
                math.admit(retained);
                core::PlannedBuffer<Integer> workspace;
                const auto material = isotropic(law, math);
                const auto two = math.constant("2");
                const auto mu = math.div(material.twice_mu, two);
                R projected_error;
                std::optional<PgFlatVolumeGradient> projected;
                if (enclose)
                    projected.emplace(project_tangent_gradient(f, material, moments,
                                                               projected_error, grid, math));
                const auto& center = projected ? *projected : f;
                std::optional<TangentPolynomialStorage> local;
                auto& storage = reuse ? reuse->state_.values().front().polynomial : local.emplace();
                const ClearTangentPolynomial clear{storage};
                const auto green =
                    strain(center, center, true, two, math, &storage.strain_terms, &storage.gram);
                auto& stress = storage.stress;
                second_piola(green, material, math, stress);
                const auto [active, count] = active_terms(center, math);
                auto& scratch = storage.coefficients;
                if (scratch.size() != strain_slots)
                    scratch = allocate<R>(math, strain_slots);
                if (partition_mul(count, count) > strain_slots)
                    (void)polynomial_workspace(retained, math, workspace);
                Entries entries;
                for (unsigned second = 0; second < gradient_lanes; ++second) {
                    for (unsigned first = 0; first <= second; ++first) {
                        tangent_polynomial(first, second, active.values().first(count), stress,
                                           material, mu, scratch.values(), math,
                                           workspace.values());
                        const auto index = packed_key(first, second);
                        entries[index] = integrate_tangent_polynomial(
                            scratch.values(), moments, f.jacobian_cubic_metres, math, retained,
                            workspace, previous.empty() ? nullptr : &previous[index]);
                        for (auto& slot : scratch.values()) {
                            math.visit(1);
                            ExactFactory::retire(slot);
                        }
                    }
                }
                auto measure = math.copy(f.jacobian_cubic_metres);
                math.cancel();
                EntryIndices entry_indices;
                for (unsigned i = 0; i < entry_indices.size(); ++i)
                    entry_indices[i] = i;
                PgFlatTangentMoments result{f,
                                            std::move(measure),
                                            std::move(entries),
                                            entry_indices,
                                            std::move(projected_error),
                                            math.info()};
                result.table_plan_ = &memory;
                return result;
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
    for (auto& entry : result.storage.values().first(result.used))
        ExactFactory::retire(entry.newtons_per_metre);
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
                const auto grid = tangent_grid_bits(mode, limits);
                const bool outward_grid = grid != 0;
                const NativeMomentTables tables{entries_, entry_indices_};
                std::optional<std::size_t> scaled;
                math.leaf_limits = limits.algebra;
                try {
                    scaled =
                        assemble_scaled_native(local_triangle, basis, tables,
                                               retained_rational_slots(), grid, math, state.scaled);
                } catch (const PartitionAbort& refusal) {
                    if (outward_grid || !exact_width_exceeded(refusal.failure))
                        throw;
                }
                std::size_t used = 0;
                ExactRational radius;
                if (scaled) {
                    used = *scaled;
                    if (outward_grid)
                        radius =
                            rank_materialize_dyadic(RankWide{1}, grid, math.leaf_limits, math.plan);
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
                // Neither a shorter volume nor a fallback from a partially
                // materialized scaled contraction may publish scratch values.
                for (auto& entry : output.values().subspan(used))
                    entry = {};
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
    core::ResourcePlan& memory, PgFlatActionScratch* scratch, PgFlatForceGrid grid) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatOriginalElasticVolumeAction> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (scratch && &scratch->memory != &memory)
                    partition_fail(core::FailureCode::InvalidInput);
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
                    auto force = force_rows(math, rows, scratch);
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
                PgFlatActionScratch local{memory};
                auto& storage = scratch ? *scratch : local;
                std::optional<Quadratics> green;
                auto& s = storage.second;
                const RetirePiola reset_piola{storage.piola};
                const NativeDualClear clear_second{s.values};
                const NativeDualClear clear_projected{storage.projected.values};
                try {
                    green.emplace(strain(f, f, true, two, math, &storage.green, &storage.products));
                    second_piola(*green, material, math, s);
                } catch (const PartitionAbort& exact) {
                    if (h != nullptr || !exact_width_exceeded(exact.failure))
                        throw;
                    green.reset();
                    return project_force_on_admitted_grid(
                        limits, false, grid, [&](std::uint32_t bits) {
                            return projected_original_action(patch, f, material, moments, two, bits,
                                                             active_live, math, storage);
                        });
                }
                auto energy =
                    strain_energy(*green, f, material, moments, f.jacobian_cubic_metres, two,
                                  partition_add(input_live, stress_width), math, storage);
                math.leaf_limits = limits.algebra;
                math.admit(partition_add(active_live, native_tensor_slots));

                std::optional<std::uint32_t> force_grid;
                auto force = original_force(patch, f, s, moments, active_live, force_grid, math,
                                            storage, grid);
                std::optional<core::PlannedBuffer<PgCartesianExactPosition>> tangent;
                if (h != nullptr) {
                    const auto tangent_live = partition_add(
                        active_live, partition_mul(std::uint64_t{2} * dim, force.size()));
                    math.leaf_limits = limits.algebra;
                    math.admit(partition_add(tangent_live, native_tensor_slots));
                    auto& first_piola = piola_storage(storage.piola, math, f, h);
                    for (auto& term : first_piola.values()) {
                        math.visit(1);
                        term = {};
                    }
                    const auto variation =
                        strain(f, *h, false, two, math, nullptr, &storage.products);
                    auto& ds = storage.projected;
                    second_piola(variation, material, math, ds);
                    add_first_piola(*h, s, first_piola.values(), math);
                    add_first_piola(f, ds, first_piola.values(), math);
                    const NativeDualClear reset_dual{storage.dual};
                    tangent.emplace(scatter(patch, f, first_piola.values(), moments, tangent_live,
                                            math, storage));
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
    const PgReferenceLimits& limits, core::ResourcePlan& memory,
    PgFlatEnergyScratch* reuse) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatElasticEnergyCoefficients> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (reuse && &reuse->memory != &memory)
                    partition_fail(core::FailureCode::InvalidInput);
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
                const auto exact_live =
                    partition_add(held, 3 * strain_width + reference_live_rationals);
                math.admit(exact_live);
                const auto elastic = isotropic(law, math);
                const auto two = math.constant("2");
                const auto eight = math.constant("8");
                GramBuffer local_products;
                auto& shared_products = reuse ? reuse->products : local_products;
                std::optional<Quadratics> green, mixed, gram;
                const auto& measure = placement.jacobian_cubic_metres;
                const auto exact_limits = math.leaf_limits;
                bool deferred = false;
                const auto prepare_gram = [&] {
                    gram.emplace(strain(direction, direction, false, two, math,
                                        reuse ? &reuse->gram : nullptr, &shared_products));
                };
                const auto complete_strains = [&] {
                    deferred = false;
                    math.leaf_limits = exact_limits;
                    green.emplace(strain(placement, placement, true, two, math,
                                         reuse ? &reuse->green : nullptr, &shared_products));
                    mixed.emplace(strain(placement, direction, false, two, math,
                                         reuse ? &reuse->mixed : nullptr, &shared_products));
                };
                try {
                    if (reuse) {
                        deferred = true;
                        check_quartic_width(direction, moments, exact_live, math, *reuse);
                        deferred = false;
                    }
                    prepare_gram();
                    const auto point = [&](R value) -> PgMaterialEnclosure {
                        auto upper = math.copy(value);
                        return {std::move(value), std::move(upper)};
                    };
                    // The quartic term depends only on H^T H. If it exceeds the
                    // exact width, try gradient projection before forming E and F^T H.
                    deferred = true;
                    const auto quartic_term = [&] {
                        auto scratch = energy_workspace(*gram, exact_live, math, shared_products);
                        const NativeDualClear clear{shared_products};
                        return point(
                            math.mul(measure, math.div(elastic_pair(*gram, *gram, elastic, moments,
                                                                    two, math, scratch),
                                                       eight)));
                    };
                    auto quartic = quartic_term();
                    complete_strains();
                    auto scratch = energy_workspace(*gram, exact_live, math, shared_products);
                    const NativeDualClear clear{shared_products};
                    // E(alpha) = green + alpha * mixed + alpha^2 * gram / 2.
                    const auto pair = [&](const Quadratics& x, const Quadratics& y) {
                        return elastic_pair(x, y, elastic, moments, two, math, scratch);
                    };
                    auto quadratic = point(math.mul(
                        measure,
                        math.div(math.add(pair(*mixed, *mixed), pair(*green, *gram)), two)));
                    auto cubic = point(math.mul(measure, math.div(pair(*mixed, *gram), two)));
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
                                             const ProjectedStrain& projected_gram,
                                             std::uint64_t live) {
                        auto scratch =
                            energy_workspace(projected_gram.value, live, math, shared_products);
                        const NativeDualClear clear{shared_products};
                        const auto pair_range = [&](const ProjectedStrain& x,
                                                    const ProjectedStrain& y) {
                            return pair_estimate(x, y, elastic, moments, two, math, scratch);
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
                        ProjectedEnergyGradient f{placement, bits, math,
                                                  reuse ? &reuse->placement : nullptr};
                        bound_projection_errors(f.lanes, spacing, math);
                        ProjectedEnergyGradient h{direction, bits, math,
                                                  reuse ? &reuse->direction : nullptr};
                        bound_projection_errors(h.lanes, spacing, math);
                        const auto projected_green = bounded_gradient_strain(
                            f, f, true, two, math, reuse ? &reuse->projected_green : nullptr,
                            &shared_products);
                        const auto projected_mixed = bounded_gradient_strain(
                            f, h, false, two, math, reuse ? &reuse->projected_mixed : nullptr,
                            &shared_products);
                        const auto projected_gram = bounded_gradient_strain(
                            h, h, false, two, math, reuse ? &reuse->projected_gram : nullptr,
                            &shared_products);
                        return bounded(projected_green, projected_mixed, projected_gram,
                                       partition_add(base_live, projected_live));
                    } catch (const PartitionAbort& projected) {
                        const bool exceeds_optional_admission =
                            !gradient_admitted &&
                            projected.failure.code == core::FailureCode::ResourceExceeded;
                        if (!exceeds_optional_admission && !exact_width_exceeded(projected.failure))
                            throw;
                        if (deferred) {
                            math.leaf_limits = exact_limits;
                            if (!gram)
                                prepare_gram();
                            complete_strains();
                        }
                        if (!green || !mixed || !gram)
                            throw;
                        // Wider strain products and additional gradient storage are optional.
                        // Retry with strain projection within the same work ledger.
                    }
                    math.leaf_limits = limits.algebra;
                    math.admit(base_live);
                    const auto projected_green = project_strain(
                        *green, bits, spacing, math, reuse ? &reuse->projected_green : nullptr);
                    const auto projected_mixed = project_strain(
                        *mixed, bits, spacing, math, reuse ? &reuse->projected_mixed : nullptr);
                    const auto projected_gram = project_strain(
                        *gram, bits, spacing, math, reuse ? &reuse->projected_gram : nullptr);
                    return bounded(projected_green, projected_mixed, projected_gram, base_live);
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
