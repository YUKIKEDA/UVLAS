#include "pg_flat_elastic_action.hpp"

#include "pg_partition_common.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <charconv>

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
constexpr auto operation = core::Operation::EvaluateStructure;
constexpr unsigned dim = 3;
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
        : values_(allocate<R>(math, polynomials * strain_slots)),
          indices_(allocate<unsigned>(math, polynomials * strain_slots)) {}

    std::span<R> polynomial(unsigned component) {
        return values_.values().subspan(component * strain_slots, strain_slots);
    }

    R& coefficient(unsigned component, unsigned term) {
        return polynomial(component)[term];
    }

    const R& coefficient(unsigned component, unsigned term) const {
        return values_.values()[component * strain_slots + term];
    }

    std::span<const unsigned> nonzero(unsigned component) const {
        return indices_.values().subspan(component * strain_slots, sizes_[component]);
    }

    void finish(ReferenceArithmetic& math) {
        for (unsigned k = 0; k < strain_slots; ++k) {
            math.visit(1);
            coefficient(trace_slot, k) =
                math.add(math.add(coefficient(0, k), coefficient(1, k)), coefficient(2, k));
        }
        for (unsigned component = 0; component < polynomials; ++component) {
            auto active = indices_.values().subspan(component * strain_slots, strain_slots);
            for (unsigned k = 0; k < strain_slots; ++k) {
                math.visit(1);
                if (coefficient(component, k).sign() != 0)
                    active[sizes_[component]++] = k;
            }
        }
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
        auto value = weighted_pair(a, b, component, moments, math);
        symmetric = math.add(symmetric, component < dim ? std::move(value) : math.mul(two, value));
    }
    auto result = math.mul(law.twice_mu, symmetric);
    if (law.lambda.sign() != 0)
        result =
            math.add(result, math.mul(law.lambda, weighted_pair(a, b, trace_slot, moments, math)));
    return result;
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
                math.admit(gradients * dim * dim + count * polynomials * strain_slots +
                           moments.plane().size() + moments.depth().size() +
                           reference_live_rationals);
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

} // namespace uvlas::structure::detail
