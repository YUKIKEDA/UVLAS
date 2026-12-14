#include "pg_flat_orientation.hpp"

#include "pg_flat_scaled_integer.hpp"
#include "pg_reference_arithmetic.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <ranges>
#include <tuple>
#include <uvlas/core/failure.hpp>

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
using Coefficients = core::PlannedBuffer<R>;
struct Term {
    unsigned u = 0;
    unsigned v = 0;
    unsigned depth = 0;
    R coefficient;
};

struct TermReference {
    unsigned u, v, depth;
    const R& coefficient;
};
using Terms = core::PlannedBuffer<Term>;
using Shape = std::pair<unsigned, unsigned>;
constexpr auto orientation_operation = core::Operation::EvaluateStructure;
constexpr unsigned maximum_surface = 27;
constexpr unsigned maximum_depth = 6;

struct Cell {
    Coefficients coefficients;
    std::uint64_t level = 0;
};

constexpr unsigned triangular_size(unsigned degree) noexcept {
    return (degree + 1) * (degree + 2) / 2;
}

std::size_t index(Shape degree, unsigned u, unsigned v, unsigned depth) noexcept {
    const auto total = static_cast<std::size_t>(u) + v;
    return static_cast<std::size_t>(depth) * triangular_size(degree.first) +
           total * (total + 1) / 2 + u;
}

// The largest binomial requested is C(27,13); the three-way products below
// are multinomial coefficients bounded by 3^27.
constexpr std::uint64_t choose(unsigned n, unsigned k) noexcept {
    std::uint64_t result = 1;
    for (unsigned i = 1; i <= k; ++i)
        result = result * (n - i + 1) / i;
    return result;
}

R integer(ReferenceArithmetic& arithmetic, std::uint64_t value) {
    std::array<char, 20> digits{};
    const auto converted = std::to_chars(digits.data(), digits.data() + digits.size(), value);
    return arithmetic.constant(
        {digits.data(), static_cast<std::size_t>(converted.ptr - digits.data())});
}

template <class T, class Nonzero>
Shape polynomial_shape(std::span<const T> terms, Shape maximum, const Nonzero& nonzero,
                       ReferenceArithmetic& arithmetic) {
    using Key = std::tuple<unsigned, unsigned, unsigned>;
    Shape degree{};
    std::optional<Key> previous;
    for (const auto& term : terms) {
        arithmetic.charge();
        if (term.u > maximum.first || term.v > maximum.first - term.u ||
            term.depth > maximum.second)
            partition_fail(core::FailureCode::InvalidInput);
        const auto surface = term.u + term.v;
        const Key key{term.depth, surface, term.u};
        if (previous && key <= *previous)
            partition_fail(core::FailureCode::InvalidInput);
        previous = key;
        if (nonzero(term)) {
            degree.first = std::max(degree.first, surface);
            degree.second = std::max(degree.second, term.depth);
        }
    }
    return degree;
}

void to_bernstein(Shape degree, std::span<R> coefficients, std::span<const Term> terms,
                  ReferenceArithmetic& arithmetic) {
    const auto [surface, thickness] = degree;
    for (const auto& term : terms) {
        arithmetic.charge();
        if (term.coefficient.sign() == 0)
            continue;
        const auto denominator = choose(surface, term.u) * choose(surface - term.u, term.v) *
                                 choose(thickness, term.depth);
        auto weighted = arithmetic.div(term.coefficient, integer(arithmetic, denominator));
        for (auto u = term.u; u <= surface - term.v; ++u) {
            const auto u_weight = choose(u, term.u);
            for (auto v = term.v; v <= surface - u; ++v) {
                const auto surface_weight = u_weight * choose(v, term.v);
                for (auto depth = term.depth; depth <= thickness; ++depth) {
                    auto& result = coefficients[index(degree, u, v, depth)];
                    const auto weight = surface_weight * choose(depth, term.depth);
                    auto contribution = arithmetic.mul(weighted, integer(arithmetic, weight));
                    result = arithmetic.add(result, contribution);
                }
            }
        }
    }
}

bool accept_cell(Shape degree, std::span<const R> coefficients, ReferenceArithmetic& arithmetic) {
    const auto [surface, thickness] = degree;
    // Vertex ordinates are actual point values, including the layer faces.
    const std::array vertices{std::pair{0U, 0U}, std::pair{surface, 0U}, std::pair{0U, surface}};
    for (const auto& [u, v] : vertices) {
        arithmetic.charge();
        if (coefficients[index(degree, u, v, 0)].sign() <= 0 ||
            coefficients[index(degree, u, v, thickness)].sign() <= 0)
            partition_fail(core::FailureCode::GeometryInvalid);
    }
    for (const auto& coefficient : coefficients) {
        arithmetic.charge();
        if (coefficient.sign() <= 0)
            return false;
    }
    return true;
}

template <class Read, class WriteLeft, class WriteRight>
void bisect_line(unsigned degree, const Read& read, const WriteLeft& write_left,
                 const WriteRight& write_right, const R& half, ReferenceArithmetic& arithmetic) {
    std::array<R, maximum_surface + 1> line;
    for (unsigned i = 0; i <= degree; ++i)
        line[i] = arithmetic.copy(read(i));
    write_left(0, arithmetic.copy(line[0]));
    write_right(degree, arithmetic.copy(line[degree]));
    for (unsigned step = 1; step <= degree; ++step) {
        for (unsigned i = 0; i <= degree - step; ++i)
            line[i] = arithmetic.mul(arithmetic.add(line[i], line[i + 1]), half);
        write_left(step, arithmetic.copy(line[0]));
        write_right(degree - step, arithmetic.copy(line[degree - step]));
    }
}

void bisect_surface(Shape degree, std::span<const R> parent, std::span<R> left, std::span<R> right,
                    const R& half, ReferenceArithmetic& arithmetic) {
    const auto [surface, thickness] = degree;
    // Bisect edge AB. The children have vertex orders (C,A,M) and (B,C,M),
    // with M the midpoint. Newest-vertex bisection makes subsequent surface
    // splits contract the triangle instead of repeating the same edge.
    for (unsigned v = 0; v <= surface; ++v) {
        const auto line_degree = surface - v;
        for (unsigned depth = 0; depth <= thickness; ++depth) {
            const auto read = [&](unsigned u) -> const R& {
                return parent[index(degree, u, v, depth)];
            };
            const auto to_left = [&](unsigned u, R value) {
                left[index(degree, line_degree - u, u, depth)] = std::move(value);
            };
            const auto to_right = [&](unsigned u, R value) {
                right[index(degree, v, line_degree - u, depth)] = std::move(value);
            };
            bisect_line(line_degree, read, to_left, to_right, half, arithmetic);
        }
    }
}

void bisect_thickness(Shape degree, std::span<const R> parent, std::span<R> left,
                      std::span<R> right, const R& half, ReferenceArithmetic& arithmetic) {
    const auto [surface, thickness] = degree;
    for (unsigned u = 0; u <= surface; ++u) {
        for (unsigned v = 0; v <= surface - u; ++v) {
            const auto read = [&](unsigned depth) -> const R& {
                return parent[index(degree, u, v, depth)];
            };
            const auto to_left = [&](unsigned depth, R value) {
                left[index(degree, u, v, depth)] = std::move(value);
            };
            const auto to_right = [&](unsigned depth, R value) {
                right[index(degree, u, v, depth)] = std::move(value);
            };
            bisect_line(thickness, read, to_left, to_right, half, arithmetic);
        }
    }
}

PgFlatOrientationCertificate certify(std::span<const Term> terms,
                                     std::uint64_t maximum_subdivisions,
                                     std::uint64_t other_live_terms,
                                     ReferenceArithmetic& arithmetic) {
    arithmetic.cancel();
    const auto degree = polynomial_shape(
        terms, {maximum_surface, maximum_depth},
        [](const auto& t) { return t.coefficient.sign() != 0; }, arithmetic);
    auto& memory = arithmetic.plan;
    const auto slot_count = triangular_size(degree.first) * (degree.second + 1);
    auto admit = [&](std::uint64_t cell_buffers) {
        const auto storage = partition_mul(cell_buffers, slot_count);
        const auto borrowed = partition_add(terms.size(), other_live_terms);
        const auto borrowed_and_temporary = partition_add(borrowed, reference_live_rationals);
        arithmetic.leaf_limits = arithmetic.limits.algebra;
        arithmetic.admit(partition_add(storage, borrowed_and_temporary));
    };
    auto allocate = [&]() {
        return partition_take(
            memory.allocate<R>(partition_index(slot_count), orientation_operation));
    };
    admit(1);
    auto root = allocate();
    arithmetic.visit(1);
    to_bernstein(degree, root.values(), terms, arithmetic);
    if (accept_cell(degree, root.values(), arithmetic)) {
        arithmetic.cancel();
        return {0, arithmetic.info()};
    }

    // DFS uses one scratch child and reuses pending buffers when returning to
    // the same frontier size. Admission accounts for retained buffers, even
    // when a sibling has already been proved.
    if (maximum_subdivisions == 0)
        partition_fail(core::FailureCode::PrecisionUnresolved);
    auto stack = partition_take(memory.allocate<Cell>(1, orientation_operation));
    stack.values().front().coefficients = std::move(root);
    std::size_t pending = 1;
    std::size_t buffers = 1;
    admit(2);
    auto left = allocate();
    const auto half = arithmetic.div(arithmetic.constant("1"), arithmetic.constant("2"));
    std::uint64_t subdivisions = 0;
    while (pending > 0) {
        auto cells = stack.values();
        if (pending != 1 || subdivisions != 0) {
            arithmetic.visit(1);
            if (accept_cell(degree, cells[pending - 1].coefficients.values(), arithmetic)) {
                --pending;
                continue;
            }
        }
        if (subdivisions == maximum_subdivisions)
            partition_fail(core::FailureCode::PrecisionUnresolved);
        if (pending == buffers) {
            if (pending == cells.size()) {
                const auto growth =
                    std::min<std::uint64_t>(cells.size(), maximum_subdivisions - pending + 1);
                const auto capacity = partition_add(cells.size(), growth);
                auto expanded = partition_take(
                    memory.allocate<Cell>(partition_index(capacity), orientation_operation));
                for (std::size_t i = 0; i < cells.size(); ++i) {
                    arithmetic.charge();
                    expanded.values()[i] = std::move(cells[i]);
                }
                stack = std::move(expanded);
                cells = stack.values();
            }
            admit(partition_add(buffers, 2));
            cells[pending].coefficients = allocate();
            ++buffers;
        }
        auto& cell = cells[pending - 1];
        auto& right = cells[pending];
        // Two surface bisections halve area twice, on the scale of one
        // thickness bisection. Skip a direction that the polynomial lacks.
        if (degree.second == 0 || (degree.first != 0 && cell.level % 3 != 2))
            bisect_surface(degree, cell.coefficients.values(), left.values(),
                           right.coefficients.values(), half, arithmetic);
        else
            bisect_thickness(degree, cell.coefficients.values(), left.values(),
                             right.coefficients.values(), half, arithmetic);
        std::swap(left, cell.coefficients);
        ++cell.level;
        right.level = cell.level;
        ++pending;
        ++subdivisions;
    }
    arithmetic.cancel();
    return {subdivisions, arithmetic.info()};
}
Terms allocate_polynomial(Shape degree, ReferenceArithmetic& arithmetic) {
    const auto size = triangular_size(degree.first) * (degree.second + 1);
    auto terms = partition_take(
        arithmetic.plan.allocate<Term>(partition_index(size), orientation_operation));
    for (unsigned depth = 0; depth <= degree.second; ++depth) {
        for (unsigned total = 0; total <= degree.first; ++total) {
            for (unsigned u = 0; u <= total; ++u) {
                arithmetic.charge();
                const auto v = total - u;
                terms.values()[index(degree, u, v, depth)] = {u, v, depth, {}};
            }
        }
    }
    return terms;
}

template <class Left, class Right>
void add_product(Shape degree, std::span<Term> output, const Left& left, const Right& right,
                 bool subtract, ReferenceArithmetic& arithmetic) {
    for (const auto& a : left) {
        arithmetic.charge();
        if (a.coefficient.sign() == 0)
            continue;
        for (const auto& b : right) {
            arithmetic.charge();
            if (b.coefficient.sign() == 0)
                continue;
            const auto slot = index(degree, a.u + b.u, a.v + b.v, a.depth + b.depth);
            auto& coefficient = output[slot].coefficient;
            const auto product = arithmetic.mul(a.coefficient, b.coefficient);
            coefficient = subtract ? arithmetic.sub(coefficient, product)
                                   : arithmetic.add(coefficient, product);
        }
    }
}

// Degree elevation puts every monomial coefficient in [0,1] in the
// Bernstein basis of the triangular prism. The l1 sum therefore bounds
// every Bernstein coefficient of F-I in each Cartesian component.
bool has_positive_determinant_coefficients(std::span<const PgFlatGradientTerm> gradient,
                                           std::uint64_t borrowed,
                                           ReferenceArithmetic& arithmetic) {
    constexpr std::size_t components = 9;
    arithmetic.admit(partition_add(borrowed, reference_live_rationals + components));
    const auto one = arithmetic.constant("1");
    const auto threshold = arithmetic.div(one, arithmetic.constant("4"));
    std::array<R, components> radius;
    for (const auto diagonal : {0U, 4U, 8U})
        radius[diagonal] = arithmetic.copy(one);
    for (const auto& term : gradient) {
        const bool constant = term.u == 0 && term.v == 0 && term.depth == 0;
        for (std::size_t k = 0; k < components; ++k) {
            arithmetic.charge();
            const auto& value = term.tensor[k];
            if (constant && k % 4 == 0) {
                radius[k] = arithmetic.sub(value, one);
                if (radius[k].sign() < 0)
                    radius[k] = arithmetic.sub(R{}, radius[k]);
            } else if (value.sign() > 0) {
                radius[k] = arithmetic.add(radius[k], value);
            } else if (value.sign() < 0) {
                radius[k] = arithmetic.sub(radius[k], value);
            }
            if (arithmetic.compare(radius[k], threshold) > 0)
                return false;
        }
    }
    if (gradient.empty())
        return false;
    // Bernstein product coefficients are convex sums of products. In
    // det(F), the diagonal term is at least (3/4)^3; the other five
    // terms subtract at most 3*(5/4)*(1/4)^2 + 2*(1/4)^3. The lower
    // bound is 5/32 > 0, including the boundary.
    return true;
}

// At surface degree <= 9 and depth degree <= 2 every monomial-to-Bernstein
// denominator divides 9! 2!. Keep one scalar net at a time, in common units.
// This proves the same product bound at triple degree even when large
// monomial coefficients cancel inside a control ordinate.
bool bounded_gradient_net(Shape degree, std::span<const PgFlatGradientTerm> gradient,
                          std::uint64_t borrowed, ReferenceArithmetic& math) {
    constexpr unsigned unit = 362880U * 2;
    static_assert(maximum_surface == 27 && maximum_depth == 6);
    const auto [surface, thickness] = degree;
    const auto count = triangular_size(surface) * (thickness + 1);
    math.admit(partition_add(borrowed, reference_live_rationals + count));
    auto net =
        partition_take(math.plan.allocate<Integer>(partition_index(count), orientation_operation));
    const auto cap = math.limits.algebra.maximum_work_bits - 2 * IntegerBackend::limb_bits;
    const auto extra = std::bit_width(unit) + partition_log(gradient.size()) + 3;
    for (std::size_t lane = 0; lane < 9; ++lane) {
        Integer common{1};
        for (const auto& term : gradient) {
            math.charge();
            const auto& value = term.tensor[lane];
            check_native_width(partition_bits(value), math.leaf_limits.maximum_value_bits);
            include_denominator(common, value, math);
        }
        check_native_width(partition_add(rank_bits(common), extra), cap);
        math.charge(count);
        for (auto& entry : net.values())
            entry = 0;
        for (const auto& term : gradient) {
            math.charge();
            if (term.tensor[lane].sign() == 0)
                continue;
            auto scaled = scale_native(common, term.tensor[lane], math);
            // Each numerator weight is at most its denominator. The extra
            // bits cover the unit, the sum of all terms and both comparisons.
            check_native_width(partition_add(rank_bits(scaled), extra), cap);
            const auto denominator = choose(surface, term.u) * choose(surface - term.u, term.v) *
                                     choose(thickness, term.depth);
            math.charge(2);
            scaled *= unit / denominator;
            for (auto u = term.u; u <= surface - term.v; ++u) {
                for (auto v = term.v; v <= surface - u; ++v) {
                    const auto weight = choose(u, term.u) * choose(v, term.v);
                    for (auto z = term.depth; z <= thickness; ++z) {
                        math.charge(2);
                        net.values()[index(degree, u, v, z)] +=
                            scaled * (weight * choose(z, term.depth));
                    }
                }
            }
        }
        math.charge(3);
        const Integer lower = common * (lane % 4 == 0 ? 3 : -1) * unit;
        const Integer upper = common * (lane % 4 == 0 ? 5 : 1) * unit;
        for (const auto& entry : net.values()) {
            math.charge(3);
            const Integer four = entry * 4;
            if (four < lower || four > upper)
                return false;
        }
    }
    return true;
}

PgFlatOrientationCertificate certify_gradient(std::span<const PgFlatGradientTerm> gradient,
                                              std::uint64_t maximum_subdivisions,
                                              ReferenceArithmetic& arithmetic) {
    constexpr auto components = std::tuple_size_v<decltype(PgFlatGradientTerm::tensor)>;
    const auto degree = polynomial_shape(
        gradient, {maximum_surface / 3, maximum_depth / 3},
        [&](const auto& term) {
            arithmetic.charge(components);
            return std::ranges::any_of(term.tensor, [](const auto& x) { return x.sign() != 0; });
        },
        arithmetic);
    const auto borrowed = partition_mul(gradient.size(), components);
    try {
        if (has_positive_determinant_coefficients(gradient, borrowed, arithmetic))
            return {0, arithmetic.info()};
        arithmetic.leaf_limits = arithmetic.limits.algebra;
        if (!gradient.empty() && bounded_gradient_net(degree, gradient, borrowed, arithmetic))
            return {0, arithmetic.info()};
    } catch (const PartitionAbort& early_bound) {
        if (early_bound.failure.code != core::FailureCode::ResourceExceeded)
            throw;
        // The optional entrywise bound may use a wider intermediate than the
        // determinant. Continue within the same spent-work limits.
    }
    arithmetic.leaf_limits = arithmetic.limits.algebra;

    const auto component = [gradient](std::size_t k) {
        return gradient | std::views::transform([k](const PgFlatGradientTerm& t) {
                   return TermReference{t.u, t.v, t.depth, t.tensor[k]};
               });
    };
    const Shape minor_degree{2 * degree.first, 2 * degree.second};
    const Shape determinant_degree{3 * degree.first, 3 * degree.second};
    const auto determinant_size =
        triangular_size(determinant_degree.first) * (determinant_degree.second + 1);
    const auto minor_size = triangular_size(minor_degree.first) * (minor_degree.second + 1);
    const auto live = partition_add(borrowed, partition_add(minor_size, determinant_size));
    arithmetic.admit(partition_add(live, reference_live_rationals));
    auto determinant = allocate_polynomial(determinant_degree, arithmetic);
    {
        auto minor = allocate_polynomial(minor_degree, arithmetic);
        for (std::size_t column = 0; column < 3; ++column) {
            for (auto& term : minor.values()) {
                arithmetic.charge();
                term.coefficient = {};
            }
            const auto next = (column + 1) % 3;
            const auto last = (column + 2) % 3;
            add_product(minor_degree, minor.values(), component(3 + next), component(6 + last),
                        false, arithmetic);
            add_product(minor_degree, minor.values(), component(3 + last), component(6 + next),
                        true, arithmetic);
            add_product(determinant_degree, determinant.values(), component(column), minor.values(),
                        false, arithmetic);
        }
    }
    // Zero terms own no integer storage. Compact the exact result before
    // admitting the live integer budget for the Bernstein conversion.
    auto terms = determinant.values();
    std::size_t count = 0;
    for (std::size_t i = 0; i < terms.size(); ++i) {
        arithmetic.charge();
        if (terms[i].coefficient.sign() == 0)
            continue;
        if (count != i)
            terms[count] = std::move(terms[i]);
        ++count;
    }
    return certify(terms.first(count), maximum_subdivisions, borrowed, arithmetic);
}

} // namespace

core::Result<PgFlatOrientationCertificate>
certify_pg_flat_orientation(std::span<const PgFlatGradientTerm> gradient,
                            std::uint64_t maximum_subdivisions, const PgReferenceLimits& limits,
                            core::ResourcePlan& memory) noexcept {
    return core::guard_entry(
        orientation_operation, core::FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<PgFlatOrientationCertificate> {
            try {
                ReferenceArithmetic arithmetic{limits, memory};
                arithmetic.cancel();
                return certify_gradient(gradient, maximum_subdivisions, arithmetic);
            } catch (const PartitionAbort& error) {
                return std::unexpected(core::Failure{error.failure.code, orientation_operation,
                                                     error.failure.details});
            }
        });
}

} // namespace uvlas::structure::detail
