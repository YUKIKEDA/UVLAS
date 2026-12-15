#include "pg_flat_placement.hpp"

#include "pg_composed_basis.hpp"
#include "pg_flat_elastic_action.hpp"
#include "pg_flat_scaled_integer.hpp"
#include "pg_reference_domain.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <functional>
#include <limits>
#include <utility>

namespace uvlas::structure::detail {
namespace {
using R = ExactRational;
using Cartesian = PgCartesianExactPosition;
constexpr unsigned depth_degree = 2;
constexpr unsigned placement_degree = 10;
constexpr unsigned gradient_degree = 9;
constexpr std::array field_bounds{10U, 9U, 2U};
constexpr core::Operation operation = core::Operation::EvaluateStructure;
constexpr unsigned dimension = 3;
constexpr unsigned components = dimension * dimension;

constexpr unsigned triangle_size(unsigned degree) noexcept {
    return (degree + 1) * (degree + 2) / 2;
}
constexpr unsigned planar_key(unsigned u, unsigned v) noexcept {
    const auto total = u + v;
    return total * (total + 1) / 2 + u;
}
constexpr unsigned placement_slots = triangle_size(placement_degree) * (depth_degree + 1);
constexpr unsigned gradient_slots = triangle_size(gradient_degree) * (depth_degree + 1);
constexpr unsigned placement_key(unsigned u, unsigned v, unsigned depth) noexcept {
    return depth * triangle_size(placement_degree) + planar_key(u, v);
}
constexpr unsigned gradient_key(unsigned u, unsigned v, unsigned depth) noexcept {
    return depth * triangle_size(gradient_degree) + planar_key(u, v);
}

template <class T>
auto allocate(ReferenceArithmetic& math, std::uint64_t count) {
    return partition_take(math.plan.allocate<T>(partition_index(count), operation));
}

template <class Action>
void visit_planar(unsigned limit, const Action& apply) {
    for (unsigned degree = 0; degree <= limit; ++degree)
        for (unsigned u = 0; u <= degree; ++u)
            apply(u, degree - u);
}

bool zero(const Cartesian& value) {
    return std::ranges::all_of(value, [](const R& x) { return x.sign() == 0; });
}

std::uint64_t cell_index(PgCellIndex cell, core::Index axis) {
    if (axis <= 0 || cell.first < 0 || cell.second < 0 || cell.first >= axis || cell.second >= axis)
        partition_fail(core::FailureCode::InvalidInput);
    return partition_add(
        partition_mul(static_cast<std::uint64_t>(cell.first), static_cast<std::uint64_t>(axis)),
        static_cast<std::uint64_t>(cell.second));
}

const R& flat_thickness(const PgReferenceSource& source, const PgGraphView& graph,
                        ReferenceArithmetic& math) {
    if (!graph.height.terms().empty())
        partition_fail(core::FailureCode::Unsupported);
    const auto thickness = partition_take(source.partition.thickness()).values;
    if (thickness.empty() || thickness.front().sign() <= 0)
        partition_fail(core::FailureCode::GeometryInvalid);
    for (const auto& value : thickness) {
        math.visit(1);
        if (value != thickness.front())
            partition_fail(core::FailureCode::Unsupported);
    }
    return thickness.front();
}

void check_support(const PgRankPreparation& rank, std::uint64_t columns, core::Index axis,
                   ReferenceArithmetic& math) {
    const auto rows = partition_take(rank.rows());
    for (std::uint64_t i = 0; i < columns; ++i) {
        math.visit(1);
        const auto support = partition_take(rank.basis_indices({partition_index(i)}));
        for (auto index : support) {
            math.visit(1);
            const auto& row = reference_at(rows, static_cast<core::Index>(index));
            static_cast<void>(cell_index(row.cell, axis));
            const auto depth = static_cast<unsigned>(row.field);
            const auto [u, v] = row.powers;
            if (depth > depth_degree || u < 0 || v < 0 ||
                u > static_cast<core::Index>(placement_degree) ||
                v > static_cast<core::Index>(placement_degree) ||
                u + v > static_cast<core::Index>(field_bounds[depth]))
                partition_fail(core::FailureCode::PrecisionUnresolved);
        }
    }
}

std::array<Cartesian, 3> inverse_cell(const PgReferenceFrame& frame, const PgGraphView& graph,
                                      const R& thickness, const R& axis_scale,
                                      ReferenceArithmetic& math) {
    const auto scale_u = math.div(axis_scale, math.mul(frame.length_metres, graph.width));
    const auto scale_v = math.div(axis_scale, frame.length_metres);
    const auto scale_z = math.div(math.constant("2"), thickness);
    std::array<Cartesian, 3> inverse;
    for (std::size_t j = 0; j < dimension; ++j) {
        inverse[0][j] =
            math.mul(scale_u, math.sub(frame.rotation[3 * j],
                                       math.mul(graph.skew, frame.rotation[3 * j + 1])));
        inverse[1][j] = math.mul(scale_v, frame.rotation[3 * j + 1]);
        inverse[2][j] = math.mul(scale_z, frame.rotation[3 * j + 2]);
    }
    return inverse;
}

void store_product(const R&, const R&, R&, ReferenceArithmetic&);
void add_scaled(R&, const R&, const R&, R&, ReferenceArithmetic&);

// Materialize one nonzero dyadic at a time. A zero entry leaves the previous
// slot available for reuse, but its value must not enter the contraction.
[[nodiscard]] bool load_transform(const PgComposedBasis::TransformColumn& column, std::size_t row,
                                  R& value, ReferenceArithmetic& math) {
    math.charge();
    if (row >= column.units.size())
        partition_fail(core::FailureCode::InvalidInput);
    if (column.units[row] == 0)
        return false;
    value = rank_materialize_dyadic(column.units[row], column.fractional_bits, math.leaf_limits,
                                    math.plan, &value);
    return true;
}

void uncondition_displacement(const PgPreparedPatch& patch, std::span<const Cartesian> current,
                              std::span<Cartesian> raw, PgFlatGradientKind kind,
                              ReferenceArithmetic& math) {
    R product, t;
    const auto reference = patch.reference_coordinates();
    for (std::size_t j = 0; j < current.size(); ++j) {
        Cartesian delta;
        for (unsigned axis = 0; axis < dimension; ++axis)
            delta[axis] = kind == PgFlatGradientKind::Placement
                              ? math.sub(current[j][axis], reference[j][axis])
                              : math.copy(current[j][axis]);
        if (zero(delta))
            continue;
        const auto column =
            PgComposedBasis::transform_column(patch.conditioning(), {partition_index(j)});
        for (std::size_t i = 0; i <= j; ++i) {
            if (load_transform(column, i, t, math))
                for (unsigned axis = 0; axis < dimension; ++axis)
                    if (delta[axis].sign() != 0)
                        add_scaled(raw[i][axis], t, delta[axis], product, math);
        }
    }
}

void sum_basis(const PgRankPreparation& rank, std::span<const Cartesian> raw, core::Index axis,
               std::span<const R, 3> scale, std::span<Cartesian> cells, ReferenceArithmetic& math) {
    R factor, product;
    R coefficient;
    const auto rows = partition_take(rank.rows());
    for (std::size_t i = 0; i < raw.size(); ++i) {
        math.visit(1);
        if (zero(raw[i]))
            continue;
        const PgRankBasisColumn column{partition_index(i)};
        const auto source = PgComposedBasis::source_column(rank, column);
        for (std::size_t entry = 0; entry < source.rows.size(); ++entry) {
            math.charge();
            const auto row_index = static_cast<core::Index>(source.rows[entry]);
            const auto& row = reference_at(rows, row_index);
            const auto depth = static_cast<unsigned>(row.field);
            const auto u = static_cast<unsigned>(row.powers.first);
            const auto v = static_cast<unsigned>(row.powers.second);
            coefficient =
                rank_exact(source.values[entry], math.leaf_limits, math.plan, &coefficient);
            store_product(coefficient, scale[depth], factor, math);
            const auto slot =
                cell_index(row.cell, axis) * placement_slots + placement_key(u, v, depth);
            for (unsigned j = 0; j < dimension; ++j)
                if (raw[i][j].sign() != 0)
                    add_scaled(cells[slot][j], factor, raw[i][j], product, math);
        }
    }
}

R integer(ReferenceArithmetic& math, unsigned value) {
    std::array<char, 10> buffer{};
    const auto end = std::to_chars(buffer.data(), buffer.data() + buffer.size(), value).ptr;
    return math.constant({buffer.data(), static_cast<std::size_t>(end - buffer.data())});
}

using Tensor = std::array<R, components>;
void differentiate(std::span<const Cartesian> cell, const std::array<Cartesian, 3>& inverse,
                   std::span<Tensor> output, ReferenceArithmetic& math) {
    for (unsigned depth = 0; depth <= depth_degree; ++depth) {
        visit_planar(field_bounds[depth], [&](unsigned u, unsigned v) {
            math.visit(1);
            const auto& coefficient = cell[placement_key(u, v, depth)];
            if (zero(coefficient))
                return;
            const std::array powers{u, v, depth};
            for (unsigned k = 0; k < dimension; ++k) {
                if (powers[k] == 0)
                    continue;
                const auto exponent = integer(math, powers[k]);
                const auto key = gradient_key(u - (k == 0 ? 1U : 0U), v - (k == 1 ? 1U : 0U),
                                              depth - (k == 2 ? 1U : 0U));
                for (unsigned i = 0; i < dimension; ++i) {
                    if (coefficient[i].sign() == 0)
                        continue;
                    const auto d = math.mul(coefficient[i], exponent);
                    for (unsigned j = 0; j < dimension; ++j)
                        if (inverse[k][j].sign() != 0)
                            output[key][3 * i + j] =
                                math.add(output[key][3 * i + j], math.mul(d, inverse[k][j]));
                }
            }
        });
    }
}

constexpr unsigned plane_slots = triangle_size(gradient_degree);
template <unsigned Degree>
using PlanarPowers = std::array<std::array<R, triangle_size(Degree)>, Degree + 1>;

template <unsigned Degree>
void planar_powers(const Cartesian& affine, PlanarPowers<Degree>& powers,
                   ReferenceArithmetic& math) {
    R product;
    powers[0][0] = math.constant("1");
    constexpr std::array offsets{std::array{0U, 0U}, std::array{1U, 0U}, std::array{0U, 1U}};
    for (unsigned n = 0; n < Degree; ++n) {
        visit_planar(n, [&](unsigned u, unsigned v) {
            math.visit(1);
            const auto& coefficient = powers[n][planar_key(u, v)];
            if (coefficient.sign() == 0)
                return;
            for (unsigned i = 0; i < dimension; ++i) {
                if (affine[i].sign() == 0)
                    continue;
                const auto idx = planar_key(u + offsets[i][0], v + offsets[i][1]);
                auto& value = powers[n + 1][idx];
                add_scaled(value, affine[i], coefficient, product, math);
            }
        });
    }
}

using LayerPolynomial = std::array<std::array<R, depth_degree + 1>, depth_degree + 1>;
LayerPolynomial layer_powers(const PgPartitionOwnedLayer& layer, ReferenceArithmetic& math) {
    const auto width = math.sub(layer.upper, layer.lower);
    LayerPolynomial powers;
    powers[0][0] = math.constant("1");
    for (unsigned n = 0; n < depth_degree; ++n) {
        for (unsigned i = 0; i <= n; ++i) {
            powers[n + 1][i] = math.add(powers[n + 1][i], math.mul(powers[n][i], layer.lower));
            powers[n + 1][i + 1] = math.add(powers[n + 1][i + 1], math.mul(powers[n][i], width));
        }
    }
    return powers;
}

void store_product(const R& a, const R& b, R& owned, ReferenceArithmetic& math) {
    math.charge();
    owned = partition_take(ExactFactory::product(a, b, math.leaf_limits, math.plan, owned));
}

// Keep borrowed factors alive through the immediate contraction. Both operands
// are already admitted local values; multiplying by +1 needs no new payload.
const R& local_product(std::reference_wrapper<const R> left, std::reference_wrapper<const R> right,
                       R& owned, ReferenceArithmetic& math) {
    const auto& a = left.get();
    const auto& b = right.get();
    const auto one = [](const R& x) {
        return x.sign() > 0 && x.numerator_bits() == 1 && x.denominator_bits() == 1;
    };
    if (one(a)) {
        math.charge();
        return b;
    }
    if (one(b)) {
        math.charge();
        return a;
    }
    store_product(a, b, owned, math);
    return owned;
}

// The transient product and each unpublished sum own distinct storage.
void add_scaled(R& target, const R& value, const R& factor, R& scratch, ReferenceArithmetic& math) {
    const auto& term = local_product(value, factor, scratch, math);
    math.charge();
    target = partition_take(
        ExactFactory::sum_or_copy(target, &term, math.leaf_limits, math.plan, &target));
}

template <std::size_t Size>
void merge_term(const std::array<R, Size>& from, const R& factor, std::array<R, Size>& into,
                R& scratch, ReferenceArithmetic& math) {
    for (std::size_t i = 0; i < Size; ++i)
        if (from[i].sign() != 0)
            add_scaled(into[i], from[i], factor, scratch, math);
}

template <unsigned Degree, class Emit>
void expand_monomial(unsigned u, unsigned v, unsigned depth, const PlanarPowers<Degree>& uc,
                     const PlanarPowers<Degree>& vc, const LayerPolynomial& zeta,
                     ReferenceArithmetic& math, const Emit& emit) {
    R planar, combined;
    visit_planar(u, [&](unsigned ua, unsigned va) {
        math.visit(1);
        const auto& a = uc[u][planar_key(ua, va)];
        if (a.sign() == 0)
            return;
        visit_planar(v, [&](unsigned ub, unsigned vb) {
            math.visit(1);
            const auto& b = vc[v][planar_key(ub, vb)];
            if (b.sign() == 0)
                return;
            const auto& product = local_product(a, b, planar, math);
            for (unsigned k = 0; k <= depth; ++k) {
                if (zeta[depth][k].sign() == 0)
                    continue;
                const auto& multiplier = local_product(product, zeta[depth][k], combined, math);
                emit(ua + ub, va + vb, k, multiplier);
            }
        });
    });
}

void canonicalize(std::span<const Tensor> local, const PlanarPowers<gradient_degree>& uc,
                  const PlanarPowers<gradient_degree>& vc, const LayerPolynomial& zeta,
                  std::span<PgFlatGradientTerm> output, PgFlatGradientKind kind,
                  ReferenceArithmetic& math) {
    R term_product;
    for (unsigned depth = 0; depth <= depth_degree; ++depth) {
        visit_planar(gradient_degree, [&](unsigned u, unsigned v) {
            math.visit(1);
            const auto idx = gradient_key(u, v, depth);
            output[idx].u = u;
            output[idx].v = v;
            output[idx].depth = depth;
            const auto& tensor = local[idx];
            if (std::ranges::all_of(tensor, [](const R& x) { return x.sign() == 0; }))
                return;
            expand_monomial<gradient_degree>(
                u, v, depth, uc, vc, zeta, math,
                [&](unsigned a, unsigned b, unsigned d, const R& factor) {
                    merge_term(tensor, factor, output[gradient_key(a, b, d)].tensor, term_product,
                               math);
                });
        });
    }
    if (kind == PgFlatGradientKind::Direction)
        return;
    const auto one = math.constant("1");
    for (std::size_t i = 0; i < dimension; ++i) {
        auto& diagonal = output.front().tensor[4 * i];
        diagonal = math.add(diagonal, one);
    }
}

struct VolumeDomain {
    const PgPartitionVolume& entry;
    const PgPartitionTriangle& triangle;
    const PgPartitionOwnedLayer& layer;
    PgCellIndex cell;
    const PgPartitionPoint& a;
    const PgPartitionPoint& b;
    const PgPartitionPoint& c;
};

VolumeDomain volume_domain(const PgIntegrationPartition& partition, core::Index volume) {
    const auto& entry = reference_at(partition_take(partition.volumes()), volume);
    const auto& triangle = reference_at(partition_take(partition.triangles()), entry.triangle);
    const auto& layer = reference_at(partition_take(partition.layers()), entry.layer);
    const auto cell = reference_at(partition_take(partition.pieces()), triangle.piece).cell;
    const auto vertices = partition_take(partition.vertices());
    return {entry,
            triangle,
            layer,
            cell,
            reference_at(vertices, triangle.vertices[0]),
            reference_at(vertices, triangle.vertices[1]),
            reference_at(vertices, triangle.vertices[2])};
}

struct PlacementDomain {
    PlacementDomain(const PgRankPreparation& selected, PgGraphView chart, PgReferenceFrame axes,
                    VolumeDomain region, const R& full_thickness, std::size_t count) noexcept
        : rank(selected),
          graph(chart),
          frame(axes),
          volume(region),
          thickness(full_thickness),
          columns(count) {}

    const PgRankPreparation& rank;
    PgGraphView graph;
    PgReferenceFrame frame;
    VolumeDomain volume;
    const R& thickness;
    std::size_t columns;
};

PlacementDomain placement_domain(const PgPreparedPatch& patch, const PgFlatVolumeGradient& gradient,
                                 ReferenceArithmetic& math) {
    if (gradient.kind != PgFlatGradientKind::Placement)
        partition_fail(core::FailureCode::InvalidInput);
    if (partition_take(patch.info()).identity != gradient.patch)
        partition_fail(core::FailureCode::StaleGeneration);
    const auto& basis = *partition_take(patch.conditioning().reference_basis());
    const auto& rank = *partition_take(basis.rank());
    const auto source = partition_take(basis.source());
    const auto graph = partition_take(source.graph.view());
    const auto frame = partition_take(basis.frame());
    const auto volume = volume_domain(source.partition, gradient.volume);
    if (volume.entry.triangle != gradient.triangle || volume.layer.id != gradient.layer)
        partition_fail(core::FailureCode::StaleGeneration);
    const auto& thickness = flat_thickness(source, graph, math);
    const auto columns = patch.reference_coordinates().size();
    check_support(rank, columns, graph.n * 2, math);
    return {rank, graph, frame, volume, thickness, columns};
}

void require_measure(const PlacementDomain& domain, const PgFlatVolumeGradient& gradient,
                     const R& two, ReferenceArithmetic& math) {
    const auto chart_jacobian =
        math.mul(math.mul(math.square(domain.frame.length_metres), domain.graph.width),
                 math.div(domain.thickness, two));
    const auto measure = math.mul(math.mul(chart_jacobian, domain.volume.triangle.twice_area),
                                  math.sub(domain.volume.layer.upper, domain.volume.layer.lower));
    if (measure != gradient.jacobian_cubic_metres)
        partition_fail(core::FailureCode::StaleGeneration);
}

template <unsigned Degree>
void fill_volume_powers(const VolumeDomain& domain, const R& axis_scale, ReferenceArithmetic& math,
                        std::span<PlanarPowers<Degree>> powers) {
    const auto map = [&](const R& x, const R& y, const R& z, core::Index background) {
        return Cartesian{math.sub(math.mul(axis_scale, x), index_value(math, 2 * background + 1)),
                         math.mul(axis_scale, math.sub(y, x)),
                         math.mul(axis_scale, math.sub(z, x))};
    };
    planar_powers<Degree>(map(domain.a.s, domain.b.s, domain.c.s, domain.cell.first), powers[0],
                          math);
    planar_powers<Degree>(map(domain.a.t, domain.b.t, domain.c.t, domain.cell.second), powers[1],
                          math);
}

auto planar_volume_powers(const VolumeDomain& domain, const R& axis_scale,
                          ReferenceArithmetic& math) {
    auto powers = allocate<PlanarPowers<gradient_degree>>(math, 2);
    fill_volume_powers<gradient_degree>(domain, axis_scale, math, powers.values());
    return powers;
}

// Reuse only the array. Release the temporary numbers on all exits, including
// a cancelled pullback or a retry on the rational path.
template <class T>
struct PullbackRows {
    core::PlannedBuffer<T>& storage;

    PullbackRows(core::PlannedBuffer<T>& buffer, std::size_t count, ReferenceArithmetic& math)
        : storage(buffer) {
        if (storage.size() < count)
            storage = allocate<T>(math, count);
        else
            clear();
    }
    ~PullbackRows() {
        clear();
    }
    void clear() noexcept {
        for (auto& row : storage.values())
            row = {};
    }
};

// Integer tables share one resource policy. A width overflow may still
// fit term-by-term rational evaluation. All outputs start empty and are
// cleared before retrying, including coefficients normalized before failure.
template <class Rows, class Action>
bool try_integer_rows(Rows output, std::uint64_t slots, ReferenceArithmetic& math,
                      const Action& apply) {
    if (partition_mul(slots, sizeof(Integer)) > math.plan.remaining_bytes())
        return false;
    const auto previous = math.leaf_limits;
    bool admitted = false;
    try {
        math.reserve_nested_rationals(math.leaf_limits, slots);
        constexpr std::uint64_t limb = IntegerBackend::limb_bits;
        const auto cap = (math.leaf_limits.maximum_work_bits / limb - 2) * limb;
        partition_take(exact_rational_admission(math.leaf_limits, cap, 0));
        admitted = true;
        apply(cap);
    } catch (const PartitionAbort& error) {
        math.leaf_limits = previous;
        const auto& usage = error.failure.details.resources;
        if (error.failure.code != core::FailureCode::ResourceExceeded ||
            (admitted && (!usage || usage->kind != core::ResourceKind::Bits)))
            throw;
        for (auto& row : output)
            row = {};
        return false;
    }
    math.leaf_limits = previous;
    return true;
}

template <class Rows>
bool dense_rows(const Rows& source, ReferenceArithmetic& math) {
    math.visit(source.size());
    // A full degree-ten row contains eleven planar coefficients.
    return std::ranges::count_if(source, [](const auto& value) { return !zero(value); }) >
           placement_degree;
}

// Each emitted factor is a product of one entry from each of three tables.
// Their denominator product therefore clears every factor, even after
// cancellations in local_product. Keep the Cartesian or gradient components separate.
template <unsigned Degree, unsigned Lanes>
bool integer_cell_dual(std::span<const std::array<R, Lanes>> canonical,
                       const PlanarPowers<Degree>& uc, const PlanarPowers<Degree>& vc,
                       const LayerPolynomial& zeta, std::span<std::array<R, Lanes>> local,
                       ReferenceArithmetic& math) {
    constexpr auto slots = (triangle_size(Degree) * (depth_degree + 1)) * Lanes;
    return try_integer_rows(local, slots, math, [&](std::uint64_t cap) {
        const auto divisor = [&](const auto& table) {
            Integer common{1};
            for (const auto& row : table)
                for (const auto& value : row)
                    include_denominator(common, value, math);
            return common;
        };
        const auto du = divisor(uc);
        const auto dv = divisor(vc);
        const auto dz = divisor(zeta);
        check_native_width(
            partition_add(rank_bits(du), partition_add(rank_bits(dv), rank_bits(dz))), cap);
        math.charge(2);
        const Integer factor_denominator = du * dv * dz;
        const auto source_denominator = divisor(canonical);
        check_native_width(
            partition_add(rank_bits(source_denominator), rank_bits(factor_denominator)), cap);
        math.charge();
        const Integer denominator = source_denominator * factor_denominator;
        using Row = std::array<Integer, Lanes>;
        auto scaled = allocate<Row>(math, (triangle_size(Degree) * (depth_degree + 1)));
        std::uint64_t bits = 0;
        for (std::size_t i = 0; i < canonical.size(); ++i) {
            math.visit(1);
            for (unsigned j = 0; j < Lanes; ++j) {
                auto& entry = scaled.values()[i][j];
                entry = scale_native(source_denominator, canonical[i][j], math);
                bits = std::max(bits, rank_bits(entry));
            }
        }
        // One expansion visits at most 66 * 66 * 3 triples.
        constexpr auto terms = triangle_size(Degree) * triangle_size(Degree) * (depth_degree + 1);
        const auto width = partition_add(bits, partition_log(terms));
        for (unsigned depth = 0; depth <= depth_degree; ++depth)
            visit_planar(
                Degree == placement_degree ? field_bounds[depth] : Degree,
                [&](unsigned u, unsigned v) {
                    Row sum{};
                    expand_monomial<Degree>(
                        u, v, depth, uc, vc, zeta, math,
                        [&](unsigned a, unsigned b, unsigned d, const R& factor) {
                            const auto units = scale_native(factor_denominator, factor, math);
                            check_native_width(partition_add(width, rank_bits(units)), cap);
                            const auto& row =
                                scaled.values()[d * triangle_size(Degree) + planar_key(a, b)];
                            for (unsigned j = 0; j < Lanes; ++j)
                                if (row[j] != 0) {
                                    math.charge(2);
                                    sum[j] += row[j] * units;
                                }
                        });
                    auto& result = local[depth * triangle_size(Degree) + planar_key(u, v)];
                    for (unsigned j = 0; j < Lanes; ++j)
                        if (sum[j] != 0)
                            result[j] = reduced_integer(std::move(sum[j]), denominator, math);
                });
    });
}

// Integrate the three Cartesian fields against every test monomial.
// The product rule separates depth from the triangle. Each plane subtotal
// is reused for all three target depths before one final normalization.
bool integer_mass_moments(std::span<const Cartesian> canonical, const PgFlatMoments& moments,
                          const R& density_measure, std::span<Cartesian> dual,
                          ReferenceArithmetic& math) {
    constexpr auto plane_count = triangle_size(2 * placement_degree);
    constexpr auto depth_count = 2 * depth_degree + 1;
    constexpr auto slots = placement_slots * dimension + plane_count + depth_count;
    return try_integer_rows(dual, slots, math, [&](std::uint64_t cap) {
        auto buffer = allocate<Integer>(math, slots);
        auto plane = buffer.values().first(plane_count);
        auto depth = buffer.values().subspan(plane_count, depth_count);
        auto field = buffer.values().last(std::size_t{placement_slots} * dimension);
        const auto scale = [&](const auto& read, std::span<Integer> output) {
            Integer common{1};
            for (std::size_t k = 0; k < output.size(); ++k) {
                math.visit(1);
                include_denominator(common, read(k), math);
            }
            std::uint64_t bits = 0;
            for (std::size_t k = 0; k < output.size(); ++k) {
                output[k] = scale_native(common, read(k), math);
                bits = std::max(bits, rank_bits(output[k]));
            }
            return std::pair{std::move(common), bits};
        };
        const auto [dp, wp] =
            scale([&](std::size_t k) -> const R& { return moments.plane()[k]; }, plane);
        const auto [dz, wz] =
            scale([&](std::size_t k) -> const R& { return moments.depth()[k]; }, depth);
        const auto [df, wf] = scale(
            [&](std::size_t k) -> const R& { return canonical[k / dimension][k % dimension]; },
            field);
        check_native_width(
            partition_add(rank_bits(df), partition_add(rank_bits(dp), rank_bits(dz))), cap);
        check_native_width(
            partition_add(partition_add(wf, wp), partition_add(wz, partition_log(placement_slots))),
            cap);
        math.charge(2);
        const Integer denominator = df * dp * dz;
        R normalized;
        visit_planar(placement_degree, [&](unsigned a, unsigned b) {
            std::array<std::array<Integer, dimension>, depth_degree + 1> sums{};
            visit_planar(placement_degree, [&](unsigned u, unsigned v) {
                math.visit(1);
                const auto& weight = plane[planar_key(u + a, v + b)];
                for (unsigned d = 0; d <= depth_degree; ++d)
                    for (unsigned j = 0; j < dimension; ++j) {
                        const auto& value = field[dimension * placement_key(u, v, d) + j];
                        if (value != 0) {
                            math.charge(2);
                            sums[d][j] += value * weight;
                        }
                    }
            });
            for (unsigned k = 0; k <= depth_degree; ++k)
                for (unsigned j = 0; j < dimension; ++j) {
                    Integer sum{};
                    math.charge(std::uint64_t{2} * (depth_degree + 1));
                    for (unsigned d = 0; d <= depth_degree; ++d)
                        sum += sums[d][j] * depth[d + k];
                    if (sum != 0) {
                        normalized =
                            reduced_integer(std::move(sum), denominator, math, &normalized);
                        dual[placement_key(a, b, k)][j] = math.mul(density_measure, normalized);
                    }
                }
        });
    });
}

void mass_cell_dual(std::span<const Cartesian> local, const PlanarPowers<placement_degree>& uc,
                    const PlanarPowers<placement_degree>& vc, const LayerPolynomial& zeta,
                    const PgFlatMoments& moments, const R& density_measure,
                    std::span<const R, 3> scales, std::span<Cartesian> canonical,
                    std::span<Cartesian> dual, std::span<Cartesian> output,
                    ReferenceArithmetic& math) {
    R term_product;
    for (unsigned depth = 0; depth <= depth_degree; ++depth)
        visit_planar(field_bounds[depth], [&](unsigned u, unsigned v) {
            math.visit(1);
            const auto& value = local[placement_key(u, v, depth)];
            if (zero(value))
                return;
            expand_monomial<placement_degree>(
                u, v, depth, uc, vc, zeta, math,
                [&](unsigned a, unsigned b, unsigned k, const R& factor) {
                    merge_term(value, factor, canonical[placement_key(a, b, k)], term_product,
                               math);
                });
        });

    // Avoid allocating dense work tables for the sparse mass probes.
    const bool dense = dense_rows(canonical, math);
    if (!dense || !integer_mass_moments(canonical, moments, density_measure, dual, math)) {
        R weight;
        for (unsigned depth = 0; depth <= depth_degree; ++depth)
            visit_planar(placement_degree, [&](unsigned u, unsigned v) {
                math.visit(1);
                const auto& value = canonical[placement_key(u, v, depth)];
                if (zero(value))
                    return;
                std::array<R, depth_degree + 1> depth_weights;
                for (unsigned k = 0; k <= depth_degree; ++k)
                    depth_weights[k] = math.mul(density_measure, moments.depth()[depth + k]);
                visit_planar(placement_degree, [&](unsigned a, unsigned b) {
                    math.visit(1);
                    const auto& plane_weight = moments.plane()[planar_key(u + a, v + b)];
                    for (unsigned k = 0; k <= depth_degree; ++k)
                        merge_term(value,
                                   local_product(plane_weight, depth_weights[k], weight, math),
                                   dual[placement_key(a, b, k)], term_product, math);
                });
            });
    }
    const bool transformed =
        dense && integer_cell_dual<placement_degree, dimension>(dual, uc, vc, zeta, output, math);
    for (unsigned depth = 0; depth <= depth_degree; ++depth)
        visit_planar(field_bounds[depth], [&](unsigned u, unsigned v) {
            auto& result = output[placement_key(u, v, depth)];
            if (!transformed)
                expand_monomial<placement_degree>(
                    u, v, depth, uc, vc, zeta, math,
                    [&](unsigned a, unsigned b, unsigned k, const R& factor) {
                        merge_term(dual[placement_key(a, b, k)], factor, result, term_product,
                                   math);
                    });
            for (auto& component : result)
                if (component.sign() != 0)
                    component = math.mul(component, scales[depth]);
        });
}

void pull_cell_dual(std::span<const Tensor> canonical, const PlanarPowers<gradient_degree>& uc,
                    const PlanarPowers<gradient_degree>& vc, const LayerPolynomial& zeta,
                    std::span<Tensor> local, ReferenceArithmetic& math) {
    R term_product;
    if (integer_cell_dual<gradient_degree, components>(canonical, uc, vc, zeta, local, math))
        return;
    for (unsigned depth = 0; depth <= depth_degree; ++depth)
        visit_planar(gradient_degree, [&](unsigned u, unsigned v) {
            auto& dual = local[gradient_key(u, v, depth)];
            expand_monomial<gradient_degree>(
                u, v, depth, uc, vc, zeta, math,
                [&](unsigned a, unsigned b, unsigned d, const R& factor) {
                    merge_term(canonical[gradient_key(a, b, d)], factor, dual, term_product, math);
                });
        });
}

void pull_shape_dual(std::span<const Tensor> gradient, const std::array<Cartesian, 3>& inverse,
                     const std::array<R, 3>& scale, std::span<Cartesian> amplitudes,
                     ReferenceArithmetic& math) {
    R scratch;
    for (unsigned depth = 0; depth <= depth_degree; ++depth)
        visit_planar(field_bounds[depth], [&](unsigned u, unsigned v) {
            math.visit(1);
            auto& result = amplitudes[placement_key(u, v, depth)];
            const std::array powers{u, v, depth};
            for (unsigned k = 0; k < dimension; ++k) {
                if (powers[k] == 0)
                    continue;
                const auto exponent = math.mul(scale[depth], integer(math, powers[k]));
                const auto& source = gradient[gradient_key(
                    u - (k == 0 ? 1U : 0U), v - (k == 1 ? 1U : 0U), depth - (k == 2 ? 1U : 0U))];
                for (unsigned i = 0; i < dimension; ++i) {
                    R response;
                    for (unsigned j = 0; j < dimension; ++j)
                        if (inverse[k][j].sign() != 0 && source[3 * i + j].sign() != 0)
                            add_scaled(response, source[3 * i + j], inverse[k][j], scratch, math);
                    if (response.sign() != 0)
                        add_scaled(result[i], response, exponent, scratch, math);
                }
            }
        });
}

void raw_rows(const PgRankPreparation& rank, PgCellIndex cell, std::span<const Cartesian> dual,
              std::span<Cartesian> output, ReferenceArithmetic& math) {
    R scratch;
    R coefficient;
    const auto rows = partition_take(rank.rows());
    for (std::size_t i = 0; i < output.size(); ++i) {
        const PgRankBasisColumn column{partition_index(i)};
        const auto source = PgComposedBasis::source_column(rank, column);
        for (std::size_t entry = 0; entry < source.rows.size(); ++entry) {
            math.visit(1);
            const auto row_index = static_cast<core::Index>(source.rows[entry]);
            const auto& row = reference_at(rows, row_index);
            if (row.cell != cell)
                continue;
            const auto& piece = dual[placement_key(static_cast<unsigned>(row.powers.first),
                                                   static_cast<unsigned>(row.powers.second),
                                                   static_cast<unsigned>(row.field))];
            if (zero(piece))
                continue;
            math.charge();
            coefficient =
                rank_exact(source.values[entry], math.leaf_limits, math.plan, &coefficient);
            for (unsigned axis = 0; axis < dimension; ++axis)
                if (piece[axis].sign() != 0)
                    add_scaled(output[i][axis], coefficient, piece[axis], scratch, math);
        }
    }
}

// The conditioning matrix is stored as integer columns divided by
// powers of two. Contract its transpose without expanding every fraction.
bool integer_condition_force(const PgConditioningCertificate& conditioning,
                             std::span<const Cartesian> raw, std::span<Cartesian> result,
                             ReferenceArithmetic& math) {
    return try_integer_rows(
        result, partition_mul(raw.size(), dimension), math, [&](std::uint64_t cap) {
            Integer common{1};
            for (const auto& row : raw)
                for (const auto& value : row)
                    include_denominator(common, value, math);
            using Row = std::array<Integer, dimension>;
            auto scaled = allocate<Row>(math, raw.size());
            std::uint64_t bits = 0;
            for (std::size_t i = 0; i < raw.size(); ++i) {
                math.visit(1);
                for (unsigned j = 0; j < dimension; ++j) {
                    auto& unit = scaled.values()[i][j];
                    unit = scale_native(common, raw[i][j], math);
                    bits = std::max(bits, rank_bits(unit));
                }
            }
            const auto width = partition_add(bits, partition_log(raw.size()));
            for (std::size_t j = 0; j < raw.size(); ++j) {
                const auto column =
                    PgComposedBasis::transform_column(conditioning, {partition_index(j)});
                if (column.units.size() != j + 1)
                    partition_fail(core::FailureCode::InvalidInput);
                check_native_width(partition_add(rank_bits(common), column.fractional_bits), cap);
                math.visit(column.units.size());
                math.charge();
                const Integer denominator = common << column.fractional_bits;
                Row sum{};
                for (std::size_t i = 0; i < column.units.size(); ++i) {
                    if (column.units[i] == 0)
                        continue;
                    check_native_width(partition_add(width, rank_bits(column.units[i])), cap);
                    const Integer factor{column.units[i]};
                    for (unsigned axis = 0; axis < dimension; ++axis) {
                        math.charge(2);
                        sum[axis] += scaled.values()[i][axis] * factor;
                    }
                }
                for (unsigned axis = 0; axis < dimension; ++axis)
                    if (sum[axis] != 0)
                        result[j][axis] = reduced_integer(std::move(sum[axis]), denominator, math);
            }
        });
}

void condition_force(const PgConditioningCertificate& conditioning, std::span<const Cartesian> raw,
                     std::span<Cartesian> result, ReferenceArithmetic& math) {
    if (dense_rows(raw, math) && integer_condition_force(conditioning, raw, result, math))
        return;
    R scratch, transform;
    for (std::size_t i = 0; i < raw.size(); ++i) {
        math.visit(1);
        if (zero(raw[i]))
            continue;
        for (std::size_t j = i; j < raw.size(); ++j) {
            const auto column =
                PgComposedBasis::transform_column(conditioning, {partition_index(j)});
            if (load_transform(column, i, transform, math))
                for (unsigned axis = 0; axis < dimension; ++axis)
                    if (raw[i][axis].sign() != 0)
                        add_scaled(result[j][axis], transform, raw[i][axis], scratch, math);
        }
    }
}

// Form the gradient of one selected raw basis in this cell, then reuse it
// across all requested conditioned columns and all displacement axes.
void raw_basis_gradient(const PgRankPreparation& rank, PgRankBasisColumn column, PgCellIndex cell,
                        std::span<const R, 3> scale, std::span<const Cartesian, 3> inverse,
                        const PlanarPowers<gradient_degree>& uc,
                        const PlanarPowers<gradient_degree>& vc, const LayerPolynomial& zeta,
                        std::span<Cartesian> output, ReferenceArithmetic& math) {
    // Each temporary has a distinct owner. The previous accumulator is
    // available as scratch only after its replacement has been admitted.
    R scaled, factor, product, contribution, sum;
    R raw;
    const auto rows = partition_take(rank.rows());
    const auto source = PgComposedBasis::source_column(rank, column);
    for (std::size_t entry = 0; entry < source.rows.size(); ++entry) {
        math.visit(1);
        const auto row_index = static_cast<core::Index>(source.rows[entry]);
        const auto& row = reference_at(rows, row_index);
        if (row.cell != cell)
            continue;
        const auto depth = static_cast<unsigned>(row.field);
        const std::array powers{static_cast<unsigned>(row.powers.first),
                                static_cast<unsigned>(row.powers.second), depth};
        math.charge();
        raw = rank_exact(source.values[entry], math.leaf_limits, math.plan, &raw);
        store_product(raw, scale[depth], scaled, math);
        for (unsigned direction = 0; direction < dimension; ++direction) {
            if (powers[direction] == 0)
                continue;
            store_product(scaled, integer(math, powers[direction]), factor, math);
            expand_monomial<gradient_degree>(
                powers[0] - (direction == 0 ? 1U : 0U), powers[1] - (direction == 1 ? 1U : 0U),
                powers[2] - (direction == 2 ? 1U : 0U), uc, vc, zeta, math,
                [&](unsigned a, unsigned b, unsigned d, const R& change) {
                    auto& coefficient = output[gradient_key(a, b, d)];
                    const auto& weighted = local_product(factor, change, product, math);
                    for (unsigned j = 0; j < dimension; ++j) {
                        if (inverse[direction][j].sign() == 0)
                            continue;
                        store_product(weighted, inverse[direction][j], contribution, math);
                        if (coefficient[j].sign() == 0) {
                            math.charge();
                            coefficient[j] = std::move(contribution);
                        } else {
                            math.charge();
                            sum = partition_take(ExactFactory::sum_or_copy(
                                coefficient[j], &contribution, math.leaf_limits, math.plan, &sum));
                            std::swap(sum, coefficient[j]);
                        }
                    }
                });
        }
    }
}

using FlatBasisRow = PgFlatBasisRow;

void retain_basis_row(FlatBasisRow& row, std::span<Cartesian> dense, ReferenceArithmetic& math) {
    std::uint64_t nonzero = 0;
    for (const auto& value : dense) {
        math.visit(1);
        if (!zero(value))
            ++nonzero;
    }
    if (row.storage.size() < nonzero)
        row.storage = allocate<PgFlatScalarGradientTerm>(math, nonzero);
    row.used = 0;
    for (unsigned depth = 0; depth <= depth_degree; ++depth)
        visit_planar(gradient_degree, [&](unsigned u, unsigned v) {
            math.visit(1);
            auto& value = dense[gradient_key(u, v, depth)];
            if (!zero(value))
                row.storage.values()[row.used++] = {u, v, depth, std::exchange(value, Cartesian{})};
        });
}

using IntegerGradient = std::array<RankCell, dimension>;

struct BasisGradientGrid {
    RankCell raw_denominator;
    RankCell odd_denominator;
    std::uint64_t fractional_bits;
};

std::optional<BasisGradientGrid> basis_gradient_grid(const PgConditioningCertificate& conditioning,
                                                     std::span<const core::Index> columns,
                                                     std::span<const FlatBasisRow> raw,
                                                     ReferenceArithmetic& math, bool has_units) {
    if (!has_units && sizeof(IntegerGradient) * gradient_slots > math.plan.remaining_bytes())
        return std::nullopt;
    const auto cap = std::min<std::uint64_t>(std::numeric_limits<RankCell>::digits,
                                             math.limits.algebra.maximum_work_bits);
    RankCell common{1};
    std::int64_t scale_growth = 0;
    for (const auto& row : raw)
        for (const auto& term : row.values()) {
            math.visit(1);
            for (const auto& value : term.physical) {
                if (value.sign() == 0)
                    continue;
                if (value.denominator_bits() > cap || value.numerator_bits() > cap)
                    return std::nullopt;
                // For D with M bits, D/d has at most M - bits(d) + 1 bits.
                scale_growth = std::max(
                    scale_growth, static_cast<std::int64_t>(value.numerator_bits()) -
                                      static_cast<std::int64_t>(value.denominator_bits()) + 1);
                math.charge();
                const auto& d = ExactFactory::value(value).backend().denom();
                const auto denominator = rank_copy_integer<RankCell>(d);
                if (common % denominator != 0) {
                    const RankCell factor = denominator / rank_gcd(math, common, denominator);
                    if (rank_bits(common) + rank_bits(factor) > cap)
                        return std::nullopt;
                    common = rank_product(math, common, factor);
                }
            }
        }
    const auto common_bits = rank_bits(common);
    const auto scaled_bits = common_bits + static_cast<std::uint64_t>(scale_growth);
    std::uint64_t transform_bits = 0;
    for (const auto index : columns)
        for (const auto& units : PgComposedBasis::transform_column(conditioning, {index}).units) {
            math.visit(1);
            transform_bits = std::max(transform_bits, rank_bits(units));
        }
    const auto scale =
        PgComposedBasis::transform_column(conditioning, {columns.back()}).fractional_bits;
    // For each lane and monomial there is at most one contribution per raw row.
    // Sum the magnitude bounds so that cancellation is never needed to stay in range.
    if (common_bits + scale > cap ||
        scaled_bits + transform_bits + static_cast<std::uint64_t>(std::bit_width(raw.size() - 1)) >
            cap)
        return std::nullopt;
    const auto trailing = boost::multiprecision::lsb(common);
    return BasisGradientGrid{common, RankCell{common >> trailing}, std::uint64_t{trailing} + scale};
}

R materialize_conditioned(const RankCell& units, const BasisGradientGrid& grid,
                          ReferenceArithmetic& math, R* scratch) {
    if (units == 0)
        return {};
    math.charge(2);
    const auto magnitude = rank_abs(units);
    const auto trailing =
        std::min<std::uint64_t>(grid.fractional_bits, boost::multiprecision::lsb(magnitude));
    RankCell numerator = magnitude >> trailing;
    const auto factor = rank_gcd(math, numerator, grid.odd_denominator);
    numerator /= factor;
    if (units < 0)
        numerator = -numerator;
    RankCell denominator = grid.odd_denominator / factor;
    denominator <<= grid.fractional_bits - trailing;
    return rank_exact(RankFraction<RankCell>{std::move(numerator), std::move(denominator)},
                      math.leaf_limits, math.plan, scratch);
}

void accumulate_conditioned_grid(PgComposedBasis::TransformColumn transform,
                                 const BasisGradientGrid& grid, std::span<const FlatBasisRow> raw,
                                 std::span<IntegerGradient> units, std::span<Cartesian> output,
                                 std::span<PgFlatScalarGradientTerm> scratch,
                                 ReferenceArithmetic& math) {
    for (std::size_t i = 0; i < transform.units.size(); ++i) {
        math.visit(1);
        const auto& factor = transform.units[i];
        if (factor == 0)
            continue;
        for (const auto& term : raw[i].values()) {
            math.visit(1);
            auto& sum = units[gradient_key(term.u, term.v, term.depth)];
            for (unsigned j = 0; j < dimension; ++j) {
                const auto& value = term.physical[j];
                if (value.sign() == 0)
                    continue;
                math.charge(2);
                const auto& exact = ExactFactory::value(value).backend();
                const RankCell quotient =
                    grid.raw_denominator / rank_copy_integer<RankCell>(exact.denom());
                const auto scaled =
                    rank_product(math, quotient, rank_copy_integer<RankCell>(exact.num()));
                sum[j] += rank_product(math, scaled, factor);
            }
        }
    }
    // Compact rows follow gradient_key order. Consume one old storage
    // position per nonzero vector, independent of its previous powers.
    for (std::size_t i = 0; i < units.size(); ++i) {
        math.visit(1);
        for (unsigned j = 0; j < dimension; ++j) {
            auto* slot = scratch.empty() ? nullptr : &scratch.front().physical[j];
            output[i][j] =
                materialize_conditioned(std::exchange(units[i][j], RankCell{}), grid, math, slot);
        }
        if (!scratch.empty() && !zero(output[i]))
            scratch = scratch.subspan(1);
    }
}

void accumulate_conditioned(const PgConditioningCertificate& conditioning, core::Index column,
                            std::span<const FlatBasisRow> raw, std::span<Cartesian> output,
                            ReferenceArithmetic& math) {
    R transform;
    const auto source = PgComposedBasis::transform_column(conditioning, {column});
    for (std::size_t i = 0; i < raw.size(); ++i) {
        math.visit(1);
        const auto terms = raw[i].values();
        if (terms.empty())
            continue;
        if (!load_transform(source, i, transform, math))
            continue;
        for (const auto& term : terms) {
            math.visit(1);
            auto& dst = output[gradient_key(term.u, term.v, term.depth)];
            for (unsigned j = 0; j < dimension; ++j)
                if (term.physical[j].sign() != 0)
                    dst[j] = math.add(dst[j], math.mul(transform, term.physical[j]));
        }
    }
}

} // namespace

core::Result<PgFlatPlacement> PgFlatPlacement::prepare(const PgPreparedPatch& patch,
                                                       const PgShellPatchState& state,
                                                       const PgReferenceLimits& limits,
                                                       core::ResourcePlan& memory) noexcept {
    return prepare_impl(patch, state.patch, state.coordinates_metres, PgFlatGradientKind::Placement,
                        limits, memory);
}

core::Result<void> PgFlatPlacement::recycle_direction(PgFlatDirectionScratch& scratch) && noexcept {
    if (kind_ != PgFlatGradientKind::Direction || memory_ != &scratch.memory_ || cells_.size() == 0)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    for (auto& triple : cells_.values())
        triple = {};
    scratch.cells_ = std::move(cells_);
    return {};
}

core::Result<PgFlatPlacement>
PgFlatPlacement::prepare_direction(const PgPreparedPatch& patch,
                                   const PgShellPatchDirection& direction,
                                   const PgReferenceLimits& limits, core::ResourcePlan& memory,
                                   PgFlatDirectionScratch* scratch) noexcept {
    return prepare_impl(patch, direction.patch, direction.coefficients_metres,
                        PgFlatGradientKind::Direction, limits, memory, scratch);
}

core::Result<PgFlatPlacement>
PgFlatPlacement::prepare_impl(const PgPreparedPatch& patch, PgPreparedPatchIdentity requested,
                              std::span<const Cartesian> values, PgFlatGradientKind kind,
                              const PgReferenceLimits& limits, core::ResourcePlan& memory,
                              PgFlatDirectionScratch* scratch) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {}, [&]() -> core::Result<PgFlatPlacement> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                const auto info = partition_take(patch.info());
                if (requested != info.identity)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto count = patch.reference_coordinates().size();
                if (values.size() != count)
                    partition_fail(core::FailureCode::InvalidInput);
                const auto& basis = *partition_take(patch.conditioning().reference_basis());
                const auto& rank = *partition_take(basis.rank());
                const auto source = partition_take(basis.source());
                const auto frame = partition_take(basis.frame());
                const auto graph = partition_take(source.graph.view());
                const auto& h = flat_thickness(source, graph, math);
                const auto axis = graph.n * 2;
                check_support(rank, count, axis, math);
                const auto cells = partition_mul(static_cast<std::uint64_t>(axis),
                                                 static_cast<std::uint64_t>(axis));
                const auto slots = partition_mul(cells, placement_slots);
                // Current and reference vectors, raw transform, cell outputs and arithmetic
                // temporaries.
                math.admit(
                    partition_add(partition_mul(3, partition_add(slots, partition_mul(3, count))),
                                  reference_live_rationals));
                const auto two = math.constant("2");
                const auto depth_scale = math.div(h, math.mul(two, frame.length_metres));
                const std::array scales{math.constant("1"), math.copy(depth_scale),
                                        math.div(math.square(depth_scale), two)};
                auto inverse = inverse_cell(frame, graph, h, index_value(math, 4 * graph.n), math);
                if (scratch && &scratch->memory_ != &memory)
                    partition_fail(core::FailureCode::InvalidInput);
                auto raw = scratch && scratch->raw_.size() == count
                               ? std::move(scratch->raw_)
                               : allocate<Cartesian>(math, count);
                auto placement = scratch && scratch->cells_.size() == slots
                                     ? std::move(scratch->cells_)
                                     : allocate<Cartesian>(math, slots);
                const auto half_thickness = math.div(h, two);
                auto chart_jacobian = math.mul(
                    math.mul(math.square(frame.length_metres), graph.width), half_thickness);
                uncondition_displacement(patch, values, raw.values(), kind, math);
                sum_basis(rank, raw.values(), axis, scales, placement.values(), math);
                if (scratch) {
                    for (auto& triple : raw.values())
                        triple = {};
                    scratch->raw_ = std::move(raw);
                }
                math.cancel();
                const auto rational_slots = partition_add(10, partition_mul(placement.size(), 3));
                return PgFlatPlacement{info.identity,
                                       kind,
                                       axis,
                                       std::move(inverse),
                                       std::move(chart_jacobian),
                                       std::move(placement),
                                       math.info(),
                                       rational_slots,
                                       memory};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

std::optional<PgFlatPlacement::DirectionParity>
PgFlatPlacement::centered_direction_parity(const PgPreparedPatch& patch,
                                           const PgFlatVolumeGradient& saved,
                                           ReferenceArithmetic& math) const {
    math.cancel();
    if (kind_ != PgFlatGradientKind::Direction || cells_.size() == 0)
        partition_fail(core::FailureCode::InvalidInput);
    if (partition_take(patch.info()).identity != patch_ || saved.patch != patch_)
        partition_fail(core::FailureCode::StaleGeneration);
    const auto& basis = *partition_take(patch.conditioning().reference_basis());
    const auto source = partition_take(basis.source());
    const auto domain = volume_domain(source.partition, saved.volume);
    if (domain.entry.triangle != saved.triangle || domain.layer.id != saved.layer)
        partition_fail(core::FailureCode::StaleGeneration);
    if (domain.layer.lower != math.neg(domain.layer.upper))
        return std::nullopt;
    const auto& rotation = partition_take(basis.frame()).rotation;
    unsigned normal = dimension;
    for (unsigned i = 0; i < dimension; ++i) {
        math.charge();
        if (rotation[dimension * i + 2].sign() == 0)
            continue;
        if (normal != dimension)
            return std::nullopt;
        normal = i;
    }
    if (normal == dimension)
        return std::nullopt;
    const auto measure = math.mul(math.mul(chart_jacobian_, domain.triangle.twice_area),
                                  math.sub(domain.layer.upper, domain.layer.lower));
    if (measure.sign() <= 0 || measure != saved.jacobian_cubic_metres)
        partition_fail(core::FailureCode::StaleGeneration);

    // Reflection negates both zeta and the normal vector component. Taking a
    // normal derivative flips the scalar parity and the derivative axis together.
    // Only a constant translation disappears under all three derivatives.
    DirectionParity result;
    const auto slot = cell_index(domain.cell, cell_axis_) * placement_slots;
    const auto cell = cells_.values().subspan(slot, placement_slots);
    for (unsigned depth = 0; depth <= depth_degree; ++depth) {
        visit_planar(field_bounds[depth], [&](unsigned u, unsigned v) {
            math.visit(1);
            if (u + v + depth == 0)
                return;
            const auto& coefficient = cell[placement_key(u, v, depth)];
            for (unsigned i = 0; i < dimension; ++i) {
                math.charge();
                if (coefficient[i].sign() == 0)
                    continue;
                if ((i == normal) != (depth % 2 != 0))
                    result.even = false;
                else
                    result.odd = false;
            }
        });
    }
    return result;
}

struct PgFlatGradientScratch::State {
    std::array<PlanarPowers<gradient_degree>, 2> powers;
    std::array<Tensor, gradient_slots> local;

    // Both transforms accumulate. Drop exact numbers even when a volume aborts.
    struct Reset {
        State& state;
        ~Reset() {
            for (auto& axis : state.powers)
                for (auto& row : axis)
                    for (auto& value : row)
                        value = {};
            for (auto& tensor : state.local)
                tensor = {};
        }
    };
};

PgFlatGradientScratch::PgFlatGradientScratch(core::ResourcePlan& memory) noexcept
    : memory_(memory) {}
PgFlatGradientScratch::~PgFlatGradientScratch() = default;

core::Result<PgFlatVolumeGradient>
PgFlatPlacement::gradient(const PgPreparedPatch& patch, core::Index volume,
                          const PgReferenceLimits& limits, core::ResourcePlan& memory,
                          PgFlatGradientScratch* scratchpad) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatVolumeGradient> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (cells_.size() == 0 || (scratchpad && &scratchpad->memory_ != &memory))
                    partition_fail(core::FailureCode::InvalidInput);
                if (partition_take(patch.info()).identity != patch_)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto& basis = *partition_take(patch.conditioning().reference_basis());
                const auto source = partition_take(basis.source());
                const auto domain = volume_domain(source.partition, volume);
                // Local and canonical output tensors, affine power tables and retained placement.
                constexpr std::uint64_t scratch = 2 * gradient_slots * components +
                                                  2 * (gradient_degree + 1) * plane_slots +
                                                  reference_live_rationals;
                math.admit(partition_add(scratch, partition_mul(cells_.size(), dimension)));
                const auto slot = cell_index(domain.cell, cell_axis_) * placement_slots;
                const auto cell = cells_.values().subspan(slot, placement_slots);
                // A constant displacement has zero derivative. Keep one planar
                // coefficient at each thickness degree for the parity check.
                const bool translation =
                    kind_ == PgFlatGradientKind::Placement &&
                    std::ranges::all_of(cell.subspan(1), [&](const Cartesian& coefficient) {
                        math.visit(1);
                        return zero(coefficient);
                    });
                auto output = allocate<PgFlatGradientTerm>(math, translation ? depth_degree + 1
                                                                             : gradient_slots);
                if (translation) {
                    for (unsigned d = 0; d <= depth_degree; ++d)
                        output.values()[d].depth = d;
                    auto terms = output.values();
                    auto& constant = terms[0].tensor;
                    for (unsigned axis = 0; axis < dimension; ++axis)
                        constant[std::size_t{4} * axis] = math.constant("1");
                } else {
                    const auto axis_scale = index_value(math, 2 * cell_axis_);
                    PgFlatGradientScratch temporary{memory};
                    auto& storage = scratchpad ? *scratchpad : temporary;
                    if (storage.state_.size() == 0)
                        storage.state_ = allocate<PgFlatGradientScratch::State>(math, 1);
                    auto& state = storage.state_.values().front();
                    const PgFlatGradientScratch::State::Reset reset{state};
                    fill_volume_powers<gradient_degree>(domain, axis_scale, math, state.powers);
                    const auto zeta = layer_powers(domain.layer, math);
                    differentiate(cell, inverse_, state.local, math);
                    canonicalize(state.local, state.powers[0], state.powers[1], zeta,
                                 output.values(), kind_, math);
                }
                math.cancel();
                auto measure = math.mul(math.mul(chart_jacobian_, domain.triangle.twice_area),
                                        math.sub(domain.layer.upper, domain.layer.lower));
                if (measure.sign() <= 0)
                    partition_fail(core::FailureCode::GeometryInvalid);
                return PgFlatVolumeGradient{patch_,
                                            volume,
                                            domain.entry.triangle,
                                            domain.layer.id,
                                            kind_,
                                            std::move(measure),
                                            std::move(output),
                                            math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

struct PgFlatMassScratch::State {
    std::array<PlanarPowers<placement_degree>, 2> powers;
    std::array<Cartesian, placement_slots> canonical, dual, local_dual;
    core::PlannedBuffer<Cartesian> raw;

    void reset(std::size_t count, ReferenceArithmetic& math) {
        if (count == 0)
            partition_fail(core::FailureCode::InvalidInput);
        if (raw.size() == 0) {
            raw = allocate<Cartesian>(math, count);
            return;
        }
        if (raw.size() != count)
            partition_fail(core::FailureCode::InvalidInput);
        // All transforms accumulate into initially zero coefficients.
        for (auto& axis : powers)
            for (auto& row : axis)
                for (auto& value : row)
                    value = {};
        for (auto* field : {&canonical, &dual, &local_dual})
            for (auto& row : *field)
                row = {};
        for (auto& row : raw.values())
            row = {};
    }
};

PgFlatMassScratch::PgFlatMassScratch(core::ResourcePlan& memory) noexcept : memory_(memory) {}
PgFlatMassScratch::~PgFlatMassScratch() = default;

core::Result<PgFlatOriginalMassAction>
PgFlatPlacement::mass_volume(const PgPreparedPatch& patch, core::Index volume, core::LayerId layer,
                             const R& density, const PgFlatMoments& moments,
                             const PgReferenceLimits& limits,
                             PgFlatMassScratch& storage) const noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatOriginalMassAction> {
            try {
                ReferenceArithmetic math{limits, storage.memory_};
                math.cancel();
                if (cells_.size() == 0 || kind_ != PgFlatGradientKind::Direction ||
                    density.sign() <= 0 ||
                    moments.plane().size() < triangle_size(2 * placement_degree) ||
                    moments.depth().size() <= std::size_t{2} * depth_degree)
                    partition_fail(core::FailureCode::InvalidInput);
                if (partition_take(patch.info()).identity != patch_)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto& basis = *partition_take(patch.conditioning().reference_basis());
                const auto& rank = *partition_take(basis.rank());
                const auto source = partition_take(basis.source());
                const auto domain = volume_domain(source.partition, volume);
                if (domain.layer.id != layer)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto count = patch.reference_coordinates().size();
                constexpr auto scratch =
                    3 * dimension * placement_slots +
                    2 * (placement_degree + 1) * triangle_size(placement_degree) +
                    reference_live_rationals;
                const auto retained = partition_add(rational_slots(), 1 + moments.plane().size() +
                                                                          moments.depth().size());
                math.admit(partition_add(partition_add(scratch, retained),
                                         partition_mul(std::uint64_t{2} * dimension, count)));
                const auto width = math.sub(domain.layer.upper, domain.layer.lower);
                const auto measure =
                    math.mul(math.mul(chart_jacobian_, domain.triangle.twice_area), width);
                if (measure.sign() <= 0)
                    partition_fail(core::FailureCode::GeometryInvalid);
                const auto density_measure = math.mul(density, measure);
                if (storage.state_.size() == 0)
                    storage.state_ = allocate<PgFlatMassScratch::State>(math, 1);
                auto& state = storage.state_.values().front();
                state.reset(count, math);
                fill_volume_powers<placement_degree>(domain, index_value(math, 2 * cell_axis_),
                                                     math, state.powers);
                const auto zeta = layer_powers(domain.layer, math);
                const auto frame = partition_take(basis.frame());
                const auto thickness = partition_take(source.partition.thickness()).values;
                const auto two = math.constant("2");
                const auto h = math.div(thickness.front(), math.mul(two, frame.length_metres));
                const std::array scales{math.constant("1"), math.copy(h),
                                        math.div(math.square(h), two)};
                const auto offset = cell_index(domain.cell, cell_axis_) * placement_slots;
                mass_cell_dual(cells_.values().subspan(offset, placement_slots), state.powers[0],
                               state.powers[1], zeta, moments, density_measure, scales,
                               state.canonical, state.dual, state.local_dual, math);
                raw_rows(rank, domain.cell, state.local_dual, state.raw.values(), math);
                auto result = allocate<Cartesian>(math, count);
                condition_force(patch.conditioning(), state.raw.values(), result.values(), math);
                auto mass = math.mul(math.mul(density_measure, moments.plane().front()),
                                     moments.depth().front());
                math.cancel();
                return PgFlatOriginalMassAction{patch_, std::move(mass), std::move(result),
                                                math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

void verify_pg_flat_gradient_domain(const PgPreparedPatch& patch,
                                    const PgFlatVolumeGradient& gradient,
                                    ReferenceArithmetic& math) {
    const auto domain = placement_domain(patch, gradient, math);
    require_measure(domain, gradient, math.constant("2"), math);
}

core::Result<core::PlannedBuffer<PgCartesianExactPosition>>
scatter_pg_flat_gradient(const PgPreparedPatch& patch, const PgFlatVolumeGradient& gradient,
                         std::span<const PgFlatGradientDual> dual, const PgReferenceLimits& limits,
                         core::ResourcePlan& memory, PgReferenceCallInfo& spent,
                         PgFlatActionScratch* scratch) noexcept {
    ReferenceArithmetic math{limits, memory};
    auto outcome = core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<core::PlannedBuffer<PgCartesianExactPosition>> {
            try {
                math.cancel();
                if (dual.size() != gradient_slots || (scratch && &scratch->memory != &memory))
                    partition_fail(core::FailureCode::InvalidInput);
                // The fixed-size cell array is overwritten before any input is read.
                if (scratch && scratch->cell_dual.size() != 0) {
                    const auto cells = scratch->cell_dual.values();
                    if (cells.size() != gradient_slots || cells.data() == dual.data())
                        partition_fail(core::FailureCode::InvalidInput);
                }
                const auto owned_domain = placement_domain(patch, gradient, math);
                const auto& [rank, graph, frame, domain, thickness, count] = owned_domain;
                constexpr std::uint64_t live =
                    2 * gradient_slots * components + 2 * (gradient_degree + 1) * plane_slots +
                    dimension * placement_slots + reference_live_rationals;
                math.admit(partition_add(live, partition_mul(std::uint64_t{2} * dimension, count)));
                const auto axis_scale = index_value(math, 4 * graph.n);
                const auto powers = planar_volume_powers(domain, axis_scale, math);
                const auto zeta = layer_powers(domain.layer, math);
                PgFlatActionScratch temporary{memory};
                auto& work = scratch ? *scratch : temporary;
                const PullbackRows local{work.cell_dual, gradient_slots, math};
                pull_cell_dual(dual, powers.values()[0], powers.values()[1], zeta,
                               work.cell_dual.values().first(gradient_slots), math);

                const auto two = math.constant("2");
                require_measure(owned_domain, gradient, two, math);
                const auto h = math.div(thickness, math.mul(two, frame.length_metres));
                const std::array scales{math.constant("1"), math.copy(h),
                                        math.div(math.square(h), two)};
                const auto inverse = inverse_cell(frame, graph, thickness, axis_scale, math);
                const PullbackRows shapes{work.shape_dual, placement_slots, math};
                pull_shape_dual(work.cell_dual.values().first(gradient_slots), inverse, scales,
                                work.shape_dual.values().first(placement_slots), math);
                const PullbackRows raw{work.raw_force, count, math};
                raw_rows(rank, domain.cell, work.shape_dual.values().first(placement_slots),
                         work.raw_force.values().first(count), math);
                auto result = allocate<Cartesian>(math, count);
                condition_force(patch.conditioning(), work.raw_force.values().first(count),
                                result.values(), math);
                return result;
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
    spent = math.info();
    return outcome;
}

PgFlatOriginalBasisVolume::PgFlatOriginalBasisVolume(const PgFlatVolumeGradient& f,
                                                     core::Index order, R&& measure,
                                                     core::PlannedBuffer<core::Index>&& columns,
                                                     core::PlannedBuffer<BasisRow>&& coefficients,
                                                     std::uint64_t coefficient_count,
                                                     PgReferenceCallInfo work) noexcept
    : patch_(f.patch),
      volume_(f.volume),
      triangle_(f.triangle),
      native_order_(order),
      layer_(f.layer),
      measure_(std::move(measure)),
      columns_(std::move(columns)),
      coefficients_(std::move(coefficients)),
      coefficient_count_(coefficient_count),
      work_(work) {}

core::Result<std::span<const PgFlatScalarGradientTerm>>
PgFlatOriginalBasisVolume::gradient(std::size_t ordinal) const& noexcept {
    if (ordinal >= columns_.size())
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    return coefficients_.values()[ordinal].values();
}

struct PgFlatOriginalBasisWorkspace::State {
    core::ResourcePlan* memory = nullptr;
    core::PlannedBuffer<Cartesian> work;
    core::PlannedBuffer<IntegerGradient> units;
    core::PlannedBuffer<FlatBasisRow> raw, output;
    core::PlannedBuffer<core::Index> ids;
    const FlatBasisRow* checked_out = nullptr;
};

core::Result<void>
PgFlatOriginalBasisVolume::recycle(PgFlatOriginalBasisWorkspace& workspace) && noexcept {
    if (workspace.state_.size() != 1 || coefficients_.size() == 0)
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    auto& state = workspace.state_.values().front();
    if (state.checked_out != coefficients_.values().data())
        return std::unexpected(core::Failure{core::FailureCode::InvalidInput, operation});
    for (auto& row : coefficients_.values()) {
        for (auto& term : row.storage.values().first(row.used))
            for (auto& component : term.physical)
                ExactFactory::retire(component);
        row.used = 0;
    }
    state.output = std::move(coefficients_);
    state.ids = std::move(columns_);
    state.checked_out = nullptr;
    coefficient_count_ = 0;
    return {};
}

PgFlatOriginalBasisWorkspace::PgFlatOriginalBasisWorkspace(
    core::PlannedBuffer<State> state) noexcept
    : state_(std::move(state)) {}
PgFlatOriginalBasisWorkspace::PgFlatOriginalBasisWorkspace(
    PgFlatOriginalBasisWorkspace&&) noexcept = default;
PgFlatOriginalBasisWorkspace&
PgFlatOriginalBasisWorkspace::operator=(PgFlatOriginalBasisWorkspace&&) noexcept = default;
PgFlatOriginalBasisWorkspace::~PgFlatOriginalBasisWorkspace() = default;

core::Result<PgFlatOriginalBasisWorkspace>
PgFlatOriginalBasisWorkspace::prepare(const PgReferenceLimits& limits,
                                      core::ResourcePlan& memory) noexcept {
    return core::guard_entry(operation, core::FailureCode::InvalidInput, {},
                             [&]() -> core::Result<PgFlatOriginalBasisWorkspace> {
                                 try {
                                     ReferenceArithmetic math{limits, memory};
                                     math.cancel();
                                     auto state = allocate<State>(math, 1);
                                     state.values().front().memory = &memory;
                                     state.values().front().work =
                                         allocate<Cartesian>(math, gradient_slots);
                                     math.cancel();
                                     return PgFlatOriginalBasisWorkspace{std::move(state)};
                                 } catch (const PartitionAbort& error) {
                                     return std::unexpected(error.failure);
                                 }
                             });
}

core::Result<PgFlatOriginalBasisVolume> PgFlatOriginalBasisVolume::prepare(
    const PgPreparedPatch& patch, const PgFlatVolumeGradient& placement,
    std::span<const core::Index> columns, const PgReferenceLimits& limits,
    core::ResourcePlan& memory) noexcept {
    return prepare(patch, placement, columns, limits, memory, nullptr);
}

core::Result<PgFlatOriginalBasisVolume> PgFlatOriginalBasisVolume::prepare(
    const PgPreparedPatch& patch, const PgFlatVolumeGradient& placement,
    std::span<const core::Index> columns, const PgReferenceLimits& limits,
    core::ResourcePlan& memory, PgFlatOriginalBasisWorkspace* workspace) noexcept {
    return core::guard_entry(
        operation, core::FailureCode::InvalidInput, {},
        [&]() -> core::Result<PgFlatOriginalBasisVolume> {
            try {
                ReferenceArithmetic math{limits, memory};
                math.cancel();
                if (placement.kind != PgFlatGradientKind::Placement || columns.empty())
                    partition_fail(core::FailureCode::InvalidInput);
                if (partition_take(patch.info()).identity != placement.patch)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto count = patch.reference_coordinates().size();
                core::Index previous = -1;
                for (const auto index : columns) {
                    math.visit(1);
                    if (index <= previous || !std::cmp_less(index, count))
                        partition_fail(core::FailureCode::InvalidInput);
                    previous = index;
                }

                const auto& conditioning = patch.conditioning();
                const auto& basis = *partition_take(conditioning.reference_basis());
                const auto& rank = *partition_take(basis.rank());
                const auto source = partition_take(basis.source());
                const auto graph = partition_take(source.graph.view());
                const auto frame = partition_take(basis.frame());
                const auto domain = volume_domain(source.partition, placement.volume);
                if (domain.entry.triangle != placement.triangle ||
                    domain.layer.id != placement.layer)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto& thickness = flat_thickness(source, graph, math);
                check_support(rank, count, graph.n * 2, math);
                const auto admit_rows = [&](std::uint64_t retained_terms) {
                    constexpr std::uint64_t scratch = 2 * (gradient_degree + 1) * plane_slots +
                                                      dimension * gradient_slots +
                                                      9 * gradient_slots + reference_live_rationals;
                    math.leaf_limits = limits.algebra;
                    math.admit(partition_add(scratch, partition_mul(dimension, retained_terms)));
                };
                admit_rows(0);
                const auto two = math.constant("2");
                const auto half = math.div(thickness, two);
                const auto chart =
                    math.mul(math.mul(math.square(frame.length_metres), graph.width), half);
                auto measure = math.mul(math.mul(chart, domain.triangle.twice_area),
                                        math.sub(domain.layer.upper, domain.layer.lower));
                if (measure != placement.jacobian_cubic_metres || measure.sign() <= 0)
                    partition_fail(core::FailureCode::StaleGeneration);
                const auto axis = index_value(math, 4 * graph.n);
                const auto powers = planar_volume_powers(domain, axis, math);
                const auto zeta = layer_powers(domain.layer, math);
                const auto inverse = inverse_cell(frame, graph, thickness, axis, math);
                const auto depth_scale = math.div(half, frame.length_metres);
                const std::array scale{math.constant("1"), math.copy(depth_scale),
                                       math.div(math.square(depth_scale), two)};

                if (workspace && (workspace->state_.size() != 1 ||
                                  workspace->state_.values().front().memory != &memory))
                    partition_fail(core::FailureCode::InvalidInput);
                std::optional<PgFlatOriginalBasisWorkspace::State> local;
                auto& state = workspace ? workspace->state_.values().front() : local.emplace();
                if (!workspace)
                    state.work = allocate<Cartesian>(math, gradient_slots);
                struct Reset {
                    PgFlatOriginalBasisWorkspace::State& state;
                    ~Reset() {
                        for (auto& cell : state.work.values())
                            cell = {};
                        for (auto& cell : state.units.values())
                            cell = {};
                        for (auto& row : state.raw.values())
                            row.clear();
                        for (auto& row : state.output.values())
                            row.clear();
                    }
                };
                const Reset reset{state};
                const auto raw_count = partition_add(static_cast<std::uint64_t>(columns.back()), 1);
                auto& raw = state.raw;
                if (raw.size() != raw_count)
                    raw = allocate<FlatBasisRow>(math, raw_count);
                std::uint64_t raw_terms = 0;
                for (std::size_t i = 0; i < raw.size(); ++i) {
                    math.visit(1);
                    admit_rows(raw_terms);
                    raw_basis_gradient(rank, {partition_index(i)}, domain.cell, scale, inverse,
                                       powers.values()[0], powers.values()[1], zeta,
                                       state.work.values(), math);
                    auto& saved = raw.values()[i];
                    retain_basis_row(saved, state.work.values(), math);
                    raw_terms = partition_add(raw_terms, saved.used);
                }
                admit_rows(raw_terms);
                const auto grid = basis_gradient_grid(conditioning, columns, raw.values(), math,
                                                      state.units.size() != 0);
                if (grid && state.units.size() == 0)
                    state.units = allocate<IntegerGradient>(math, gradient_slots);
                auto& ids = state.ids;
                auto& output = state.output;
                if (ids.size() != columns.size())
                    ids = allocate<core::Index>(math, columns.size());
                if (output.size() != columns.size())
                    output = allocate<FlatBasisRow>(math, columns.size());
                std::uint64_t output_terms = 0;
                for (std::size_t i = 0; i < columns.size(); ++i) {
                    math.visit(1);
                    admit_rows(partition_add(raw_terms, output_terms));
                    const auto column = columns[i];
                    if (grid)
                        accumulate_conditioned_grid(
                            PgComposedBasis::transform_column(conditioning, {column}), *grid,
                            raw.values(), state.units.values(), state.work.values(),
                            output.values()[i].storage.values(), math);
                    else
                        accumulate_conditioned(
                            conditioning, column,
                            raw.values().first(static_cast<std::size_t>(column) + 1),
                            state.work.values(), math);
                    ids.values()[i] = column;
                    auto& saved = output.values()[i];
                    retain_basis_row(saved, state.work.values(), math);
                    output_terms = partition_add(output_terms, saved.used);
                }
                math.cancel();
                const auto order = partition_index(partition_mul(count, dimension));
                state.checked_out = output.values().data();
                return PgFlatOriginalBasisVolume{
                    placement,         order,        std::move(measure), std::move(ids),
                    std::move(output), output_terms, math.info()};
            } catch (const PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace uvlas::structure::detail
