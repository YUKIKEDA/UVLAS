#include "case_pg_lateral_traction.hpp"

#include "io/si_case_detail.hpp"
#include "pg_aero_attachment.hpp"
#include "structure/pg_material_grid.hpp"
#include "structure/pg_reference_domain.hpp"
#include "structure/pg_reference_projection.hpp"
#include "structure/pg_trace_polynomial.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace s = io::schema;
using core::FailureCode;
using namespace pg::detail;
using R = pg::ExactRational;
using Bound = pg::PgMaterialEnclosure;
constexpr auto operation = core::Operation::PrepareModel;

void limit(std::uint64_t count, std::uint64_t maximum) {
    if (count > maximum)
        partition_fail(FailureCode::ResourceExceeded);
}

template <class T>
auto allocate(ReferenceArithmetic& math, std::uint64_t count) {
    math.visit(count);
    return partition_take(math.plan.allocate<T>(partition_index(count), operation));
}

struct Selection {
    std::uint64_t id{};
    std::uint64_t boundary{};
    core::Index first{}, count{};
};

struct Atom {
    core::Index segment{}, edge{};
    bool canonical_direction{};
    R lower, upper;
};

struct BoundaryView {
    std::span<const pg::PgPartitionPoint> vertices, original;
    std::span<const pg::PgPartitionEdge> edges;
    std::span<const pg::PgPartitionEdgeTrace> traces;
    std::span<const pg::PgPartitionSource> sources;
    std::span<const pg::PgPartitionBoundaryRecord> names;
    std::span<const pg::PgPartitionLateralFace> faces;
    std::span<const pg::PgPartitionOwnedLayer> layers;
};

BoundaryView boundary_view(const pg::PgPreparedPatch& patch) {
    const auto basis = partition_take(patch.conditioning().reference_basis());
    const auto& partition = partition_take(basis->source()).partition;
    return {partition_take(partition.vertices()),      partition_take(partition.source_points()),
            partition_take(partition.edges()),         partition_take(partition.edge_traces()),
            partition_take(partition.sources()),       partition_take(partition.boundaries()),
            partition_take(partition.lateral_faces()), partition_take(partition.layers())};
}

template <class Visit>
void visit_loads(const s::Shell& shell, decltype(s::AnalysisStatic::loads) analysis_loads,
                 ReferenceArithmetic& math, Visit visit) {
    const auto visit_list = [&](const auto& list, bool member) {
        for (core::Index i = 0; std::cmp_less(i, list.size()); ++i) {
            math.visit(1);
            const auto entry = partition_take(list.at(i)).record();
            const auto* traction = std::get_if<s::LoadTraction>(&entry);
            if (traction == nullptr)
                continue;
            const auto target = traction->region.record().target.record();
            const bool selected =
                target.kind.selected() == decltype(target.kind.selected())::ItemShell &&
                target.id.unsigned_value() == shell.id.unsigned_value();
            if (member || selected)
                visit(*traction, selected);
        }
    };
    visit_list(shell.loads, true);
    visit_list(analysis_loads, false);
}

template <class Field>
R read_quantity(const io::SiCase& source, Field value, io::SchemaDimension units,
                ReferenceArithmetic& math) {
    math.charge();
    const auto recipe = partition_take(source.quantity(value)).recipe;
    if (recipe.dimensions.exponents != units.exponents || recipe.pi_power != 0)
        partition_fail(FailureCode::InvalidInput);
    return partition_take(io::materialize_rational(recipe, math.leaf_limits, math.plan));
}

R traction_multiplier(const io::SiCase& source, decltype(s::LoadTraction::multiplier) field,
                      const R* instant, ReferenceArithmetic& math) {
    constexpr io::SchemaDimension seconds{{0, 0, 1, 0}}, dimensionless{{0, 0, 0, 0}};
    const auto time = field.record();
    if (const auto* constant = std::get_if<s::TimeSeriesConstant>(&time)) {
        if (constant->value.size() != 1)
            partition_fail(FailureCode::InvalidInput);
        return read_quantity(source, partition_take(constant->value.at(0)), dimensionless, math);
    }
    const auto* polynomial = std::get_if<s::TimeSeriesPolynomial>(&time);
    if (instant == nullptr || polynomial == nullptr)
        partition_fail(FailureCode::Unsupported);
    if (polynomial->domain.size() != 2 || polynomial->coefficients.size() == 0)
        partition_fail(FailureCode::InvalidInput);
    const auto begin =
        read_quantity(source, partition_take(polynomial->domain.at(0)), seconds, math);
    const auto end = read_quantity(source, partition_take(polynomial->domain.at(1)), seconds, math);
    const auto origin = read_quantity(source, polynomial->origin, seconds, math);
    const auto scale = read_quantity(source, polynomial->scale, seconds, math);
    if (scale.sign() <= 0 || math.compare(begin, end) >= 0 || math.compare(*instant, begin) < 0 ||
        math.compare(*instant, end) >= 0)
        partition_fail(FailureCode::InvalidInput);

    const auto x = math.div(math.sub(*instant, origin), scale);
    R multiplier;
    for (auto i = partition_index(polynomial->coefficients.size()); i > 0; --i) {
        math.visit(1);
        const auto coefficients = partition_take(polynomial->coefficients.at(i - 1));
        if (coefficients.size() != 1)
            partition_fail(FailureCode::InvalidInput);
        const auto coefficient =
            read_quantity(source, partition_take(coefficients.at(0)), dimensionless, math);
        multiplier = math.add(math.mul(multiplier, x), coefficient);
    }
    return multiplier;
}

std::array<R, 3> world_traction(const io::SiCase& source, const s::LoadTraction& traction,
                                const R* instant, ReferenceArithmetic& math) {
    const auto spatial = traction.spatial.record();
    const auto* vector = std::get_if<s::ReferenceFieldConstant>(&spatial);
    if (traction.area.selected() != decltype(traction.area.selected())::ItemReference ||
        traction.frame.selected() != decltype(traction.frame.selected())::ItemWorld ||
        vector == nullptr)
        partition_fail(FailureCode::Unsupported);
    if (vector->value.size() != 3)
        partition_fail(FailureCode::InvalidInput);
    constexpr io::SchemaDimension pressure{{-1, 1, -2, 0}};
    const auto scale = traction_multiplier(source, traction.multiplier, instant, math);
    std::array<R, 3> result;
    for (core::Index i = 0; i < 3; ++i)
        result[static_cast<std::size_t>(i)] = math.mul(
            scale, read_quantity(source, partition_take(vector->value.at(i)), pressure, math));
    return result;
}

void validate_rule(std::span<const pg::PgLineQuadratureNode> nodes, const R& one,
                   ReferenceArithmetic& math) {
    if (nodes.empty())
        partition_fail(FailureCode::InvalidInput);
    R sum;
    const R* previous = nullptr;
    for (const auto& node : nodes) {
        math.visit(1);
        if (node.coordinate.sign() < 0 || math.compare(node.coordinate, one) > 0 ||
            node.weight.sign() <= 0 ||
            (previous != nullptr && math.compare(*previous, node.coordinate) >= 0))
            partition_fail(FailureCode::InvalidInput);
        sum = math.add(sum, node.weight);
        previous = &node.coordinate;
    }
    if (math.compare(sum, one) != 0)
        partition_fail(FailureCode::InvalidInput);
}

const pg::PgPartitionNamedSource* named(const BoundaryView& view,
                                        const pg::PgPartitionEdgeTrace& trace, core::Index id) {
    const auto& source = reference_at(view.sources, trace.source);
    const auto* name = std::get_if<pg::PgPartitionNamedSource>(&source.descriptor);
    return name != nullptr && name->boundary == id ? name : nullptr;
}

std::uint64_t count_atoms(const BoundaryView& view, core::Index id, ReferenceArithmetic& math) {
    std::uint64_t count = 0;
    for (const auto& trace : view.traces) {
        math.visit(1);
        if (named(view, trace, id) != nullptr)
            ++count;
    }
    if (count == 0)
        partition_fail(FailureCode::GeometryInvalid);
    return count;
}

Atom locate_atom(const BoundaryView& view, const pg::PgPartitionBoundaryRecord& record,
                 const pg::PgPartitionNamedSource& name, const pg::PgPartitionEdgeTrace& trace,
                 ReferenceArithmetic& math) {
    if (name.segment < 0 || name.segment >= record.point_count - 1)
        partition_fail(FailureCode::GeometryInvalid);
    const auto& edge = reference_at(view.edges, trace.edge);
    if (!edge.external || edge.left.has_value() == edge.right.has_value())
        partition_fail(FailureCode::GeometryInvalid);
    const auto& start = reference_at(view.original, record.first_point + name.segment);
    const auto& stop = reference_at(view.original, record.first_point + name.segment + 1);
    const auto& first = reference_at(view.vertices, edge.vertices[0]);
    const auto& last = reference_at(view.vertices, edge.vertices[1]);
    const bool use_s = math.compare(start.s, stop.s) != 0;
    const auto coordinate = [&](const auto& point) -> const R& {
        return use_s ? point.s : point.t;
    };
    const auto span = math.sub(coordinate(stop), coordinate(start));
    if (span.sign() == 0)
        partition_fail(FailureCode::GeometryInvalid);
    auto x = math.div(math.sub(coordinate(first), coordinate(start)), span);
    auto y = math.div(math.sub(coordinate(last), coordinate(start)), span);
    const auto orientation = math.compare(x, y);
    if (orientation == 0 || (orientation < 0) != trace.canonical_direction)
        partition_fail(FailureCode::GeometryInvalid);
    if (orientation > 0)
        std::swap(x, y);
    return {name.segment, trace.edge, trace.canonical_direction, std::move(x), std::move(y)};
}

void prepare_atoms(const BoundaryView& view, core::Index id, std::span<Atom> atoms,
                   std::span<std::uint8_t> seen, const R& one, ReferenceArithmetic& math,
                   CasePgLateralTractionDiagnostic& where) {
    const auto& record = reference_at(view.names, id);
    std::size_t i = 0;
    for (const auto& trace : view.traces) {
        math.visit(1);
        if (const auto* segment = named(view, trace, id)) {
            where.segment = segment->segment;
            where.atom = trace.edge;
            // This also rejects positive overlap between different original segments in one Load.
            auto& used = seen[static_cast<std::size_t>(trace.edge)];
            if (used != 0)
                partition_fail(FailureCode::GeometryInvalid);
            used = 1;
            atoms[i++] = locate_atom(view, record, *segment, trace, math);
        }
    }
    std::ranges::sort(atoms, [&](const auto& a, const auto& b) {
        math.visit(1);
        if (a.segment != b.segment)
            return a.segment < b.segment;
        const auto order = math.compare(a.lower, b.lower);
        return order == 0 ? a.edge < b.edge : order < 0;
    });
    std::size_t cursor = 0;
    const R zero;
    where.atom.reset();
    for (core::Index segment = 0; segment < record.point_count - 1; ++segment) {
        math.visit(1);
        where.segment = segment;
        const R* endpoint = &zero;
        while (cursor < atoms.size() && atoms[cursor].segment == segment) {
            const auto& atom = atoms[cursor++];
            where.atom = atom.edge;
            if (math.compare(*endpoint, atom.lower) != 0)
                partition_fail(FailureCode::GeometryInvalid);
            endpoint = &atom.upper;
            seen[static_cast<std::size_t>(atom.edge)] = 0;
        }
        if (math.compare(*endpoint, one) != 0)
            partition_fail(FailureCode::GeometryInvalid);
        where.atom.reset();
    }
    if (cursor != atoms.size())
        partition_fail(FailureCode::GeometryInvalid);
    where.segment.reset();
}

std::span<const pg::PgPartitionLateralFace> atom_faces(const BoundaryView& view, const Atom& atom,
                                                       ReferenceArithmetic& math) {
    // The partition stores physical faces in edge order, with contiguous layers.
    const auto first = std::ranges::lower_bound(
        view.faces, atom.edge,
        [&](core::Index a, core::Index b) {
            math.visit(1);
            return a < b;
        },
        &pg::PgPartitionLateralFace::edge);
    const auto offset = static_cast<std::size_t>(first - view.faces.begin());
    if (view.faces.size() - offset < view.layers.size())
        partition_fail(FailureCode::GeometryInvalid);
    const auto end = offset + view.layers.size();
    if (end < view.faces.size() && view.faces[end].edge == atom.edge)
        partition_fail(FailureCode::GeometryInvalid);
    return view.faces.subspan(offset, view.layers.size());
}

pg::PgReferenceLimits remaining(const ReferenceArithmetic& math, std::uint64_t held_rationals) {
    auto limits = math.limits;
    limits.maximum_scalar_operations -= math.scalar_operations;
    limits.maximum_partition_visits -= math.partition_visits;
    math.reserve_nested_rationals(limits.algebra, held_rationals);
    return limits;
}

template <class Comparator>
Bound two_word_bound(const Comparator& comparator, const R& base) {
    auto& math = comparator.math;
    const auto high = reference_binary64(math, pg_round_word(comparator, base));
    const auto residual = math.sub(base, high);
    if (comparator.compare(residual, {}) == 0)
        return {math.copy(high), math.copy(high)};
    const auto low = pg_round_word(comparator, residual);
    const auto low_exact = reference_binary64(math, low);
    auto middle = math.add(high, low_exact);
    const auto sign = comparator.compare(residual, low_exact);
    if (sign == 0)
        return {math.copy(middle), std::move(middle)};
    auto endpoint = math.add(
        high, reference_binary64(
                  math, std::nextafter(low, sign * std::numeric_limits<double>::infinity())));
    return sign < 0 ? Bound{std::move(endpoint), std::move(middle)}
                    : Bound{std::move(middle), std::move(endpoint)};
}

Bound positive_root(const pg::PgReferenceScalar& square, const R& g, FailureCode nonpositive,
                    ReferenceArithmetic& math) {
    const auto sign = square.radical.sign();
    const auto squared_term = sign == 0 ? R{} : math.mul(g, math.square(square.radical));
    const PgProjectionComparator squared{math, squared_term, sign};
    if (squared.compare(square.rational, {}) <= 0)
        partition_fail(nonpositive);
    const PgPositiveRootComparator root{math, squared, square.rational};
    auto result = two_word_bound(root, {});
    if (result.lower.sign() <= 0)
        partition_fail(FailureCode::PrecisionUnresolved);
    return result;
}

Bound scaled_shape(const pg::PgReferenceScalar& shape, const Bound& root_g, const R& weight,
                   ReferenceArithmetic& math) {
    auto rational = math.mul(shape.rational, weight);
    if (shape.radical.sign() == 0)
        return {math.copy(rational), std::move(rational)};
    const auto radical = math.mul(shape.radical, weight);
    const bool negative = radical.sign() < 0;
    return {math.add(rational, math.mul(radical, negative ? root_g.upper : root_g.lower)),
            math.add(rational, math.mul(radical, negative ? root_g.lower : root_g.upper))};
}

bool flat_constant_thickness(const pg::PgPreparedPatch& patch, ReferenceArithmetic& math) {
    const auto* basis = partition_take(patch.conditioning().reference_basis());
    const auto source = partition_take(basis->source());
    if (!partition_take(source.graph.view()).height.terms().empty())
        return false;
    const auto thickness = partition_take(source.partition.thickness()).values;
    return !thickness.empty() && std::ranges::all_of(thickness, [&](const auto& value) {
        math.visit(1);
        return value == thickness.front();
    });
}

std::optional<R> exact_positive_root(const R& square, ReferenceArithmetic& math) {
    if (square.sign() <= 0)
        partition_fail(FailureCode::GeometryInvalid);
    const auto width = std::max(square.numerator_bits(), square.denominator_bits());
    // Allow headroom for the integer Newton starting value and the square of
    // its rounded root. If the optional exact path is too wide, use the
    // existing bounded projection route.
    constexpr auto capacity = std::numeric_limits<RankWide>::digits;
    if (partition_add(width, 2) > static_cast<std::uint64_t>(capacity) ||
        partition_add(width, 2) > math.leaf_limits.maximum_work_bits)
        return {};
    const auto limb_bits = std::numeric_limits<RankWord>::digits;
    math.charge(2 + square.numerator_bits() / limb_bits + square.denominator_bits() / limb_bits);
    const auto fraction = rank_fraction<RankWide>(square);
    const auto numerator = conditioning_root(math, fraction.numerator);
    if (rank_product(math, numerator, numerator) != fraction.numerator)
        return {};
    const auto denominator = conditioning_root(math, fraction.denominator);
    if (rank_product(math, denominator, denominator) != fraction.denominator)
        return {};
    math.charge();
    return rank_exact(RankFraction<RankWide>{numerator, denominator}, math.leaf_limits, math.plan);
}

void append_exact_force(Bound& sum, const R& coefficient, const R& pascals,
                        ReferenceArithmetic& math) {
    if (coefficient.sign() == 0 || pascals.sign() == 0)
        return;
    const auto force = math.mul(coefficient, pascals);
    const bool point = sum.lower == sum.upper;
    sum.lower = math.add(sum.lower, force);
    sum.upper = point ? math.copy(sum.lower) : math.add(sum.upper, force);
}

using EdgeMoments = std::array<R, *std::ranges::max_element(pg_trace_field_slots)>;

void accumulate_face_moments(std::span<const CasePgLateralTractionPoint> points, EdgeMoments& edge,
                             std::array<R, 3>& depth, const pg::PgTraceDepth& layer,
                             ReferenceArithmetic& math) {
    const auto interval = math.sub(layer.upper_first, layer.lower_first);
    for (std::size_t first = 0; first < points.size();) {
        std::size_t last = first;
        const auto& along = points[first].face_along;
        R weight;
        do {
            math.visit(1);
            const auto& point = points[last++];
            weight = math.add(weight, point.weight);
            if (first == 0) {
                const auto z = math.add(layer.lower_first, math.mul(interval, point.depth));
                const auto weighted_z = math.mul(point.weight, z);
                depth[1] = math.add(depth[1], weighted_z);
                depth[2] = math.add(depth[2], math.mul(weighted_z, z));
            }
        } while (last < points.size() && math.compare(points[last].face_along, along) == 0);
        if (first == 0) {
            // The tensor weights contain the same edge weight throughout
            // this group, and the original depth weights sum to one.
            depth[1] = math.div(depth[1], weight);
            depth[2] = math.div(depth[2], weight);
        }
        auto weighted_power = std::move(weight);
        for (std::size_t power = 0; power < edge.size(); ++power) {
            edge[power] = math.add(edge[power], weighted_power);
            if (power + 1 < edge.size())
                weighted_power = math.mul(weighted_power, along);
        }
        first = last;
    }
}

bool accumulate_flat_face(const pg::PgPreparedPatch& patch, const BoundaryView& view,
                          std::span<const CasePgLateralTractionPoint> points,
                          const std::array<R, 3>& pascals, const R& one,
                          std::span<pg::PgShellCartesianEnclosure> force,
                          std::uint64_t nested_payload, ReferenceArithmetic& math) {
    const auto& point = points.front();
    const auto& face = reference_at(view.faces, point.face);
    const auto* basis = partition_take(patch.conditioning().reference_basis());
    const auto exact_area = [&]() -> std::optional<R> {
        const auto reference = partition_take(basis->evaluate_geometry(
            pg::PgReferenceLateralPoint{point.face, point.face_along, point.depth},
            remaining(math, nested_payload), math.plan));
        math.visit(reference.call_info.partition_visits);
        math.charge(reference.call_info.scalar_operations);
        const auto* lateral = std::get_if<pg::PgReferenceLateralMeasure>(&reference.measure);
        if (lateral == nullptr || reference.layer != point.layer)
            partition_fail(FailureCode::StaleGeneration);
        if (reference.g != one)
            return {};
        const auto& square = lateral->area.squared_norm;
        return exact_positive_root(math.add(square.rational, square.radical), math);
    }();
    if (!exact_area)
        return false;

    const R zero;
    const std::array span{pg::PgTraceEdgeSpan{face.edge, zero, one,
                                              face.canonical_direction ? zero : one,
                                              face.canonical_direction ? one : zero, face.layer}};
    core::Workspace workspace{core::PlannedBuffer<std::byte>{}};
    const auto identity = partition_take(patch.info()).identity;
    const auto trace = partition_take(
        pg::PgFullTrace::prepare_support(patch, span, identity, patch.reference_coordinates(),
                                         {remaining(math, partition_add(nested_payload, 3)),
                                          partition_mul(pg_trace_row_count, force.size())},
                                         workspace, math.plan));
    const auto info = partition_take(trace.info());
    math.visit(info.preparation.partition_visits);
    math.charge(info.preparation.scalar_operations);
    const auto& layer = trace.overlaps().front().left_depth;
    EdgeMoments edge;
    const auto trace_values =
        partition_add(info.nonzeros, partition_add(partition_mul(info.original_rows, 4),
                                                   partition_mul(info.overlaps, 12)));
    const auto leaf_limits = math.leaf_limits;
    math.leaf_limits = math.limits.algebra;
    // Include the retained exact trace, both moment vectors and scalar temporaries.
    math.admit(partition_add(nested_payload, partition_add(trace_values, edge.size() + 3 + 16)));
    std::array<R, 3> depth{math.constant("1"), {}, {}};
    accumulate_face_moments(points, edge, depth, layer, math);
    for (const auto& row : trace.original_rows()) {
        math.visit(1);
        if (row.unique_row < 0)
            continue;
        // The trace fields already contain 1/L and 1/(2L^2). On the flat
        // reference g = 1, and the affine face has constant physical area.
        const auto weight = math.mul(
            *exact_area, math.mul(row.scale, math.mul(edge[row.power],
                                                      depth[static_cast<std::size_t>(row.field)])));
        for (const auto& term : partition_take(trace.unique_row(row.unique_row))) {
            math.visit(1);
            const auto coefficient = math.mul(term.coefficient, weight);
            auto& column = force[static_cast<std::size_t>(term.column)];
            for (std::size_t axis = 0; axis < column.size(); ++axis)
                append_exact_force(column[axis], coefficient, pascals[axis], math);
        }
    }
    math.leaf_limits = leaf_limits;
    return true;
}

void append_force(Bound& sum, const Bound& shape, const Bound& area, const R& pascals,
                  std::uint32_t grid, ReferenceArithmetic& math) {
    if (pascals.sign() == 0)
        return;
    // Area is strictly positive; each extremum chooses its magnitude by the sign of the shape.
    const auto lower = math.mul(shape.lower, shape.lower.sign() < 0 ? area.upper : area.lower);
    const auto upper = math.mul(shape.upper, shape.upper.sign() < 0 ? area.lower : area.upper);
    const bool negative = pascals.sign() < 0;
    const auto lo = math.mul(negative ? upper : lower, pascals);
    const auto hi = math.mul(negative ? lower : upper, pascals);
    sum.lower = math.add(sum.lower, outward_material_grid(lo, grid, GridEnd::Lower, math));
    sum.upper = math.add(sum.upper, outward_material_grid(hi, grid, GridEnd::Upper, math));
}

} // namespace

core::Result<CasePgLateralTraction>
CasePgLateralTraction::prepare(const io::SiCase& source, const CaseStaticPgPointPatch& bound,
                               const CasePgLateralTractionRule& rule,
                               const CasePgLateralTractionLimits& limits, core::ResourcePlan& plan,
                               CasePgLateralTractionDiagnostic* diagnostic) noexcept {
    return prepare_at(source, bound, nullptr, rule, limits, plan, diagnostic);
}

core::Result<CasePgLateralTraction> CasePgLateralTraction::prepare_at(
    const io::SiCase& source, const CasePgMaterialPatch& bound, const R* instant,
    const CasePgLateralTractionRule& rule, const CasePgLateralTractionLimits& limits,
    core::ResourcePlan& plan, CasePgLateralTractionDiagnostic* diagnostic,
    pg::PgReferenceCallInfo* used) noexcept {
    CasePgLateralTractionDiagnostic where;
    ReferenceArithmetic math{limits.reference, plan};
    auto result = partition_entry([&]() -> core::Result<CasePgLateralTraction> {
        math.cancel();
        const auto& typed = partition_take(source.source_case()).get();
        const auto identity = partition_take(typed.identity());
        if (!io::detail::same_identity(identity, bound.source()))
            partition_fail(FailureCode::StaleGeneration);
        const auto root = partition_take(typed.root());
        const auto analysis = root.analysis.record();
        const auto loads_in_analysis = [&]() -> decltype(s::AnalysisStatic::loads) {
            if (instant != nullptr) {
                if (const auto* transient = std::get_if<s::AnalysisTransient>(&analysis))
                    return transient->loads;
            } else if (const auto* statics = std::get_if<s::AnalysisStatic>(&analysis)) {
                return statics->loads;
            }
            partition_fail(FailureCode::Unsupported);
        }();
        const auto model = root.model.record();
        std::optional<s::Shell> shell;
        const auto shell_id = bound.shell().value();
        for (core::Index i = 0; std::cmp_less(i, model.shells.size()); ++i) {
            math.visit(1);
            const auto member = partition_take(model.shells.at(i)).record();
            if (member.id.unsigned_value() == shell_id) {
                shell.emplace(member);
                break;
            }
        }
        if (!shell)
            partition_fail(FailureCode::InvalidInput);
        const auto info = partition_take(bound.patch().info());
        const auto view = boundary_view(bound.patch());
        limit(partition_add(rule.edge.size(), rule.depth.size()), limits.maximum_rule_nodes);
        limit(view.layers.size(), limits.maximum_layers);
        math.admit();
        const auto one = math.constant("1");
        validate_rule(rule.edge, one, math);
        validate_rule(rule.depth, one, math);

        std::uint64_t load_count = 0;
        visit_loads(*shell, loads_in_analysis, math, [&](const auto& load, bool) {
            where.load = load.id.unsigned_value();
            limit(++load_count, limits.maximum_loads);
        });
        auto loads = allocate<Load>(math, load_count);
        auto selection = allocate<Selection>(math, load_count);
        math.leaf_limits = limits.reference.algebra;
        math.admit(partition_add(reference_live_rationals, partition_mul(load_count, 3)));
        std::size_t i = 0;
        std::uint64_t atom_count = 0;
        const auto points_per_atom =
            partition_mul(view.layers.size(), partition_mul(rule.edge.size(), rule.depth.size()));
        visit_loads(*shell, loads_in_analysis, math, [&](const auto& traction, bool selected) {
            const auto region = traction.region.record();
            const auto id = traction.id.unsigned_value(),
                       boundary = region.boundary.unsigned_value();
            where = {.load = id, .boundary = boundary};
            if (!selected || region.geometry.unsigned_value() != shell->geometry.unsigned_value())
                partition_fail(FailureCode::InvalidInput);
            if (region.kind.selected() != decltype(region.kind.selected())::ItemEdge ||
                region.side.selected() != decltype(region.side.selected())::ItemInterior)
                partition_fail(FailureCode::Unsupported);
            if (boundary >= view.names.size())
                partition_fail(FailureCode::InvalidInput);
            const auto count = count_atoms(view, partition_index(boundary), math);
            selection.values()[i] = {id, boundary, partition_index(atom_count),
                                     partition_index(count)};
            atom_count = partition_add(atom_count, count);
            limit(atom_count, limits.maximum_atoms);
            limit(partition_mul(atom_count, points_per_atom), limits.maximum_points);
            loads.values()[i++] = {world_traction(source, traction, instant, math),
                                   partition_index(partition_mul(count, points_per_atom))};
        });
        const auto point_count = partition_mul(atom_count, points_per_atom);
        auto points = allocate<CasePgLateralTractionPoint>(math, point_count);
        if (point_count == 0)
            return CasePgLateralTraction{identity, bound.shell(), info.identity, std::move(loads),
                                         std::move(points)};
        auto atoms = allocate<Atom>(math, atom_count);
        auto seen = allocate<std::uint8_t>(math, view.edges.size());
        math.leaf_limits = limits.reference.algebra;
        const auto held = partition_add(
            partition_mul(3, load_count),
            partition_add(partition_mul(2, atom_count), partition_mul(4, point_count)));
        math.admit(partition_add(reference_live_rationals, held));
        std::size_t cursor = 0;
        for (const auto& load : selection.values()) {
            where = {.load = load.id, .boundary = load.boundary};
            auto group = atoms.values().subspan(static_cast<std::size_t>(load.first),
                                                static_cast<std::size_t>(load.count));
            prepare_atoms(view, partition_index(load.boundary), group, seen.values(), one, math,
                          where);
            for (const auto& atom : group) {
                where.segment = atom.segment;
                where.atom = atom.edge;
                where.face.reset();
                where.layer.reset();
                const auto faces = atom_faces(view, atom, math);
                for (std::size_t j = 0; j < faces.size(); ++j) {
                    math.visit(1);
                    const auto& face = faces[j];
                    const auto face_index =
                        partition_index(static_cast<std::size_t>(&face - view.faces.data()));
                    where.face = face_index;
                    where.layer = view.layers[j].id;
                    if (face.edge != atom.edge || face.layer != partition_index(j))
                        partition_fail(FailureCode::GeometryInvalid);
                    const bool forward = atom.canonical_direction == face.canonical_direction;
                    for (const auto& u : rule.edge)
                        for (const auto& v : rule.depth) {
                            math.visit(1);
                            points.values()[cursor++] = {load.id,
                                                         load.boundary,
                                                         atom.segment,
                                                         atom.edge,
                                                         face_index,
                                                         view.layers[j].id,
                                                         math.copy(u.coordinate),
                                                         forward ? math.copy(u.coordinate)
                                                                 : math.sub(one, u.coordinate),
                                                         math.copy(v.coordinate),
                                                         math.mul(u.weight, v.weight)};
                        }
                }
            }
        }
        math.cancel();
        return CasePgLateralTraction{identity, bound.shell(), info.identity, std::move(loads),
                                     std::move(points)};
    });
    if (diagnostic != nullptr)
        *diagnostic = result ? CasePgLateralTractionDiagnostic{} : where;
    if (used != nullptr && result)
        *used = math.info();
    return result;
}

core::Result<CasePgLateralTractionForce>
CasePgLateralTraction::evaluate(const CaseStaticPgPointPatch& bound, double time_seconds,
                                const CasePgLateralTractionAccuracy& accuracy,
                                const CasePgLateralTractionLimits& limits, core::ResourcePlan& plan,
                                CasePgLateralTractionDiagnostic* diagnostic) const noexcept {
    return assemble(bound, time_seconds, accuracy, limits, plan, diagnostic);
}

core::Result<CasePgLateralTractionForce> CasePgLateralTraction::evaluate_startup(
    const io::SiCase& source, const CasePgMaterialPatch& bound,
    const case_clock_detail::Grid& clock, const PgAeroTrial& trial,
    const CasePgLateralTractionRule& rule, const CasePgLateralTractionAccuracy& accuracy,
    const CasePgLateralTractionLimits& limits, core::ResourcePlan& plan,
    CasePgLateralTractionDiagnostic* diagnostic) noexcept {
    if (diagnostic != nullptr)
        *diagnostic = {};
    return partition_entry([&]() -> core::Result<CasePgLateralTractionForce> {
        ReferenceArithmetic math{limits.reference, plan};
        math.cancel();
        const auto state = partition_take(trial.startup_state());
        const auto view = partition_take(trial.kinematics());
        const auto address = view.address;
        const auto& typed = partition_take(source.source_case()).get();
        const auto identity = partition_take(typed.identity());
        if (!io::detail::same_identity(identity, bound.source()) ||
            !io::detail::same_identity(identity, view.source) ||
            !io::detail::same_identity(identity, clock.source) ||
            state.patch != partition_take(bound.patch().info()).identity ||
            address.stamp != clock.stamp || view.time.stamp != address.stamp ||
            address.side != aero::detail::pchip::RequestedSide::Right ||
            view.time.side != address.side || address.step != 0 ||
            address.interval >= clock.intervals.size())
            partition_fail(FailureCode::StaleGeneration);
        const auto& time = clock.intervals.values()[address.interval].begin;
        if (pg::detail::partition_bits(time) > limits.reference.algebra.maximum_value_bits)
            partition_fail(FailureCode::ResourceExceeded);
        const auto exact = partition_take(
            io::detail::copy_rational_words(time, plan, limits.reference.cancellation));
        const auto expected = exact.view();
        const auto same = [&](auto left, auto right) {
            return std::ranges::equal(left, right, [&](auto a, auto b) {
                math.visit(1);
                return a == b;
            });
        };
        if (expected.sign != view.time.time.sign ||
            !same(expected.numerator, view.time.time.numerator) ||
            !same(expected.denominator, view.time.time.denominator))
            partition_fail(FailureCode::StaleGeneration);
        auto preparation = limits;
        preparation.reference = remaining(math, 1);
        pg::PgReferenceCallInfo preparation_work{};
        const auto prepared = partition_take(prepare_at(source, bound, &time, rule, preparation,
                                                        plan, diagnostic, &preparation_work));
        math.charge(preparation_work.scalar_operations);
        math.visit(preparation_work.partition_visits);
        auto evaluation = limits;
        evaluation.reference = remaining(math, 0);
        auto force = partition_take(
            prepared.assemble(bound, std::nullopt, accuracy, evaluation, plan, diagnostic));
        math.charge(force.call_info.scalar_operations);
        math.visit(force.call_info.partition_visits);
        force.call_info = math.info();
        return force;
    });
}

core::Result<CasePgLateralTractionForce>
CasePgLateralTraction::assemble(const CasePgMaterialPatch& bound, std::optional<double> static_time,
                                const CasePgLateralTractionAccuracy& accuracy,
                                const CasePgLateralTractionLimits& limits, core::ResourcePlan& plan,
                                CasePgLateralTractionDiagnostic* diagnostic) const noexcept {
    CasePgLateralTractionDiagnostic where;
    auto result = partition_entry([&]() -> core::Result<CasePgLateralTractionForce> {
        ReferenceArithmetic math{limits.reference, plan};
        math.cancel();
        const auto info = partition_take(bound.patch().info());
        if (!source_ || !io::detail::same_identity(*source_, bound.source()) ||
            shell_ != bound.shell() || patch_ != info.identity)
            partition_fail(FailureCode::StaleGeneration);
        if (static_time && !std::isfinite(*static_time))
            partition_fail(FailureCode::Nonfinite);
        if (accuracy.maximum_force_width_newtons.sign() < 0)
            partition_fail(FailureCode::InvalidInput);
        if (accuracy.sum_fraction_bits >= 32768)
            partition_fail(FailureCode::PrecisionUnsupported);
        limit(loads_.size(), limits.maximum_loads);
        limit(points_.size(), limits.maximum_points);
        const auto retained =
            partition_add(partition_mul(loads_.size(), 3), partition_mul(points_.size(), 4));
        const auto assembly = partition_add(retained, partition_mul(info.basis.rank, 6));
        const auto nested_payload = partition_add(assembly, reference_live_rationals);
        const auto batch =
            partition_add(reference_live_rationals, partition_mul(info.basis.rank, 8));
        math.admit(partition_add(assembly, batch));
        auto force = allocate<pg::PgShellCartesianEnclosure>(math, info.basis.rank);
        const bool flat =
            accuracy.sum_mode == CasePgLateralTractionSumMode::ExactFlatWhenRational &&
            points_.size() != 0 && flat_constant_thickness(bound.patch(), math);
        const R one = flat ? math.constant("1") : R{};
        const auto view = flat ? boundary_view(bound.patch()) : BoundaryView{};
        std::size_t cursor = 0;
        for (const auto& load : loads_.values()) {
            const auto end = cursor + static_cast<std::size_t>(load.point_count);
            while (cursor < end) {
                const auto first = cursor++;
                const auto& reference_point = points_.values()[first];
                where = {reference_point.load, reference_point.boundary, reference_point.segment,
                         reference_point.atom, reference_point.face,     reference_point.layer};
                if (flat)
                    while (cursor < end && points_.values()[cursor].face == reference_point.face) {
                        math.visit(1);
                        ++cursor;
                    }
                const auto points = points_.values().subspan(first, cursor - first);
                if (flat && accumulate_flat_face(bound.patch(), view, points, load.pascals, one,
                                                 force.values(), nested_payload, math))
                    continue;
                for (const auto& point : points) {
                    math.visit(1);
                    const pg::PgReferencePoint query =
                        pg::PgReferenceLateralPoint{point.face, point.face_along, point.depth};
                    auto sample = partition_take(bound.patch().evaluate_reference(
                        std::span{&query, 1}, remaining(math, nested_payload), plan));
                    math.visit(sample.call_info.partition_visits);
                    math.charge(sample.call_info.scalar_operations);
                    const auto& reference = sample.points.values().front();
                    const auto* lateral =
                        std::get_if<pg::PgReferenceLateralMeasure>(&reference.measure);
                    if (lateral == nullptr || reference.layer != point.layer ||
                        sample.column_count != info.basis.rank)
                        partition_fail(FailureCode::StaleGeneration);
                    const auto columns = sample.columns.values();
                    const auto area = positive_root(lateral->area.squared_norm, reference.g,
                                                    FailureCode::GeometryInvalid, math);
                    const auto root_g =
                        std::ranges::any_of(columns,
                                            [&](const auto& entry) {
                                                math.visit(1);
                                                return entry.value.radical.sign() != 0;
                                            })
                            ? positive_root({math.copy(reference.g), {}}, reference.g,
                                            FailureCode::GeometryInvalid, math)
                            : Bound{};
                    for (std::size_t column = 0; column < columns.size(); ++column) {
                        math.visit(1);
                        const auto shape =
                            scaled_shape(columns[column].value, root_g, point.weight, math);
                        for (std::size_t axis = 0; axis < 3; ++axis)
                            append_force(force.values()[column][axis], shape, area,
                                         load.pascals[axis], accuracy.sum_fraction_bits, math);
                    }
                }
            }
        }
        where = {};
        for (const auto& row : force.values()) {
            math.visit(1);
            for (const auto& axis : row)
                if (math.compare(math.sub(axis.upper, axis.lower),
                                 accuracy.maximum_force_width_newtons) > 0)
                    partition_fail(FailureCode::PrecisionUnresolved);
        }
        math.cancel();
        return CasePgLateralTractionForce{*source_, patch_, shell_, std::move(force), math.info()};
    });
    if (diagnostic != nullptr)
        *diagnostic = result ? CasePgLateralTractionDiagnostic{} : where;
    return result;
}

} // namespace uvlas::coupling::detail
