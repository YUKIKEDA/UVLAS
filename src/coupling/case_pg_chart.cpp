#include "case_pg_chart.hpp"

#include "case_external_pg_chart.hpp"
#include "case_pg_support_input.hpp"
#include "structure/pg_reference_domain.hpp"

#include <algorithm>
#include <array>
#include <charconv>
#include <memory>
#include <memory_resource>
#include <type_traits>
#include <uvlas/structure/pg_flat_gram.hpp>

namespace uvlas::coupling::detail {
namespace {
namespace pg = structure;
namespace s = io::schema;
using core::FailureCode;
using namespace pg::detail;
using R = pg::ExactRational;
constexpr auto operation = core::Operation::PrepareModel;

struct Input {
    const io::SiCase& source;
    ReferenceArithmetic math;
    std::uint64_t work;

    void step(std::uint64_t count = 1) {
        math.cancel();
        if (count > work)
            partition_fail(FailureCode::ResourceExceeded);
        work -= count;
    }

    template <class T>
    auto allocate(std::uint64_t count) {
        step(count);
        return partition_take(math.plan.allocate<T>(partition_index(count), operation));
    }

    template <class Field>
    R rational(Field input) {
        const auto value = input.record();
        const auto numerator = value.numerator.text();
        const auto denominator = value.denominator.text();
        step(partition_add(1, partition_add(numerator.size(), denominator.size())));
        math.charge();
        return partition_take(
            R::from_integer_pair(numerator, denominator, math.leaf_limits, math.plan));
    }

    template <class T>
    auto views(std::uint64_t count) {
        static_assert(std::is_trivially_destructible_v<T>);
        return allocate<std::byte>(partition_add(partition_mul(count, sizeof(T)), alignof(T) - 1));
    }
};

bool missing_rule(const CasePgRuleBinding& rule) noexcept {
    if (const auto* flat = std::get_if<CasePgContinuousFlat>(&rule.quadrature))
        return flat->fractional_bits == 0;
    if (const auto* points =
            std::get_if<std::span<const pg::PgDiscreteVolumePoint>>(&rule.quadrature))
        return points->empty();
    const auto* product = std::get_if<pg::PgVolumeProductRule>(&rule.quadrature);
    return product == nullptr || product->radial.empty() || product->transverse.empty() ||
           product->depth.empty();
}
pg::PgPreparedPatch prepare_patch(const io::SiCase& source, const CasePgRuleBinding& rule,
                                  const CasePgChartLimits& limits, core::Workspace& workspace,
                                  core::ResourcePlan& plan, pg::PgReferenceGeometry* qualified) {
    auto geometry = qualified != nullptr
                        ? std::move(*qualified)
                        : partition_take(prepare_case_pg_reference(
                              source, rule.shell, limits.reference, workspace, plan));
    auto basis = partition_take(
        pg::PgReferenceBasis::prepare(std::move(geometry), limits.rank, workspace, plan));
    if (const auto* flat = std::get_if<CasePgContinuousFlat>(&rule.quadrature)) {
        auto gram = partition_take(pg::PgFlatGram::prepare(
            std::move(basis), flat->fractional_bits,
            {limits.gram.arithmetic, limits.gram.maximum_integer_steps}, workspace, plan));
        auto certificate = partition_take(std::move(gram).generate_and_certify(
            limits.factor_grid, limits.factor, workspace, plan));
        return partition_take(
            pg::PgPreparedPatch::prepare(std::move(certificate), limits.patch, workspace, plan));
    }
    const auto* points = std::get_if<std::span<const pg::PgDiscreteVolumePoint>>(&rule.quadrature);
    auto gram = partition_take(
        points != nullptr
            ? pg::PgDiscreteGram::prepare(std::move(basis), *points, limits.gram_grid, limits.gram,
                                          workspace, plan)
            : pg::PgDiscreteGram::prepare_product(
                  std::move(basis), std::get<pg::PgVolumeProductRule>(rule.quadrature),
                  limits.gram_grid, limits.gram, workspace, plan));
    auto certificate = partition_take(
        std::move(gram).generate_and_certify(limits.factor_grid, limits.factor, workspace, plan));
    return partition_take(
        pg::PgPreparedPatch::prepare(std::move(certificate), limits.patch, workspace, plan));
}

struct Endpoint {
    core::Index patch{};
    core::Index boundary{};
};

Endpoint endpoint(const s::Region& region, const s::Model& model, Input& input) {
    const auto target = region.target.record();
    if (target.kind.selected() != decltype(target.kind.selected())::ItemShell ||
        region.kind.selected() != decltype(region.kind.selected())::ItemEdge ||
        region.side.selected() != decltype(region.side.selected())::ItemInterior)
        partition_fail(FailureCode::Unsupported);
    for (core::Index i = 0; i < partition_index(model.shells.size()); ++i) {
        input.step();
        const auto shell = partition_take(model.shells.at(i)).record();
        if (shell.id.unsigned_value() != target.id.unsigned_value())
            continue;
        if (shell.geometry.unsigned_value() != region.geometry.unsigned_value())
            partition_fail(FailureCode::InvalidInput);
        return {i, partition_index(region.boundary.unsigned_value())};
    }
    partition_fail(FailureCode::InvalidInput);
}

struct NamedBoundary {
    core::Index ordinal;
    std::span<const pg::PgPartitionPoint> vertices;
    std::span<const pg::PgPartitionEdge> edges;
    std::span<const pg::PgPartitionPiece> pieces;
    std::span<const pg::PgPartitionEdgeTrace> traces;
    std::span<const pg::PgPartitionSource> sources;
    std::span<const pg::PgPartitionPoint> original_points;
    pg::PgPartitionBoundaryRecord record;
};

NamedBoundary named_boundary(const pg::PgPreparedPatch& patch, core::Index ordinal) {
    const auto basis = partition_take(patch.conditioning().reference_basis());
    const auto& partition = partition_take(basis->source()).partition;
    return {ordinal,
            partition_take(partition.vertices()),
            partition_take(partition.edges()),
            partition_take(partition.pieces()),
            partition_take(partition.edge_traces()),
            partition_take(partition.sources()),
            partition_take(partition.source_points()),
            reference_at(partition_take(partition.boundaries()), ordinal)};
}

const pg::PgPartitionNamedSource* named_segment(const NamedBoundary& boundary,
                                                const pg::PgPartitionEdgeTrace& trace) {
    const auto& descriptor = reference_at(boundary.sources, trace.source).descriptor;
    const auto* segment = std::get_if<pg::PgPartitionNamedSource>(&descriptor);
    return segment != nullptr && segment->boundary == boundary.ordinal ? segment : nullptr;
}

R index_rational(core::Index value, ReferenceArithmetic& math) {
    std::array<char, 24> digits{};
    const auto result = std::to_chars(digits.data(), digits.data() + digits.size(), value);
    return math.constant({digits.data(), static_cast<std::size_t>(result.ptr - digits.data())});
}

std::uint64_t named_size(const NamedBoundary& boundary, Input& input) {
    std::uint64_t count = 0;
    for (const auto& trace : boundary.traces) {
        input.step();
        if (named_segment(boundary, trace) != nullptr)
            ++count;
    }
    if (count == 0)
        partition_fail(FailureCode::GeometryInvalid);
    return count;
}

void admit_trace_input(Input& input, std::uint64_t live) {
    auto& math = input.math;
    // The preceding constraint's staging buffers are already gone.
    math.leaf_limits = math.limits.algebra;
    math.admit(partition_add(reference_live_rationals, live));
}

struct EdgeRange {
    core::Index edge{};
    pg::PgCellIndex cell;
    R first, last;
    bool increasing{}, forward{};
};

template <class Parameter>
auto ranges(const NamedBoundary& boundary, const std::uint64_t count, Parameter parameter,
            Input& input) {
    auto records = input.allocate<EdgeRange>(count);
    std::size_t n = 0;
    auto& math = input.math;
    for (const auto& trace : boundary.traces) {
        input.step();
        const auto* segment = named_segment(boundary, trace);
        if (segment == nullptr)
            continue;
        const auto& edge = reference_at(boundary.edges, trace.edge);
        const auto& a = reference_at(boundary.vertices, edge.vertices[0]);
        const auto& b = reference_at(boundary.vertices, edge.vertices[1]);
        R x = parameter(*segment, a);
        R y = parameter(*segment, b);
        const auto order = math.compare(x, y);
        if (order == 0)
            partition_fail(FailureCode::GeometryInvalid);
        const bool increasing = order < 0;
        if (!increasing)
            std::swap(x, y);
        records.values()[n++] = {trace.edge,   reference_at(boundary.pieces, trace.piece).cell,
                                 std::move(x), std::move(y),
                                 increasing,   increasing == trace.canonical_direction};
    }
    std::ranges::sort(records.values(), [&](const auto& a, const auto& b) {
        input.step();
        return math.compare(a.first, b.first) < 0;
    });
    for (std::size_t i = 1; i < records.values().size(); ++i)
        if (math.compare(records.values()[i - 1].last, records.values()[i].first) != 0)
            partition_fail(FailureCode::GeometryInvalid);
    return records;
}

std::span<const pg::PgTraceEdgeSpan> construct_spans(std::span<const EdgeRange> records,
                                                     std::span<std::byte> storage, const R& zero,
                                                     const R& one) {
    std::pmr::monotonic_buffer_resource arena(storage.data(), storage.size(),
                                              std::pmr::null_memory_resource());
    auto* result =
        std::pmr::polymorphic_allocator<pg::PgTraceEdgeSpan>{&arena}.allocate(records.size());
    for (std::size_t i = 0; i < records.size(); ++i) {
        const auto& record = records[i];
        std::construct_at(result + i, record.edge, record.first, record.last,
                          record.increasing ? zero : one, record.increasing ? one : zero,
                          std::nullopt);
    }
    return {result, records.size()};
}

struct Affine {
    std::array<R, 2> value, slope;
};

template <class Map>
Affine read_map(Map map, const R& one, Input& input) {
    if (map.size() != 3)
        partition_fail(FailureCode::InvalidInput);
    Affine output;
    for (core::Index d = 0; d < 3; ++d) {
        const auto terms = partition_take(map.at(d));
        if (terms.size() > 2 || (d == 2 && terms.size() != 1))
            partition_fail(FailureCode::Unsupported);
        std::array<bool, 2> seen{};
        for (core::Index i = 0; i < partition_index(terms.size()); ++i) {
            input.step();
            const auto term = partition_take(terms.at(i)).record();
            const auto eta = partition_take(term.powers.at(0)).unsigned_value();
            const auto zeta = partition_take(term.powers.at(1)).unsigned_value();
            auto value = input.rational(term.coefficient);
            if (d == 2) {
                if (eta != 0 || zeta != 1 || input.math.compare(value, one) != 0)
                    partition_fail(FailureCode::Unsupported);
                continue;
            }
            if (eta > 1 || zeta != 0 || seen[eta])
                partition_fail(FailureCode::Unsupported);
            seen[eta] = true;
            const auto k = static_cast<std::size_t>(d);
            (eta == 0 ? output.value[k] : output.slope[k]) = std::move(value);
        }
    }
    if (output.slope[0].sign() == 0 && output.slope[1].sign() == 0)
        partition_fail(FailureCode::GeometryInvalid);
    return output;
}

bool same_map(const Affine& a, const Affine& b, ReferenceArithmetic& math) {
    for (std::size_t d = 0; d < a.value.size(); ++d)
        if (math.compare(a.value[d], b.value[d]) != 0 || math.compare(a.slope[d], b.slope[d]) != 0)
            return false;
    return true;
}

R parameter(const Affine& line, const pg::PgPartitionPoint& point, ReferenceArithmetic& math) {
    const auto d = line.slope[0].sign() == 0 ? 1U : 0U;
    const auto& first = d == 0 ? point.s : point.t;
    const auto& second = d == 0 ? point.t : point.s;
    auto eta = math.div(math.sub(first, line.value[d]), line.slope[d]);
    const auto expected = math.add(line.value[1 - d], math.mul(eta, line.slope[1 - d]));
    if (math.compare(second, expected) != 0)
        partition_fail(FailureCode::GeometryInvalid);
    return eta;
}

struct Tile {
    R first, last;
    pg::PgCellIndex left{}, right{};
    bool reversed{};
};

Tile tile(const s::TraceMap& mapping, const R& one, Input& input) {
    auto& math = input.math;
    if (mapping.domain.size() != 4)
        partition_fail(FailureCode::Unsupported);
    Tile result;
    const auto negative = math.neg(one);
    std::array<R, 4> eta;
    std::array<bool, 4> upper{};
    for (core::Index i = 0; i < 4; ++i) {
        const auto point = partition_take(mapping.domain.at(i));
        const auto j = static_cast<std::size_t>(i);
        eta[j] = input.rational(partition_take(point.at(0)));
        const auto depth = input.rational(partition_take(point.at(1)));
        upper[j] = math.compare(depth, one) == 0;
        if (!upper[j] && math.compare(depth, negative) != 0)
            partition_fail(FailureCode::Unsupported);
    }
    const auto bounds = std::ranges::minmax_element(
        eta, [&](const auto& a, const auto& b) { return math.compare(a, b) < 0; });
    result.first = math.copy(*bounds.min);
    result.last = math.copy(*bounds.max);
    if (math.compare(result.first, result.last) == 0)
        partition_fail(FailureCode::GeometryInvalid);
    std::array<bool, 4> seen{};
    for (std::size_t i = 0; i < eta.size(); ++i) {
        const bool right = math.compare(eta[i], result.last) == 0;
        if (!right && math.compare(eta[i], result.first) != 0)
            partition_fail(FailureCode::Unsupported);
        const auto corner = (right ? 2U : 0U) + (upper[i] ? 1U : 0U);
        if (seen[corner])
            partition_fail(FailureCode::InvalidInput);
        seen[corner] = true;
        auto next = (i + 1) % eta.size();
        if ((upper[i] == upper[next]) == (math.compare(eta[i], eta[next]) == 0))
            partition_fail(FailureCode::GeometryInvalid);
    }
    const auto cell = [](auto field) {
        return pg::PgCellIndex{partition_index(partition_take(field.at(0)).unsigned_value()),
                               partition_index(partition_take(field.at(1)).unsigned_value())};
    };
    result.left = cell(mapping.first_cell);
    result.right = cell(mapping.second_cell);
    result.reversed =
        mapping.orientation.selected() == decltype(mapping.orientation.selected())::ItemReversed;
    return result;
}

void validate_coverage(std::span<const EdgeRange> ranges_, std::span<const Tile> tiles,
                       bool first_side, bool relative_reversed, Input& input) {
    auto& math = input.math;
    if (math.compare(ranges_.front().first, tiles.front().first) != 0 ||
        math.compare(ranges_.back().last, tiles.back().last) != 0)
        partition_fail(FailureCode::GeometryInvalid);
    for (std::size_t i = 0, j = 0; i < ranges_.size() && j < tiles.size();) {
        input.step();
        const auto& range = ranges_[i];
        const auto& tile_ = tiles[j];
        if (range.cell != (first_side ? tile_.left : tile_.right) ||
            range.forward != ranges_.front().forward || tile_.reversed != relative_reversed)
            partition_fail(FailureCode::GeometryInvalid);
        const auto end = math.compare(range.last, tile_.last);
        if (end <= 0)
            ++i;
        if (end >= 0)
            ++j;
    }
}

pg::PgFullTrace connection(const s::JointAdhesive& joint, const pg::PgPreparedPatch& left,
                           core::Index left_boundary, const pg::PgPreparedPatch& right,
                           core::Index right_boundary, const pg::PgTraceLimits& trace_limits,
                           core::Workspace& workspace, Input& input) {
    if (joint.split_at_attachment.boolean() || joint.mapping.size() == 0)
        partition_fail(FailureCode::Unsupported);
    auto& math = input.math;
    const auto left_named = named_boundary(left, left_boundary);
    const auto right_named = named_boundary(right, right_boundary);
    const auto lcount = named_size(left_named, input);
    const auto rcount = named_size(right_named, input);
    const auto records = partition_add(partition_add(lcount, rcount), joint.mapping.size());
    admit_trace_input(input, partition_mul(2, records));
    const auto zero = R{};
    const auto one = math.constant("1");
    const auto first = partition_take(joint.mapping.at(0)).record();
    const auto left_map = read_map(first.first, one, input);
    const auto right_map = read_map(first.second, one, input);
    auto tiles = input.allocate<Tile>(joint.mapping.size());
    for (std::size_t i = 0; i < tiles.values().size(); ++i) {
        input.step();
        const auto mapping = partition_take(joint.mapping.at(partition_index(i))).record();
        if (!same_map(left_map, read_map(mapping.first, one, input), math) ||
            !same_map(right_map, read_map(mapping.second, one, input), math))
            partition_fail(FailureCode::Unsupported);
        tiles.values()[i] = tile(mapping, one, input);
    }
    std::ranges::sort(tiles.values(), [&](const auto& a, const auto& b) {
        input.step();
        return math.compare(a.first, b.first) < 0;
    });
    for (std::size_t i = 1; i < tiles.values().size(); ++i)
        if (math.compare(tiles.values()[i - 1].last, tiles.values()[i].first) != 0)
            partition_fail(FailureCode::GeometryInvalid);

    const auto l = ranges(
        left_named, lcount,
        [&](const auto&, const auto& point) { return parameter(left_map, point, math); }, input);
    const auto r = ranges(
        right_named, rcount,
        [&](const auto&, const auto& point) { return parameter(right_map, point, math); }, input);
    const auto reversed = l.values().front().forward != r.values().front().forward;
    validate_coverage(l.values(), tiles.values(), true, reversed, input);
    validate_coverage(r.values(), tiles.values(), false, reversed, input);
    auto lviews = input.views<pg::PgTraceEdgeSpan>(l.values().size());
    auto rviews = input.views<pg::PgTraceEdgeSpan>(r.values().size());
    const auto lspans = construct_spans(l.values(), lviews.values(), zero, one);
    const auto rspans = construct_spans(r.values(), rviews.values(), zero, one);
    auto nested = trace_limits;
    math.reserve_nested_rationals(nested.arithmetic.algebra,
                                  partition_add(10, partition_mul(2, records)));
    auto trace = partition_take(
        pg::PgFullTrace::prepare(left, lspans, right, rspans, nested, workspace, math.plan));
    const auto& overlaps = trace.overlaps();
    // The declared material map pairs equal zeta. It can represent equal depths
    // only when both physical full thicknesses match across the entire edge.
    for (const auto& overlap : overlaps) {
        input.step();
        const auto& a = overlap.left_depth;
        const auto& b = overlap.right_depth;
        if (math.compare(a.lower_first, b.lower_first) != 0 ||
            math.compare(a.lower_last, b.lower_last) != 0 ||
            math.compare(a.upper_first, b.upper_first) != 0 ||
            math.compare(a.upper_last, b.upper_last) != 0)
            partition_fail(FailureCode::GeometryInvalid);
    }
    return trace;
}

bool validate_support(const s::SupportTraceConstraint& declaration,
                      const CaseMotionFrameLimits& limits, bool motion_enabled, Input& input) {
    if (declaration.components.size() != 3)
        partition_fail(FailureCode::Unsupported);
    input.step(7); // The event count and at most six component lookups.
    const auto stationary =
        partition_take(stationary_case_pg_motion(input.source, declaration.motion.record()));
    if (!motion_enabled && !stationary)
        partition_fail(FailureCode::Unsupported);
    std::array<bool, 3> seen{};
    for (core::Index i = 0; i < 3; ++i) {
        input.step();
        const auto d = partition_take(declaration.components.at(i)).unsigned_value();
        if (d >= seen.size() || seen[d])
            partition_fail(FailureCode::InvalidInput);
        seen[d] = true;
    }
    if (!motion_enabled) {
        const auto frame = partition_take(CaseMotionFrame::prepare(input.source, declaration.motion,
                                                                   limits, input.math.plan,
                                                                   input.math.limits.cancellation));
        static_cast<void>(frame);
    }
    return stationary;
}

pg::PgFullTrace support(const pg::PgPreparedPatch& patch, core::Index ordinal,
                        const pg::PgTraceLimits& trace_limits, core::Workspace& workspace,
                        Input& input) {
    const auto boundary = named_boundary(patch, ordinal);
    const auto end = boundary.record.point_count - 1;
    auto& math = input.math;
    const auto count = named_size(boundary, input);
    admit_trace_input(input, partition_mul(2, count));
    const auto records = ranges(
        boundary, count,
        [&](const pg::PgPartitionNamedSource& segment, const pg::PgPartitionPoint& point) {
            const auto i = boundary.record.first_point + segment.segment;
            const auto& a = reference_at(boundary.original_points, i);
            const auto& b = reference_at(boundary.original_points, i + 1);
            const bool along_s = math.compare(a.s, b.s) != 0;
            const auto& first = along_s ? a.s : a.t;
            const auto& last = along_s ? b.s : b.t;
            const auto& value = along_s ? point.s : point.t;
            const auto local = math.div(math.sub(value, first), math.sub(last, first));
            return math.add(index_rational(segment.segment, math), local);
        },
        input);
    const auto zero = R{};
    const auto one = math.constant("1");
    if (math.compare(records.values().front().first, zero) != 0 ||
        math.compare(records.values().back().last, index_rational(end, math)) != 0)
        partition_fail(FailureCode::GeometryInvalid);
    auto views = input.views<pg::PgTraceEdgeSpan>(records.values().size());
    const auto spans = construct_spans(records.values(), views.values(), zero, one);
    auto nested = trace_limits;
    math.reserve_nested_rationals(nested.arithmetic.algebra,
                                  partition_add(2, partition_mul(2, count)));
    return partition_take(pg::PgFullTrace::prepare_support(
        patch, spans, partition_take(patch.info()).identity, patch.reference_coordinates(), nested,
        workspace, math.plan));
}

struct MotionPreparation {
    const aero::detail::pchip::PchipInputStamp& stamp;
    const CaseStructuralSupportLimits& limits;
    aero::detail::pchip::CurveWorkspace& workspace;
};

} // namespace

core::Result<const pg::PgPreparedPatch*> CasePgChart::patch(core::Index index) const& noexcept {
    if (index < 0 || static_cast<std::uint64_t>(index) >= patches_.values().size())
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    const auto& patch = patches_.values()[static_cast<std::size_t>(index)];
    if (!patch)
        return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
    return &*patch;
}

core::Result<CasePgShellReference>
CasePgChart::shell_reference(numerics::PatchId shell, std::uint64_t maximum_patch_visits,
                             std::stop_token stop) const& noexcept {
    return core::guard_entry(
        operation, FailureCode::InvalidInput, {}, [&]() -> core::Result<CasePgShellReference> {
            const auto failure = [](FailureCode code) {
                return std::unexpected(core::Failure{code, operation});
            };
            if (stop.stop_requested())
                return failure(FailureCode::Cancelled);
            const auto& owner = chart();
            const auto id = owner.identity();
            if (!id)
                return std::unexpected(id.error());
            const auto& original = owner.original();
            const auto system = original.info();
            if (!system)
                return std::unexpected(system.error());
            const auto layout = original.layout();
            if (layout.size() != patch_count())
                return failure(FailureCode::StaleGeneration);
            for (std::size_t i = 0; i < layout.size(); ++i) {
                if (stop.stop_requested())
                    return failure(FailureCode::Cancelled);
                if (maximum_patch_visits == 0)
                    return failure(FailureCode::ResourceExceeded);
                --maximum_patch_visits;
                const auto& columns = layout[i];
                if (columns.id != shell)
                    continue;
                const auto actual = patch(static_cast<core::Index>(i));
                if (!actual)
                    return std::unexpected(actual.error());
                const auto& reference = **actual;
                const auto qualified = reference.info();
                if (!qualified)
                    return std::unexpected(qualified.error());
                const auto rule = reference.fixed_rule();
                if (columns.basis != qualified->identity || columns.first < 0 ||
                    columns.first > system->columns || columns.count <= 0 ||
                    columns.count > system->columns - columns.first ||
                    static_cast<std::uint64_t>(columns.count) != qualified->basis.rank ||
                    (rule && rule->empty()))
                    return failure(FailureCode::StaleGeneration);
                // Continuous flat conditioning owns a volume certificate, not a finite rule.
                return CasePgShellReference{
                    reference, owner, columns, *id,
                    rule.value_or(std::span<const pg::PgOwnedDiscreteVolumePoint>{})};
            }
            return failure(FailureCode::InvalidInput);
        });
}

core::Result<CasePgMaterialPatch>
CasePgMaterialPatch::from_support(const CaseStructuralSupport& support, numerics::PatchId shell,
                                  const structure::PgPreparedPatch& patch,
                                  std::uint64_t maximum_patch_visits,
                                  const std::stop_token& stop) noexcept {
    return core::guard_entry(operation, FailureCode::InvalidInput, {},
                             [&]() -> core::Result<CasePgMaterialPatch> {
                                 const auto fail = [](FailureCode code) {
                                     return std::unexpected(core::Failure{code, operation});
                                 };
                                 if (stop.stop_requested())
                                     return fail(FailureCode::Cancelled);
                                 const auto info = patch.info();
                                 if (!info)
                                     return std::unexpected(info.error());
                                 const auto& original = support.support().chart().original();
                                 for (const auto& columns : original.layout()) {
                                     if (stop.stop_requested())
                                         return fail(FailureCode::Cancelled);
                                     if (maximum_patch_visits == 0)
                                         return fail(FailureCode::ResourceExceeded);
                                     --maximum_patch_visits;
                                     if (columns.id != shell)
                                         continue;
                                     if (columns.basis != info->identity || columns.count <= 0 ||
                                         !std::cmp_equal(columns.count, info->basis.rank))
                                         return fail(FailureCode::StaleGeneration);
                                     return CasePgMaterialPatch{support.source(), shell, patch};
                                 }
                                 return fail(FailureCode::InvalidInput);
                             });
}

core::Result<CasePgMaterialPatch>
CasePgChart::material_patch(numerics::PatchId shell, std::uint64_t maximum_patch_visits,
                            std::stop_token stop) const& noexcept {
    const auto reference = shell_reference(shell, maximum_patch_visits, std::move(stop));
    if (!reference)
        return std::unexpected(reference.error());
    return CasePgMaterialPatch{source_, reference->columns().id, reference->patch()};
}

core::Result<CaseStaticPgPointPatch>
CasePgChart::static_point_patch(numerics::PatchId shell, std::uint64_t maximum_patch_visits,
                                std::stop_token stop) const& noexcept {
    if (!static_case_)
        return std::unexpected(core::Failure{FailureCode::Unsupported, operation});
    const auto reference = shell_reference(shell, maximum_patch_visits, std::move(stop));
    if (!reference)
        return std::unexpected(reference.error());
    return CaseStaticPgPointPatch{source_, reference->columns().id, reference->patch()};
}

const CaseStructuralSupport* CasePgChart::motion() const& noexcept {
    return std::get_if<CaseStructuralSupport>(&chart_);
}

const pg::PgSparseChart& CasePgChart::chart() const& noexcept {
    if (const auto* ready = motion())
        return ready->support().chart();
    return std::get_if<pg::PgChartOwner>(&chart_)->exact();
}

const pg::PgChartCandidate* CasePgChart::numerical() const& noexcept {
    if (const auto* ready = motion())
        return ready->support().numerical();
    return std::get_if<pg::PgChartOwner>(&chart_)->numerical();
}

core::Result<const pg::PgPreparedPatch*>
CaseComponentPgChart::patch(core::Index i) const& noexcept {
    if (i >= 0 && static_cast<std::uint64_t>(i) < patches_.size()) {
        if (const auto& patch = patches_.values()[static_cast<std::size_t>(i)])
            return &*patch;
    }
    return std::unexpected(core::Failure{FailureCode::InvalidInput, operation});
}

core::Result<CaseStaticPgPointPatch>
CaseComponentPgChart::point_patch(core::Index i) const& noexcept {
    const auto selected = patch(i);
    if (!selected)
        return std::unexpected(selected.error());
    const auto layout = chart_.original().layout();
    const auto index = static_cast<std::size_t>(i);
    const auto info = (*selected)->info();
    if (!info)
        return std::unexpected(info.error());
    if (index >= layout.size() || layout[index].basis != info->identity)
        return std::unexpected(core::Failure{FailureCode::StaleGeneration, operation});
    return CaseStaticPgPointPatch{source_, layout[index].id, **selected};
}

core::Result<void> CasePgChart::prepare_numerical(const numerics::linear::Scales& forward,
                                                  const numerics::linear::Scales& transpose,
                                                  const pg::PgChartCandidatePreparation& request,
                                                  core::ResourcePlan& plan) & noexcept {
    if (auto* ready = std::get_if<CaseStructuralSupport>(&chart_))
        return ready->support_.prepare_numerical(forward, transpose, request, plan);
    return std::get_if<pg::PgChartOwner>(&chart_)->prepare_numerical(forward, transpose, request,
                                                                     plan);
}

namespace case_pg_chart_detail {
using PointEvidence = std::span<const std::optional<CaseNastranPointSupport>>;

const CaseNastranPointSupport& validated_point(const s::SupportConstraint& point,
                                               PointEvidence points, Input& input) {
    for (const auto& entry : points) {
        input.step();
        if (entry && entry->mapping.support.value() == point.id.unsigned_value())
            return *entry;
    }
    partition_fail(FailureCode::Unsupported);
}

struct Builder {
    template <class Chart = CasePgChart>
    static core::Result<Chart> prepare(const io::SiCase&, std::span<const CasePgRuleBinding>,
                                       const CasePgChartLimits&, const MotionPreparation*,
                                       core::Workspace&, core::ResourcePlan&, std::stop_token,
                                       std::span<std::optional<pg::PgReferenceGeometry>> = {},
                                       std::optional<PointEvidence> = {}) noexcept;
};

template <class Chart>
core::Result<Chart>
Builder::prepare(const io::SiCase& source, std::span<const CasePgRuleBinding> rules,
                 const CasePgChartLimits& caller, const MotionPreparation* motion,
                 core::Workspace& workspace, core::ResourcePlan& plan, std::stop_token stop,
                 std::span<std::optional<pg::PgReferenceGeometry>> qualified,
                 std::optional<PointEvidence> points) noexcept {
    constexpr bool use_points = std::is_same_v<Chart, CaseComponentPgChart>;
    return core::guard_entry(
        operation, FailureCode::InvalidInput, {}, [&]() -> core::Result<Chart> {
            try {
                // MSVC implements request_stop() as a non-const member.
                // NOLINTNEXTLINE(misc-const-correctness)
                std::stop_source cancellation;
                const auto request = [&]() noexcept { cancellation.request_stop(); };
                const std::stop_callback caller_stop{std::move(stop), request};
                const std::stop_callback reference_stop{caller.reference.cancellation, request};
                const std::stop_callback graph_stop{caller.reference.graph.cancellation, request};
                const std::stop_callback coefficient_stop{
                    caller.reference.coefficients.cancellation, request};
                const std::stop_callback partition_stop{caller.reference.partition.cancellation,
                                                        request};
                const std::stop_callback geometry_stop{caller.reference.geometry.cancellation,
                                                       request};
                const std::stop_callback rank_stop{caller.rank.cancellation, request};
                const std::stop_callback gram_stop{caller.gram.arithmetic.cancellation, request};
                const std::stop_callback factor_stop{caller.factor.cancellation, request};
                const std::stop_callback patch_stop{caller.patch.cancellation, request};
                const std::stop_callback trace_stop{caller.trace.arithmetic.cancellation, request};
                const std::stop_callback constraints_stop{
                    caller.constraints.arithmetic.cancellation, request};
                const std::stop_callback chart_stop{caller.chart.arithmetic.cancellation, request};

                const std::stop_callback motion_trace_stop{
                    motion == nullptr ? std::stop_token{}
                                      : motion->limits.region_trace.arithmetic.cancellation,
                    request};
                const std::stop_callback motion_exact_stop{
                    motion == nullptr ? std::stop_token{}
                                      : motion->limits.exact.arithmetic.cancellation,
                    request};
                const std::stop_callback motion_chart_stop{
                    motion == nullptr ? std::stop_token{}
                                      : motion->limits.exact.chart_verification.cancellation,
                    request};

                const auto token = cancellation.get_token();
                auto limits = caller;
                limits.reference.cancellation = token;
                limits.rank.cancellation = token;
                limits.gram.arithmetic.cancellation = token;
                limits.factor.cancellation = token;
                limits.patch.cancellation = token;
                limits.trace.arithmetic.cancellation = token;
                limits.constraints.arithmetic.cancellation = token;
                limits.chart.arithmetic.cancellation = token;

                Input input{source, {limits.trace.arithmetic, plan}, limits.maximum_input_work};
                input.step();
                const auto& typed_case = partition_take(source.source_case()).get();
                const auto root = partition_take(typed_case.root());
                limits.gram.maximum_workers = std::min(
                    limits.gram.maximum_workers, root.resources.record().threads.unsigned_value());
                const auto model = root.model.record();
                const auto source_count = partition_add(model.joints.size(), model.supports.size());
                if (rules.empty() || rules.size() != model.shells.size())
                    partition_fail(FailureCode::InvalidInput);
                if (!qualified.empty() && qualified.size() != rules.size())
                    partition_fail(FailureCode::InvalidInput);
                if (rules.size() > limits.constraints.maximum_patches ||
                    source_count > limits.constraints.maximum_sources)
                    partition_fail(FailureCode::ResourceExceeded);

                for (std::size_t i = 0; i < rules.size(); ++i) {
                    input.step();
                    const auto shell = partition_take(model.shells.at(partition_index(i))).record();
                    if (rules[i].shell != shell.id.unsigned_value() || missing_rule(rules[i]))
                        partition_fail(FailureCode::InvalidInput);
                }
                const auto support_count = static_cast<std::size_t>(model.supports.size());
                core::PlannedBuffer<std::byte> support_storage;
                if (motion != nullptr) {
                    if (support_count > motion->limits.maximum_group_supports)
                        partition_fail(FailureCode::ResourceExceeded);
                    support_storage = input.views<pg::PgConstraintId>(support_count);
                }
                std::pmr::monotonic_buffer_resource support_arena(support_storage.values().data(),
                                                                  support_storage.values().size(),
                                                                  std::pmr::null_memory_resource());
                auto* support_ids =
                    motion == nullptr
                        ? nullptr
                        : std::pmr::polymorphic_allocator<pg::PgConstraintId>{&support_arena}
                              .allocate(support_count);
                std::size_t moving_count = 0;
                std::size_t stationary_start = support_count;
                std::uint64_t point_count = 0;
                for (core::Index i = 0; i < partition_index(model.supports.size()); ++i) {
                    input.step();
                    const auto constraint = partition_take(model.supports.at(i)).record();
                    if (const auto* point = std::get_if<s::SupportConstraint>(&constraint);
                        use_points && point != nullptr) {
                        if (points)
                            static_cast<void>(validated_point(*point, *points, input));
                        ++point_count;
                        continue;
                    }
                    const auto* fixed = std::get_if<s::SupportTraceConstraint>(&constraint);
                    if (fixed == nullptr)
                        partition_fail(FailureCode::Unsupported);
                    static_cast<void>(endpoint(fixed->region.record(), model, input));
                    const bool stationary =
                        validate_support(*fixed, limits.support_frame, motion != nullptr, input);
                    if (support_ids != nullptr) {
                        const auto id = pg::PgConstraintId{fixed->id.unsigned_value()};
                        const auto offset = stationary ? --stationary_start : moving_count++;
                        std::construct_at(support_ids + offset, id);
                    }
                }
                if (motion != nullptr && moving_count == 0)
                    partition_fail(FailureCode::InvalidInput);
                const auto trace_count = source_count - point_count;
                auto patches = input.allocate<std::optional<pg::PgPreparedPatch>>(rules.size());
                auto traces = input.allocate<std::optional<pg::PgFullTrace>>(trace_count);
                auto patch_storage = input.views<pg::PgConstraintPatchBinding>(rules.size());
                auto trace_storage = input.views<pg::PgConstraintTraceBinding>(trace_count);
                std::pmr::monotonic_buffer_resource patch_arena(patch_storage.values().data(),
                                                                patch_storage.values().size(),
                                                                std::pmr::null_memory_resource());
                std::pmr::monotonic_buffer_resource trace_arena(trace_storage.values().data(),
                                                                trace_storage.values().size(),
                                                                std::pmr::null_memory_resource());
                auto* patch_bindings =
                    std::pmr::polymorphic_allocator<pg::PgConstraintPatchBinding>{&patch_arena}
                        .allocate(rules.size());
                auto* trace_bindings =
                    std::pmr::polymorphic_allocator<pg::PgConstraintTraceBinding>{&trace_arena}
                        .allocate(static_cast<std::size_t>(trace_count));

                for (std::size_t i = 0; i < rules.size(); ++i) {
                    input.step();
                    auto* imported = qualified.empty() || !qualified[i] ? nullptr : &*qualified[i];
                    const auto& patch = patches.values()[i].emplace(
                        prepare_patch(source, rules[i], limits, workspace, plan, imported));
                    std::construct_at(patch_bindings + i, numerics::PatchId{rules[i].shell}, patch);
                }

                std::size_t k = 0;
                for (core::Index i = 0; i < partition_index(model.joints.size()); ++i, ++k) {
                    input.step();
                    const auto joint = partition_take(model.joints.at(i)).record();
                    const auto* adhesive = std::get_if<s::JointAdhesive>(&joint);
                    if (adhesive == nullptr)
                        partition_fail(FailureCode::Unsupported);
                    const auto l = endpoint(adhesive->first.record(), model, input);
                    const auto r = endpoint(adhesive->second.record(), model, input);
                    if (l.patch == r.patch)
                        partition_fail(FailureCode::InvalidInput);
                    const auto& trace = traces.values()[k].emplace(connection(
                        *adhesive, patch_bindings[static_cast<std::size_t>(l.patch)].patch,
                        l.boundary, patch_bindings[static_cast<std::size_t>(r.patch)].patch,
                        r.boundary, limits.trace, workspace, input));
                    std::construct_at(trace_bindings + k,
                                      pg::PgConstraintId{adhesive->id.unsigned_value()}, trace,
                                      l.patch, r.patch);
                }
                for (core::Index i = 0; i < partition_index(model.supports.size()); ++i) {
                    input.step();
                    const auto constraint = partition_take(model.supports.at(i)).record();
                    if constexpr (use_points)
                        if (std::holds_alternative<s::SupportConstraint>(constraint))
                            continue;
                    const auto* fixed = std::get_if<s::SupportTraceConstraint>(&constraint);
                    if (fixed == nullptr)
                        partition_fail(FailureCode::Unsupported);
                    const auto selected = endpoint(fixed->region.record(), model, input);
                    const auto& trace = traces.values()[k].emplace(
                        support(patch_bindings[static_cast<std::size_t>(selected.patch)].patch,
                                selected.boundary, limits.trace, workspace, input));
                    std::construct_at(trace_bindings + k++,
                                      pg::PgConstraintId{fixed->id.unsigned_value()}, trace,
                                      selected.patch, std::nullopt);
                }
                if constexpr (use_points) {
                    const auto identity = partition_take(typed_case.identity());
                    auto point_rows =
                        input.allocate<std::optional<CaseStaticPgPointRow>>(point_count);
                    auto point_storage = input.views<pg::PgConstraintPointBinding>(point_count);
                    std::pmr::monotonic_buffer_resource point_arena(
                        point_storage.values().data(), point_storage.values().size(),
                        std::pmr::null_memory_resource());
                    auto* point_bindings =
                        std::pmr::polymorphic_allocator<pg::PgConstraintPointBinding>{&point_arena}
                            .allocate(static_cast<std::size_t>(point_count));
                    ReferenceArithmetic point_work{limits.patch, plan};
                    const auto evidence_slots = points ? partition_mul(points->size(), 5) : 0;
                    auto live = evidence_slots;
                    std::size_t next = 0;
                    for (core::Index i = 0; i < partition_index(model.supports.size()); ++i) {
                        input.step();
                        const auto constraint = partition_take(model.supports.at(i)).record();
                        const auto* point = std::get_if<s::SupportConstraint>(&constraint);
                        if (point == nullptr)
                            continue;
                        const auto* evidence =
                            points ? &validated_point(*point, *points, input) : nullptr;
                        const auto shell = io::detail::MeshShellId{
                            point->target.record().target.record().id.unsigned_value()};
                        const auto rule = std::ranges::find_if(rules, [&](const auto& item) {
                            input.step();
                            return item.shell == shell.value();
                        });
                        if (rule == rules.end())
                            partition_fail(FailureCode::InvalidInput);
                        const auto patch = static_cast<std::size_t>(rule - rules.begin());
                        const auto& basis = patch_bindings[patch].patch;
                        auto row_limits = limits.patch;
                        row_limits.maximum_scalar_operations -= point_work.scalar_operations;
                        row_limits.maximum_partition_visits -= point_work.partition_visits;
                        point_work.reserve_nested_rationals(row_limits.algebra, live);
                        const auto& row = point_rows.values()[next].emplace(partition_take(
                            evidence != nullptr
                                ? assemble_case_nastran_static_point_row(*evidence, basis,
                                                                         row_limits, plan)
                                : assemble_case_static_pg_point_row(
                                      source, *point,
                                      CaseStaticPgPointPatch{identity, patch_bindings[patch].id,
                                                             basis},
                                      row_limits, plan)));
                        point_work.charge(row.call_info.scalar_operations);
                        point_work.visit(row.call_info.partition_visits);
                        live = partition_add(live, partition_add(row.terms.size(), 3));
                        std::construct_at(point_bindings + next++,
                                          pg::PgConstraintPointBinding{
                                              pg::PgConstraintId{row.support.value()}, row.basis,
                                              partition_index(patch), row.world_components,
                                              row.terms.values(), row.prescribed_metres});
                    }
                    auto constraint_limits = limits.constraints;
                    point_work.reserve_nested_rationals(constraint_limits.arithmetic.algebra,
                                                        evidence_slots);
                    auto original = partition_take(pg::PgGlobalConstraints::prepare(
                        {patch_bindings, rules.size()}, {trace_bindings, k}, {point_bindings, next},
                        constraint_limits, workspace, plan));
                    point_rows = {};
                    auto chart_limits = limits.chart;
                    point_work.reserve_nested_rationals(chart_limits.arithmetic.algebra,
                                                        evidence_slots);
                    auto chart = partition_take(pg::PgComponentSparseChart::prepare(
                        std::move(original), chart_limits, workspace, plan));
                    input.step(0);
                    return Chart{identity, std::move(patches), std::move(chart)};
                } else {
                    auto original = partition_take(pg::PgGlobalConstraints::prepare(
                        {patch_bindings, rules.size()}, {trace_bindings, k}, limits.constraints,
                        workspace, plan));
                    auto chart = partition_take(pg::PgSparseChart::prepare(
                        std::move(original), limits.chart, workspace, plan));
                    if (motion != nullptr) {
                        // Bind the very chart and patch owners used in row assembly. No new trace
                        // or factorization replaces this chart during evaluation.
                        const CasePgSupportSelection selection{
                            {support_ids, moving_count},
                            {support_ids + stationary_start, support_count - stationary_start}};
                        auto support = partition_take(prepare_case_structural_pg_support(
                            source, std::move(chart), {patch_bindings, rules.size()}, selection,
                            motion->stamp, workspace, motion->workspace, motion->limits, plan,
                            token));
                        input.step(0);
                        return CasePgChart{std::move(patches), std::move(support)};
                    }
                    const auto analysis = root.analysis.record();
                    const auto identity = partition_take(typed_case.identity());
                    input.step(0);
                    CasePgChart result{std::move(patches), std::move(chart), identity,
                                       std::holds_alternative<s::AnalysisStatic>(analysis)};
                    result.fixed_transient_ =
                        std::holds_alternative<s::AnalysisTransient>(analysis);
                    return result;
                }
            } catch (const pg::detail::PartitionAbort& error) {
                return std::unexpected(error.failure);
            }
        });
}

} // namespace case_pg_chart_detail

struct CaseExternalPgChartBuilder {
    static void check_rule_capacity(std::span<const CasePgRuleBinding> rules,
                                    const CasePgChartLimits& limits) {
        if (rules.empty())
            partition_fail(FailureCode::InvalidInput);
        if (rules.size() > limits.constraints.maximum_patches)
            partition_fail(FailureCode::ResourceExceeded);
    }

    template <class Chart = CasePgChart, class Match>
    static auto finish(const io::SiCase& si,
                       core::PlannedBuffer<std::optional<CaseExternalPg<Match>>>&& qualified,
                       std::span<const CasePgRuleBinding> rules, CasePgChartLimits limits,
                       core::Workspace& workspace, core::ResourcePlan& plan,
                       const std::stop_token& stop,
                       case_pg_chart_detail::PointEvidence points = {}) {
        auto geometry = partition_take(plan.allocate<std::optional<pg::PgReferenceGeometry>>(
            partition_index(rules.size()), operation));
        auto evidence = partition_take(
            plan.allocate<std::optional<Match>>(partition_index(qualified.size()), operation));
        const auto step = [&] {
            if (stop.stop_requested())
                partition_fail(FailureCode::Cancelled);
            if (limits.maximum_input_work == 0)
                partition_fail(FailureCode::ResourceExceeded);
            --limits.maximum_input_work;
        };
        for (std::size_t i = 0; i < qualified.size(); ++i) {
            step();
            auto& entry = qualified.values()[i];
            if (!entry)
                partition_fail(FailureCode::InvalidInput);
            auto& member = *entry;
            const auto shell = [&] {
                if constexpr (std::is_same_v<Match, CaseNastranPgMatch>)
                    return member.match_.planar.shell;
                else
                    return member.match_.shell;
            }();
            const auto rule = std::ranges::find_if(rules, [&](const auto& candidate) {
                step();
                return candidate.shell == shell.value();
            });
            if (rule == rules.end())
                partition_fail(FailureCode::InvalidInput);
            auto& slot = geometry.values()[static_cast<std::size_t>(rule - rules.begin())];
            if (slot)
                partition_fail(FailureCode::InvalidInput);
            slot.emplace(std::move(member.reference_));
            evidence.values()[i].emplace(std::move(member.match_));
        }
        auto chart = partition_take(case_pg_chart_detail::Builder::prepare<Chart>(
            si, rules, limits, nullptr, workspace, plan, stop, geometry.values(), points));
        return std::pair{std::move(chart), std::move(evidence)};
    }

    static core::Result<CaseGmshPgChart>
    gmsh(const io::SiCase& si, const io::detail::ExternalMeshSidecarBinding& binding,
         std::span<const CasePgRuleBinding> rules, const CaseGmshPgChartLimits& caller,
         core::Workspace& workspace, core::ResourcePlan& plan, const std::stop_token& stop,
         CaseGmshPgChartDiagnostic* diagnostic) noexcept {
        if (diagnostic)
            *diagnostic = {};
        return partition_entry([&]() -> core::Result<CaseGmshPgChart> {
            std::stop_source cancellation;
            const auto request = [&]() noexcept { cancellation.request_stop(); };
            const std::stop_callback caller_stop{stop, request};
            const std::stop_callback reference_stop{caller.chart.reference.cancellation, request};
            const std::stop_callback external_stop{
                caller.correspondence.geometry.arithmetic.cancellation, request};
            const std::stop_callback support_stop{caller.support.arithmetic.cancellation, request};
            const auto token = cancellation.get_token();
            if (token.stop_requested())
                partition_fail(FailureCode::Cancelled);
            check_rule_capacity(rules, caller.chart);
            const auto* source = std::get_if<io::detail::GmshSidecar>(&binding.sidecar().payload());
            if (source == nullptr)
                partition_fail(FailureCode::Unsupported);
            const auto declarations = source->supports.values();
            const auto joint_declarations = source->joints.values();
            if (declarations.size() > caller.maximum_support_mappings ||
                joint_declarations.size() > caller.maximum_joint_mappings)
                partition_fail(FailureCode::ResourceExceeded);
            auto chart_limits = caller.chart;
            chart_limits.reference.cancellation = token;
            auto qualified = partition_take(CaseGmshPgSet::prepare(
                si, binding, chart_limits.reference, caller.correspondence, caller.shells,
                workspace, plan, diagnostic ? &diagnostic->shell : nullptr));
            auto supports = partition_take(plan.allocate<std::optional<CaseGmshSupportBoundary>>(
                partition_index(declarations.size()), operation));
            auto joints = partition_take(plan.allocate<std::optional<CaseGmshJointBoundary>>(
                partition_index(joint_declarations.size()), operation));
            auto support_limits = caller.support;
            support_limits.arithmetic.cancellation = token;
            for (std::size_t i = 0; i < declarations.size(); ++i) {
                const auto& row = declarations[i];
                supports.values()[i].emplace(partition_take(certify_case_gmsh_support_boundary(
                    si, binding, qualified, row.support, row.physical, support_limits, plan,
                    diagnostic ? &diagnostic->support : nullptr)));
            }
            for (std::size_t i = 0; i < joint_declarations.size(); ++i) {
                const auto& row = joint_declarations[i];
                joints.values()[i].emplace(partition_take(certify_case_gmsh_joint_boundary(
                    si, binding, qualified, row.joint, {row.first, row.second}, support_limits,
                    plan, diagnostic ? &diagnostic->joint : nullptr)));
            }
            auto [chart, evidence] = finish(si, std::move(qualified.shells_), rules, chart_limits,
                                            workspace, plan, token);
            return CaseGmshPgChart{std::move(chart), std::move(evidence), std::move(supports),
                                   std::move(joints)};
        });
    }

    template <class Result = CaseNastranPgChart>
    static core::Result<Result>
    nastran(const io::SiCase& si, const io::detail::ExternalMeshSidecarBinding& binding,
            const io::detail::NastranLaminateCards& quantities,
            std::span<const CasePgRuleBinding> rules, const CaseNastranPgChartLimits& caller,
            core::Workspace& workspace, core::ResourcePlan& plan, const std::stop_token& stop,
            CaseNastranPgSetDiagnostic* diagnostic,
            const CaseNastranPointPgChartLimits* point_limits = nullptr,
            std::optional<CaseNastranPointSupportDiagnostic>* point_diagnostic = nullptr) noexcept {
        constexpr bool use_points = std::is_same_v<Result, CaseNastranPointPgChart>;
        if (diagnostic)
            *diagnostic = {};
        return partition_entry([&]() -> core::Result<Result> {
            // MSVC implements request_stop() as a non-const member.
            // NOLINTNEXTLINE(misc-const-correctness)
            std::stop_source cancellation;
            const auto request = [&]() noexcept { cancellation.request_stop(); };
            const std::stop_callback caller_stop{stop, request};
            const std::stop_callback reference_stop{caller.chart.reference.cancellation, request};
            const std::stop_callback external_stop{
                caller.correspondence.geometry.arithmetic.cancellation, request};
            const std::stop_callback point_stop{point_limits == nullptr
                                                    ? std::stop_token{}
                                                    : point_limits->support.arithmetic.cancellation,
                                                request};
            const auto token = cancellation.get_token();
            if (token.stop_requested())
                partition_fail(FailureCode::Cancelled);
            check_rule_capacity(rules, caller.chart);
            const auto* source =
                std::get_if<io::detail::NastranSidecar>(&binding.sidecar().payload());
            if (source == nullptr || source->beams.size() != 0 || source->masses.size() != 0 ||
                (!use_points && source->supports.size() != 0) || source->joints.size() != 0)
                partition_fail(FailureCode::Unsupported);
            if constexpr (use_points) {
                if (point_limits == nullptr)
                    partition_fail(FailureCode::InvalidInput);
                if (source->supports.size() > point_limits->maximum_support_mappings)
                    partition_fail(FailureCode::ResourceExceeded);
            }
            auto chart_limits = caller.chart;
            chart_limits.reference.cancellation = token;
            auto qualified = partition_take(CaseNastranPlanarPgSet::prepare(
                si, binding, quantities, chart_limits.reference, caller.correspondence,
                caller.shells, workspace, plan, diagnostic));
            if constexpr (use_points) {
                const auto mappings = source->supports.values();
                auto supports =
                    partition_take(plan.allocate<std::optional<CaseNastranPointSupport>>(
                        partition_index(mappings.size()), operation));
                auto support_limits = point_limits->support;
                support_limits.arithmetic.cancellation = token;
                ReferenceArithmetic point_work{support_limits.arithmetic, plan};
                for (std::size_t i = 0; i < mappings.size(); ++i) {
                    const auto& row = mappings[i];
                    auto remaining = support_limits;
                    remaining.arithmetic.maximum_scalar_operations -= point_work.scalar_operations;
                    remaining.arithmetic.maximum_partition_visits -= point_work.partition_visits;
                    point_work.reserve_nested_rationals(remaining.arithmetic.algebra,
                                                        partition_mul(i, 5));
                    const auto& verified = supports.values()[i].emplace(partition_take(
                        certify_case_nastran_static_point_support(si, binding, qualified, row.set,
                                                                  row.grid, remaining, plan,
                                                                  point_diagnostic)));
                    point_work.charge(verified.call_info.scalar_operations);
                    point_work.visit(verified.call_info.partition_visits);
                }
                auto [chart, evidence] = finish<CaseComponentPgChart>(
                    si, std::move(qualified.shells_), rules, chart_limits, workspace, plan, token,
                    supports.values());
                return Result{std::move(chart), std::move(evidence), std::move(supports)};
            } else {
                auto [chart, evidence] = finish(si, std::move(qualified.shells_), rules,
                                                chart_limits, workspace, plan, token);
                return Result{std::move(chart), std::move(evidence)};
            }
        });
    }
};

core::Result<CaseGmshPgChart> prepare_case_gmsh_pg_chart(
    const io::SiCase& si, const io::detail::ExternalMeshSidecarBinding& binding,
    std::span<const CasePgRuleBinding> rules, const CaseGmshPgChartLimits& limits,
    core::Workspace& workspace, core::ResourcePlan& plan, const std::stop_token& stop,
    CaseGmshPgChartDiagnostic* diagnostic) noexcept {
    return CaseExternalPgChartBuilder::gmsh(si, binding, rules, limits, workspace, plan, stop,
                                            diagnostic);
}

core::Result<CaseNastranPgChart> prepare_case_nastran_pg_chart(
    const io::SiCase& si, const io::detail::ExternalMeshSidecarBinding& binding,
    const io::detail::NastranLaminateCards& quantities, std::span<const CasePgRuleBinding> rules,
    const CaseNastranPgChartLimits& limits, core::Workspace& workspace, core::ResourcePlan& plan,
    const std::stop_token& stop, CaseNastranPgSetDiagnostic* diagnostic) noexcept {
    return CaseExternalPgChartBuilder::nastran(si, binding, quantities, rules, limits, workspace,
                                               plan, stop, diagnostic);
}

core::Result<CaseNastranPointPgChart> prepare_case_nastran_pg_chart(
    const io::SiCase& si, const io::detail::ExternalMeshSidecarBinding& binding,
    const io::detail::NastranLaminateCards& quantities, std::span<const CasePgRuleBinding> rules,
    const CaseNastranPointPgChartLimits& limits, core::Workspace& workspace,
    core::ResourcePlan& plan, const std::stop_token& stop,
    CaseNastranPointPgChartDiagnostic* diagnostic) noexcept {
    if (diagnostic)
        *diagnostic = {};
    return CaseExternalPgChartBuilder::nastran<CaseNastranPointPgChart>(
        si, binding, quantities, rules, limits.base, workspace, plan, stop,
        diagnostic ? &diagnostic->shell : nullptr, &limits,
        diagnostic ? &diagnostic->support : nullptr);
}

core::Result<CasePgChart>
prepare_case_pg_chart(const io::SiCase& source, std::span<const CasePgRuleBinding> rules,
                      const CasePgChartLimits& limits, core::Workspace& workspace,
                      core::ResourcePlan& plan, std::stop_token stop) noexcept {
    return case_pg_chart_detail::Builder::prepare(source, rules, limits, nullptr, workspace, plan,
                                                  std::move(stop));
}

core::Result<CaseComponentPgChart>
prepare_case_component_pg_chart(const io::SiCase& source, std::span<const CasePgRuleBinding> rules,
                                const CasePgChartLimits& limits, core::Workspace& workspace,
                                core::ResourcePlan& plan, std::stop_token stop) noexcept {
    return case_pg_chart_detail::Builder::prepare<CaseComponentPgChart>(
        source, rules, limits, nullptr, workspace, plan, std::move(stop));
}

core::Result<CasePgChart> prepare_case_pg_motion_chart(
    const io::SiCase& source, std::span<const CasePgRuleBinding> rules,
    const CasePgChartLimits& limits, aero::detail::pchip::PchipInputStamp stamp,
    const CaseStructuralSupportLimits& support_limits, core::Workspace& workspace,
    aero::detail::pchip::CurveWorkspace& motion_workspace, core::ResourcePlan& plan,
    std::stop_token stop) noexcept {
    const MotionPreparation motion{stamp, support_limits, motion_workspace};
    return case_pg_chart_detail::Builder::prepare(source, rules, limits, &motion, workspace, plan,
                                                  std::move(stop));
}

} // namespace uvlas::coupling::detail
