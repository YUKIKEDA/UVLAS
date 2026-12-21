#include "case_pg_flat_observation_csv.hpp"

#include "case_beam_static.hpp"
#include "case_pg_flat_observation_budget.hpp"
#include "io/observation_csv.hpp"
#include "structure/pg_reference_projection.hpp"

#include <algorithm>
#include <bit>
#include <charconv>
#include <limits>

namespace uvlas::coupling::detail {
namespace {
using namespace structure::detail;
using namespace flat_observation_budget;
using core::FailureCode;
using Kind = CasePgFlatObservationKind;
using Column = io::detail::ObservationCsvColumn;
constexpr auto operation = core::Operation::WriteResults;

// Fixed path syntax plus all decimal digits of an unsigned 64-bit Case index.
using PointLabel = std::array<char, sizeof("/observations//origin") +
                                        std::numeric_limits<std::uint64_t>::digits10 + 1>;
std::string_view point_label(PointLabel& storage, std::uint64_t index, std::string_view suffix) {
    constexpr std::string_view prefix = "/observations/";
    auto* start = std::ranges::copy(prefix, storage.data()).out;
    auto* end = storage.data() + storage.size();
    const auto result = std::to_chars(start, end, index);
    if (result.ec != std::errc{})
        partition_fail(FailureCode::ResourceExceeded);
    auto* last = std::ranges::copy(suffix, result.ptr).out;
    return {storage.data(), last};
}

} // namespace

namespace flat_observation_budget {
using namespace structure::detail;
core::PlannedBuffer<std::size_t> selected_indices(const schema::Case& root,
                                                  ReferenceArithmetic& math) {
    const auto cadence = root.output.record().observations.record();
    if (cadence.every_steps.unsigned_value() != 1)
        partition_fail(FailureCode::Unsupported);
    const auto wanted = cadence.observations;
    if (wanted.size() == 0)
        return {};
    struct Location {
        std::uint64_t id{};
        std::size_t index{};
    };
    auto locations = partition_take(
        math.plan.allocate<Location>(partition_index(root.observations.size()), operation));
    auto lookup = locations.values();
    for (std::size_t i = 0; i < lookup.size(); ++i) {
        math.visit(1);
        const auto declaration = partition_take(root.observations.at(partition_index(i))).record();
        lookup[i] = {
            std::visit([](const auto& row) { return row.id.unsigned_value(); }, declaration), i};
    }
    const auto key = [&](const Location& item) {
        math.visit(1);
        return item.id;
    };
    std::ranges::sort(lookup, {}, key);
    auto result =
        partition_take(math.plan.allocate<std::size_t>(partition_index(wanted.size()), operation));
    for (std::size_t i = 0; i < result.size(); ++i) {
        math.visit(1);
        const auto id = partition_take(wanted.at(partition_index(i))).unsigned_value();
        const auto found = std::ranges::lower_bound(lookup, id, {}, key);
        if (found == lookup.end() || found->id != id)
            partition_fail(FailureCode::InvalidInput);
        result.values()[i] = found->index;
    }
    return result;
}

// Compute the smallest outward binary64 radius about the actual two retained words.
// Rounding the midpoint can move the farther endpoint to either side.
io::ScaledTwoWord enclose(const structure::PgMaterialEnclosure& interval, const R& allowance,
                          ReferenceArithmetic& math) {
    if (math.compare(interval.lower, interval.upper) > 0)
        partition_fail(FailureCode::InvalidInput);
    const R zero;
    const PgProjectionComparator compare{math, zero, 0};
    const auto mid = math.div(math.add(interval.lower, interval.upper), math.constant("2"));
    const auto words = pg_project_words(compare, mid, allowance, core::Precision::TwoWord);
    const auto center =
        math.add(reference_binary64(math, words.high), reference_binary64(math, words.low));
    const auto left = math.sub(center, interval.lower);
    const auto right = math.sub(interval.upper, center);
    const auto& needed = math.compare(left, right) > 0 ? left : right;
    double radius = pg_round_word(compare, needed);
    if (math.compare(reference_binary64(math, radius), needed) < 0) {
        auto bits = std::bit_cast<std::uint64_t>(radius);
        if (bits == pg_binary64_max_finite)
            partition_fail(FailureCode::PrecisionUnresolved);
        radius = std::bit_cast<double>(bits + 1);
    }
    if (math.compare(reference_binary64(math, radius), allowance) > 0)
        partition_fail(FailureCode::PrecisionUnresolved);
    return {words.high, words.low, radius, 0};
}

} // namespace flat_observation_budget

namespace {
void append_observation(const io::SiCase& source, const io::schema::ObservationBudget& budget,
                        const CasePgFlatEquilibriumObservation& observed, std::string_view point,
                        std::string_view basis, std::span<Column> columns,
                        std::span<io::SiEnclosure> values, ReferenceArithmetic& math) {
    const auto algebra = group_budget(budget.groups, Group::ItemAlgebra, math);
    if (!algebra)
        partition_fail(FailureCode::Unsupported);
    const bool material_point = observed.kind != Kind::Reaction;
    for (std::size_t axis = 0; axis < columns.size(); ++axis) {
        math.visit(1);
        const auto units = material_point ? metres : axis < 3 ? force : moment;
        const auto index = partition_index(axis);
        const auto scale =
            nonnegative_si(source, partition_take(budget.scale.at(index)), units, math);
        if (scale.sign() <= 0)
            partition_fail(FailureCode::InvalidInput);
        const auto full = component_budget(source, budget, index, scale, units, math);
        const auto share = component_budget(source, *algebra, index, scale, units, math);
        values[axis] =
            enclose(observed.values[axis], math.compare(full, share) < 0 ? full : share, math);
        columns[axis] = {observed.id,
                         axis,
                         observed.kind == Kind::Position ? "position"
                         : material_point                ? "displacement"
                         : axis < 3                      ? "reaction_force"
                                                         : "reaction_moment",
                         material_point ? "m"
                         : axis < 3     ? "N"
                                        : "N*m",
                         basis,
                         point,
                         {},
                         io::detail::ObservationSide::None};
    }
}
core::Result<core::PlannedBuffer<char>>
encode_rows(const io::SiCase& source, const CasePgFlatEquilibriumAccepted* accepted,
            std::span<const CasePgFlatEquilibriumObservation> rows, std::uint64_t checkpoint_number,
            const structure::PgReferenceLimits& limits, core::ResourcePlan& plan) noexcept {
    return core::guard_entry(
        operation, FailureCode::PrecisionUnresolved, {},
        [&]() -> core::Result<core::PlannedBuffer<char>> {
            try {
                ReferenceArithmetic math{limits, plan};
                math.cancel();
                const auto& checked = partition_take(source.source_case()).get();
                if (accepted && !io::detail::same_identity(accepted->identity().source,
                                                           partition_take(checked.identity())))
                    partition_fail(FailureCode::StaleGeneration);
                const auto root = partition_take(checked.root());
                const auto precision =
                    root.numerics.record().precision.record().returned.selected();
                if (precision != decltype(precision)::ItemRetained ||
                    root.observations.size() != rows.size() || rows.empty())
                    partition_fail(FailureCode::Unsupported);
                const auto selected = selected_indices(root, math);
                if (selected.size() == 0)
                    return core::PlannedBuffer<char>{};
                math.admit();
                std::uint64_t count = 0;
                for (const auto index : selected.values()) {
                    const auto& row = rows[index];
                    math.visit(1);
                    count = partition_add(count, row.kind == Kind::Reaction ? 6 : 3);
                }
                auto columns =
                    partition_take(plan.allocate<Column>(partition_index(count), operation));
                auto values = partition_take(
                    plan.allocate<io::SiEnclosure>(partition_index(count), operation));
                auto labels = partition_take(
                    plan.allocate<PointLabel>(partition_index(selected.size()), operation));
                core::PlannedBuffer<PointLabel> frames;
                std::size_t offset = 0;
                for (std::size_t slot = 0; slot < selected.size(); ++slot) {
                    const auto i = selected.values()[slot];
                    math.visit(1);
                    const auto& row = rows[i];
                    const auto definition =
                        partition_take(root.observations.at(partition_index(i))).record();
                    const auto add = [&](const auto& observation, Kind kind, std::size_t width) {
                        if (row.id.value() != observation.id.unsigned_value() || row.kind != kind)
                            partition_fail(FailureCode::StaleGeneration);
                        std::string_view basis = "world";
                        if (std::holds_alternative<schema::BasisExplicit>(
                                observation.basis.record())) {
                            if (frames.size() == 0)
                                frames = partition_take(plan.allocate<PointLabel>(
                                    partition_index(selected.size()), operation));
                            basis = point_label(frames.values()[slot], i, "/basis");
                        }
                        append_observation(
                            source, observation.budget.record(), row,
                            point_label(labels.values()[slot], i,
                                        kind == Kind::Reaction ? "/origin" : "/point"),
                            basis, columns.values().subspan(offset, width),
                            values.values().subspan(offset, width), math);
                        offset += width;
                    };
                    if (const auto* point = std::get_if<schema::ObservationPoint>(&definition)) {
                        add(*point, flat_point_kind(*point), 3);
                    } else if (const auto* support =
                                   std::get_if<schema::ObservationReaction>(&definition)) {
                        add(*support, Kind::Reaction, 6);
                    } else
                        partition_fail(FailureCode::Unsupported);
                }
                const std::array samples{
                    io::detail::ObservationCsvSample{{}, checkpoint_number, 0, values.values()}};
                return io::detail::encode_observation_csv(
                    columns.values(), samples,
                    {columns.values().size(), 1, PointLabel{}.size(),
                     static_cast<std::size_t>(plan.remaining_bytes())},
                    plan, limits.cancellation);
            } catch (const PartitionAbort& error) {
                return std::unexpected(
                    core::Failure{error.failure.code, operation, error.failure.details});
            }
        });
}

} // namespace

core::Result<core::PlannedBuffer<char>>
encode_flat_observations(const io::SiCase& source, const CasePgFlatEquilibriumAccepted& accepted,
                         std::uint64_t checkpoint_number,
                         const structure::PgReferenceLimits& limits,
                         core::ResourcePlan& plan) noexcept {
    return encode_rows(source, &accepted, accepted.observations(), checkpoint_number, limits, plan);
}

core::Result<core::PlannedBuffer<char>> run_beam_observations(const io::SiCase& source,
                                                              const CaseBeamChainReference& chain,
                                                              const CasePgReferenceLimits& limits,
                                                              core::ResourcePlan& plan) noexcept {
    const auto rows = static_axial::solve(source, chain, limits, plan);
    if (!rows)
        return std::unexpected(rows.error());
    return encode_rows(source, nullptr, rows->values(), 0, limits.geometry, plan);
}

} // namespace uvlas::coupling::detail
