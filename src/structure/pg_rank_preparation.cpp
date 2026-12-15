#include "pg_composed_basis.hpp"
#include "pg_rank_lift.hpp"
#include "pg_rank_witness.hpp"
#include "pg_reference_polynomials.hpp"

#include <limits>
#include <ranges>
#include <tuple>
#include <utility>

namespace uvlas::structure::detail {
using RankCoordinate = RankFraction<RankWide>;

struct RankCoordinateEntry {
    std::uint32_t basis = 0;
    RankCoordinate value;
};

struct RankCoordinateStore {
    using Block = core::PlannedBuffer<RankCoordinateEntry>;
    static constexpr std::uint64_t block_size = 64;

    [[nodiscard]] static std::uint64_t blocks_for(std::uint64_t count) noexcept {
        return count / block_size + (count % block_size != 0 ? 1 : 0);
    }

    [[nodiscard]] const RankCoordinateEntry& at(std::size_t i) const noexcept {
        return blocks.values()[i / block_size].values()[i % block_size];
    }

    void append(std::uint32_t basis, RankCoordinate value, core::ResourcePlan& plan) {
        if (used == capacity)
            partition_fail(core::FailureCode::ResourceExceeded);
        auto& block = blocks.values()[used / block_size];
        if (block.size() == 0)
            block = rank_allocate<RankCoordinateEntry>(plan, std::min(block_size, capacity - used));
        block.values()[used % block_size] = {basis, std::move(value)};
        ++used;
    }

    core::PlannedBuffer<Block> blocks;
    core::PlannedBuffer<std::size_t> offsets;
    std::uint64_t capacity = 0;
    std::size_t used = 0;
};

struct PgRankState {
    PgRankPreparationInfo info;
    RankWitness witness;
    std::array<PgCoefficientSource, rank_max_columns> provenance{};
    std::uint32_t columns = 0;
    std::uint32_t originals = 0;
    core::PlannedBuffer<PgRankRow> rows;
    core::PlannedBuffer<std::uint32_t> selected;
    core::PlannedBuffer<std::uint32_t> anchor_alias_prefix;
    core::PlannedBuffer<std::uint64_t> basis_offsets, recipe_offsets;
    core::PlannedBuffer<std::uint32_t> basis_rows;
    core::PlannedBuffer<RankFraction<RankCell>> basis_values;
    core::PlannedBuffer<RankSourceMap> recipe_values;
    RankCoordinateStore coordinates;
};
} // namespace uvlas::structure::detail

namespace uvlas::structure {
namespace {
using namespace detail;

inline void count_rank_state(RankSizer& size, const RankShape& shape,
                             std::uint64_t coordinate_count, bool replay) {
    size.add<PgRankState>(1);
    size.add<PgRankRow>(shape.rows);
    size.add<std::uint32_t>(partition_add(shape.rank_ceiling, shape.candidate_terms));
    size.add<std::uint32_t>(std::uint64_t{shape.originals} + 1);
    size.add<std::uint64_t>(std::uint64_t{shape.rank_ceiling} + 1);
    size.add<RankFraction<RankCell>>(shape.candidate_terms);
    size.add<RankSourceMap>(shape.map_terms);
    if (replay) {
        size.add<RankCoordinate>(coordinate_count);
    } else {
        size.add<RankCoordinateEntry>(coordinate_count);
        size.add<RankCoordinateStore::Block>(RankCoordinateStore::blocks_for(coordinate_count));
        size.add<std::size_t>(std::uint64_t{shape.candidates} + 1);
    }
}

[[nodiscard]] auto rank_state_storage(core::ResourcePlan& plan, const RankShape& shape,
                                      std::uint64_t coordinate_count, bool replay,
                                      RankBudget& budget) {
    auto state = rank_allocate<PgRankState>(plan, 1);
    auto& out = state.values().front();
    out.rows = rank_allocate<PgRankRow>(plan, shape.rows);
    out.selected = rank_allocate<std::uint32_t>(plan, shape.rank_ceiling);
    out.anchor_alias_prefix =
        rank_allocate<std::uint32_t>(plan, std::uint64_t{shape.originals} + 1);
    auto aliases = out.anchor_alias_prefix.values();
    aliases.front() = 0;
    const auto anchors = rank_required + shape.columns;
    for (std::uint32_t j = 0; j < shape.originals; ++j) {
        budget.charge();
        aliases[j + 1] = aliases[j] + (shape.map_counts[anchors + j] == 1 ? 1U : 0U);
    }
    if (!replay) {
        auto& store = out.coordinates;
        store.capacity = coordinate_count;
        store.blocks = rank_allocate<RankCoordinateStore::Block>(
            plan, RankCoordinateStore::blocks_for(coordinate_count));
        store.offsets = rank_allocate<std::size_t>(plan, std::uint64_t{shape.candidates} + 1);
    }
    out.columns = shape.columns;
    out.originals = shape.originals;
    fill_rank_rows(shape, out.rows.values());
    return state;
}

struct RankCoordinateColumn {
    const RankCoordinateStore& coordinates;
    std::size_t first = 0, last = 0;
    std::optional<std::size_t> unit;

    [[nodiscard]] const RankCoordinate& at(std::size_t row, RankBudget* budget = nullptr) const {
        static const RankCoordinate zero;
        static const RankCoordinate one{RankWide{1}, RankWide{1}};
        if (unit)
            return row == *unit ? one : zero;
        const auto indices = std::views::iota(first, last);
        const auto match = std::ranges::lower_bound(indices, row, {}, [&](std::size_t i) {
            if (budget != nullptr)
                budget->charge();
            return coordinates.at(i).basis;
        });
        if (match == indices.end())
            return zero;
        const auto& entry = coordinates.at(*match);
        return entry.basis == row ? entry.value : zero;
    }
};

[[nodiscard]] std::optional<std::size_t> rank_anchor_alias(const PgRankState& state,
                                                           std::size_t candidate) {
    const auto anchors = rank_required + state.columns;
    if (candidate < anchors)
        return std::nullopt;
    const auto raw = candidate - anchors;
    const auto aliases = state.anchor_alias_prefix.values();
    if (aliases[raw] == aliases[raw + 1])
        return std::nullopt;
    return rank_required + raw;
}

[[nodiscard]] RankCoordinateColumn rank_coordinate_column(const PgRankState& state,
                                                          std::size_t candidate,
                                                          RankBudget* budget = nullptr) {
    candidate = rank_anchor_alias(state, candidate).value_or(candidate);
    const auto selected = state.selected.values().first(state.info.rank);
    const auto found = std::lower_bound(selected.begin(), selected.end(), candidate,
                                        [budget](auto ordinal, auto target) {
                                            if (budget != nullptr)
                                                budget->charge();
                                            return ordinal < target;
                                        });
    if (found != selected.end() && *found == candidate)
        return {state.coordinates, 0, 0, static_cast<std::size_t>(found - selected.begin())};
    const auto offsets = state.coordinates.offsets.values();
    return {state.coordinates, offsets[candidate], offsets[candidate + 1], std::nullopt};
}

bool rank_proof_and_coordinates(const RankShape& shape, const RankColumns& columns,
                                const RankFactor& factor, RankLift& lift, PgRankState& out,
                                std::uint32_t prime, RankBudget& budget,
                                const PgRankState* previous, std::span<RankCoordinate> replay,
                                core::ResourcePlan& plan) {
    const auto r = factor.rank;
    out.info.rank = r;
    const auto selected = factor.selected.values().first(r);
    std::copy(selected.begin(), selected.end(), out.selected.values().begin());
    rank_pivot_matrix(columns, factor, lift, budget);
    const bool compare_columns = previous != nullptr && r == previous->info.rank &&
                                 shape.candidates == previous->info.candidates;
    bool coordinates_match = previous == nullptr || compare_columns;
    // A failed prime can leave allocated blocks. Reset their used prefix and
    // overwrite entries instead of charging another table on the next prime.
    out.coordinates.used = 0;
    for (std::uint32_t j = 0; j < shape.candidates; ++j) {
        const auto index = factor.prefix.values()[j];
        const bool basis_column = index < r && selected[index] == j;
        const auto alias = rank_anchor_alias(out, j);
        if (alias && basis_column)
            partition_fail(core::FailureCode::RankUnresolved);
        auto to = previous != nullptr ? replay.first(r) : std::span<RankCoordinate>{};
        budget.charge(r);
        if (basis_column) {
            // This column is the actual basis column. Check the same full-row
            // identity through the general source proof, including zeros.
            auto scaled = lift.scaled.values().first(r);
            std::fill(scaled.begin(), scaled.end(), RankWide{0});
            scaled[index] = 1;
            if (!rank_prove(columns, factor, lift, j, RankWide{1}, lift.residual.values(), false,
                            budget))
                partition_fail(core::FailureCode::RankUnresolved);
            if (previous != nullptr) {
                std::ranges::fill(to, RankCoordinate{});
                to[index].numerator = 1;
            }
        } else {
            rank_lift_column(columns, factor, lift, j, prime, budget);
            const auto from = lift.recovered.values();
            const auto canonical = alias && previous == nullptr
                                       ? std::optional{rank_coordinate_column(out, *alias, &budget)}
                                       : std::nullopt;
            for (std::uint32_t k = 0; k < r; ++k) {
                budget.charge();
                RankCoordinate coordinate;
                if (from[k].numerator != 0) {
                    // M_b y = M_j, therefore C_b (e_b/e_j)y = C_j.
                    auto n = rank_product(budget, from[k].numerator,
                                          RankWide{columns.column_scale.values()[selected[k]]});
                    auto d = rank_product(budget, from[k].denominator,
                                          RankWide{columns.column_scale.values()[j]});
                    coordinate = normalized_rank_fraction(budget, std::move(n), std::move(d));
                }
                if (canonical) {
                    if (!rank_equal_fraction(canonical->at(k, &budget), coordinate, budget))
                        partition_fail(core::FailureCode::RankUnresolved);
                } else if (previous != nullptr) {
                    to[k] = std::move(coordinate);
                } else if (coordinate.numerator != 0) {
                    out.coordinates.append(k, std::move(coordinate), plan);
                }
            }
        }
        if (previous == nullptr)
            out.coordinates.offsets.values()[j + 1] = out.coordinates.used;
        // A replay proves every column, then compares it before reusing this storage.
        if (compare_columns) {
            const auto saved = rank_coordinate_column(*previous, j, &budget);
            for (std::size_t k = 0; k < to.size(); ++k) {
                if (!rank_equal_fraction(saved.at(k, &budget), to[k], budget))
                    coordinates_match = false;
            }
        }
    }
    return coordinates_match;
}

[[nodiscard]] RankFraction<RankCell> rank_recipe_value(const RankInputMap& entry,
                                                       RankBudget& budget) {
    budget.charge();
    if (entry.coefficient == nullptr)
        return {RankCell{entry.negative ? -1 : 1}, RankCell{1}};
    const auto& native = ExactFactory::value(*entry.coefficient).backend();
    budget.charge(std::uint64_t{native.num().size()} + native.denom().size());
    auto value = rank_fraction<RankCell>(*entry.coefficient);
    if (entry.negative)
        value.numerator = -value.numerator;
    return value;
}

void own_rank_recipe(PgRankState& out, RankColumns& columns,
                     const PgCoefficientDictionary& dictionary, const RankShape& shape,
                     RankBudget& budget, core::ResourcePlan& plan) {
    const auto sources = partition_take(dictionary.columns());
    budget.charge(sources.size());
    std::copy(sources.begin(), sources.end(), out.provenance.begin());
    out.recipe_values = rank_allocate<RankSourceMap>(plan, shape.map_terms);
    const auto borrowed = columns.map_entries.values();
    auto owned = out.recipe_values.values();
    for (std::size_t i = 0; i < borrowed.size(); ++i) {
        const auto& entry = borrowed[i];
        owned[i] = {entry.source, rank_recipe_value(entry, budget)};
    }
    out.recipe_offsets = std::move(columns.map_offsets);
}

[[nodiscard]] std::span<const RankSourceMap> rank_recipe(const PgRankState& out,
                                                         std::size_t candidate) {
    const auto offsets = out.recipe_offsets.values();
    const auto start = static_cast<std::size_t>(offsets[candidate]);
    const auto stop = static_cast<std::size_t>(offsets[candidate + 1]);
    return out.recipe_values.values().subspan(start, stop - start);
}

void rank_match_recipe(const PgRankState& previous, const PgCoefficientDictionary& dictionary,
                       const RankShape& shape, RankBudget& budget) {
    const auto sources = partition_take(dictionary.columns());
    budget.charge();
    if (shape.columns != previous.columns || shape.originals != previous.originals)
        partition_fail(core::FailureCode::StaleGeneration);
    for (std::size_t i = 0; i < sources.size(); ++i) {
        budget.charge();
        const auto& a = previous.provenance[i];
        const auto& b = sources[i];
        if (a.kind != b.kind || a.first != b.first || a.second != b.second ||
            a.component != b.component || a.axis != b.axis || a.original != b.original)
            partition_fail(core::FailureCode::StaleGeneration);
    }

    std::array<std::size_t, rank_max_candidates> counts{};
    rank_map_terms(dictionary, shape, [&](std::uint32_t candidate, const RankInputMap& entry) {
        budget.charge();
        if (candidate >= shape.candidates)
            partition_fail(core::FailureCode::RankUnresolved);
        const auto saved = rank_recipe(previous, candidate);
        const auto i = counts[candidate]++;
        if (i >= saved.size() || saved[i].source != entry.source ||
            !rank_equal_fraction(saved[i].coefficient, rank_recipe_value(entry, budget), budget))
            partition_fail(core::FailureCode::StaleGeneration);
    });
    for (std::size_t candidate = 0; candidate < shape.candidates; ++candidate) {
        budget.charge();
        if (counts[candidate] != rank_recipe(previous, candidate).size())
            partition_fail(core::FailureCode::StaleGeneration);
    }
}

void rank_own_basis(const RankShape& shape, const RankColumns& columns, const RankFactor& factor,
                    PgRankState& out, RankBudget& budget, core::ResourcePlan& plan) {
    const auto selected = factor.selected.values().first(factor.rank);
    std::uint64_t terms = 0;
    for (const auto j : selected) {
        budget.charge();
        terms = partition_add(terms, columns.values.column(j).size());
    }
    out.basis_offsets = rank_allocate<std::uint64_t>(plan, factor.rank + 1);
    out.basis_rows = rank_allocate<std::uint32_t>(plan, terms);
    out.basis_values = rank_allocate<RankFraction<RankCell>>(plan, terms);

    std::uint64_t position = 0;
    for (std::uint32_t k = 0; k < factor.rank; ++k) {
        const auto j = selected[k];
        budget.charge();
        if (j < rank_required)
            ++out.info.independent_required;
        bool has_c = false, has_rp = false;
        for (const auto& entry : columns.values.column(j)) {
            budget.charge();
            auto denominator = rank_product(budget, RankWide{columns.row_scale.values()[entry.row]},
                                            RankWide{columns.column_scale.values()[j]});
            const auto value =
                normalized_rank_fraction(budget, RankWide{entry.value}, std::move(denominator));
            out.basis_rows.values()[static_cast<std::size_t>(position)] = entry.row;
            out.basis_values.values()[static_cast<std::size_t>(position++)] = {
                RankCell{value.numerator}, RankCell{value.denominator}};
            if (out.rows.values()[entry.row].field == PgCoefficientField::C)
                has_c = true;
            else
                has_rp = true;
        }
        if (has_c && has_rp)
            partition_fail(core::FailureCode::RankUnresolved);
        if (has_c)
            ++out.info.rank_c;
        out.basis_offsets.values()[k + 1] = position;
    }
    out.info.active_rows = shape.rows;
    out.info.anchor_rows = shape.trace_rows;
    out.info.candidates = shape.candidates;
    out.info.rank = factor.rank;
    out.info.normalized_terms = columns.values.offsets.values()[shape.candidates];
    out.info.proof_rows = partition_mul(shape.rows, shape.candidates);
    out.info.verified_anchor_rows = partition_mul(shape.originals, shape.trace_rows);
}

[[nodiscard]] const PgRankState& rank_state(const core::PlannedBuffer<PgRankState>& buffer) {
    if (buffer.size() != 1)
        partition_fail(core::FailureCode::InvalidInput);
    return buffer.values().front();
}

[[nodiscard]] std::size_t rank_index(core::Index index, std::uint64_t count) {
    if (index < 0 || static_cast<std::uint64_t>(index) >= count)
        partition_fail(core::FailureCode::InvalidInput);
    return static_cast<std::size_t>(index);
}

[[nodiscard]] ExactRational rank_read_coordinate(const PgRankState& state, PgRankBasisColumn basis,
                                                 std::size_t candidate, const ExactLimits& limits,
                                                 core::ResourcePlan& plan) {
    const auto k = rank_index(basis.value, state.info.rank);
    return rank_exact(rank_coordinate_column(state, candidate).at(k), limits, plan);
}

[[nodiscard]] core::PlannedBuffer<PgRankState>
prepare_rank_state(const PgCoefficientDictionary& dictionary,
                   const PgIntegrationPartition& partition, RankBudget& budget,
                   core::ResourcePlan& plan, const PgRankState* previous) {
    const auto shape = count_rank_input(dictionary, partition, budget);
    const auto domain_count = count_rank_domain(partition, budget);
    if (previous != nullptr) {
        rank_match_witness(previous->witness, partition_take(dictionary.graph()), partition,
                           domain_count, budget);
        rank_match_recipe(*previous, dictionary, shape, budget);
    }
    RankSizer forecast;
    count_rank_columns(forecast, shape);
    count_rank_factor(forecast, shape);
    count_rank_lift(forecast, shape);
    // An anchor recipe with no correction is only the earlier original column.
    // Exclude these aliases as well as the proved unit columns from the table.
    const auto anchors = rank_required + shape.columns;
    const auto anchor_recipes = std::span{shape.map_counts}.subspan(anchors, shape.originals);
    budget.charge(anchor_recipes.size());
    const auto aliases = static_cast<std::uint32_t>(std::ranges::count(anchor_recipes, 1U));
    const auto distinct = shape.candidates - aliases;
    const auto largest = std::min(shape.rank_ceiling, distinct / 2);
    const auto coordinate_count =
        previous == nullptr ? partition_mul(largest, distinct - largest) : shape.rank_ceiling;
    count_rank_state(forecast, shape, coordinate_count, previous != nullptr);
    count_rank_witness(forecast, domain_count);
    if (forecast.bytes > budget.limits.maximum_payload_bytes ||
        forecast.bytes > plan.remaining_bytes())
        partition_fail(core::FailureCode::ResourceExceeded);

    const auto starting = plan.allocated_bytes();
    auto state = rank_state_storage(plan, shape, coordinate_count, previous != nullptr, budget);
    auto replay = rank_allocate<RankCoordinate>(plan, previous != nullptr ? coordinate_count : 0);
    auto& out = state.values().front();
    fill_rank_witness(out.witness, dictionary, partition, domain_count, budget, plan);
    auto columns = assemble_rank_columns(dictionary, shape, budget, plan);
    auto factor = rank_factor_storage(plan, shape);
    auto lift = rank_lift_storage(plan, shape);
    rank_order_rows(shape, columns.values, factor, budget);
    for (const auto prime : rank_primes) {
        bool coordinates_match = false;
        try {
            rank_discover(shape, columns, factor, prime, budget);
            coordinates_match = rank_proof_and_coordinates(shape, columns, factor, lift, out, prime,
                                                           budget, previous, replay.values(), plan);
        } catch (const PartitionAbort& error) {
            if (error.failure.code == core::FailureCode::RankUnresolved)
                continue;
            throw;
        }
        if (!coordinates_match)
            partition_fail(core::FailureCode::RankUnresolved);
        rank_own_basis(shape, columns, factor, out, budget, plan);
        own_rank_recipe(out, columns, dictionary, shape, budget, plan);
        budget.charge();
        out.info.prime = prime;
        out.info.steps = budget.steps;
        out.info.preflight_bytes = forecast.bytes;
        out.info.allocated_payload_bytes = plan.allocated_bytes() - starting;
        if (out.info.allocated_payload_bytes > forecast.bytes)
            partition_fail(core::FailureCode::ResourceExceeded);
        return state;
    }
    partition_fail(core::FailureCode::RankUnresolved);
}

template <class T>
void rank_compare(std::span<const T> a, std::span<const T> b, RankBudget& budget) {
    budget.charge(a.size());
    if (!std::ranges::equal(a, b))
        partition_fail(core::FailureCode::RankUnresolved);
}

void rank_compare_result(const PgRankState& a, const PgRankState& b, RankBudget& budget) {
    if (a.info.rank != b.info.rank || a.info.rank_c != b.info.rank_c ||
        a.info.independent_required != b.info.independent_required ||
        a.info.active_rows != b.info.active_rows || a.info.candidates != b.info.candidates)
        partition_fail(core::FailureCode::RankUnresolved);
    const auto r = static_cast<std::size_t>(a.info.rank);
    rank_compare(a.selected.values().first(r), b.selected.values().first(r), budget);
    rank_compare(a.basis_offsets.values(), b.basis_offsets.values(), budget);
    rank_compare(a.basis_rows.values(), b.basis_rows.values(), budget);
    const auto rows = a.rows.values();
    for (std::size_t i = 0; i < rows.size(); ++i) {
        budget.charge();
        const auto& x = rows[i];
        const auto& y = b.rows.values()[i];
        if (x.field != y.field || x.cell != y.cell || x.powers.first != y.powers.first ||
            x.powers.second != y.powers.second)
            partition_fail(core::FailureCode::RankUnresolved);
    }
    for (std::size_t i = 0; i < a.basis_values.size(); ++i)
        if (!rank_equal_fraction(a.basis_values.values()[i], b.basis_values.values()[i], budget))
            partition_fail(core::FailureCode::RankUnresolved);
    // Every source recipe was matched against the current input before replaying.
    // The identical selected ordinals therefore also certify the same T.
}

template <class T, class F>
core::Result<T> rank_entry(F&& fn, const PgRankPreparationLimits& limits,
                           core::Workspace& workspace) noexcept {
    return partition_entry([&]() -> core::Result<T> {
        try {
            const auto lease = partition_take(workspace.acquire());
            static_cast<void>(lease);
            auto budget = RankBudget{limits};
            budget.charge(0);
            if (limits.maximum_digits == 0 || limits.maximum_digits > 128)
                partition_fail(core::FailureCode::ResourceExceeded);
            return fn(budget);
        } catch (const std::overflow_error&) {
            partition_fail(core::FailureCode::ResourceExceeded);
        } catch (const std::range_error&) {
            partition_fail(core::FailureCode::ResourceExceeded);
        }
    });
}

} // namespace

PgRankPreparation::PgRankPreparation(core::PlannedBuffer<PgRankState> state) noexcept
    : state_(std::move(state)) {}
PgRankPreparation::PgRankPreparation(PgRankPreparation&&) noexcept = default;
PgRankPreparation& PgRankPreparation::operator=(PgRankPreparation&&) noexcept = default;
PgRankPreparation::~PgRankPreparation() = default;

core::Result<PgRankPreparation>
PgRankPreparation::prepare(const PgCoefficientDictionary& dictionary,
                           const PgIntegrationPartition& partition,
                           const PgRankPreparationLimits& limits, core::Workspace& workspace,
                           core::ResourcePlan& plan) noexcept {
    return rank_entry<PgRankPreparation>(
        [&](RankBudget& budget) -> core::Result<PgRankPreparation> {
            return PgRankPreparation{
                prepare_rank_state(dictionary, partition, budget, plan, nullptr)};
        },
        limits, workspace);
}

core::Result<PgRankValidationInfo>
PgRankPreparation::validate_for(const PgCoefficientDictionary& dictionary,
                                const PgIntegrationPartition& partition,
                                const PgRankPreparationLimits& limits, core::Workspace& workspace,
                                core::ResourcePlan& plan) const noexcept {
    return rank_entry<PgRankValidationInfo>(
        [&](RankBudget& budget) -> core::Result<PgRankValidationInfo> {
            const auto& previous = rank_state(state_);
            const auto replay = prepare_rank_state(dictionary, partition, budget, plan, &previous);
            const auto& current = rank_state(replay);
            rank_compare_result(previous, current, budget);
            budget.charge(0);
            return PgRankValidationInfo{budget.steps, current.info.preflight_bytes,
                                        current.info.allocated_payload_bytes};
        },
        limits, workspace);
}

core::Result<std::span<const PgRankRow>> PgRankPreparation::rows() const& noexcept {
    return partition_entry([&]() -> core::Result<std::span<const PgRankRow>> {
        return rank_state(state_).rows.values();
    });
}
core::Result<std::span<const std::uint32_t>> PgRankPreparation::selected() const& noexcept {
    return partition_entry([&]() -> core::Result<std::span<const std::uint32_t>> {
        const auto& state = rank_state(state_);
        return state.selected.values().first(state.info.rank);
    });
}
core::Result<PgRankPreparationInfo> PgRankPreparation::preparation() const noexcept {
    return partition_entry(
        [&]() -> core::Result<PgRankPreparationInfo> { return rank_state(state_).info; });
}
core::Result<PgRankWitnessInfo> PgRankPreparation::witness() const noexcept {
    return partition_entry([&]() -> core::Result<PgRankWitnessInfo> {
        const auto& source = rank_state(state_).witness;
        return PgRankWitnessInfo{source.n,
                                 source.convention,
                                 source.recipe_version,
                                 source.reduction_version,
                                 source.height_count,
                                 source.domain.size(),
                                 source.activity_count,
                                 source.graph_identity};
    });
}

core::Result<PgRankChartParameters>
PgRankPreparation::source_chart(const ExactLimits& limits,
                                core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankChartParameters> {
        const auto& source = rank_state(state_).witness;
        return PgRankChartParameters{rank_exact(source.x0, limits, plan),
                                     rank_exact(source.width, limits, plan),
                                     rank_exact(source.skew, limits, plan)};
    });
}

core::Result<PgRankHeightTerm>
PgRankPreparation::source_height(core::Index index, const ExactLimits& limits,
                                 core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankHeightTerm> {
        const auto& source = rank_state(state_).witness;
        const auto& value = source.height[rank_index(index, source.height_count)];
        return PgRankHeightTerm{value.powers, rank_exact(value.coefficient, limits, plan)};
    });
}

core::Result<PgRankDomainPoint>
PgRankPreparation::source_domain(core::Index index, const ExactLimits& limits,
                                 core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankDomainPoint> {
        const auto& source = rank_state(state_).witness;
        const auto& value = source.domain.values()[rank_index(index, source.domain.size())];
        return PgRankDomainPoint{rank_exact(value.s, limits, plan),
                                 rank_exact(value.t, limits, plan)};
    });
}

core::Result<PgRankActivityCell>
PgRankPreparation::source_activity(core::Index index, const ExactLimits& limits,
                                   core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankActivityCell> {
        const auto& source = rank_state(state_).witness;
        const auto& value = source.activity[rank_index(index, source.activity_count)];
        return PgRankActivityCell{value.cell, rank_exact(value.area, limits, plan), value.active};
    });
}

core::Result<std::span<const PgCoefficientSource>> PgRankPreparation::provenance() const& noexcept {
    return partition_entry([&]() -> core::Result<std::span<const PgCoefficientSource>> {
        const auto& state = rank_state(state_);
        return std::span{state.provenance}.first(state.columns);
    });
}

core::Result<std::uint64_t>
PgRankPreparation::recipe_terms(PgRankRequiredColumn target) const noexcept {
    return partition_entry([&]() -> core::Result<std::uint64_t> {
        return rank_recipe(rank_state(state_), rank_index(target.value, rank_required)).size();
    });
}

core::Result<std::uint64_t>
PgRankPreparation::recipe_terms(PgRankAnchorColumn target) const noexcept {
    return partition_entry([&]() -> core::Result<std::uint64_t> {
        const auto& state = rank_state(state_);
        return rank_recipe(state, rank_required + state.columns +
                                      rank_index(target.value, state.originals))
            .size();
    });
}

core::Result<PgRankRecipeTerm> PgRankPreparation::recipe(PgRankRequiredColumn target,
                                                         core::Index term,
                                                         const ExactLimits& limits,
                                                         core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankRecipeTerm> {
        const auto values =
            rank_recipe(rank_state(state_), rank_index(target.value, rank_required));
        const auto& entry = values[rank_index(term, values.size())];
        return PgRankRecipeTerm{{entry.source}, rank_exact(entry.coefficient, limits, plan)};
    });
}

core::Result<PgRankRecipeTerm> PgRankPreparation::recipe(PgRankAnchorColumn target,
                                                         core::Index term,
                                                         const ExactLimits& limits,
                                                         core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<PgRankRecipeTerm> {
        const auto& state = rank_state(state_);
        const auto values = rank_recipe(state, rank_required + state.columns +
                                                   rank_index(target.value, state.originals));
        const auto& entry = values[rank_index(term, values.size())];
        return PgRankRecipeTerm{{entry.source}, rank_exact(entry.coefficient, limits, plan)};
    });
}

core::Result<std::optional<PgRankTranslationAxis>>
PgRankPreparation::translation_axis(PgRankRequiredColumn target) const noexcept {
    return partition_entry([&]() -> core::Result<std::optional<PgRankTranslationAxis>> {
        static_cast<void>(rank_state(state_));
        const auto index = rank_index(target.value, rank_required);
        constexpr std::array axes{PgRankTranslationAxis::X, PgRankTranslationAxis::Y,
                                  PgRankTranslationAxis::Z};
        if (index < rank_required - axes.size())
            return std::nullopt;
        return axes[index - (rank_required - axes.size())];
    });
}

std::array<std::array<ExactRational, 3>, 3> PgRankPreparation::basis_cell_jet(
    ReferenceArithmetic& math, PgRankBasisColumn column, PgCellIndex cell, const ExactRational& u,
    const ExactRational& v, const ExactRational& axis_scale, bool derivatives,
    PgRankMonomialPowers* powers, std::array<ExactRational, 3>* scratch) const {
    const auto& state = rank_state(state_);
    math.visit(1);
    const auto k = rank_index(column.value, state.info.rank);
    const auto begin = static_cast<std::size_t>(state.basis_offsets.values()[k]);
    const auto end = static_cast<std::size_t>(state.basis_offsets.values()[k + 1]);
    const auto indices = state.basis_rows.values().subspan(begin, end - begin);
    const auto key = [&](std::uint32_t ordinal) {
        math.visit(1);
        const auto& row = state.rows.values()[ordinal];
        return std::tuple{row.field, row.cell.first, row.cell.second};
    };
    constexpr std::array fields{PgCoefficientField::R, PgCoefficientField::P,
                                PgCoefficientField::C};
    std::array<std::array<ExactRational, 3>, 3> jet{};
    const auto orders = std::span{reference_orders}.first(derivatives ? jet.front().size() : 1);
    for (std::size_t field = 0; field < fields.size(); ++field) {
        const auto target = std::tuple{fields[field], cell.first, cell.second};
        const auto first = std::partition_point(indices.begin(), indices.end(),
                                                [&](auto i) { return key(i) < target; });
        auto last = first;
        while (last != indices.end() && key(*last) == target)
            ++last;
        if (powers != nullptr) {
            const auto count = static_cast<std::size_t>(last - first);
            const auto offset = begin + static_cast<std::size_t>(first - indices.begin());
            auto exact = powers->common_sum(math, state.rows.values(), {first, last},
                                            state.basis_values.values().subspan(offset, count),
                                            scratch ? &(*scratch)[field] : nullptr);
            if (exact) {
                jet[field][0] = std::move(*exact);
                continue;
            }
        }
        for (auto term = first; term != last; ++term) {
            const auto& row = state.rows.values()[*term];
            const auto offset = begin + static_cast<std::size_t>(term - indices.begin());
            math.charge();
            const auto coefficient =
                rank_exact(state.basis_values.values()[offset], math.leaf_limits, math.plan);
            if (powers != nullptr) {
                jet[field][0] =
                    math.add(jet[field][0], powers->term(math, coefficient, row.powers));
                continue;
            }
            for (std::size_t i = 0; i < orders.size(); ++i) {
                const auto order = orders[i];
                if (order.first > row.powers.first || order.second > row.powers.second)
                    continue;
                auto value =
                    times_monomial(math, math.copy(coefficient), row.powers.first, order.first, u);
                value = times_monomial(math, std::move(value), row.powers.second, order.second, v);
                jet[field][i] = math.add(jet[field][i], value);
            }
        }
        for (std::size_t i = 1; i < orders.size(); ++i)
            jet[field][i] = math.mul(jet[field][i], axis_scale);
    }
    return jet;
}

bool PgRankMonomialPowers::fits(const ExactRational& u, const ExactRational& v,
                                const ExactLimits& limits) {
    // The validated rank dictionaries bound the total degree and store the
    // coefficients in RankCell. Bound the products before any cancellation.
    const auto width =
        partition_add(std::numeric_limits<RankCell>::digits,
                      partition_mul(degree, std::max(partition_bits(u), partition_bits(v))));
    return width <= std::min(limits.maximum_value_bits, limits.maximum_work_bits);
}

const ExactRational& PgRankMonomialPowers::Axis::power(ReferenceArithmetic& math,
                                                       std::size_t exponent) {
    if (exponent == 1)
        return coordinate;
    while (last_power < exponent) {
        auto& next = values[last_power - 1];
        next = math.mul(last_power == 1 ? coordinate : values[last_power - 2], coordinate);
        ++last_power;
    }
    return values[exponent - 2];
}

ExactRational PgRankMonomialPowers::term(ReferenceArithmetic& math,
                                         const ExactRational& coefficient, ExactPowers exponents) {
    const auto a = static_cast<std::size_t>(exponents.first);
    const auto b = static_cast<std::size_t>(exponents.second);
    if (a == 0)
        return b == 0 ? math.copy(coefficient) : math.mul(coefficient, v_.power(math, b));
    if (b != 0 && reuse_ != Reuse::Axis) {
        // Positive mixed powers occupy consecutive diagonals of the degree bound.
        const auto order = a + b;
        auto& mixed = mixed_[(order - 2) * (order - 1) / 2 + a - 1];
        if (const auto& ready = mixed)
            return math.mul(coefficient, *ready);
        const auto& stored = mixed.emplace(math.mul(u_.power(math, a), v_.power(math, b)));
        return math.mul(coefficient, stored);
    }
    auto value = math.mul(coefficient, u_.power(math, a));
    if (b != 0)
        value = math.mul(value, v_.power(math, b));
    return value;
}

const Integer& PgRankMonomialPowers::IntegerPowers::power(const IntegerBackend& base,
                                                          std::size_t exponent) {
    values[0] = 1;
    while (initialized < exponent) {
        values[initialized + 1] = values[initialized] * Integer{base};
        ++initialized;
    }
    return values[exponent];
}

std::optional<ExactRational>
PgRankMonomialPowers::common_sum(ReferenceArithmetic& math, std::span<const PgRankRow> rows,
                                 std::span<const std::uint32_t> indices,
                                 std::span<const RankFraction<RankCell>> coefficients,
                                 ExactRational* scratch) {
    if (reuse_ != Reuse::CommonDenominator || coefficients.size() <= 1)
        return std::nullopt;
    // Charge the same scalar work as the mixed-power path: load, scale and
    // accumulate one coefficient. The width check also bounds the integer work.
    const auto steps = partition_mul(3, coefficients.size());
    if (steps > math.limits.maximum_scalar_operations - math.scalar_operations)
        return std::nullopt;

    ExactPowers previous{-1, -1};
    std::size_t max_u = 0, max_v = 0;
    std::uint64_t numerator_bits = 0, coefficient_denominator_bits = 1;
    for (std::size_t i = 0; i < indices.size(); ++i) {
        math.cancel();
        const auto powers = rows[indices[i]].powers;
        if (std::tie(powers.first, powers.second) <= std::tie(previous.first, previous.second))
            return std::nullopt;
        previous = powers;
        max_u = std::max(max_u, static_cast<std::size_t>(powers.first));
        max_v = std::max(max_v, static_cast<std::size_t>(powers.second));
        numerator_bits = std::max(numerator_bits, rank_bits(coefficients[i].numerator));
        const auto bits = rank_bits(coefficients[i].denominator);
        if (bits > 1)
            coefficient_denominator_bits = partition_add(coefficient_denominator_bits, bits);
    }
    const auto coordinate_bits = partition_add(partition_mul(max_u, partition_bits(u_.coordinate)),
                                               partition_mul(max_v, partition_bits(v_.coordinate)));
    const auto numerator_bound = partition_add(numerator_bits, partition_log(indices.size()));
    const auto denominator_bound = partition_add(coordinate_bits, coefficient_denominator_bits);
    const auto width = partition_add(denominator_bound, numerator_bound);
    if (width > math.leaf_limits.maximum_value_bits)
        return std::nullopt;
    const auto admitted = exact_rational_admission(math.leaf_limits, width, 0);
    if (!admitted) {
        if (admitted.error().code == core::FailureCode::ResourceExceeded)
            return std::nullopt;
        throw PartitionAbort{admitted.error()};
    }

    // The product bounds the coefficient LCM before any arbitrary-precision
    // arithmetic. Reduce the completed sum just once.
    math.charge(steps);
    Integer coefficient_denominator = 1;
    for (const auto& coefficient : coefficients) {
        math.cancel();
        const Integer denominator{coefficient.denominator};
        if (coefficient_denominator % denominator != 0) {
            const Integer divisor =
                boost::multiprecision::gcd(coefficient_denominator, denominator);
            coefficient_denominator *= denominator / divisor;
        }
    }
    const auto& u = ExactFactory::value(u_.coordinate).backend();
    const auto& v = ExactFactory::value(v_.coordinate).backend();
    // Consume the canonical rows in descending (a,b), grouping by outer degree.
    // Each Horner accumulator homogenizes just the consumed suffix, so the old
    // common-denominator width bound also covers all partial accumulators.
    Integer sum = 0;
    auto i = indices.size();
    std::size_t outer_degree = max_u;
    while (i != 0) {
        math.cancel();
        const auto outer = rows[indices[i - 1]].powers.first;
        const auto a = static_cast<std::size_t>(outer);
        const auto max_inner = static_cast<std::size_t>(rows[indices[i - 1]].powers.second);
        auto inner_degree = max_inner;
        Integer inner = 0;
        do {
            --i;
            math.cancel();
            const auto b = static_cast<std::size_t>(rows[indices[i]].powers.second);
            if (b < inner_degree)
                inner *= v_num_.power(v.num(), inner_degree - b);
            Integer coefficient{coefficients[i].numerator};
            if (coefficients[i].denominator != 1)
                coefficient *= coefficient_denominator / Integer{coefficients[i].denominator};
            else if (coefficient_denominator != 1)
                coefficient *= coefficient_denominator;
            if (b < max_inner)
                coefficient *= v_den_.power(v.denom(), max_inner - b);
            inner += coefficient;
            inner_degree = b;
        } while (i != 0 && rows[indices[i - 1]].powers.first == outer);
        if (inner_degree != 0)
            inner *= v_num_.power(v.num(), inner_degree);
        if (max_inner < max_v)
            inner *= v_den_.power(v.denom(), max_v - max_inner);
        if (a < outer_degree)
            sum *= u_num_.power(u.num(), outer_degree - a);
        if (a < max_u)
            inner *= u_den_.power(u.denom(), max_u - a);
        sum += inner;
        outer_degree = a;
    }
    if (outer_degree != 0)
        sum *= u_num_.power(u.num(), outer_degree);
    if (sum == 0)
        return ExactRational{};
    Integer den = coefficient_denominator * u_den_.power(u.denom(), max_u);
    den *= v_den_.power(v.denom(), max_v);
    const Integer divisor = boost::multiprecision::gcd(rank_abs(sum), den);
    sum /= divisor;
    den /= divisor;
    return rank_exact(RankFraction<Integer>{std::move(sum), std::move(den)}, math.leaf_limits,
                      math.plan, scratch);
}

core::Result<std::span<const std::uint32_t>>
PgRankPreparation::basis_indices(PgRankBasisColumn column) const& noexcept {
    return partition_entry([&]() -> core::Result<std::span<const std::uint32_t>> {
        const auto& state = rank_state(state_);
        const auto k = rank_index(column.value, state.info.rank);
        const auto start = static_cast<std::size_t>(state.basis_offsets.values()[k]);
        const auto end = static_cast<std::size_t>(state.basis_offsets.values()[k + 1]);
        return state.basis_rows.values().subspan(start, end - start);
    });
}

detail::PgComposedBasis::SourceColumn
detail::PgComposedBasis::source_column(const PgRankPreparation& rank, PgRankBasisColumn column) {
    const auto& state = rank_state(rank.state_);
    const auto k = rank_index(column.value, state.info.rank);
    const auto start = static_cast<std::size_t>(state.basis_offsets.values()[k]);
    const auto end = static_cast<std::size_t>(state.basis_offsets.values()[k + 1]);
    return {state.basis_rows.values().subspan(start, end - start),
            state.basis_values.values().subspan(start, end - start)};
}

core::Result<ExactRational> PgRankPreparation::basis(PgRankBasisColumn column, core::Index row,
                                                     const ExactLimits& limits,
                                                     core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<ExactRational> {
        const auto& state = rank_state(state_);
        const auto k = rank_index(column.value, state.info.rank);
        const auto i = rank_index(row, state.info.active_rows);
        const auto begin = static_cast<std::size_t>(state.basis_offsets.values()[k]);
        const auto end = static_cast<std::size_t>(state.basis_offsets.values()[k + 1]);
        const auto rows = state.basis_rows.values().subspan(begin, end - begin);
        const auto found = std::lower_bound(rows.begin(), rows.end(), i);
        if (found == rows.end() || *found != i)
            return ExactRational{};
        return rank_exact(
            state.basis_values.values()[begin + static_cast<std::size_t>(found - rows.begin())],
            limits, plan);
    });
}
core::Result<ExactRational> PgRankPreparation::source_map(PgRankBasisColumn column,
                                                          PgRankOriginalColumn source,
                                                          const ExactLimits& limits,
                                                          core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<ExactRational> {
        const auto& state = rank_state(state_);
        const auto k = rank_index(column.value, state.info.rank);
        const auto i = rank_index(source.value, state.columns);
        const auto values = rank_recipe(state, state.selected.values()[k]);
        ExactRational result;
        for (const auto& entry : values)
            if (entry.source == i) {
                auto value = rank_exact(entry.coefficient, limits, plan);
                result = partition_take(result.add(value, limits, plan));
            }
        return result;
    });
}
core::Result<ExactRational> PgRankPreparation::original(PgRankBasisColumn basis,
                                                        PgRankOriginalColumn original,
                                                        const ExactLimits& limits,
                                                        core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<ExactRational> {
        const auto& state = rank_state(state_);
        const auto j = rank_index(original.value, state.columns);
        return rank_read_coordinate(state, basis, rank_required + j, limits, plan);
    });
}
core::Result<ExactRational> PgRankPreparation::required(PgRankBasisColumn basis,
                                                        PgRankRequiredColumn required,
                                                        const ExactLimits& limits,
                                                        core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<ExactRational> {
        const auto& state = rank_state(state_);
        return rank_read_coordinate(state, basis, rank_index(required.value, rank_required), limits,
                                    plan);
    });
}
core::Result<ExactRational> PgRankPreparation::anchor(PgRankBasisColumn basis,
                                                      PgRankAnchorColumn anchor,
                                                      const ExactLimits& limits,
                                                      core::ResourcePlan& plan) const noexcept {
    return partition_entry([&]() -> core::Result<ExactRational> {
        const auto& state = rank_state(state_);
        const auto j = rank_index(anchor.value, state.originals);
        return rank_read_coordinate(state, basis, rank_required + state.columns + j, limits, plan);
    });
}

} // namespace uvlas::structure
